#!/usr/bin/env python3
"""SEAMOBIO job engine (prototype 0.1).

Runs the analyses a user ticked, in the background, and writes two files that the website reads:
  OUTDIR/progress.json   state, percent, current step, per-step status, ETA (updated every second while running)
  OUTDIR/results.json    per-step results, parameters, commands, tool versions, input checksums, timings

Usage:
  seamobio_engine.py run JOB.json OUTDIR
  seamobio_engine.py status OUTDIR

JOB.json example:
  {"id": "demo", "analyses": ["check", "align", "tree"], "threads": 2,
   "inputs": {"fasta": "/path/seqs.fasta"}}
Analyses: check, align, tree, blast_pair, sanger, ngs_variants.   (tree needs align; both need inputs.fasta)
Inputs by analysis: check/align/tree -> fasta; blast_pair -> blast_query, blast_subject (fasta);
  sanger -> ab1 (+ optional reference); ngs_variants -> reference, reads1 (+ optional reads2).
Tool binaries are found on PATH, or in the folder named by the SEAMOBIO_BIN environment variable.
Prototype limits: no sandboxing yet (run inside a container before accepting uploads from the public).
"""
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time

ENGINE_VERSION = "0.1"
MAX_INPUT_BYTES = int(float(os.environ.get("SEAMOBIO_MAX_INPUT_MB", "5000")) * 1024 * 1024)   # [MAXIMUM FILE SIZE] to be set with the lab
STEP_TIMEOUT = int(float(os.environ.get("SEAMOBIO_STEP_TIMEOUT_MIN", "1440")) * 60)        # longest single tool run (the web layer also enforces a whole-job limit)
BIN = os.environ.get("SEAMOBIO_BIN")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def exe(name):
    return os.path.join(BIN, name) if BIN else name


class StepError(Exception):
    pass


class Ctx:
    def __init__(self, job, out):
        self.job, self.out = job, out
        self.threads = int(job.get("threads", 2))
        self.inputs = {}
        self.commands = []
        self.shared = {}

    def path(self, *p):
        return os.path.join(self.out, *p)

    def run(self, cmd, stdout_path=None, timeout=None):
        timeout = timeout or STEP_TIMEOUT
        self.commands.append(cmd)
        try:
            with open(stdout_path, "w") if stdout_path else open(os.devnull, "w") as fo:
                r = subprocess.run(cmd, stdout=fo if stdout_path else subprocess.PIPE, stderr=subprocess.PIPE,
                                   text=True, timeout=timeout)
        except FileNotFoundError:
            raise StepError(f"tool not found: {cmd[0]}")
        except subprocess.TimeoutExpired:
            raise StepError(f"timed out after {timeout // 60} minutes: {os.path.basename(cmd[0])}")
        if r.returncode != 0:
            err = (r.stderr or "")
            if r.returncode in (-9, -11, 137, 139) or re.search(r"Segmentation fault|bad_alloc|Cannot allocate memory|out of memory|Killed", err, re.I):
                raise StepError(f"{os.path.basename(cmd[0])} stopped, most likely because the computer ran out of memory. "
                                "Try a smaller input, or ask the lab to raise the memory limit.")
            raise StepError(f"{os.path.basename(cmd[0])} failed (exit {r.returncode}): {(r.stderr or '')[-400:].strip()}")
        return r.stdout if not stdout_path else ""


# ---------- helpers ----------
def read_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path, errors="replace"):
        line = line.rstrip("\n\r")
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:].strip(), []
        elif name is not None:
            buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def seq_type(recs):
    letters = "".join(s for _, s in recs[:50]).upper()
    if not letters:
        return "empty"
    nuc = sum(letters.count(c) for c in "ACGTUN-")
    return "nucleotide" if nuc / len(letters) > 0.9 else "protein"


def tool_version(name):
    flags = {"mafft": ["--version"], "iqtree3": ["--version"], "blastn": ["-version"], "blastp": ["-version"],
             "fastp": ["--version"], "bwa": [], "samtools": ["--version"], "bcftools": ["--version"]}[name]
    try:
        r = subprocess.run([exe(name)] + flags, capture_output=True, text=True, timeout=30)
    except Exception:
        return "not found"
    txt = (r.stdout + "\n" + r.stderr)
    if name == "bwa":
        m = re.search(r"Version:\s*(\S+)", txt)
        return m.group(1) if m else "unknown"
    for line in txt.splitlines():
        if line.strip():
            return line.strip()
    return "unknown"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------- steps ----------
def step_check(c):
    recs = read_fasta(c.inputs["fasta"])
    if not recs:
        raise StepError("no FASTA records found in the input file")
    kind = seq_type(recs)
    rows, ids = [], {}
    for name, s in recs:
        su = s.upper()
        row = {"id": name.split()[0], "length": len(s)}
        if kind == "nucleotide":
            row["gc_percent"] = round(100 * (su.count("G") + su.count("C")) / max(1, len(su) - su.count("N") - su.count("-")), 1)
            row["n_percent"] = round(100 * su.count("N") / max(1, len(su)), 2)
            row["invalid_chars"] = sorted(set(su) - set("ACGTUNRYSWKMBDHV-"))
        else:
            row["invalid_chars"] = sorted(set(su) - set("ACDEFGHIKLMNPQRSTVWYXBZUO*-"))
        ids[row["id"]] = ids.get(row["id"], 0) + 1
        rows.append(row)
    dup = [k for k, v in ids.items() if v > 1]
    warnings = []
    if dup:
        warnings.append(f"duplicate sequence IDs: {', '.join(dup[:5])}")
    if any(r["invalid_chars"] for r in rows):
        warnings.append("some records contain characters outside the expected alphabet")
    if any(r["length"] == 0 for r in rows):
        warnings.append("some records are empty")
    return {"type": kind, "records": len(rows), "min_length": min(r["length"] for r in rows),
            "max_length": max(r["length"] for r in rows), "per_record": rows[:1000],
            "per_record_note": (f"first 1000 of {len(rows)} records shown" if len(rows) > 1000 else None), "warnings": warnings}


def step_align(c):
    recs = read_fasta(c.inputs["fasta"])
    if len(recs) < 2:
        raise StepError("alignment needs at least 2 sequences")
    out = c.path("aligned.fasta")
    c.run([exe("mafft"), "--auto", "--thread", str(c.threads), "--quiet", c.inputs["fasta"]], stdout_path=out)
    al = read_fasta(out)
    if len(al) != len(recs):
        raise StepError("alignment returned a different number of sequences than the input")
    cols = len(al[0][1])
    gaps = sum(s.count("-") for _, s in al)
    c.shared["aligned"] = out
    return {"program": "mafft --auto", "sequences": len(al), "columns": cols,
            "gap_percent": round(100 * gaps / (cols * len(al)), 2), "file": "aligned.fasta"}


def step_tree(c):
    aln = c.shared.get("aligned")
    if not aln:
        raise StepError("tree needs a finished alignment")
    n = len(read_fasta(aln))
    if n < 3:
        raise StepError("a tree needs at least 3 sequences")
    kind = seq_type(read_fasta(aln))
    prefix = c.path("iq")
    # 1 thread by default: with 2 threads, identical runs gave identical topologies but 5 of 31 bootstrap supports differed by up to 1 point
    tthreads = int(c.job.get("tree_threads", 1))
    cmd = [exe("iqtree3"), "-s", aln, "-m", "MFP", "-T", str(tthreads), "--seed", "1", "--prefix", prefix, "-redo", "-quiet"]
    cmd += ["-st", "AA" if kind == "protein" else "DNA"]
    if n >= 4:
        cmd += ["-B", "1000"]
    c.run(cmd)
    rep = open(prefix + ".iqtree").read()
    model = re.search(r"Best-fit model according to BIC: (\S+)", rep)
    ll = re.search(r"Log-likelihood of the tree: (\S+)", rep)
    bic = re.search(r"Bayesian information criterion \(BIC\) score: (\S+)", rep)
    nwk = open(prefix + ".treefile").read().strip()
    sup = [float(x) for x in re.findall(r"\)(\d+(?:\.\d+)?):", nwk)]
    res = {"program": "IQ-TREE ModelFinder + ML" + (" + UFBoot (1000)" if n >= 4 else ""), "seed": 1, "threads": tthreads,
           "reproducible_bit_for_bit": tthreads == 1,
           "model": model.group(1) if model else None, "log_likelihood": float(ll.group(1)) if ll else None,
           "bic": float(bic.group(1)) if bic else None, "tips": n, "newick": nwk, "file": "iq.treefile"}
    if sup:
        res["support_min"], res["support_mean"] = min(sup), round(sum(sup) / len(sup), 1)
        res["nodes_support_ge_95"] = sum(1 for x in sup if x >= 95)
        res["nodes_total"] = len(sup)
    return res


def step_blast_pair(c):
    q, s = c.inputs["blast_query"], c.inputs["blast_subject"]
    kind = seq_type(read_fasta(q))
    if kind == "protein":
        prog, extra, params = "blastp", [], "blastp defaults: BLOSUM62, gap 11/1, word size 3 (BLAST+ command-line defaults)"
    else:
        prog, extra, params = "blastn", ["-task", "megablast"], "megablast defaults: match 1 / mismatch -2, word size 28"
    out = c.path("blast.json")
    c.run([exe(prog), "-query", q, "-subject", s, "-evalue", c.job.get("blast_evalue", "10"), "-outfmt", "15"] + extra, stdout_path=out)
    j = json.load(open(out))["BlastOutput2"][0]["report"]["results"]
    hits = (j.get("bl2seq") or j.get("search", {}).get("hits") and [j["search"]])[0]["hits"] if (j.get("bl2seq") or j.get("search")) else []
    hsps = []
    for h in hits:
        for x in h["hsps"]:
            hsps.append({"bit_score": round(x["bit_score"], 2), "evalue": x["evalue"], "identity": x["identity"],
                         "align_len": x["align_len"], "gaps": x["gaps"], "identity_percent": round(100 * x["identity"] / x["align_len"], 2),
                         "query_from": x["query_from"], "query_to": x["query_to"], "hit_from": x["hit_from"], "hit_to": x["hit_to"]})
    hsps.sort(key=lambda x: -x["bit_score"])
    return {"program": prog, "parameters": params, "blocks": len(hsps), "total_bit_score": round(sum(x["bit_score"] for x in hsps), 2),
            "top_blocks": hsps[:10]}


def step_sanger(c):
    try:
        import seamobio_sanger
    except ImportError as e:
        raise StepError(f"the Sanger step needs Biopython, which is not installed on this server ({e})")
    try:
        # "sanger_reference" lets a job run Sanger and NGS together with different references; "reference" still works alone
        rep = seamobio_sanger.report(c.inputs["ab1"], c.inputs.get("sanger_reference", c.inputs.get("reference")), het_ratio=float(c.job.get("het_ratio", 0.30)))
    except (ValueError, KeyError, OSError) as e:
        raise StepError(f"this does not look like a readable .ab1 trace file ({type(e).__name__}: {str(e)[:80]})")
    json.dump(rep, open(c.path("sanger.json"), "w"), indent=1)
    rep["program"] = "seamobio_sanger (Biopython ABI parser, Mott-style trim, local alignment)"
    return rep


def step_ngs_variants(c):
    ref, r1, r2 = c.inputs["reference"], c.inputs["reads1"], c.inputs.get("reads2")
    d = c.path("ngs")
    os.makedirs(d, exist_ok=True)
    shutil.copy(ref, f"{d}/ref.fa")
    t1, t2 = f"{d}/t1.fq", f"{d}/t2.fq"
    fp = [exe("fastp"), "-i", r1, "-o", t1, "-q", "20", "-l", "50", "-j", f"{d}/fastp.json", "-h", f"{d}/fastp.html", "-w", str(c.threads)]
    if r2:
        fp += ["-I", r2, "-O", t2]
    c.run(fp)
    qc = json.load(open(f"{d}/fastp.json"))["summary"]
    c.run([exe("bwa"), "index", f"{d}/ref.fa"])
    sam = f"{d}/aln.sam"
    c.run([exe("bwa"), "mem", "-t", str(c.threads), f"{d}/ref.fa", t1] + ([t2] if r2 else []), stdout_path=sam)
    c.run([exe("samtools"), "sort", "-@", str(c.threads), "-o", f"{d}/s.bam", sam])
    c.run([exe("samtools"), "index", f"{d}/s.bam"])
    os.remove(sam)
    flag = c.run([exe("samtools"), "flagstat", f"{d}/s.bam"])
    mapped = re.search(r"(\d+) \+ 0 mapped \(([\d.]+)%", flag)
    min_dp = int(c.job.get("min_depth", 10))
    c.commands.append([exe("samtools"), "depth", "-a", f"{d}/s.bam"])
    dproc = subprocess.Popen([exe("samtools"), "depth", "-a", f"{d}/s.bam"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    npos = dsum = dlow = 0           # streamed: a large genome never has to fit in memory
    for line in dproc.stdout:
        v = int(line.rsplit("\t", 1)[1])
        npos += 1
        dsum += v
        if v < min_dp:
            dlow += 1
    dproc.wait()
    ploidy = str(c.job.get("ploidy", 1))
    mp = subprocess.Popen([exe("bcftools"), "mpileup", "-f", f"{d}/ref.fa", "-Ou", "-d", "1000", "-a", "AD", f"{d}/s.bam"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    cl = subprocess.Popen([exe("bcftools"), "call", "-mv", "--ploidy", ploidy, "-Ou"], stdin=mp.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    mp.stdout.close()
    nm = subprocess.Popen([exe("bcftools"), "norm", "-f", f"{d}/ref.fa", "-Ov", "-o", f"{d}/calls.vcf"], stdin=cl.stdout, stderr=subprocess.DEVNULL)
    cl.stdout.close()
    nm.wait()
    c.commands.append(["bcftools mpileup | bcftools call -mv --ploidy " + ploidy + " | bcftools norm"])
    if nm.returncode != 0:
        raise StepError("variant calling pipeline failed")
    var, nvar = [], 0
    for line in open(f"{d}/calls.vcf"):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        dp = int(float(info.get("DP", 0)))
        if dp >= min_dp:
            nvar += 1
            if len(var) < 5000:
                var.append({"chrom": f[0], "pos": int(f[1]), "ref": f[3], "alt": f[4], "qual": float(f[5]), "depth": dp,
                        "type": "SNV" if len(f[3]) == 1 and len(f[4]) == 1 else "indel"})
    return {"pipeline": "fastp -> bwa mem -> samtools -> bcftools call", "ploidy": int(ploidy), "min_depth": min_dp,
            "reads_before": qc["before_filtering"]["total_reads"], "reads_after": qc["after_filtering"]["total_reads"],
            "mapped_percent": float(mapped.group(2)) if mapped else None,
            "mean_depth": round(dsum / npos, 1) if npos else None,
            "positions_below_min_depth_percent": round(100 * dlow / max(1, npos), 2),
            "variants_total": nvar, "variants": var, "file": "ngs/calls.vcf"}


STEPS = {
    "check": (step_check, "Sequence check", ["fasta"], [], ["fasta"]),
    "align": (step_align, "Multiple sequence alignment (MAFFT)", ["fasta"], [], ["mafft"]),
    "tree": (step_tree, "Phylogenetic tree (IQ-TREE)", ["fasta"], ["align"], ["iqtree3"]),
    "blast_pair": (step_blast_pair, "Pairwise BLAST", ["blast_query", "blast_subject"], [], ["blastn", "blastp"]),
    "sanger": (step_sanger, "Sanger trace report", ["ab1"], [], []),
    "ngs_variants": (step_ngs_variants, "NGS variant calling", ["reference", "reads1"], [], ["fastp", "bwa", "samtools", "bcftools"]),
}


def estimate(name, c):
    def size(k):
        return os.path.getsize(c.inputs[k]) if k in c.inputs else 0
    fa = size("fasta")
    if name == "check":
        return 1 + fa * 1e-7
    if name == "align":
        return 1 + fa * 1.5e-5
    if name == "tree":
        return 3 + fa * 2e-5
    if name == "blast_pair":
        return 2 + (size("blast_query") + size("blast_subject")) * 1e-6
    if name == "sanger":
        return 2 + size("ab1") * 1e-6
    if name == "ngs_variants":
        return 15 + (size("reads1") + size("reads2")) * 4e-6 + size("reference") * 3e-5
    return 5


# ---------- runner ----------
_WRITE_LOCK = threading.Lock()


def atomic_write(path, obj):
    """Write a JSON file so that a reader never sees half of it. Safe to call from two threads at once
    (the once-a-second progress ticker and the step runner both write progress.json)."""
    for attempt in range(5):
        try:
            text = json.dumps(obj, indent=1)       # the other thread may be editing obj: retry if it changes mid-way
            break
        except RuntimeError:
            time.sleep(0.01)
    else:
        text = json.dumps(obj, indent=1)
    with _WRITE_LOCK:
        tmp = f"{path}.{os.getpid()}.{threading.get_ident()}.tmp"
        with open(tmp, "w") as f:
            f.write(text)
        os.replace(tmp, path)


def run_job(job_path, out):
    job = json.load(open(job_path))
    os.makedirs(out, exist_ok=True)
    c = Ctx(job, out)
    analyses = job.get("analyses", [])
    unknown = [a for a in analyses if a not in STEPS]
    started = time.time()
    prog = {"job_id": job.get("id"), "state": "starting", "percent": 0, "current_step": None, "eta_seconds": None,
            "steps": [], "started": started, "updated": started}
    res = {"engine_version": ENGINE_VERSION, "job_id": job.get("id"), "analyses": analyses, "parameters": {k: v for k, v in job.items() if k not in ("inputs",)},
           "inputs": {}, "steps": {}, "tool_versions": {}, "state": "starting"}
    atomic_write(c.path("progress.json"), prog)
    if unknown:
        prog["state"] = res["state"] = "failed"
        prog["error"] = res["error"] = f"unknown analysis: {', '.join(unknown)}"
        atomic_write(c.path("progress.json"), prog)
        atomic_write(c.path("results.json"), res)
        return 1
    # copy and fingerprint inputs
    os.makedirs(c.path("input"), exist_ok=True)
    for key, p in job.get("inputs", {}).items():
        if not os.path.isfile(p):
            prog["state"] = res["state"] = "failed"
            prog["error"] = res["error"] = f"input file missing: {key}"
            atomic_write(c.path("progress.json"), prog)
            atomic_write(c.path("results.json"), res)
            return 1
        if os.path.getsize(p) > MAX_INPUT_BYTES:
            prog["state"] = res["state"] = "failed"
            prog["error"] = res["error"] = f"input too large: {key}"
            atomic_write(c.path("progress.json"), prog)
            atomic_write(c.path("results.json"), res)
            return 1
        safe = re.sub(r"[^A-Za-z0-9._-]", "_", os.path.basename(p))
        dst = c.path("input", f"{key}__{safe}")
        try:
            os.link(p, dst)          # same disk: no second copy of a large file
        except OSError:
            shutil.copy(p, dst)
        c.inputs[key] = dst
        res["inputs"][key] = {"name": os.path.basename(p), "bytes": os.path.getsize(dst), "sha256": sha256(dst)}
    est = {a: estimate(a, c) for a in analyses}
    prog["steps"] = [{"name": a, "label": STEPS[a][1], "status": "waiting", "estimate_seconds": round(est[a], 1)} for a in analyses]
    prog["state"] = "running"
    state = {"cur": None, "cur_start": None, "ratio": 1.0, "done_est": 0.0, "done_act": 0.0}
    stop = threading.Event()

    def push():
        now = time.time()
        total = sum(est.values()) or 1
        r = min(10.0, max(0.2, state["done_act"] / state["done_est"])) if state["done_est"] > 0 else 1.0
        running_part = 0.0
        remaining = sum(est[a] for a in analyses if next(s for s in prog["steps"] if s["name"] == a)["status"] == "waiting") * r
        if state["cur"]:
            el = now - state["cur_start"]
            e_run = est[state["cur"]] * r
            running_part = min(el / max(e_run, 1e-6), 0.95) * est[state["cur"]]
            remaining += max(e_run - el, 1.0)
        prog["percent"] = round(min(99.0, 100 * (state["done_est"] + running_part) / total), 1)
        prog["current_step"] = state["cur"]
        prog["eta_seconds"] = round(remaining) if (state["cur"] or remaining) else 0
        prog["updated"] = now
        try:
            atomic_write(c.path("progress.json"), prog)
        except OSError:
            pass                       # progress is advisory: a failed update must never stop the analysis

    def ticker():
        while not stop.wait(1.0):
            push()
    th = threading.Thread(target=ticker, daemon=True)
    th.start()
    failed = False
    for a in analyses:
        fn, label, needs_inputs, deps, tools = STEPS[a]
        st = next(s for s in prog["steps"] if s["name"] == a)
        missing = [k for k in needs_inputs if k not in c.inputs]
        bad_dep = [d for d in deps if res["steps"].get(d, {}).get("status") != "done"]
        if missing or bad_dep:
            st["status"] = "skipped"
            reason = (f"missing input: {', '.join(missing)}" if missing else f"needs {', '.join(bad_dep)} to finish first")
            st["reason"] = reason
            res["steps"][a] = {"status": "skipped", "reason": reason}
            state["done_est"] += est[a]
            continue
        st["status"] = "running"
        state["cur"], state["cur_start"] = a, time.time()
        c.commands = []
        t0 = time.time()
        try:
            r = fn(c)
            dt = time.time() - t0
            st["status"], st["seconds"] = "done", round(dt, 1)
            res["steps"][a] = {"status": "done", "seconds": round(dt, 1), "result": r, "commands": c.commands}
            for t in tools:
                if t != "fasta":
                    res["tool_versions"][t] = tool_version(t) if t in ("mafft", "iqtree3", "blastn", "blastp", "fastp", "bwa", "samtools", "bcftools") else "n/a"
        except StepError as e:
            dt = time.time() - t0
            failed = True
            st["status"], st["seconds"], st["error"] = "failed", round(dt, 1), str(e)
            res["steps"][a] = {"status": "failed", "seconds": round(dt, 1), "error": str(e), "commands": c.commands}
        except Exception as e:  # unexpected bug: record, do not crash the whole job silently
            dt = time.time() - t0
            failed = True
            st["status"], st["seconds"], st["error"] = "failed", round(dt, 1), f"internal error: {type(e).__name__}: {e}"
            res["steps"][a] = {"status": "failed", "seconds": round(dt, 1), "error": st["error"], "commands": c.commands}
        state["done_est"] += est[a]
        state["done_act"] += time.time() - t0
        state["cur"] = None
        push()
    stop.set()
    th.join(timeout=3)
    finished = time.time()
    any_done = any(s["status"] == "done" for s in prog["steps"])
    if not any_done and not failed:
        failed = True   # every step was skipped (missing inputs): nothing ran, so this must not look like a success
        res["error"] = prog["error"] = "no analysis could run: " + "; ".join(
            f"{s['name']}: {s.get('reason', 'skipped')}" for s in prog["steps"]) if prog["steps"] else "no analyses were selected"
    prog["state"] = res["state"] = "failed" if (failed and not any_done) else ("finished_with_errors" if failed else "finished")
    prog.update(percent=100.0 if not failed or any_done else prog["percent"], current_step=None, eta_seconds=0, finished=finished, updated=finished)
    res["started"], res["finished"], res["total_seconds"] = started, finished, round(finished - started, 1)
    atomic_write(c.path("results.json"), res)
    atomic_write(c.path("progress.json"), prog)
    return 0 if not failed else 2


def main(argv):
    if len(argv) >= 4 and argv[1] == "run":
        return run_job(argv[2], argv[3])
    if len(argv) >= 3 and argv[1] == "status":
        print(open(os.path.join(argv[2], "progress.json")).read())
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
