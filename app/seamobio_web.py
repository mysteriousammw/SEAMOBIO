#!/usr/bin/env python3
"""SEAMOBIO web layer (prototype 0.1, lab use).

One small program, Python standard library only (no packages to install or keep up to date).
It gives lab members a browser page to submit sequences, a queue that runs one job at a time,
live progress with an estimated finish time, a single-use results link, and results kept on disk.
The analyses themselves are run by seamobio_engine.py, which is unchanged in how it computes.

Start:   SEAMOBIO_PASSWORD='choose-a-lab-password' python3 seamobio_web.py
Open:    http://localhost:8000   (other lab computers: http://<this-computer-name>:8000)

Settings (environment variables):
  SEAMOBIO_PASSWORD        lab password (required; set SEAMOBIO_OPEN=1 only for a private demo on your own computer)
  SEAMOBIO_DATA            folder for uploads and results         (default ./seamobio-data)
  SEAMOBIO_HOST / PORT     listen address and port                (default 0.0.0.0 / 8000)
  SEAMOBIO_MAX_UPLOAD_MB   largest whole submission               (default 2000)  [set with the lab; uploads stream to disk]
  SEAMOBIO_MIN_FREE_MB     free disk space to keep after an upload (default 500)
  SEAMOBIO_MAX_QUEUE       jobs allowed to wait at once           (default 20)
  SEAMOBIO_JOB_MINUTES     longest time one job may run           (default 1440 = 24 hours)
  SEAMOBIO_THREADS         threads per job                        (default 2)
  SEAMOBIO_MEM_MB          memory cap per job, 0 = none           (default 0; the container sets its own cap)
  SEAMOBIO_RETENTION_DAYS  delete finished jobs older than this, 0 = keep forever (default 0)
  SEAMOBIO_HTTPS=1         mark cookies Secure (only when served over https)
  SEAMOBIO_BASE_URL        address people use to reach this site, put in e-mailed links, e.g. http://lab-pc:8000
  E-mail (optional; without SMTP_HOST the e-mail box is hidden and the link is shown on the job page):
  SEAMOBIO_SMTP_HOST / _PORT (587) / _USER / _PASSWORD / _FROM, SEAMOBIO_SMTP_MODE = starttls (default) | ssl | plain
Tool binaries are found on PATH or in the folder named by SEAMOBIO_BIN (same as the engine).
"""
import base64
import hashlib
import hmac
import html
import http.server
import json
import os
import re
import secrets
import shutil
import signal
import socketserver
import subprocess
import sys
import threading
import time
from email import policy
from email.parser import BytesParser
from urllib.parse import quote, urlparse

WEB_VERSION = "0.1"
HERE = os.path.dirname(os.path.abspath(__file__))
ENGINE = os.path.join(HERE, "seamobio_engine.py")
DATA = os.path.abspath(os.environ.get("SEAMOBIO_DATA", "./seamobio-data"))
JOBS = os.path.join(DATA, "jobs")
PASSWORD = os.environ.get("SEAMOBIO_PASSWORD", "")
OPEN_MODE = os.environ.get("SEAMOBIO_OPEN") == "1"
MAX_UPLOAD = int(float(os.environ.get("SEAMOBIO_MAX_UPLOAD_MB", "2000")) * 1024 * 1024)
MIN_FREE = int(float(os.environ.get("SEAMOBIO_MIN_FREE_MB", "500")) * 1024 * 1024)
MAX_QUEUE = int(os.environ.get("SEAMOBIO_MAX_QUEUE", "20"))
JOB_SECONDS = int(float(os.environ.get("SEAMOBIO_JOB_MINUTES", "1440")) * 60)
THREADS = int(os.environ.get("SEAMOBIO_THREADS", "2"))
MEM_MB = int(os.environ.get("SEAMOBIO_MEM_MB", "0"))
RETENTION_DAYS = float(os.environ.get("SEAMOBIO_RETENTION_DAYS", "0"))
SECURE_COOKIE = os.environ.get("SEAMOBIO_HTTPS") == "1"
BASE_URL = os.environ.get("SEAMOBIO_BASE_URL", "").rstrip("/")
SMTP_HOST = os.environ.get("SEAMOBIO_SMTP_HOST", "")
SMTP_PORT = int(os.environ.get("SEAMOBIO_SMTP_PORT", "587"))
SMTP_USER = os.environ.get("SEAMOBIO_SMTP_USER", "")
SMTP_PASSWORD = os.environ.get("SEAMOBIO_SMTP_PASSWORD", "")
SMTP_FROM = os.environ.get("SEAMOBIO_SMTP_FROM", "") or SMTP_USER
SMTP_MODE = os.environ.get("SEAMOBIO_SMTP_MODE", "starttls")
EMAIL_RE = re.compile(r"^[^@\s<>,;]{1,64}@[^@\s<>,;]{1,190}\.[^@\s<>,;]{2,24}$")
SESSION_SECONDS = 12 * 3600
ID_RE = re.compile(r"^[A-Za-z0-9_-]{16,40}$")

# analysis name -> (label, required file fields, optional file fields)
ANALYSES = {
    "check": ("Sequence check", ["fasta"], []),
    "align": ("Multiple sequence alignment (MAFFT)", ["fasta"], []),
    "tree": ("Phylogenetic tree (IQ-TREE)", ["fasta"], []),
    "blast_pair": ("Pairwise BLAST (two sequences)", ["blast_query", "blast_subject"], []),
    "sanger": ("Sanger trace report", ["ab1"], ["sanger_reference"]),
    "ngs_variants": ("NGS variant calling", ["reference", "reads1"], ["reads2"]),
}
FILE_FIELDS = {
    "fasta": "Sequences (FASTA)",
    "blast_query": "Query sequence (FASTA)",
    "blast_subject": "Subject sequence (FASTA)",
    "ab1": "Sanger trace (.ab1)",
    "sanger_reference": "Reference sequence for the trace (FASTA, optional)",
    "reference": "Reference genome (FASTA)",
    "reads1": "Reads, file 1 (FASTQ)",
    "reads2": "Reads, file 2 (FASTQ, optional, for paired reads)",
}
DOWNLOADS = {  # published file name -> label
    "aligned.fasta": "Alignment (FASTA)", "iq.treefile": "Tree (Newick)", "iq.iqtree": "IQ-TREE report",
    "blast.json": "BLAST result (JSON)", "sanger.json": "Sanger report (JSON)", "ngs/calls.vcf": "Variant calls (VCF)",
    "ngs/fastp.html": "Read quality report (HTML)", "results.json": "Full reproducibility record (JSON)",
}
STATE_TEXT = {"queued": "Waiting in the queue", "running": "Running", "finished": "Finished",
              "finished_with_errors": "Finished with errors", "failed": "Failed"}

LOCK = threading.Lock()
QUEUE = []                      # job ids waiting, oldest first
QCOND = threading.Condition(LOCK)
FAILS = {}                      # ip -> [timestamps of failed logins]


# ---------------------------------------------------------------- storage
def ensure_dirs():
    os.makedirs(JOBS, exist_ok=True)
    keyp = os.path.join(DATA, "secret.key")
    if not os.path.exists(keyp):
        fd = os.open(keyp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        with os.fdopen(fd, "wb") as f:
            f.write(secrets.token_bytes(32))
    global SECRET
    SECRET = open(keyp, "rb").read()


def jdir(jid):
    return os.path.join(JOBS, jid)


def read_json(path, default=None):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return default


def write_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, path)


def get_status(jid):
    return read_json(os.path.join(jdir(jid), "status.json"))


def set_status(jid, **kw):
    with LOCK:
        st = get_status(jid) or {}
        st.update(kw)
        write_json(os.path.join(jdir(jid), "status.json"), st)
        return st


def consume_token(jid):
    """Mark the single-use link as used. Returns False if somebody else already used it."""
    with LOCK:
        st = get_status(jid) or {}
        if st.get("token_used"):
            return False
        st.update(token_used=True, token_used_at=time.time())
        write_json(os.path.join(jdir(jid), "status.json"), st)
        return True


def all_jobs():
    rows = []
    try:
        names = os.listdir(JOBS)
    except OSError:
        return rows
    for n in names:
        st = get_status(n) if ID_RE.match(n) else None
        if st:
            rows.append(st)
    rows.sort(key=lambda s: -s.get("created", 0))
    return rows


# ---------------------------------------------------------------- signed cookies
def sign(payload):
    b = base64.urlsafe_b64encode(payload.encode()).decode().rstrip("=")
    mac = hmac.new(SECRET, b.encode(), hashlib.sha256).hexdigest()
    return f"{b}.{mac}"


def unsign(token):
    try:
        b, mac = token.rsplit(".", 1)
        good = hmac.new(SECRET, b.encode(), hashlib.sha256).hexdigest()
        if not hmac.compare_digest(mac, good):
            return None
        return base64.urlsafe_b64decode(b + "=" * (-len(b) % 4)).decode()
    except Exception:
        return None


def make_cookie(name, value, max_age):
    c = f"{name}={value}; Path=/; HttpOnly; SameSite=Strict; Max-Age={max_age}"
    return c + ("; Secure" if SECURE_COOKIE else "")


# ---------------------------------------------------------------- worker
def preexec_limits():
    import resource
    lim = MEM_MB * 1024 * 1024
    resource.setrlimit(resource.RLIMIT_AS, (lim, lim))


def run_one(jid):
    d = jdir(jid)
    st = get_status(jid)
    if not st:
        return
    set_status(jid, state="running", started=time.time())
    out = os.path.join(d, "out")
    log = open(os.path.join(d, "engine.log"), "w")
    try:
        p = subprocess.Popen([sys.executable, ENGINE, "run", os.path.join(d, "job.json"), out],
                             stdout=log, stderr=log, start_new_session=True,
                             preexec_fn=preexec_limits if MEM_MB > 0 else None)
        try:
            p.wait(timeout=JOB_SECONDS)
            timed_out = False
        except subprocess.TimeoutExpired:
            timed_out = True
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except OSError:
                pass
            p.wait()
    except Exception as e:  # the engine could not even start
        log.close()
        set_status(jid, state="failed", finished=time.time(), error=f"the analysis engine could not start ({type(e).__name__})")
        return
    log.close()
    res = read_json(os.path.join(out, "results.json"))
    if timed_out:
        set_status(jid, state="failed", finished=time.time(),
                   error="stopped: the job ran longer than the time limit of " + (f"{JOB_SECONDS // 60} minutes" if JOB_SECONDS >= 120 else f"{JOB_SECONDS} seconds"))
    elif not res:
        set_status(jid, state="failed", finished=time.time(), error="the engine stopped before writing results (see engine.log on the server)")
    else:
        err = res.get("error")
        if res.get("state") == "failed" and not err:
            msgs = [f"{n}: {x.get('error') or x.get('reason')}" for n, x in res.get("steps", {}).items() if x.get("status") != "done"]
            err = "; ".join(msgs) or "the analysis failed"
        set_status(jid, state=res.get("state", "failed"), finished=time.time(), error=err)


def send_result_email(jid):
    """Send the finished-job e-mail. Never raises: the outcome is written to the job's status."""
    st = get_status(jid) or {}
    addr = st.get("email")
    if not addr or not SMTP_HOST:
        return
    try:
        import smtplib
        from email.message import EmailMessage
        base = st.get("base_url", "")
        label = st.get("label") or "your analysis"
        names = ", ".join(ANALYSES[a][0].split(" (")[0] for a in st.get("analyses", []) if a in ANALYSES)
        m = EmailMessage()
        m["Subject"] = f"SEAMOBIO: {label}: " + ("finished" if st.get("state") in ("finished", "finished_with_errors") else "did not finish")
        m["From"] = SMTP_FROM
        m["To"] = addr
        if st.get("state") in ("finished", "finished_with_errors"):
            note = "Some analyses did not finish; the results page says which and why.\n\n" if st["state"] == "finished_with_errors" else ""
            m.set_content(f"Your SEAMOBIO job \"{label}\" ({names}) has finished.\n\n{note}"
                          f"Open the results (the link works once, in one browser; you will be asked to confirm):\n{base}/r/{st['result_token']}\n\n"
                          "If the link has already been used, ask the lab to open the job from the Lab jobs page.\n"
                          "Results stay on the lab computer. The results page lists the tool versions and settings used.\n")
        else:
            m.set_content(f"Your SEAMOBIO job \"{label}\" ({names}) did not finish.\n\nReason: {st.get('error') or 'unknown'}\n\n"
                          f"Details are on the job page (sign in first):\n{base}/job/{jid}\n")
        if SMTP_MODE == "ssl":
            smtp = smtplib.SMTP_SSL(SMTP_HOST, SMTP_PORT, timeout=30)
        else:
            smtp = smtplib.SMTP(SMTP_HOST, SMTP_PORT, timeout=30)
        with smtp:
            smtp.ehlo()
            if SMTP_MODE == "starttls":
                smtp.starttls()
                smtp.ehlo()
            if SMTP_USER:
                smtp.login(SMTP_USER, SMTP_PASSWORD)
            smtp.send_message(m)
        set_status(jid, email_status="sent")
    except Exception as e:
        sys.stderr.write(f"e-mail for job {jid} failed: {type(e).__name__}: {e}\n")
        set_status(jid, email_status=f"not sent ({type(e).__name__})")


def worker():
    last_clean = 0
    while True:
        with QCOND:
            while not QUEUE:
                QCOND.wait(timeout=60)
                if not QUEUE:
                    break
            jid = QUEUE.pop(0) if QUEUE else None
        if jid:
            try:
                run_one(jid)
            except Exception as e:
                set_status(jid, state="failed", finished=time.time(), error=f"internal error ({type(e).__name__})")
            if (get_status(jid) or {}).get("email"):
                threading.Thread(target=send_result_email, args=(jid,), daemon=True).start()
        if RETENTION_DAYS > 0 and time.time() - last_clean > 3600:
            last_clean = time.time()
            clean_old()


def clean_old():
    cutoff = time.time() - RETENTION_DAYS * 86400
    for st in all_jobs():
        if st.get("state") in ("finished", "finished_with_errors", "failed") and st.get("finished", st.get("created", 0)) < cutoff:
            shutil.rmtree(jdir(st["id"]), ignore_errors=True)


def recover_queue():
    """After a restart, jobs that were running or waiting go back in the queue (oldest first)."""
    for st in sorted(all_jobs(), key=lambda s: s.get("created", 0)):
        if st.get("state") in ("queued", "running"):
            shutil.rmtree(os.path.join(jdir(st["id"]), "out"), ignore_errors=True)
            set_status(st["id"], state="queued", recovered=True)
            QUEUE.append(st["id"])


def queue_position(jid):
    with LOCK:
        return QUEUE.index(jid) + 1 if jid in QUEUE else None


# ---------------------------------------------------------------- tree drawing (Newick -> SVG)
def parse_newick(s):
    s = s.strip().rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        n = {"name": "", "len": 0.0, "kids": []}
        if pos < len(s) and s[pos] == "(":
            pos += 1
            while True:
                n["kids"].append(node())
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
                raise ValueError("bad newick")
        m = re.match(r"[^:,();]*", s[pos:])
        n["name"] = m.group(0)
        pos += len(m.group(0))
        if pos < len(s) and s[pos] == ":":
            m = re.match(r":([0-9.eE+-]+)", s[pos:])
            n["len"] = float(m.group(1))
            pos += len(m.group(0))
        return n
    return node()


def tree_svg(newick):
    try:
        root = parse_newick(newick)
    except Exception:
        return ""
    tips = []

    def depth(n, x):
        n["x"] = x + n["len"]
        for k in n["kids"]:
            depth(k, n["x"])
        if not n["kids"]:
            tips.append(n)
    depth(root, 0.0)
    for i, t in enumerate(tips):
        t["y"] = i
    def ypos(n):
        if n["kids"]:
            for k in n["kids"]:
                ypos(k)
            n["y"] = (n["kids"][0]["y"] + n["kids"][-1]["y"]) / 2
    ypos(root)
    maxx = max(t["x"] for t in tips) or 1.0
    row, left, plot_w = 16, 12, 560
    longest = max(len(t["name"]) for t in tips)
    width = left + plot_w + 8 + int(longest * 7.2) + 12
    height = len(tips) * row + 34
    sx = plot_w / maxx
    parts = []

    def draw(n):
        px, py = left + n["x"] * sx, 10 + n["y"] * row
        if n["kids"]:
            ys = [10 + k["y"] * row for k in n["kids"]]
            parts.append(f'<line class="br" x1="{px:.1f}" y1="{min(ys):.1f}" x2="{px:.1f}" y2="{max(ys):.1f}"/>')
            for k in n["kids"]:
                kx, ky = left + k["x"] * sx, 10 + k["y"] * row
                parts.append(f'<line class="br" x1="{px:.1f}" y1="{ky:.1f}" x2="{kx:.1f}" y2="{ky:.1f}"/>')
                draw(k)
            if n["name"] and n is not root:
                parts.append(f'<text class="sup" x="{px - 3:.1f}" y="{py - 3:.1f}" text-anchor="end">{html.escape(n["name"])}</text>')
        else:
            parts.append(f'<text class="tip" x="{px + 5:.1f}" y="{py + 4:.1f}">{html.escape(n["name"])}</text>')
    draw(root)
    scale = maxx / 4
    mag = 10 ** int(__import__("math").floor(__import__("math").log10(scale))) if scale > 0 else 1
    scale = round(scale / mag) * mag or mag
    y = 10 + len(tips) * row + 8
    parts.append(f'<line class="br" x1="{left}" y1="{y}" x2="{left + scale * sx:.1f}" y2="{y}"/>'
                 f'<text class="sup" x="{left}" y="{y + 14}">{scale:g} substitutions per site</text>')
    return (f'<svg class="tree" role="img" aria-label="Phylogenetic tree with {len(tips)} tips" '
            f'viewBox="0 0 {width} {height}" width="{width}" height="{height}">{"".join(parts)}</svg>')


# ---------------------------------------------------------------- HTML
def esc(x):
    return html.escape(str(x), quote=True)


def fmt_secs(s):
    if s is None:
        return "estimating"
    s = int(round(s))
    if s < 60:
        return f"{s} s"
    if s < 3600:
        return f"{s // 60} min {s % 60:02d} s"
    return f"{s // 3600} h {(s % 3600) // 60:02d} min"


def fmt_bytes(n):
    for unit, size in (("GB", 1024 ** 3), ("MB", 1024 ** 2), ("KB", 1024)):
        if n >= size:
            return f"{n / size:.1f} {unit}" if unit == "GB" else f"{n // size} {unit}"
    return f"{n} bytes"


def fmt_time(ts):
    return time.strftime("%d %b %Y, %H:%M", time.localtime(ts)) if ts else "not yet"


LOGO = ('<svg class="logo" viewBox="0 0 24 24" width="24" height="24" aria-hidden="true">'
        '<rect x="2" y="2" width="9" height="9" rx="2" fill="#6FC293"/><rect x="13" y="2" width="9" height="9" rx="2" fill="#7BA7EC"/>'
        '<rect x="2" y="13" width="9" height="9" rx="2" fill="#DEA826"/><rect x="13" y="13" width="9" height="9" rx="2" fill="#E56F86"/></svg>')


def page(title, main, rail="", active="", authed=True, rail_first=False, extra_attrs=""):
    nav = ""
    if authed:
        def a(href, text, key):
            cur = ' aria-current="page"' if key == active else ""
            return f'<a href="{href}"{cur}>{text}</a>'
        logout = ('<form method="post" action="/logout" class="inline"><button class="link" type="submit">Sign out</button></form>'
                  if not OPEN_MODE else "")
        nav = f'<nav aria-label="Main">{a("/", "New analysis", "home")}{a("/jobs", "Lab jobs", "jobs")}{a("/about", "Tools and versions", "about")}{logout}</nav>'
    layout = "layout rail-first" if rail_first else "layout"
    rail_html = f'<aside class="rail"><div class="panel">{rail}</div></aside>' if rail else ""
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title)} · SEAMOBIO</title><link rel="icon" href="/favicon.svg" type="image/svg+xml">
<link rel="stylesheet" href="/static/app.css"></head>
<body {extra_attrs}><a class="skip" href="#main">Skip to content</a>
<header class="top"><a class="brand" href="/">{LOGO}<span>SEAMOBIO</span></a>{nav}</header>
<div class="{layout}"><main id="main">{main}</main>{rail_html}</div>
<footer class="foot">SEAMOBIO prototype {WEB_VERSION} for lab use. Results record the exact tool versions, settings and input checksums so they can be repeated.</footer>
<script src="/static/app.js" defer></script></body></html>"""


def login_page(msg=""):
    err = f'<p class="error" role="alert">{esc(msg)}</p>' if msg else ""
    main = f"""<h1>Sign in</h1><p>Enter the lab password to submit and view analyses.</p>{err}
<form method="post" action="/login" class="stack"><div class="field"><label for="pw">Lab password</label>
<input id="pw" name="password" type="password" autocomplete="current-password" required autofocus></div>
<button class="btn primary" type="submit">Sign in</button></form>"""
    return page("Sign in", main, authed=False)


def home_page(err="", form=None):
    form = form or {}
    boxes = ""
    for key, (label, req, opt) in ANALYSES.items():
        ck = " checked" if key in form.get("analyses", ["check", "align", "tree"] if not form else []) else ""
        boxes += f'<label class="check"><input type="checkbox" name="analyses" value="{key}"{ck}><span>{esc(label)}</span></label>'
    groups = ""
    for key, (label, req, opt) in ANALYSES.items():
        files = ""
        for f in req + opt:
            if f == "fasta" and key != "check":
                continue
            req_attr = "" if f in opt else ""
            files += (f'<div class="field"><label for="f_{f}">{esc(FILE_FIELDS[f])}</label>'
                      f'<input id="f_{f}" name="{f}" type="file"{req_attr}></div>')
        if key in ("align", "tree"):
            continue
        groups += f'<fieldset class="group" data-for="{key}"><legend>{esc(label)}</legend>{files}</fieldset>'
    seq_note = ('<p class="hint">Sequence check, alignment and tree all use the same FASTA file. '
                'A tree needs an alignment, so ticking Tree also runs the alignment.</p>')
    errhtml = f'<p class="error" role="alert">{esc(err)}</p>' if err else ""
    limit = fmt_bytes(MAX_UPLOAD)
    mail = (f'<div class="field"><label for="email">E-mail the results link to (optional)</label>'
            f'<input id="email" name="email" type="email" maxlength="254" autocomplete="email" value="{esc(form.get("email", ""))}" aria-describedby="email-hint">'
            f'<p id="email-hint" class="hint">When the job finishes, a link to the results is sent here. You can also use the link shown on the job page.</p></div>'
            if SMTP_HOST else '<p class="hint">E-mail is not set up on this server. When the job finishes, the link is shown on the job page.</p>')
    panel = f"""<h2>Start an analysis</h2>{errhtml}
<form id="submit" method="post" action="/submit" enctype="multipart/form-data" class="stack">
<div class="field"><label for="label">Job name (optional)</label><input id="label" name="label" type="text" maxlength="80" value="{esc(form.get('label', ''))}"></div>{mail}
<fieldset class="group"><legend>Analyses</legend>{boxes}</fieldset>{seq_note}
<div class="subfields">{groups}</div>
<details class="opts"><summary>Settings</summary>
<div class="field"><label for="ploidy">Ploidy for variant calling</label><select id="ploidy" name="ploidy"><option value="1">1 (haploid: viruses, bacteria)</option><option value="2">2 (diploid)</option></select></div>
<div class="field"><label for="min_depth">Minimum read depth to report a variant</label><input id="min_depth" name="min_depth" type="number" min="1" max="1000" value="10"></div></details>
<p class="hint">Largest submission: {limit}. Large files upload as fast as your network allows; keep this page open until the upload finishes, then you can close it. Files stay on the lab computer.</p>
<div id="upload" hidden><div class="bar" role="progressbar" aria-valuemin="0" aria-valuemax="100" aria-valuenow="0" aria-label="Upload progress"><span id="upfill"></span></div><p id="uptext" role="status" aria-live="polite" class="muted"></p></div>
<button class="btn primary block" type="submit">Run analysis</button></form>"""
    main = """<h1>Analyse sequences</h1>
<p class="lead">Upload your files, tick the analyses you want, and leave the page. The job runs in the background; you can close the browser and open it again from Lab jobs.</p>
<h2>What it runs</h2>
<ul class="plain">
<li><strong>Sequence check:</strong> counts, lengths, GC content, invalid characters, duplicate names.</li>
<li><strong>Alignment:</strong> MAFFT with automatic strategy.</li>
<li><strong>Tree:</strong> IQ-TREE with ModelFinder, 1000 ultrafast bootstraps, fixed random seed, one thread so repeats are identical.</li>
<li><strong>Pairwise BLAST:</strong> BLAST+ (megablast for DNA, blastp for protein) on two sequences you upload.</li>
<li><strong>Sanger trace report:</strong> quality, trimming, mixed peaks, and variants against a reference.</li>
<li><strong>NGS variant calling:</strong> fastp, BWA-MEM, samtools, bcftools on one sample against one reference.</li>
</ul>
<p>Each of these was tested against real data or known truth before it was added. The test record is in the project validation log.</p>"""
    return page("New analysis", main, panel, active="home")


def about_page():
    vers = tool_versions()
    rows = "".join(f"<tr><th scope='row'>{esc(k)}</th><td class='mono'>{esc(v)}</td></tr>" for k, v in vers.items())
    main = f"""<h1>Tools and versions</h1><p>These are the programs installed on this computer right now. Every results page also records the versions used for that job.</p>
<div class="scroll" role="region" aria-label="Tool versions" tabindex="0"><table><thead><tr><th scope="col">Tool</th><th scope="col">Version</th></tr></thead><tbody>{rows}</tbody></table></div>
<p class="hint">SEAMOBIO web layer {esc(WEB_VERSION)}. Engine {esc(engine_version())}.</p>"""
    return page("Tools and versions", main, active="about")


_VER_CACHE = {}


def engine_version():
    m = re.search(r'ENGINE_VERSION = "([^"]+)"', open(ENGINE).read())
    return m.group(1) if m else "unknown"


def tool_versions():
    if _VER_CACHE:
        return _VER_CACHE
    sys.path.insert(0, HERE)
    import seamobio_engine as eng
    for t in ("mafft", "iqtree3", "blastn", "blastp", "fastp", "bwa", "samtools", "bcftools"):
        _VER_CACHE[t] = eng.tool_version(t)
    return _VER_CACHE


def jobs_page():
    rows = ""
    for st in all_jobs()[:300]:
        names = ", ".join(ANALYSES[a][0].split(" (")[0] for a in st.get("analyses", []) if a in ANALYSES)
        link = f"/results/{st['id']}" if st.get("state") in ("finished", "finished_with_errors") else f"/job/{st['id']}"
        label = st.get("label") or "Untitled job"
        rows += (f'<tr><th scope="row"><a href="{link}">{esc(label)}</a></th><td>{esc(names)}</td>'
                 f'<td>{esc(STATE_TEXT.get(st.get("state"), st.get("state", "")))}</td><td>{esc(fmt_time(st.get("created")))}</td></tr>')
    if not rows:
        rows = '<tr><td colspan="4">No jobs yet.</td></tr>'
    try:
        du = shutil.disk_usage(DATA)
        disk = f"Free disk space for results: {fmt_bytes(du.free)} of {fmt_bytes(du.total)}."
    except OSError:
        disk = ""
    main = f"""<h1>Lab jobs</h1><p>Every job stays on this computer until it is deleted. {esc(disk)}</p>
<div class="scroll" role="region" aria-label="Jobs" tabindex="0"><table><thead><tr><th scope="col">Job</th><th scope="col">Analyses</th><th scope="col">State</th><th scope="col">Submitted</th></tr></thead><tbody>{rows}</tbody></table></div>"""
    return page("Lab jobs", main, active="jobs")


def job_page(jid, st):
    label = st.get("label") or "Untitled job"
    names = ", ".join(ANALYSES[a][0].split(" (")[0] for a in st.get("analyses", []) if a in ANALYSES)
    link = ""
    if st.get("state") in ("finished", "finished_with_errors"):
        link = f'<p><a class="btn primary block" href="/results/{esc(jid)}">Open results</a></p>'
    rail = f"""<h2>Job summary</h2>
<dl class="kv"><dt>Name</dt><dd>{esc(label)}</dd><dt>Analyses</dt><dd>{esc(names)}</dd><dt>Submitted</dt><dd>{esc(fmt_time(st.get('created')))}</dd>
<dt>State</dt><dd id="state">{esc(STATE_TEXT.get(st.get('state'), ''))}</dd></dl>
<div class="bar" role="progressbar" aria-valuemin="0" aria-valuemax="100" aria-valuenow="0" aria-label="Job progress"><span id="barfill"></span></div>
<p id="eta" role="status" aria-live="polite" class="muted"></p><p id="mail" class="muted"></p><div id="link">{link}</div>"""
    main = f"""<h1>{esc(label)}</h1><p id="msg" class="lead">This page updates by itself. You can close it and come back from Lab jobs.</p>
<ol id="steps" class="steps"></ol><p id="err" class="error" role="alert" hidden></p>"""
    return page("Job progress", main, rail, active="jobs", rail_first=True, extra_attrs=f'data-job="{esc(jid)}"')


# ---------------------------------------------------------------- results rendering
def kv_table(d, skip=()):
    rows = ""
    for k, v in d.items():
        if k in skip or isinstance(v, (list, dict)) or v is None:
            continue
        s = str(v)
        if len(s) > 160:
            s = s[:160] + " ... (see download)"
        rows += f"<tr><th scope='row'>{esc(k.replace('_', ' '))}</th><td class='mono'>{esc(s)}</td></tr>"
    return f'<table class="kvt"><tbody>{rows}</tbody></table>' if rows else ""


def rows_table(rows, cols=None, cap=200, label="Table"):
    if not rows:
        return "<p class='muted'>None.</p>"
    cols = cols or [k for k in rows[0].keys() if not isinstance(rows[0][k], (list, dict))]
    head = "".join(f"<th scope='col'>{esc(c.replace('_', ' '))}</th>" for c in cols)
    body = ""
    for r in rows[:cap]:
        body += "<tr>" + "".join(f"<td class='mono'>{esc(', '.join(map(str, r.get(c))) if isinstance(r.get(c), list) else r.get(c, ''))}</td>" for c in cols) + "</tr>"
    more = f"<p class='hint'>Showing the first {cap} of {len(rows)} rows. The full table is in the download.</p>" if len(rows) > cap else ""
    return f'<div class="scroll" role="region" aria-label="{esc(label)}" tabindex="0"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>{more}'


def alignment_preview(path, kind, max_seq=40, max_col=120):
    try:
        recs, name, buf = [], None, []
        for line in open(path, errors="replace"):
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:].split()[0] if line[1:].split() else "", []
            elif name is not None:
                buf.append(line)
        if name is not None:
            recs.append((name, "".join(buf)))
    except OSError:
        return ""
    if not recs:
        return ""
    ref = recs[0][1]
    lines = []
    for n, s in recs[:max_seq]:
        cells = ""
        for i, ch in enumerate(s[:max_col]):
            u = ch.upper()
            cls = {"A": "ba", "C": "bc", "G": "bg", "T": "bt", "U": "bt", "-": "bd"}.get(u, "bo") if kind == "nucleotide" else ("bd" if u == "-" else "bo")
            cells += f'<span class="{cls}">{esc(ch)}</span>'
        lines.append(f'<div class="arow"><span class="aname" title="{esc(n)}">{esc(n[:24])}</span><span class="acells">{cells}</span></div>')
    note = f"Showing the first {min(len(recs), max_seq)} sequences and the first {min(len(ref), max_col)} of {len(ref)} columns. The full alignment is in the download."
    return f'<div class="scroll aln" role="region" aria-label="Alignment preview" tabindex="0">{"".join(lines)}</div><p class="hint">{note}</p>'


def render_step(name, step, outdir):
    label = ANALYSES[name][0] if name in ANALYSES else name
    status = step.get("status")
    if status == "skipped":
        return f'<section class="step"><h2>{esc(label)}</h2><p class="muted">Not run: {esc(step.get("reason", ""))}.</p></section>'
    if status == "failed":
        return f'<section class="step"><h2>{esc(label)}</h2><p class="error">Failed: {esc(step.get("error", ""))}</p></section>'
    r = step.get("result", {})
    body = ""
    if name == "check":
        w = "".join(f"<li>{esc(x)}</li>" for x in r.get("warnings", []))
        body = (f"<p>{r.get('records')} {esc(r.get('type'))} sequences, {r.get('min_length')} to {r.get('max_length')} long.</p>"
                + (f'<div class="note"><strong>Warnings</strong><ul>{w}</ul></div>' if w else "<p>No problems found.</p>")
                + rows_table(r.get("per_record", []), label="Sequence check per record"))
    elif name == "align":
        kind = "nucleotide"
        chk = None
        body = kv_table(r, skip=("file",)) + alignment_preview(os.path.join(outdir, "aligned.fasta"), kind)
    elif name == "tree":
        body = kv_table(r, skip=("newick", "file", "program")) + f'<p class="muted">{esc(r.get("program", ""))}</p>'
        svg = tree_svg(r.get("newick", ""))
        if svg:
            body += f'<div class="scroll" role="region" aria-label="Tree" tabindex="0">{svg}</div><p class="hint">Numbers on branches are ultrafast bootstrap support (0 to 100).</p>'
    elif name == "ngs_variants":
        body = kv_table(r, skip=("file", "pipeline")) + f"<p class='muted'>{esc(r.get('pipeline', ''))}</p>" + "<h3>Variants</h3>" + rows_table(r.get("variants", []), cap=300, label="Variants")
    elif name == "blast_pair":
        body = kv_table(r, skip=("top_blocks",)) + "<h3>Aligned blocks</h3>" + rows_table(r.get("top_blocks", []), label="BLAST blocks")
    else:  # sanger and any future step: show every simple value, then each list of records as a table
        body = kv_table(r, skip=("file",))
        for k, v in r.items():
            if isinstance(v, list) and v and isinstance(v[0], dict):
                body += f"<h3>{esc(k.replace('_', ' '))}</h3>" + rows_table(v, label=k)
    return f'<section class="step"><h2>{esc(label)} <span class="tag">done in {fmt_secs(step.get("seconds"))}</span></h2>{body}</section>'


def results_page(jid, st, res):
    d = os.path.join(jdir(jid), "out")
    label = st.get("label") or "Untitled job"
    steps = ""
    for a in res.get("analyses", []):
        s = res.get("steps", {}).get(a)
        if s:
            steps += render_step(a, s, d)
    dl = "".join(f'<li><a href="/download/{esc(jid)}/{quote(n)}">{esc(t)}</a></li>' for n, t in DOWNLOADS.items() if os.path.isfile(os.path.join(d, n)))
    inputs = "".join(f"<tr><th scope='row'>{esc(k)}</th><td class='mono'>{esc(v['name'])}</td><td class='mono wrap'>{esc(v['sha256'])}</td><td>{v['bytes']:,} bytes</td></tr>" for k, v in res.get("inputs", {}).items())
    tools = "".join(f"<tr><th scope='row'>{esc(k)}</th><td class='mono'>{esc(v)}</td></tr>" for k, v in res.get("tool_versions", {}).items())
    cmds = ""
    for a, s in res.get("steps", {}).items():
        for c in s.get("commands", []):
            cmds += esc(" ".join(c if isinstance(c, list) else [str(c)])) + "\n"
    params = json.dumps(res.get("parameters", {}), indent=1)
    state = res.get("state")
    note = ""
    if state == "finished_with_errors":
        note = '<div class="note"><strong>Some analyses did not finish.</strong> The ones that finished are shown below; the others say why.</div>'
    rail = f"""<h2>Your job</h2><dl class="kv"><dt>Name</dt><dd>{esc(label)}</dd><dt>State</dt><dd>{esc(STATE_TEXT.get(state, state))}</dd>
<dt>Finished</dt><dd>{esc(fmt_time(res.get('finished')))}</dd><dt>Run time</dt><dd>{esc(fmt_secs(res.get('total_seconds')))}</dd></dl>
<h3>Downloads</h3><ul class="plain">{dl}</ul>"""
    main = f"""<h1>{esc(label)}</h1>{note}{steps}
<section class="step"><h2>How this was produced</h2>
<p>This record is enough to repeat the analysis with the same tools.</p>
<h3>Tool versions</h3><table class="kvt"><tbody>{tools}</tbody></table>
<h3>Input files</h3><div class="scroll" role="region" aria-label="Input files" tabindex="0"><table><thead><tr><th scope="col">Field</th><th scope="col">File</th><th scope="col">SHA-256</th><th scope="col">Size</th></tr></thead><tbody>{inputs}</tbody></table></div>
<h3>Settings</h3><pre class="code">{esc(params)}</pre>
<h3>Commands</h3><pre class="code">{cmds}</pre>
<p class="hint">Engine {esc(res.get('engine_version', ''))}, web layer {esc(WEB_VERSION)}.</p></section>"""
    return page("Results", main, rail, active="jobs", rail_first=True)


def message_page(title, text, code=200):
    return page(title, f"<h1>{esc(title)}</h1><p>{esc(text)}</p>", authed=False), code


# ---------------------------------------------------------------- static
CSS = r""":root{--bg:#F5F7FA;--surface:#fff;--inset:#EEF2F7;--line:#DCE2EA;--ctl:#78849A;--ink:#13203A;--body:#2E3A52;--muted:#566177;
--accent:#0A7C78;--accent-hover:#074F4C;--link:#0A6B67;--tint:#E1EFEE;--focus:#2C6BD8;--hl:#FFF3D1;--err:#9B1C1C;
--na:#6FC293;--nc:#7BA7EC;--ng:#DEA826;--nt:#E56F86;--sa:#CDEBD8;--sc:#CBDDF8;--sg:#F8E3B2;--st:#F6CFCB;
--shadow:0 1px 2px rgba(19,32,58,.06),0 8px 24px rgba(19,32,58,.07)}
*{box-sizing:border-box}html{font-size:100%;-webkit-text-size-adjust:100%}
body{margin:0;background:var(--bg);color:var(--body);font:1rem/1.6 "Instrument Sans",system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
h1,h2,h3{font-family:"Bricolage Grotesque","Instrument Sans",system-ui,sans-serif;color:var(--ink);line-height:1.2;margin:0 0 .6rem}
h1{font-size:2rem;letter-spacing:-.02em;margin-top:.4rem}h2{font-size:1.3rem;letter-spacing:-.01em;margin-top:1.6rem}h3{font-size:1.05rem;margin-top:1.2rem}
p{margin:.4rem 0 .8rem;max-width:68ch}.lead{font-size:1.1rem}.muted,.hint{color:var(--muted)}.hint{font-size:.9rem}
a{color:var(--link)}a:focus-visible,button:focus-visible,input:focus-visible,select:focus-visible,summary:focus-visible,[tabindex]:focus-visible{outline:3px solid var(--focus);outline-offset:2px}
.skip{position:absolute;left:-999px;top:0;background:var(--surface);padding:.6rem 1rem;z-index:10}.skip:focus{left:8px;top:8px}
.top{display:flex;gap:1.5rem;align-items:center;justify-content:space-between;flex-wrap:wrap;padding:.9rem 1.5rem;border-bottom:1px solid var(--line);background:var(--surface)}
.brand{display:flex;gap:.6rem;align-items:center;text-decoration:none;color:var(--ink);font:700 1.15rem "Bricolage Grotesque",system-ui,sans-serif;letter-spacing:-.01em}
nav{display:flex;gap:1.2rem;align-items:center;flex-wrap:wrap}nav a{color:var(--body);text-decoration:none;padding:.5rem .1rem;border-bottom:2px solid transparent}
nav a[aria-current=page]{color:var(--ink);border-bottom-color:var(--accent);font-weight:600}
.inline{display:inline;margin:0}button.link{background:none;border:0;color:var(--link);font:inherit;cursor:pointer;padding:.5rem 0;text-decoration:underline}
.layout{display:grid;grid-template-columns:minmax(0,1fr) 25rem;gap:3rem;max-width:78rem;margin:0 auto;padding:2rem 1.5rem 3rem;align-items:start}
.rail{position:sticky;top:1rem;min-width:0}main{min-width:0}
.panel{background:var(--surface);border:1px solid var(--line);border-radius:14px;box-shadow:var(--shadow);padding:1.4rem}.panel h2{margin-top:0}
@media (max-width:980px){.layout{grid-template-columns:minmax(0,1fr);gap:1.5rem}.rail{position:static}.rail-first .rail{order:-1}}
.stack>*+*{margin-top:1rem}.field label,legend{display:block;font-weight:600;color:var(--ink);margin-bottom:.3rem}
input[type=text],input[type=password],input[type=number],select,input[type=file]{width:100%;min-height:3rem;padding:.6rem .8rem;font:inherit;font-size:1rem;color:var(--ink);background:var(--surface);border:1px solid var(--ctl);border-radius:10px}
input[type=file]{padding:.55rem .6rem}
.group{border:1px solid var(--line);border-radius:10px;padding:.9rem 1rem;margin:0}.group legend{padding:0 .4rem}
.check{display:flex;gap:.7rem;align-items:center;min-height:2.75rem}.check input{width:1.25rem;height:1.25rem;accent-color:var(--accent)}
.subfields .group{margin-top:.8rem}.subfields .field+.field{margin-top:.8rem}.opts summary{cursor:pointer;min-height:2.75rem;display:flex;align-items:center;font-weight:600;color:var(--ink)}
.btn{display:inline-flex;justify-content:center;align-items:center;min-height:3rem;padding:.6rem 1.3rem;border-radius:10px;border:1px solid var(--ctl);background:var(--surface);color:var(--ink);font:600 1rem inherit;cursor:pointer;text-decoration:none;transition:background-color .14s ease-out,transform .14s ease-out}
.btn.primary{background:var(--accent);border-color:var(--accent);color:#fff}.btn.block{display:flex;width:100%}
@media (hover:hover) and (pointer:fine){.btn.primary:hover{background:var(--accent-hover)}}.btn:active{transform:scale(.97)}
.error{color:var(--err);font-weight:600}.note{background:var(--hl);border:1px solid #E5C766;border-radius:10px;padding:.8rem 1rem;margin:1rem 0}.note ul{margin:.3rem 0 0}
.plain{list-style:none;padding:0;margin:.4rem 0}.plain li{padding:.45rem 0;border-top:1px solid var(--line)}.plain li:last-child{border-bottom:1px solid var(--line)}
.kv{display:grid;grid-template-columns:auto 1fr;gap:.35rem 1rem;margin:0 0 1rem}.kv dt{color:var(--muted)}.kv dd{margin:0;color:var(--ink);overflow-wrap:anywhere;min-width:0}
.bar{height:10px;background:var(--inset);border-radius:99px;overflow:hidden;border:1px solid var(--line)}.bar span{display:block;height:100%;background:var(--accent);transform-origin:left;transform:scaleX(0);transition:transform .5s linear}
.steps{list-style:none;padding:0;margin:1rem 0}.steps li{display:grid;grid-template-columns:auto 1fr auto;gap:.8rem;align-items:baseline;padding:.8rem 0;border-top:1px solid var(--line)}.steps li:last-child{border-bottom:1px solid var(--line)}
.st{font-weight:600;color:var(--ink)}.st.done::before{content:"\2713  "}.st.failed::before{content:"\2717  "}.st.running::before{content:"\25B6  ";color:var(--accent)}.st.skipped::before{content:"\2013  "}.st.waiting::before{content:"\00B7  "}
.step{border-top:1px solid var(--line);margin-top:1.5rem;padding-top:.5rem}.tag{font:400 .85rem "Instrument Sans",system-ui,sans-serif;color:var(--muted);margin-left:.5rem}
.scroll{overflow:auto;max-width:100%;max-height:32rem;border:1px solid var(--line);border-radius:10px;background:var(--surface)}
table{border-collapse:collapse;width:100%;font-size:.92rem;font-variant-numeric:tabular-nums}th,td{text-align:left;padding:.5rem .75rem;border-bottom:1px solid var(--line);vertical-align:top}thead th{background:var(--inset);color:var(--ink);position:sticky;top:0}
.kvt{margin:.5rem 0 1rem;border:1px solid var(--line);border-radius:10px;overflow:hidden;background:var(--surface)}.kvt th{width:14rem;font-weight:600;color:var(--ink)}tr:last-child>*{border-bottom:0}
.mono,.code,.aln{font-family:"JetBrains Mono",ui-monospace,SFMono-Regular,Menlo,Consolas,monospace}.wrap{overflow-wrap:anywhere;font-size:.8rem}
.code{background:var(--inset);border:1px solid var(--line);border-radius:10px;padding:.8rem 1rem;overflow:auto;font-size:.82rem;white-space:pre-wrap;overflow-wrap:anywhere}
.aln{padding:.6rem;font-size:.8rem;line-height:1.1;white-space:nowrap}.arow{display:flex;gap:.6rem;align-items:center;margin:2px 0}.aname{width:11rem;flex:none;overflow:hidden;text-overflow:ellipsis;color:var(--muted)}
.acells span{display:inline-block;width:.9ch;text-align:center;border-radius:2px}.ba{background:var(--sa)}.bc{background:var(--sc)}.bg{background:var(--sg)}.bt{background:var(--st)}.bd{color:var(--muted)}
.tree{display:block;max-width:none}.tree .br{stroke:var(--ctl);stroke-width:1.2;fill:none}.tree .tip{font:12px "JetBrains Mono",ui-monospace,monospace;fill:var(--ink)}.tree .sup{font:10px "Instrument Sans",system-ui,sans-serif;fill:var(--muted)}
.foot{border-top:1px solid var(--line);color:var(--muted);font-size:.85rem;padding:1.2rem 1.5rem;text-align:center}
[hidden]{display:none!important}
@media (prefers-reduced-motion:reduce){*{transition:none!important}}
@media print{.top,.foot,.rail,.skip{display:none}.layout{display:block}.panel{box-shadow:none}}
"""

JS = r"""(function(){
'use strict';
var form=document.getElementById('submit');
if(form){
  var need={check:['fasta'],align:['fasta'],tree:['fasta'],blast_pair:['blast_query','blast_subject'],sanger:['ab1'],ngs_variants:['reference','reads1']};
  var groups=form.querySelectorAll('.group[data-for]');
  function sync(){
    var on={};
    form.querySelectorAll('input[name=analyses]').forEach(function(c){on[c.value]=c.checked;});
    groups.forEach(function(g){g.hidden=!on[g.getAttribute('data-for')];});
    // the shared FASTA field lives in the check group; show it if check, align or tree is ticked
    var fa=form.querySelector('.group[data-for=check]');
    if(fa){fa.hidden=!(on.check||on.align||on.tree);}
  }
  form.addEventListener('change',sync);sync();
  form.addEventListener('submit',function(e){
    var checked=[].slice.call(form.querySelectorAll('input[name=analyses]:checked')).map(function(c){return c.value;});
    var missing=[];
    checked.forEach(function(a){need[a].forEach(function(f){var el=form.querySelector('input[name='+f+']');if(!el||!el.files.length){if(missing.indexOf(f)<0)missing.push(f);}});});
    if(!checked.length){e.preventDefault();alert('Tick at least one analysis.');return;}
    if(missing.length){e.preventDefault();var el=form.querySelector('input[name='+missing[0]+']');alert('Please choose a file for: '+(el&&el.previousElementSibling?el.previousElementSibling.textContent:missing[0]));if(el)el.focus();return;}
    e.preventDefault();
    var btn=form.querySelector('button[type=submit]');btn.disabled=true;btn.textContent='Uploading...';
    var box=document.getElementById('upload'),fill=document.getElementById('upfill'),txt=document.getElementById('uptext'),bar=box.querySelector('.bar');
    box.hidden=false;
    var x=new XMLHttpRequest();
    var t0=Date.now();
    function mb(n){return n>=1073741824?(n/1073741824).toFixed(1)+' GB':Math.round(n/1048576)+' MB';}
    x.upload.onprogress=function(ev){
      if(!ev.lengthComputable)return;
      var f=ev.loaded/ev.total;fill.style.transform='scaleX('+f+')';bar.setAttribute('aria-valuenow',Math.round(f*100));
      var secs=(Date.now()-t0)/1000,rate=ev.loaded/Math.max(secs,0.5);
      txt.textContent='Uploaded '+mb(ev.loaded)+' of '+mb(ev.total)+(f<1&&secs>3?'. About '+Math.max(1,Math.round((ev.total-ev.loaded)/rate))+' s left.':'.');
    };
    x.onload=function(){
      if(x.responseURL&&/\/job\//.test(x.responseURL)){location.href=x.responseURL;return;}
      document.open();document.write(x.responseText);document.close();
    };
    x.onerror=function(){btn.disabled=false;btn.textContent='Run analysis';txt.textContent='The upload failed. Check your connection and the file size, then try again.';};
    x.open('POST','/submit');x.send(new FormData(form));
  });
}
var job=document.body.getAttribute('data-job');
if(job){
  var labels={waiting:'Waiting',running:'Running',done:'Done',failed:'Failed',skipped:'Skipped'};
  var timer=null,mailtries=0;
  function eta(s){if(s==null)return'estimating';s=Math.round(s);if(s<60)return s+' s';if(s<3600)return Math.floor(s/60)+' min '+('0'+(s%60)).slice(-2)+' s';return Math.floor(s/3600)+' h '+('0'+Math.floor(s%3600/60)).slice(-2)+' min';}
  function poll(){
    fetch('/api/job/'+job,{credentials:'same-origin',cache:'no-store'}).then(function(r){if(!r.ok)throw new Error(r.status);return r.json();}).then(function(d){
      document.getElementById('state').textContent=d.state_text;
      var p=d.progress||{},pct=p.percent||0;
      var bar=document.querySelector('.bar');bar.setAttribute('aria-valuenow',Math.round(pct));
      document.getElementById('barfill').style.transform='scaleX('+(pct/100)+')';
      var e=document.getElementById('eta');
      if(d.state==='queued'){e.textContent=d.queue_position?('Position in the queue: '+d.queue_position):'Waiting to start';}
      else if(d.state==='running'){e.textContent=Math.round(pct)+' percent. Estimated time left: '+eta(p.eta_seconds)+'. The estimate improves as steps finish.';}
      else{e.textContent='';}
      var ol=document.getElementById('steps');ol.textContent='';
      (p.steps||[]).forEach(function(s){
        var li=document.createElement('li');
        var a=document.createElement('span');a.className='st '+s.status;a.textContent=labels[s.status]||s.status;
        var b=document.createElement('span');b.textContent=s.label+(s.error?': '+s.error:(s.reason?': '+s.reason:''));
        var c=document.createElement('span');c.className='muted';c.textContent=s.seconds!=null?(s.seconds+' s'):(s.status==='waiting'||s.status==='running'?('about '+eta(s.estimate_seconds)):'');
        li.appendChild(a);li.appendChild(b);li.appendChild(c);ol.appendChild(li);
      });
      var ml=document.getElementById('mail');
      if(d.email_to){ml.textContent=d.email_status==='sent'?('Link e-mailed to '+d.email_to+'.'):(d.email_status?('E-mail to '+d.email_to+': '+d.email_status+'. Use the link below.'):('A link will be e-mailed to '+d.email_to+' when the job finishes.'));}
      var er=document.getElementById('err');
      if(d.error){er.textContent=d.error;er.hidden=false;}else{er.hidden=true;}
      if(d.state==='finished'||d.state==='finished_with_errors'){
        var l=document.getElementById('link');l.textContent='';
        var a2=document.createElement('a');a2.className='btn primary block';a2.href='/results/'+job;a2.textContent='Open results';l.appendChild(a2);
        if(d.email_to&&!d.email_status&&mailtries++<10){timer=setTimeout(poll,1500);}
        if(d.result_link){var q=document.createElement('p');q.className='hint';q.textContent='Single-use link for sharing (works once, in one browser): ';
          var u=document.createElement('input');u.type='text';u.readOnly=true;u.value=location.origin+d.result_link;u.setAttribute('aria-label','Single-use results link');q.appendChild(u);l.appendChild(q);}
        return;
      }
      if(d.state==='failed'){return;}
      timer=setTimeout(poll,2000);
    }).catch(function(){timer=setTimeout(poll,5000);});
  }
  poll();
}
})();
"""

FAVICON = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24"><rect x="2" y="2" width="9" height="9" rx="2" fill="#6FC293"/>'
           '<rect x="13" y="2" width="9" height="9" rx="2" fill="#7BA7EC"/><rect x="2" y="13" width="9" height="9" rx="2" fill="#DEA826"/>'
           '<rect x="13" y="13" width="9" height="9" rx="2" fill="#E56F86"/></svg>')


# ---------------------------------------------------------------- streaming upload
class FormError(Exception):
    pass


def parse_multipart_stream(rfile, length, boundary, in_dir):
    """Read a multipart/form-data body of `length` bytes without ever holding a file in memory.
    Files for known file fields are written to in_dir as <field>__<safe name>.
    Returns (fields, files): fields maps name -> [text values]; files maps field -> (original name, path, bytes)."""
    delim = b"\r\n--" + boundary
    first = b"--" + boundary
    state = {"buf": b"", "left": length}

    def fill():
        if state["left"] <= 0:
            return False
        chunk = rfile.read(min(1 << 20, state["left"]))
        if not chunk:
            raise FormError("the upload ended early")
        state["left"] -= len(chunk)
        state["buf"] += chunk
        return True

    while first not in state["buf"]:
        if len(state["buf"]) > 8192 or not fill():
            raise FormError("not a valid form")
    state["buf"] = state["buf"].split(first, 1)[1]
    fields, files = {}, {}
    while True:
        while len(state["buf"]) < 2:
            if not fill():
                raise FormError("the form ended early")
        if state["buf"][:2] == b"--":
            break
        if state["buf"][:2] != b"\r\n":
            raise FormError("not a valid form")
        state["buf"] = state["buf"][2:]
        while b"\r\n\r\n" not in state["buf"]:
            if len(state["buf"]) > 16384 or not fill():
                raise FormError("not a valid form")
        head, state["buf"] = state["buf"].split(b"\r\n\r\n", 1)
        name = filename = None
        for line in head.decode("utf-8", "replace").split("\r\n"):
            if line.lower().startswith("content-disposition"):
                mn = re.search(r'\bname="([^"]*)"', line)
                mf = re.search(r'filename="([^"]*)"', line)
                name = mn.group(1) if mn else None
                filename = mf.group(1) if mf else None
        sink, path, size, text = None, None, 0, b""
        if filename and name in FILE_FIELDS:
            safe = re.sub(r"[^A-Za-z0-9._-]", "_", os.path.basename(filename.replace("\\", "/")))[:100] or "file"
            path = os.path.join(in_dir, f"{name}__{safe}")
            sink = open(path, "wb")
        try:
            while True:
                j = state["buf"].find(delim)
                if j >= 0:
                    data, state["buf"] = state["buf"][:j], state["buf"][j + len(delim):]
                    done = True
                else:
                    keep = len(delim) - 1
                    data, state["buf"], done = (state["buf"][:-keep], state["buf"][-keep:], False) if len(state["buf"]) > keep else (b"", state["buf"], False)
                if data:
                    if sink:
                        sink.write(data)
                        size += len(data)
                    elif filename is None:
                        text += data
                        if len(text) > 65536:
                            raise FormError("a form field is too long")
                if done:
                    break
                if not fill():
                    raise FormError("the upload ended early")
        finally:
            if sink:
                sink.close()
        if sink:
            if size > 0:
                files[name] = (filename, path, size)
            else:
                os.remove(path)
        elif filename is None and name:
            fields.setdefault(name, []).append(text.decode("utf-8", "replace"))
    while state["left"] > 0:               # epilogue: read it so the connection stays in step
        if not fill():
            break
        state["buf"] = b""
    return fields, files


# ---------------------------------------------------------------- HTTP
class Handler(http.server.BaseHTTPRequestHandler):
    server_version = "SEAMOBIO"
    sys_version = ""
    protocol_version = "HTTP/1.1"
    timeout = 120          # seconds without data from the browser before the connection is dropped

    def log_message(self, fmt, *args):
        sys.stderr.write("%s %s\n" % (time.strftime("%H:%M:%S"), fmt % args))

    # -- helpers
    def send(self, body, code=200, ctype="text/html; charset=utf-8", headers=None):
        if isinstance(body, str):
            body = body.encode()
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Referrer-Policy", "same-origin")   # not no-referrer: browsers then send "Origin: null" on form posts
        self.send_header("Content-Security-Policy", "default-src 'none'; style-src 'self'; script-src 'self'; img-src 'self' data:; connect-src 'self'; form-action 'self'; base-uri 'none'; frame-ancestors 'none'")
        for k, v in (headers or []):
            self.send_header(k, v)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def redirect(self, to, headers=None):
        self.send("", 303, headers=[("Location", to)] + (headers or []))

    def cookies(self):
        out = {}
        for part in (self.headers.get("Cookie") or "").split(";"):
            if "=" in part:
                k, v = part.strip().split("=", 1)
                out[k] = v
        return out

    def authed(self):
        if OPEN_MODE:
            return True
        v = unsign(self.cookies().get("sm_s", "") or "")
        if not v:
            return False
        try:
            kind, exp = v.split("|")
            return kind == "s" and float(exp) > time.time()
        except ValueError:
            return False

    def job_cookie_ok(self, jid):
        v = unsign(self.cookies().get("sm_j_" + jid[:12], "") or "")
        try:
            kind, j, exp = (v or "").split("|")
            return kind == "j" and j == jid and float(exp) > time.time()
        except ValueError:
            return False

    def same_origin(self):
        origin = self.headers.get("Origin")
        if not origin:
            return True
        return urlparse(origin).netloc == (self.headers.get("Host") or "")

    def need_login(self):
        self.redirect("/login")

    # -- GET
    def do_HEAD(self):
        self.do_GET()

    def do_GET(self):
        path = urlparse(self.path).path
        try:
            if path == "/static/app.css":
                return self.send(CSS, ctype="text/css; charset=utf-8")
            if path == "/static/app.js":
                return self.send(JS, ctype="application/javascript; charset=utf-8")
            if path == "/favicon.svg":
                return self.send(FAVICON, ctype="image/svg+xml")
            if path == "/healthz":
                return self.send("ok\n", ctype="text/plain")
            if path == "/login":
                return self.send(login_page())
            m = re.match(r"^/r/([A-Za-z0-9_-]{16,64})$", path)
            if m:
                return self.single_use(m.group(1))
            m = re.match(r"^/(?:results|job|api/job|download)/([A-Za-z0-9_-]+)(?:/(.*))?$", path)
            if m and (path.startswith("/results/") or path.startswith("/download/")):
                jid = m.group(1)
                if not ID_RE.match(jid):
                    return self.not_found()
                if not (self.authed() or self.job_cookie_ok(jid)):
                    return self.need_login()
                return self.results(jid) if path.startswith("/results/") else self.download(jid, m.group(2) or "")
            if not self.authed():
                if path.startswith("/api/"):
                    return self.send(json.dumps({"error": "sign in required"}), 401, "application/json")
                return self.need_login()
            if path == "/":
                return self.send(home_page())
            if path == "/jobs":
                return self.send(jobs_page())
            if path == "/about":
                return self.send(about_page())
            m = re.match(r"^/job/([A-Za-z0-9_-]+)$", path)
            if m and ID_RE.match(m.group(1)):
                st = get_status(m.group(1))
                if not st:
                    return self.not_found()
                return self.send(job_page(m.group(1), st))
            m = re.match(r"^/api/job/([A-Za-z0-9_-]+)$", path)
            if m and ID_RE.match(m.group(1)):
                return self.api_job(m.group(1))
            return self.not_found()
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as e:
            sys.stderr.write(f"error in GET {path}: {type(e).__name__}: {e}\n")
            body, code = message_page("Something went wrong", "The page could not be shown. The problem has been recorded on the server.", 500)
            self.send(body, code)

    def not_found(self):
        body, code = message_page("Not found", "This page or job does not exist.", 404)
        self.send(body, code)

    def api_job(self, jid):
        st = get_status(jid)
        if not st:
            return self.send(json.dumps({"error": "not found"}), 404, "application/json")
        prog = read_json(os.path.join(jdir(jid), "out", "progress.json"))
        d = {"state": st.get("state"), "state_text": STATE_TEXT.get(st.get("state"), ""), "queue_position": queue_position(jid),
             "progress": prog, "error": st.get("error") or (prog or {}).get("error"),
             "email_to": st.get("email"), "email_status": st.get("email_status")}
        if st.get("state") in ("finished", "finished_with_errors") and not st.get("token_used"):
            d["result_link"] = "/r/" + st["result_token"]
        self.send(json.dumps(d), ctype="application/json")

    def find_by_token(self, token):
        for st in all_jobs():
            if st.get("result_token") and hmac.compare_digest(st["result_token"], token):
                return st
        return None

    def single_use(self, token, consume=False):
        st = self.find_by_token(token)
        if not st:
            body, code = message_page("Link not found", "This results link is not valid.", 404)
            return self.send(body, code)
        if st.get("state") not in ("finished", "finished_with_errors"):
            body, code = message_page("Not ready yet", "This analysis has not finished. Try the link again when it has.", 200)
            return self.send(body, code)
        used = ("This link has already been used",
                "Results links work once. Ask a lab member to open the job from Lab jobs, or run the analysis again.")
        if st.get("token_used"):
            body, code = message_page(*used, 410)
            return self.send(body, code)
        if not consume:
            # A mail scanner or link preview only reads this page; the link is used up by the button, not by the visit.
            main = (f'<h1>Open your results</h1><p>Job: {esc(st.get("label") or "Untitled job")}.</p>'
                    f'<p>This link works once, in one browser. Open it in the browser you want to keep using.</p>'
                    f'<form method="post" action="/r/{esc(token)}"><button class="btn primary" type="submit">Open the results</button></form>')
            return self.send(page("Open your results", main, authed=False))
        if not consume_token(st["id"]):   # two simultaneous opens: only one may win
            body, code = message_page(*used, 410)
            return self.send(body, code)
        ck = make_cookie("sm_j_" + st["id"][:12], sign(f"j|{st['id']}|{time.time() + 90 * 86400}"), 90 * 86400)
        return self.redirect(f"/results/{st['id']}", [("Set-Cookie", ck)])

    def results(self, jid):
        st = get_status(jid)
        if not st:
            return self.not_found()
        if st.get("state") not in ("finished", "finished_with_errors"):
            return self.redirect(f"/job/{jid}") if self.authed() else self.not_found()
        res = read_json(os.path.join(jdir(jid), "out", "results.json"))
        if not res:
            return self.not_found()
        self.send(results_page(jid, st, res))

    def download(self, jid, name):
        if name not in DOWNLOADS:
            return self.not_found()
        p = os.path.join(jdir(jid), "out", name)
        if not os.path.isfile(p):
            return self.not_found()
        with open(p, "rb") as f:
            data = f.read()
        ctype = "application/json" if name.endswith(".json") else "application/octet-stream"
        self.send(data, ctype=ctype, headers=[("Content-Disposition", f'attachment; filename="{os.path.basename(name)}"')])

    # -- POST
    def read_body(self, limit):
        try:
            n = int(self.headers.get("Content-Length", ""))
        except ValueError:
            return None, 411
        if n < 0 or n > limit:
            # Read and discard the upload (never storing it) so the browser can still show our message;
            # anything absurdly large is cut off instead.
            self.close_connection = True
            if 0 <= n <= 2 * 1024 ** 3:
                left = n
                while left > 0:
                    chunk = self.rfile.read(min(1 << 20, left))
                    if not chunk:
                        break
                    left -= len(chunk)
            return None, 413
        return self.rfile.read(n), 0

    def do_POST(self):
        path = urlparse(self.path).path
        try:
            if not self.same_origin():
                sys.stderr.write(f"refused POST {path}: Origin={self.headers.get('Origin')!r} Host={self.headers.get('Host')!r}\n")
                self.close_connection = True      # the unread body must not be mistaken for the next request
                body, code = message_page("Request refused", "This request came from another site.", 403)
                return self.send(body, code)
            if path == "/login":
                return self.login()
            if path == "/logout":
                return self.redirect("/login", [("Set-Cookie", make_cookie("sm_s", "", 0))])
            if path == "/submit":
                if not self.authed():
                    return self.need_login()
                return self.submit()
            m = re.match(r"^/r/([A-Za-z0-9_-]{16,64})$", path)
            if m:
                return self.single_use(m.group(1), consume=True)
            self.not_found()
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as e:
            sys.stderr.write(f"error in POST {path}: {type(e).__name__}: {e}\n")
            self.close_connection = True
            body, code = message_page("Something went wrong", "The request could not be completed. The problem has been recorded on the server.", 500)
            self.send(body, code)

    def login(self):
        data, err = self.read_body(4096)
        if err:
            body, code = message_page("Request too large", "That request is too large.", err)
            return self.send(body, code)
        ip = self.client_address[0]
        now = time.time()
        with LOCK:
            FAILS[ip] = [t for t in FAILS.get(ip, []) if now - t < 300]
            locked = len(FAILS[ip]) >= 8
        if locked:
            return self.send(login_page("Too many wrong passwords. Wait five minutes and try again."), 429)
        pw = ""
        for part in data.decode("utf-8", "replace").split("&"):
            if part.startswith("password="):
                from urllib.parse import unquote_plus
                pw = unquote_plus(part[9:])
        if PASSWORD and hmac.compare_digest(hashlib.sha256(pw.encode()).digest(), hashlib.sha256(PASSWORD.encode()).digest()):
            ck = make_cookie("sm_s", sign(f"s|{time.time() + SESSION_SECONDS}"), SESSION_SECONDS)
            return self.redirect("/", [("Set-Cookie", ck)])
        with LOCK:
            FAILS.setdefault(ip, []).append(now)
        time.sleep(1.0)
        self.send(login_page("That password is not correct."), 401)

    def discard(self, n):
        """Read and throw away n bytes of the request so the browser can still show our answer."""
        self.close_connection = True
        left = n
        while 0 < left <= max(2 * 1024 ** 3, 2 * MAX_UPLOAD):
            chunk = self.rfile.read(min(1 << 20, left))
            if not chunk:
                break
            left -= len(chunk)

    def submit(self):
        ctype = self.headers.get("Content-Type", "")
        mb = re.search(r'boundary=("?)([^";]+)\1', ctype)
        try:
            length = int(self.headers.get("Content-Length", ""))
        except ValueError:
            length = -1
        if not ctype.startswith("multipart/form-data") or not mb or length < 0:
            self.close_connection = True
            return self.send(home_page("The form was not sent correctly. Reload the page and try again."), 400)
        boundary = mb.group(2).encode()
        if length > MAX_UPLOAD + 65536:
            self.discard(length)
            return self.send(home_page(f"This submission is larger than the {fmt_bytes(MAX_UPLOAD)} limit. Reduce the files or ask the lab to raise the limit."), 413)
        with LOCK:
            waiting = len(QUEUE)
        if waiting >= MAX_QUEUE:
            self.discard(length)
            return self.send(home_page(f"The queue is full ({MAX_QUEUE} jobs waiting). Try again later."), 503)
        try:
            free = shutil.disk_usage(DATA).free
        except OSError:
            free = 1 << 60
        if free < length + MIN_FREE:
            self.discard(length)
            return self.send(home_page(f"The server does not have enough free disk space for this upload ({fmt_bytes(free)} free). Tell the person who looks after this computer."), 507)
        jid = secrets.token_urlsafe(16)
        d = jdir(jid)
        in_dir = os.path.join(d, "in")

        def fail(msg, code):
            shutil.rmtree(d, ignore_errors=True)
            return self.send(home_page(msg, form), code)
        form = {}
        try:
            os.makedirs(in_dir)
            fields, files = parse_multipart_stream(self.rfile, length, boundary, in_dir)
        except FormError as e:
            self.close_connection = True
            return fail(f"The upload could not be read ({e}). Try again.", 400)
        except OSError as e:
            sys.stderr.write(f"could not save upload: {e}\n")
            self.close_connection = True
            return fail("The files could not be saved on the server. The disk may be full. Tell the person who looks after this computer.", 507)
        analyses = list(dict.fromkeys(a for a in fields.get("analyses", []) if a in ANALYSES))
        form = {"analyses": analyses, "label": (fields.get("label", [""])[0])[:80], "email": fields.get("email", [""])[0].strip()}
        if not analyses:
            return fail("Tick at least one analysis.", 400)
        email = form["email"]
        if email and not (len(email) <= 254 and EMAIL_RE.match(email)):
            return fail("That e-mail address does not look right.", 400)
        if "tree" in analyses and "align" not in analyses:
            analyses.insert(analyses.index("tree"), "align")
        order = list(ANALYSES)
        analyses.sort(key=order.index)
        missing = [FILE_FIELDS[f] for a in analyses for f in ANALYSES[a][1] if f not in files]
        if missing:
            return fail("Choose a file for: " + "; ".join(dict.fromkeys(missing)) + ".", 400)
        needed = set()
        for a in analyses:
            needed.update(ANALYSES[a][1] + ANALYSES[a][2])
        inputs = {}
        for f, (fn, path, size) in list(files.items()):
            if f in needed:
                inputs[f] = path
            else:
                os.remove(path)

        def num(name, default, lo, hi):
            try:
                return max(lo, min(hi, int(fields.get(name, [default])[0])))
            except ValueError:
                return default
        job = {"id": jid, "analyses": analyses, "threads": THREADS, "ploidy": num("ploidy", 1, 1, 2), "min_depth": num("min_depth", 10, 1, 1000), "inputs": inputs}
        base = BASE_URL or f"{'https' if SECURE_COOKIE else 'http'}://{self.headers.get('Host', 'localhost')}"
        st = {"id": jid, "state": "queued", "created": time.time(), "analyses": analyses, "label": form["label"],
              "result_token": secrets.token_urlsafe(24), "token_used": False, "base_url": base,
              "email": email if (email and SMTP_HOST) else None, "email_status": None}
        try:
            write_json(os.path.join(d, "job.json"), job)
            write_json(os.path.join(d, "status.json"), st)
        except OSError:
            return fail("The job could not be saved on the server. The disk may be full.", 507)
        with QCOND:
            QUEUE.append(jid)
            QCOND.notify()
        self.redirect(f"/job/{jid}")


class Server(socketserver.ThreadingMixIn, http.server.HTTPServer):
    daemon_threads = True
    allow_reuse_address = True
    request_queue_size = 32


def main():
    if not PASSWORD and not OPEN_MODE:
        print("Set a lab password first, for example:\n  SEAMOBIO_PASSWORD='your-lab-password' python3 seamobio_web.py\n"
              "(Use SEAMOBIO_OPEN=1 instead only for a private demo on your own computer.)", file=sys.stderr)
        return 2
    ensure_dirs()
    recover_queue()
    threading.Thread(target=worker, daemon=True).start()
    host, port = os.environ.get("SEAMOBIO_HOST", "0.0.0.0"), int(os.environ.get("SEAMOBIO_PORT", os.environ.get("PORT", "8000")))
    srv = Server((host, port), Handler)
    print(f"SEAMOBIO web {WEB_VERSION} on http://{host}:{port}  data: {DATA}" + ("  [OPEN MODE: no password]" if OPEN_MODE else ""), flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
