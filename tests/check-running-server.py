#!/usr/bin/env python3
"""Check that a RUNNING SEAMOBIO server works, using the sample files in data/sequences/.

Usage:  python3 tests/check-running-server.py http://localhost:8000 [--password PW] [--data data/sequences]
        (the password can also be given in the SEAMOBIO_PASSWORD environment variable)

It signs in, submits four small jobs (Zika alignment and tree, pairwise BLAST, a Sanger trace, NGS variant
calling), waits for each, downloads each job's results.json and compares the key numbers with the values
recorded when these same files were run on the development machine (13 Dec 2026). Takes about 1 to 2 minutes.
It needs only Python 3.8 or newer (no extra packages), and it can run on any computer that can reach the server.
The jobs it creates stay in the server's job list (label "server check"); delete them later if you wish.
Exit code 0 = every check passed.
"""
import argparse, http.client, json, os, sys, time, urllib.parse, uuid

ap = argparse.ArgumentParser()
ap.add_argument("url")
ap.add_argument("--password", default=os.environ.get("SEAMOBIO_PASSWORD", ""))
ap.add_argument("--data", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "sequences"))
ap.add_argument("--limit", type=int, default=900, help="seconds to wait for each job (default 900)")
args = ap.parse_args()
if not args.password:
    sys.exit("Give the lab password with --password or the SEAMOBIO_PASSWORD environment variable.")

u = urllib.parse.urlparse(args.url if "://" in args.url else "http://" + args.url)
ORIGIN = f"{u.scheme}://{u.netloc}"
COOKIES = {}
FAILS = 0


def check(name, ok, extra=""):
    global FAILS
    print(("PASS  " if ok else "FAIL  ") + name + (f"   [{extra}]" if extra else ""), flush=True)
    if not ok:
        FAILS += 1


def req(method, path, body=None, headers=None):
    h = dict(headers or {})
    if COOKIES:
        h["Cookie"] = "; ".join(f"{k}={v}" for k, v in COOKIES.items())
    if method == "POST":
        h["Origin"] = ORIGIN
    cls = http.client.HTTPSConnection if u.scheme == "https" else http.client.HTTPConnection
    c = cls(u.hostname, u.port or (443 if u.scheme == "https" else 80), timeout=180)
    c.request(method, path, body, h)
    r = c.getresponse()
    data = r.read()
    for k, v in r.getheaders():
        if k.lower() == "set-cookie":
            n, val = v.split(";")[0].split("=", 1)
            if "Max-Age=0" in v:
                COOKIES.pop(n, None)
            else:
                COOKIES[n] = val
    return r.status, {k.lower(): v for k, v in r.getheaders()}, data


def multipart(fields, files):
    b = "----" + uuid.uuid4().hex
    out = b""
    for k, vs in fields.items():
        for v in (vs if isinstance(vs, list) else [vs]):
            out += f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n'.encode()
    for k, (fn, data) in files.items():
        out += (f'--{b}\r\nContent-Disposition: form-data; name="{k}"; filename="{fn}"\r\n'
                f'Content-Type: application/octet-stream\r\n\r\n').encode() + data + b"\r\n"
    return out + f"--{b}--\r\n".encode(), {"Content-Type": f"multipart/form-data; boundary={b}"}


def rd(name):
    with open(os.path.join(args.data, name), "rb") as f:
        return f.read()


def submit(analyses, files):
    body, hh = multipart({"analyses": analyses, "label": "server check"}, files)
    s, h, d = req("POST", "/submit", body, hh)
    if s != 303:
        check(f"submit {analyses}", False, f"HTTP {s}: {d[:200].decode('utf8', 'replace')}")
        return None
    return h["location"].rsplit("/", 1)[1]


def wait(jid):
    t = time.time()
    while time.time() - t < args.limit:
        j = json.loads(req("GET", f"/api/job/{jid}")[2])
        if j["state"] in ("finished", "finished_with_errors", "failed"):
            return j
        time.sleep(1)
    return {"state": "timed out", "error": f"no result after {args.limit} s"}


print(f"Checking {ORIGIN}")
try:
    s, _, d = req("GET", "/healthz")
except OSError as e:
    sys.exit(f"Cannot reach {ORIGIN}: {e}\nIs the server running, and is the address and port right?")
check("server answers /healthz", s == 200)
s, *_ = req("POST", "/login", "password=wrong-password-for-test", {"Content-Type": "application/x-www-form-urlencoded"})
check("a wrong password is refused", s in (401, 403, 200) and not COOKIES)
s, *_ = req("POST", "/login", "password=" + urllib.parse.quote(args.password), {"Content-Type": "application/x-www-form-urlencoded"})
check("the lab password signs in", s == 303 and bool(COOKIES), f"HTTP {s}")
if not COOKIES:
    sys.exit("Could not sign in; check the password (and that the address matches SEAMOBIO_BASE_URL's host).")

# job: (label, analyses, files, expectations as list of (step, key, expected))
JOBS = [
    ("Zika: sequence check, alignment, tree", ["check", "tree"], {"fasta": ("zika34.fasta", rd("zika34.fasta"))},
     [("check", "records", 34), ("align", "columns", 10812), ("tree", "model", "TN+F+I"), ("tree", "tips", 34)]),
    ("Pairwise BLAST (DNA)", ["blast_pair"], {"blast_query": ("nt_query.fa", rd("nt_query.fa")), "blast_subject": ("nt_subject.fa", rd("nt_subject.fa"))},
     [("blast_pair", "total_bit_score", 18008.2)]),
    ("Sanger trace report", ["sanger"], {"ab1": ("trace.ab1", rd("trace.ab1"))},
     [("sanger", "bases", 1165), ("sanger", "kept", 1076), ("sanger", "trim_start", 14), ("sanger", "trim_end", 1090)]),
    ("NGS variant calling", ["ngs_variants"],
     {"reference": ("ngs_ref.fa", rd("ngs_ref.fa")), "reads1": ("ngs_r1.fq", rd("ngs_r1.fq")), "reads2": ("ngs_r2.fq", rd("ngs_r2.fq"))},
     [("ngs_variants", "variants_total", 46), ("ngs_variants", "mapped_percent", 100.0), ("ngs_variants", "mean_depth", 30.0)]),
]
ids = []
for label, analyses, files, exp in JOBS:
    jid = submit(analyses, files)
    ids.append(jid)
    if jid:
        print(f"      submitted: {label} (job {jid})", flush=True)

for (label, analyses, files, exp), jid in zip(JOBS, ids):
    if not jid:
        continue
    t0 = time.time()
    j = wait(jid)
    check(f"{label}: finished", j["state"] == "finished", f"{j['state']} in {time.time() - t0:.0f} s" + (f"; {j.get('error')}" if j.get("error") else ""))
    s, _, d = req("GET", f"/download/{jid}/results.json")
    if s != 200:
        check(f"{label}: results.json downloads", False, f"HTTP {s}")
        continue
    res = json.loads(d)
    for step, key, want in exp:
        got = res.get("steps", {}).get(step, {}).get("result", {}).get(key)
        check(f"{label}: {step} {key} = {want}", got == want, f"got {got}")
    if analyses == ["check", "tree"]:
        print("      tool versions in this run:", ", ".join(f"{k} {v}" for k, v in res.get("tool_versions", {}).items()))

print()
print("All checks passed. The server works." if FAILS == 0 else f"{FAILS} check(s) FAILED. Copy this whole output and send it to Claude.")
sys.exit(0 if FAILS == 0 else 1)
