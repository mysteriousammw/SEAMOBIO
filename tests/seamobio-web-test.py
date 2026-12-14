#!/usr/bin/env python3
"""Automated test of the SEAMOBIO web layer. It starts its own server on a free port with a throw-away data folder.

Usage:  python3 seamobio-web-test.py TEST_DATA_DIR [--browser] [--big]
  TEST_DATA_DIR  the folder written by seamobio-make-test-data.py (zika34.fasta, nt_query.fa, ... trace.ab1, ngs_*.fq)
  --browser      also drive the real pages in Chromium (needs: pip install playwright && playwright install chromium)
  --big          also upload a 90 MB file and report the server's peak memory
Set SEAMOBIO_TEST_PYTHON to the Python that has Biopython if the one running this script does not.
It starts the server from the app/ folder by itself; the tools (mafft, iqtree3, blast+, fastp, bwa, samtools, bcftools) must be on PATH.
Exit code 0 means every check passed.
"""
import hashlib
import http.client
import json
import os
import random
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import socketserver
import threading
import time
import uuid

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "app")   # folder that holds seamobio_web.py
PW = "test-lab-password"
RESULTS = []


def check(name, cond, extra=""):
    RESULTS.append(bool(cond))
    print(("PASS  " if cond else "FAIL  ") + name + (f"   [{extra}]" if extra else ""), flush=True)


class Client:
    def __init__(self, port):
        self.port, self.ck = port, {}

    def req(self, method, path, body=None, headers=None, origin=True):
        h = dict(headers or {})
        if self.ck:
            h["Cookie"] = "; ".join(f"{k}={v}" for k, v in self.ck.items())
        if method == "POST" and origin:
            h["Origin"] = f"http://localhost:{self.port}"
        c = http.client.HTTPConnection("localhost", self.port, timeout=180)
        c.request(method, path, body, h)
        r = c.getresponse()
        data = r.read()
        for k, v in r.getheaders():
            if k.lower() == "set-cookie":
                n, val = v.split(";")[0].split("=", 1)
                if "Max-Age=0" in v:
                    self.ck.pop(n, None)
                else:
                    self.ck[n] = val
        return r.status, {k.lower(): v for k, v in r.getheaders()}, data

    def login(self, pw=PW):
        return self.req("POST", "/login", f"password={pw}", {"Content-Type": "application/x-www-form-urlencoded"})


class SMTPSink(socketserver.ThreadingTCPServer):
    """A tiny mail server that only records what it is sent, so e-mail can be tested without a real account."""
    allow_reuse_address = True
    daemon_threads = True
    messages = []


class SinkHandler(socketserver.StreamRequestHandler):
    def handle(self):
        def w(text):
            self.wfile.write((text + "\r\n").encode()); self.wfile.flush()
        w("220 sink ready"); data_mode = False; buf = []
        for raw in self.rfile:
            line = raw.decode("utf-8", "replace").rstrip("\r\n")
            if data_mode:
                if line == ".":
                    data_mode = False; self.server.messages.append("\n".join(buf)); buf = []; w("250 queued")
                else:
                    buf.append(line[1:] if line.startswith("..") else line)
                continue
            cmd = line.upper()
            if cmd == "DATA":
                data_mode = True; w("354 go")
            elif cmd == "QUIT":
                w("221 bye"); return
            else:
                w("250 ok")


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


def wait_job(c, jid, limit=300):
    t = time.time()
    while time.time() - t < limit:
        j = json.loads(c.req("GET", f"/api/job/{jid}")[2])
        if j["state"] in ("finished", "finished_with_errors", "failed"):
            return j
        time.sleep(0.5)
    raise SystemExit(f"job {jid} did not finish in {limit} s")


def main(argv):
    args = [a for a in argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        return 2
    D = os.path.abspath(args[0])
    rd = lambda n: open(os.path.join(D, n), "rb").read()
    tmp = tempfile.mkdtemp(prefix="seamobio-test-")
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    env = dict(os.environ, SEAMOBIO_PASSWORD=PW, SEAMOBIO_DATA=tmp, SEAMOBIO_PORT=str(port), SEAMOBIO_HOST="127.0.0.1",
               SEAMOBIO_MAX_UPLOAD_MB="20" if "--big" not in argv else "120")
    sink = SMTPSink(("127.0.0.1", 0), SinkHandler)
    threading.Thread(target=sink.serve_forever, daemon=True).start()
    env.update(SEAMOBIO_SMTP_HOST="127.0.0.1", SEAMOBIO_SMTP_PORT=str(sink.server_address[1]), SEAMOBIO_SMTP_MODE="plain",
               SEAMOBIO_SMTP_FROM="seamobio@test.local", SEAMOBIO_BASE_URL=f"http://localhost:{port}")
    srv = subprocess.Popen([os.environ.get("SEAMOBIO_TEST_PYTHON", sys.executable), os.path.join(HERE, "seamobio_web.py")], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    try:
        for _ in range(60):
            try:
                if Client(port).req("GET", "/healthz")[0] == 200:
                    break
            except OSError:
                time.sleep(0.25)
        else:
            print("server did not start")
            return 1
        run_checks(port, rd, tmp, srv, "--browser" in argv, "--big" in argv, D, sink)
    finally:
        sink.shutdown()
        srv.terminate()
        try:
            srv.wait(timeout=5)
        except subprocess.TimeoutExpired:
            srv.kill()
        shutil.rmtree(tmp, ignore_errors=True)
    n, bad = len(RESULTS), RESULTS.count(False)
    print(f"\n{n - bad} of {n} checks passed" + ("" if not bad else f", {bad} FAILED"))
    return 1 if bad else 0


def run_checks(port, rd, tmp, srv, browser, big, D, sink):
    a = Client(port)
    # ---- access control
    s, h, _ = a.req("GET", "/"); check("signed-out visitor is sent to the sign-in page", s == 303 and h["location"] == "/login")
    for p in ("/jobs", "/about", "/results/" + "A" * 22, "/download/" + "A" * 22 + "/results.json"):
        check(f"signed-out {p[:12]} refused", a.req("GET", p)[0] == 303)
    check("signed-out API answers 401", a.req("GET", "/api/job/" + "A" * 22)[0] == 401)
    check("wrong password refused", a.login("wrong")[0] == 401 and "sm_s" not in a.ck)
    s, *_ = a.req("POST", "/login", f"password={PW}", {"Content-Type": "application/x-www-form-urlencoded", "Origin": "http://evil.example"}, origin=False)
    check("sign-in from another site refused", s == 403)
    check("right password signs in", a.login()[0] == 303 and "sm_s" in a.ck)
    s, h, d = a.req("GET", "/")
    check("home page loads with strict content policy", s == 200 and "default-src 'none'" in h["content-security-policy"] and b"Start an analysis" in d)
    for p in ("/jobs", "/about", "/static/app.css", "/static/app.js", "/favicon.svg"):
        check(f"GET {p}", a.req("GET", p)[0] == 200)
    for p in ("/job/../../etc/passwd", "/download/../../etc/passwd", "/results/..%2f..%2fetc%2fpasswd",
              "/download/" + "A" * 22 + "/../../secret.key", "/job/%2e%2e"):
        s, _, d = a.req("GET", p)
        check(f"path trick {p[:30]} not served", s in (303, 404) and b"root:" not in d)
    # ---- form validation
    body, hh = multipart({"analyses": []}, {})
    s, _, d = a.req("POST", "/submit", body, hh); check("nothing ticked gives a clear message", s == 400 and b"Tick at least one" in d)
    body, hh = multipart({"analyses": ["blast_pair"]}, {"blast_query": ("q.fa", rd("nt_query.fa"))})
    s, _, d = a.req("POST", "/submit", body, hh); check("missing file is named", s == 400 and b"Subject sequence" in d)
    body, hh = multipart({"analyses": ["check"]}, {"fasta": ("big.fa", b">x\n" + b"A" * (21 * 1024 * 1024))}) if not big else (None, None)
    if body:
        s, _, d = a.req("POST", "/submit", body, hh); check("upload over the limit gives a friendly 413", s == 413 and b"limit" in d)
    s, *_ = a.req("POST", "/submit", "x=1", {"Content-Type": "application/x-www-form-urlencoded"}); check("non-form post refused", s == 400)

    def job(analyses, files, extra=None, label="test"):
        body, hh = multipart({"analyses": analyses, "label": label, **(extra or {})}, files)
        s, h, d = a.req("POST", "/submit", body, hh)
        assert s == 303, (s, d[:300])
        return h["location"].rsplit("/", 1)[1]

    # ---- Zika tree, results page, downloads, single-use link
    sha = hashlib.sha256(rd("zika34.fasta")).hexdigest()
    jid = job(["check", "tree"], {"fasta": ("zika 34 (1).fasta", rd("zika34.fasta"))}, label="Zika <b>x</b>")
    j = wait_job(a, jid)
    check("Zika job finished", j["state"] == "finished", j.get("error") or "")
    check("alignment was added automatically before the tree", [x["name"] for x in j["progress"]["steps"]] == ["check", "align", "tree"])
    s, _, d = a.req("GET", f"/results/{jid}")
    check("results page shows model, drawn tree and the escaped job name", s == 200 and b"TN+F+I" in d and b"<svg" in d and b"Zika &lt;b&gt;x&lt;/b&gt;" in d and b"Zika <b>x</b>" not in d)
    res = json.loads(a.req("GET", f"/download/{jid}/results.json")[2])
    check("input checksum recorded equals the uploaded file", res["inputs"]["fasta"]["sha256"] == sha)
    check("tree run is flagged as bit-for-bit repeatable", res["steps"]["tree"]["result"]["reproducible_bit_for_bit"] is True)
    for n in ("aligned.fasta", "iq.treefile", "iq.iqtree"):
        s, h, _ = a.req("GET", f"/download/{jid}/{n}"); check(f"download {n}", s == 200 and "attachment" in h["content-disposition"])
    check("engine.log is not downloadable", a.req("GET", f"/download/{jid}/engine.log")[0] == 404)
    check("uploaded inputs are not downloadable", a.req("GET", f"/download/{jid}/input/fasta__x")[0] == 404)
    tok = j["result_link"]
    form_hdr = {"Content-Type": "application/x-www-form-urlencoded"}
    s1, _, d1 = Client(port).req("GET", tok); s2 = Client(port).req("GET", tok)[0]
    check("visiting the link only shows a confirm page (a mail scanner cannot use it up)", s1 == 200 and s2 == 200 and b"Open the results" in d1)
    # race: eight browsers press the button at the same moment; exactly one may succeed
    out = []
    def hit():
        c = Client(port); out.append(c.req("POST", tok, "", form_hdr)[0])
    ts = [threading.Thread(target=hit) for _ in range(8)]
    [t.start() for t in ts]; [t.join() for t in ts]
    check("single-use link: exactly one of 8 simultaneous opens succeeds", sorted(out) == [303] + [410] * 7, str(sorted(out)))
    c2 = Client(port)
    # the winner's cookie is not available here, so test cookie behaviour with a second job below
    jid2 = job(["check"], {"fasta": ("z.fa", rd("zika34.fasta"))})
    j2 = wait_job(a, jid2)
    b = Client(port); s, h, _ = b.req("POST", j2["result_link"], "", form_hdr)
    check("link opens without login and sets a cookie", s == 303 and h["location"] == f"/results/{jid2}" and any(k.startswith("sm_j_") for k in b.ck))
    check("same browser can read results", b.req("GET", f"/results/{jid2}")[0] == 200)
    check("same browser can download", b.req("GET", f"/download/{jid2}/results.json")[0] == 200)
    check("link holder cannot browse other jobs", b.req("GET", "/jobs")[0] == 303 and b.req("GET", f"/results/{jid}")[0] == 303)
    check("second use of the link is refused (page and button)", c2.req("GET", j2["result_link"])[0] == 410 and c2.req("POST", j2["result_link"], "", form_hdr)[0] == 410)
    check("lab member can still open the results", a.req("GET", f"/results/{jid2}")[0] == 200)

    # ---- the other analyses, submitted together so they queue
    ids = {
        "bl": job(["blast_pair"], {"blast_query": ("q.fa", rd("nt_query.fa")), "blast_subject": ("s.fa", rd("nt_subject.fa"))}),
        "aa": job(["blast_pair"], {"blast_query": ("q.fa", rd("aa_query.fa")), "blast_subject": ("s.fa", rd("aa_subject.fa"))}),
        "sg": job(["sanger"], {"ab1": ("trace.ab1", rd("trace.ab1"))}),
        "ng": job(["ngs_variants"], {"reference": ("ref.fa", rd("ngs_ref.fa")), "reads1": ("r1.fq", rd("ngs_r1.fq")), "reads2": ("r2.fq", rd("ngs_r2.fq"))}, {"ploidy": "1", "min_depth": "10"}),
    }
    st = json.loads(a.req("GET", f"/api/job/{ids['ng']}")[2])
    check("later jobs wait in the queue with a position", st["state"] in ("queued", "running", "finished") and (st["state"] != "queued" or st["queue_position"] >= 1))
    fin = {k: wait_job(a, v) for k, v in ids.items()}
    check("all four jobs finished", all(f["state"] == "finished" for f in fin.values()), str({k: f["state"] for k, f in fin.items()}))
    R = lambda k: json.loads(a.req("GET", f"/download/{ids[k]}/results.json")[2])
    r = R("bl")["steps"]["blast_pair"]["result"]; check("DNA BLAST total bits = 18008.2 (matches NCBI)", r["total_bit_score"] == 18008.2, str(r["total_bit_score"]))
    r = R("ng")["steps"]["ngs_variants"]["result"]; check("NGS: 46 variants, all reads mapped, 30x", len(r["variants"]) == 46 and r["mapped_percent"] == 100.0 and r["mean_depth"] == 30.0, f'{len(r["variants"])} / {r["mapped_percent"]} / {r["mean_depth"]}')
    for k in ids:
        check(f"results page renders for {k}", a.req("GET", f"/results/{ids[k]}")[0] == 200)
    p = [os.path.join(tmp, "jobs", ids["sg"], "in", f) for f in os.listdir(os.path.join(tmp, "jobs", ids["sg"], "in")) if f.startswith("ab1__")][0]
    check("binary .ab1 upload is byte-identical", hashlib.sha256(open(p, "rb").read()).hexdigest() == hashlib.sha256(rd("trace.ab1")).hexdigest())

    # ---- failures end clearly
    jb = job(["sanger"], {"ab1": ("bad.ab1", os.urandom(5000))}); r = wait_job(a, jb)
    check("random bytes as a trace: failed with a plain message", r["state"] == "failed" and "readable .ab1" in (r.get("error") or ""), r.get("error") or "")
    check("failed job page renders", a.req("GET", f"/job/{jb}")[0] == 200)
    jo = job(["check", "align", "tree"], {"fasta": ("one.fa", b">only\nACGTACGT\n")}); r = wait_job(a, jo)
    check("one sequence: check done, alignment refused with a reason, tree skipped", r["state"] == "finished_with_errors" and [x["status"] for x in r["progress"]["steps"]] == ["done", "failed", "skipped"])
    check("partly finished job still has a results page", a.req("GET", f"/results/{jo}")[0] == 200)
    jt = job(["check"], {"fasta": ("notes.txt", b"hello, this is not FASTA\n")}); r = wait_job(a, jt)
    check("text file as FASTA: failed with a message", r["state"] == "failed" and "no FASTA" in (r.get("error") or ""), r.get("error") or "")

    # ---- streaming upload keeps every byte, whatever the size or content
    rnd0 = random.Random(7)
    for size in (1, 1048575, 1048576, 1048577, 3 * 1048576 + 5):
        blob = rnd0.randbytes(size - 40) + b"\r\n--" + b"x" * 20 + b"\r\n--\r\n" + b"Content-Disposition: form-data" if size > 100 else b"A"
        jx = job(["sanger"], {"ab1": ("odd.ab1", blob)}, label=f"integrity {size}")
        pth = [os.path.join(tmp, "jobs", jx, "in", f) for f in os.listdir(os.path.join(tmp, "jobs", jx, "in"))][0]
        check(f"upload of {len(blob):,} bytes (with form-like text inside) is stored byte-identical", hashlib.sha256(open(pth, "rb").read()).hexdigest() == hashlib.sha256(blob).hexdigest())
        wait_job(a, jx)
    body, hh = multipart({"analyses": ["check"]}, {"fasta": ("c.fa", b">a\nACGT\n")})
    cut = body[: len(body) // 2]
    try:
        cx = http.client.HTTPConnection("localhost", port, timeout=10); hdr = dict(hh, Cookie="; ".join(f"{k}={v}" for k, v in a.ck.items()), Origin=f"http://localhost:{port}")
        cx.putrequest("POST", "/submit"); [cx.putheader(k, v) for k, v in hdr.items()]; cx.putheader("Content-Length", str(len(body))); cx.endheaders(); cx.send(cut); cx.close()
    except OSError:
        pass
    time.sleep(1)
    check("a cut-off upload leaves no half-made job visible", all(json.loads(a.req("GET", "/api/job/" + x)[2]).get("state") for x in os.listdir(os.path.join(tmp, "jobs")) if os.path.exists(os.path.join(tmp, "jobs", x, "status.json"))))

    # ---- e-mail
    s, _, d = a.req("GET", "/"); check("home page offers an e-mail box when SMTP is set up", b'name="email"' in d)
    body, hh = multipart({"analyses": ["check"], "email": "not-an-email"}, {"fasta": ("c.fa", b">a\nACGT\n")})
    s, _, d = a.req("POST", "/submit", body, hh); check("a badly formed e-mail address is refused", s == 400 and b"e-mail address" in d)
    body, hh = multipart({"analyses": ["check"], "email": "x@example.org\r\nBcc: spy@example.org"}, {"fasta": ("c.fa", b">a\nACGT\n")})
    s, _, d = a.req("POST", "/submit", body, hh); check("an address with a hidden extra header line is refused", s == 400)
    n0 = len(sink.messages)
    jm = job(["check", "align"], {"fasta": ("z.fa", rd("zika34.fasta"))}, {"email": "student@example.org"}, label="mail test")
    jr = wait_job(a, jm)
    for _ in range(40):
        jr = json.loads(a.req("GET", f"/api/job/{jm}")[2])
        if jr["email_status"]:
            break
        time.sleep(0.25)
    check("e-mail reported as sent on the job", jr["email_status"] == "sent", str(jr["email_status"]))
    msg = sink.messages[n0] if len(sink.messages) > n0 else ""
    check("e-mail went to the right person with the right subject", "To: student@example.org" in msg and "mail test" in msg and "finished" in msg)
    m = re.search(rf"http://localhost:{port}/r/[A-Za-z0-9_-]+", msg)
    check("e-mail contains the single-use link", bool(m))
    if m:
        e1 = Client(port); path = m.group(0).split(str(port), 1)[1]
        check("the e-mailed link opens a confirm page, then the results", e1.req("GET", path)[0] == 200 and e1.req("POST", path, "", form_hdr)[0] == 303 and e1.req("GET", f"/results/{jm}")[0] == 200)
    sink.shutdown(); sink.server_close(); time.sleep(0.3)
    jn = job(["check"], {"fasta": ("z.fa", rd("zika34.fasta"))}, {"email": "student@example.org"}, label="mail down")
    jr = wait_job(a, jn)
    for _ in range(40):
        jr = json.loads(a.req("GET", f"/api/job/{jn}")[2])
        if jr["email_status"]:
            break
        time.sleep(0.25)
    check("when the mail server is down the job still finishes and says the e-mail was not sent", jr["state"] == "finished" and str(jr["email_status"]).startswith("not sent"), str(jr["email_status"]))

    if big:
        mb = 90
        rnd = random.Random(1)
        line = lambda: "".join(rnd.choice("ACGT") for _ in range(70)) + "\n"
        block = "".join(line() for _ in range(1000))
        data = b">big\n" + (block * (mb * 1024 * 1024 // len(block))).encode()
        t = time.time(); body, hh = multipart({"analyses": ["check"]}, {"fasta": ("big.fa", data)})
        s, h, _ = a.req("POST", "/submit", body, hh)
        ok = s == 303
        why = f"http {s}"
        if ok:
            r = wait_job(a, h["location"].rsplit("/", 1)[1], 600)
            ok = r["state"] == "finished"
            why = f"state {r['state']} {r.get('error') or ''}"
        hwm = [int(l.split()[1]) for l in open(f"/proc/{srv.pid}/status") if l.startswith("VmHWM")][0] // 1024 if os.path.exists(f"/proc/{srv.pid}/status") else -1
        check(f"{mb} MB upload accepted and checked", ok, f"{time.time() - t:.0f} s, {why}")
        outs = []
        for i in range(6):          # regression: a progress-file race once made about half of these fail
            body, hh = multipart({"analyses": ["check"]}, {"fasta": ("big.fa", data)})
            s2, h2, _ = a.req("POST", "/submit", body, hh)
            outs.append(wait_job(a, h2["location"].rsplit("/", 1)[1], 600)["state"] if s2 == 303 else f"http {s2}")
        check("six more big jobs in a row all finish", outs == ["finished"] * 6, str(outs))
        check(f"server memory stays far below the file size during a {mb} MB upload (streamed to disk)", 0 < hwm < 200, f"peak {hwm} MB")
    if browser:
        browser_checks(port, rd)


def browser_checks(port, rd):
    from playwright.sync_api import sync_playwright
    base = f"http://localhost:{port}"
    with sync_playwright() as p:
        b = p.chromium.launch()
        pg = b.new_context(viewport={"width": 1280, "height": 900}).new_page()
        errs = []
        pg.on("console", lambda m: errs.append(m.text) if m.type == "error" else None)
        pg.on("pageerror", lambda e: errs.append(str(e)))
        pg.goto(base + "/")
        check("browser: signed-out visit lands on the sign-in page", pg.url.endswith("/login"))
        pg.fill("#pw", PW); pg.click("button[type=submit]"); pg.wait_for_url(base + "/")
        # client-side validation: no file chosen
        msgs = []
        pg.on("dialog", lambda d: (msgs.append(d.message), d.accept()))
        pg.click("#submit button[type=submit]")
        pg.wait_for_timeout(300)
        check("browser: submitting without a file is stopped with a message", bool(msgs), msgs[0] if msgs else "")
        # ticking Tree shows only the FASTA field; ticking BLAST shows its two fields
        visible = lambda sel: pg.locator(sel).is_visible()
        check("browser: only the fields for ticked analyses are shown", visible("#f_fasta") and not visible("#f_ab1") and not visible("#f_reads1"))
        pg.check("input[value=sanger]")
        check("browser: ticking Sanger reveals its trace field", visible("#f_ab1"))
        pg.uncheck("input[value=sanger]")
        tmpf = tempfile.mkdtemp(); fp = os.path.join(tmpf, "zika.fasta"); open(fp, "wb").write(rd("zika34.fasta"))
        pg.fill("#label", "Browser test"); pg.set_input_files("#f_fasta", fp)
        pg.click("#submit button[type=submit]"); pg.wait_for_url(re.compile(r".*/job/.+"))
        job_url = pg.url
        pg.wait_for_selector("#steps li")
        seen_running = False; pct = []
        for _ in range(120):
            txt = pg.inner_text("#steps")
            seen_running = seen_running or "Running" in txt
            pct.append(float(pg.get_attribute(".bar", "aria-valuenow") or 0))
            if pg.is_visible("#link a"):
                break
            pg.wait_for_timeout(500)
        check("browser: progress page showed steps while running", seen_running)
        check("browser: progress bar rose to 100", max(pct) >= 99, f"max {max(pct)}")
        check("browser: Open results button and single-use link appeared", pg.is_visible("#link a") and pg.is_visible("#link input"))
        link = pg.input_value("#link input")
        pg.click("#link a"); pg.wait_for_url(re.compile(r".*/results/.+"))
        check("browser: results page shows the tree", pg.locator("svg.tree").count() == 1)
        # leaving the page mid-job: a job keeps running and the progress page can be reopened
        fp2 = os.path.join(tmpf, "z2.fasta"); open(fp2, "wb").write(rd("zika34.fasta"))
        pg.goto(base + "/"); pg.check("input[value=tree]"); pg.set_input_files("#f_fasta", fp2)
        pg.click("#submit button[type=submit]"); pg.wait_for_url(re.compile(r".*/job/.+")); url2 = pg.url
        pg.goto("about:blank"); pg.wait_for_timeout(1500)       # tab "closed" while the job runs
        pg.goto(url2); pg.wait_for_selector("#steps li", timeout=15000)
        for _ in range(120):
            if pg.is_visible("#link a"):
                break
            pg.wait_for_timeout(500)
        check("browser: closing the tab mid-job does not stop it; reopening shows it finished", pg.is_visible("#link a"))
        # phone width: no sideways scrolling on the main pages
        pg.set_viewport_size({"width": 390, "height": 844})
        for path in ("/", "/jobs", "/about"):
            pg.goto(base + path)
            check(f"browser: no sideways scroll on a phone at {path}", not pg.evaluate("document.documentElement.scrollWidth > document.documentElement.clientWidth"))
        check("browser: no console errors in any page", not errs, "; ".join(errs)[:200])
        b.close()
        shutil.rmtree(tmpf, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
