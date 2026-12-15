# SEAMOBIO

**Sequence Analysis and Molecular Bioinformatics.** A small web platform for a lab. A researcher uploads sequences or sequencing files, ticks the analyses they want, and the server runs validated tools in the background with live progress. Closing the browser tab does not stop a job. When a job finishes, the results page shows the results and gives a single-use link (it can also be emailed). Results are kept on the server's disk.

Prototype 0.1, December 2026. First target: use inside one lab, behind one shared lab password. It is not built for the open internet yet (see "Not done yet").

**Sitting at a lab computer with no server administrator?** Follow [`LAB-COMPUTER-GUIDE.md`](LAB-COMPUTER-GUIDE.md) (Linux or Windows, every command spelled out). The longer guide below is written for a server you reach over SSH.

## What it can analyse

| Analysis | Tool and version | Input |
|---|---|---|
| Sequence check | built in (Biopython 1.88) | FASTA |
| Multiple sequence alignment | MAFFT 7.526 | FASTA |
| Phylogenetic tree | IQ-TREE 3.1.4 (ModelFinder, 1000 ultrafast bootstraps, fixed seed) | FASTA (aligned automatically first) |
| Pairwise BLAST | BLAST+ 2.17.0 | two FASTA files (DNA or protein) |
| Sanger trace report | Biopython ABI reader + local alignment | `.ab1` (reference FASTA optional) |
| NGS variant calling | fastp 1.4.0, BWA 0.7.19, samtools 1.25, bcftools 1.25 | reference FASTA + FASTQ reads (single or paired) |

Every results page lists the exact tool versions, commands and input checksums that were used.

## What is in this repository

| Folder or file | What it holds |
|---|---|
| `app/` | The program: `seamobio_web.py` (website, queue, email), `seamobio_engine.py` (runs the tools), `seamobio_sanger.py` (Sanger report) |
| `docker/` | Docker files (`Dockerfile`, `docker-compose.yml`, `env.example`) and the pinned tool lists (`seamobio-env-lock.txt` for Docker, `seamobio-environment.yml` for no-Docker installs) |
| `data/sequences/` | Small sample inputs (real Zika genomes, a Sanger trace, simulated NGS reads) |
| `tests/` | `check-running-server.py` (the quick "is it working" check), `seamobio-web-test.py` (full automated test), `seamobio-make-test-data.py`, Sanger and NGS tests |
| `validation/` | Scripts that compare the tools with published papers and with NCBI/UGENE (see `docs/seamobio-validation-log.md`). Most were written for the earlier tool versions listed in that log (IQ-TREE 2.0.7); `seamobio-run-validation-iq3.sh` is the IQ-TREE 3 version. `seamobio-colab-validation.py` is text to paste into Google Colab cells (it contains Colab `!` commands), not a plain Python file |
| `docs/` | `seamobio-lab-setup.md` (longer setup guide and FAQ), `seamobio-validation-log.md` (what was checked and the results), engine notes, blueprint, analysis catalogue |
| `design/` | The calm-minimalism style sheet and canvas build script for the design mock-ups |
| `LAB-COMPUTER-GUIDE.md` | Beginner's step-by-step for a lab computer used as the server (Linux, and Windows through WSL 2) |
| `start.sh`, `stop.sh` | Start and stop the program without Docker |

---

# Start it on the server (step by step)

Everything below is written for a Linux server you reach by SSH, because that is the most likely kind of server. If it turns out to be Windows, go to "If the server is Windows" at the end.

## Step 0. Questions for the server's administrator (do this first)

Ask these, and write the answers down:

1. **What is the address of the server and how do I log in?** (for example `ssh yourname@animalbio-server`) Do I get my own folder, and is there a limit on disk space?
2. **Operating system and processor.** After you log in, type `uname -m`. It must say `x86_64`. (If it says `aarch64`, tell Claude; the pinned versions have only been checked for x86_64.)
3. **Memory and disk.** Type `free -h` (look at "Total", at least 8 GB is wanted, 16 GB or more is better) and `df -h ~` (free space; plan for 20 GB or more, since each job needs about two to three times the size of its input).
4. **Internet from the server.** The first install downloads tools from `conda.anaconda.org` (and `micro.mamba.pm` for the installer). Test with `curl -sI https://conda.anaconda.org | head -1`; it should print a line with `200`. If it fails, ask the administrator to allow those two addresses.
5. **Can other lab computers reach the server on port 8000?** Some university networks block this. If not, section "Reaching it from your own computer" below gives a workaround that needs only SSH.
6. **Is the server allowed to run a program all the time?** Should it keep running when you log out, and does it restart after a power cut? (see "Keeping it running").
7. **Docker.** Is Docker installed, and may you use it without `sudo`? If yes, the Docker route is also possible; if not, use the route below, which needs no administrator rights.

## Step 1. Get the files onto the server

Pick one.

**A. From GitHub, on the server** (the repository is private at first, so GitHub will ask you to sign in; use your user name and a personal access token as the password):
```
git clone https://github.com/mysteriousammw/SEAMOBIO.git
cd SEAMOBIO
```

**B. From your own computer** (works even if the server cannot reach GitHub). On GitHub use Code, then Download ZIP. Then, in a terminal on your own computer (Windows 10/11 has `scp` built in):
```
scp SEAMOBIO-main.zip yourname@animalbio-server:~
ssh yourname@animalbio-server
unzip SEAMOBIO-main.zip
cd SEAMOBIO-main
```
(`unzip` may be called `unzip` or you can ask the administrator to install it.)

## Step 2. Install the tools (once)

Install micromamba, a small program that installs scientific tools in their own folder without administrator rights. This is the one-line installer from the micromamba documentation; accept the defaults, then log out and back in (or run `source ~/.bashrc`):
```
"${SHELL}" <(curl -L micro.mamba.pm/install.sh)
```
Then create the tool environment from the pinned list (about 94 packages; allow 5 to 15 minutes):
```
micromamba create -y -f docker/seamobio-environment.yml
```
Check it:
```
micromamba run -n seamobio mafft --version
micromamba run -n seamobio iqtree3 --version
```
Expected: `v7.526` for MAFFT and `IQ-TREE version 3.1.4` for IQ-TREE. If a version is different, stop and tell Claude before going on.

## Step 3. Settings

```
cp docker/env.example .env
nano .env
```
(`nano` is a simple editor: Ctrl+O then Enter saves, Ctrl+X leaves.) Change these lines:

- `SEAMOBIO_PASSWORD=` the shared lab password. Use letters and numbers only, no spaces. This is the only protection, so do not use a password you use anywhere else.
- `SEAMOBIO_BASE_URL=` the address people will type, for example `http://animalbio-server:8000` (the server's name or IP address; `hostname -I` shows the IP). It is used in emailed links.
- `SEAMOBIO_THREADS=` how many CPU cores one job may use (default 2). Leave 2 for the first test.
- `SEAMOBIO_MAX_UPLOAD_MB=` the largest single submission (default 2000, that is 2 GB).

Leave the email lines empty for now. With them empty, the results link is shown on the job page.

## Step 4. Start it

```
./start.sh
```
You should see `SEAMOBIO starting on port 8000` and `SEAMOBIO web 0.1 on http://0.0.0.0:8000`. Leave this window open; press Ctrl+C to stop it. (To keep it running after you log out, see "Keeping it running".)

## Step 5. Open it and check it works

**Quick look.** On any computer that can reach the server, open `http://animalbio-server:8000` in a browser, and sign in with the lab password. You should see "Start an analysis".

**The check.** Open a second window (a second SSH login, or your own computer if it has Python 3.8 or newer) and run from the repository folder:
```
python3 tests/check-running-server.py http://animalbio-server:8000 --password YOUR-LAB-PASSWORD
```
(On the server itself you can use `http://localhost:8000`.) It uses the sample files in `data/sequences/`, submits four jobs, and takes one to two minutes. Every line should say `PASS` and the last line should be `All checks passed. The server works.` The numbers it expects were recorded on the development machine:

| Job | What it must give |
|---|---|
| Zika: check, align, tree | 34 sequences, 10,812 alignment columns, best model `TN+F+I`, 34 tips (IQ-TREE 3.1.4, MAFFT 7.526) |
| Pairwise BLAST (DNA) | total bit score 18,008.2 (this also matches the NCBI website's 18008) |
| Sanger trace | 1,165 bases read, 1,076 kept after quality trimming (positions 14 to 1090) |
| NGS variant calling | 46 variants found, 100% of reads mapped, mean depth 30x |

If a line says `FAIL`, copy the whole output and send it to Claude. Do not guess.

**By hand, in the browser** (what a lab member would do). Open "Start an analysis", tick Sequence check, Multiple sequence alignment and Phylogenetic tree, choose `data/sequences/zika34.fasta`, press Run. You should see a progress bar with the step names and a time estimate, and it should finish in about 15 seconds. Open the results, and try closing the tab and coming back through "Lab jobs".

**What to test next, with real use.** Submit one real small FASTA from the lab. Then submit something large and close the tab, to confirm the job keeps going. Then ask a colleague to open the site from their own computer.

## Step 6. The automated full test (optional, about 4 minutes)

This starts its own temporary server and runs 70 checks (sign-in rules, upload integrity, the queue, the single-use link, failure cases):
```
micromamba run -n seamobio python tests/seamobio-web-test.py data/sequences
```
Expected last line: `70 of 70 checks passed`. (With `--browser --big` it runs 85 checks including real-browser checks and a 90 MB upload; that needs `pip install playwright` and `playwright install chromium`, so skip it on the server.)

---

# Reaching it from your own computer

**If the lab network lets you reach the server's port 8000:** use `http://server-name:8000`.

**If it does not (or you are not on the university network):** use an SSH tunnel. In a terminal on your own computer:
```
ssh -L 8000:localhost:8000 yourname@animalbio-server
```
Leave that window open and open `http://localhost:8000` in your browser. The page comes through your SSH login. Only you can use it this way; other people must use the server's address, or run their own tunnel.

To make the site reachable only through such tunnels (not from the network), put `SEAMOBIO_HOST=127.0.0.1` in `.env`.

# Keeping it running

`./start.sh` stops when you close the window. Choose one:

- **tmux** (if installed): `tmux new -s seamobio`, run `./start.sh`, press Ctrl+B then D to leave it running. Come back with `tmux attach -t seamobio`.
- **Plain background start:** `nohup ./start.sh > seamobio.log 2>&1 &` and stop with `./stop.sh`. Read messages with `tail -f seamobio.log`.
- **Start again after a reboot or power cut (no administrator needed):** type `crontab -e` and add the line below (use the real full path of the folder). Not tested here, so check it once by rebooting when it is convenient:
  `@reboot cd /home/yourname/SEAMOBIO && nohup ./start.sh >> seamobio.log 2>&1 &`
  (Some servers do not run user cron jobs; ask the administrator.)

**What happens on sleep, power cut or restart.** A computer that sleeps pauses the program; it carries on when the computer wakes (not tested), and nobody can reach the site while it sleeps. A power cut, crash or restart stops the running job. When SEAMOBIO starts again, the job that was running and every job that was waiting start again from the beginning; uploaded files and finished results are kept. (This restart recovery was tested by force-killing the program in the middle of a job: both results came out identical.) A server does not usually sleep; a laptop or an instrument computer does.

# Day-to-day

| Task | How |
|---|---|
| Stop | `./stop.sh` (or Ctrl+C if it is in the foreground) |
| Start again | `./start.sh` |
| Where results are | the `seamobio-data/` folder in the repository folder (or the folder in `SEAMOBIO_DATA`). Each job has its own folder under `jobs/` |
| Back up | copy the `seamobio-data/` folder |
| Free disk space | delete old folders in `seamobio-data/jobs/` while it is stopped, or set `SEAMOBIO_RETENTION_DAYS` in `.env` |
| Change the password | edit `.env`, then `./stop.sh` and `./start.sh`. To sign everyone out, delete `seamobio-data/secret.key` while it is stopped |
| Update the program | download the newer files, keep `.env` and `seamobio-data/`, restart |
| Turn on email of the results link | fill the `SEAMOBIO_SMTP_*` lines in `.env`; details in `docs/seamobio-lab-setup.md`, section 6. Ask the university IT for the outgoing mail (SMTP) settings |

# If something goes wrong

| What you see | What to do |
|---|---|
| `micromamba: command not found` | log out and in again, or run `source ~/.bashrc`; if still missing, redo Step 2 |
| `No lab password set` or `Change SEAMOBIO_PASSWORD` | edit `.env` (Step 3) |
| `The tool environment 'seamobio' does not exist yet` | run the `micromamba create` line from Step 2 |
| The create step fails with a network error | the server cannot reach `conda.anaconda.org`; ask the administrator (Step 0, question 4) |
| The page does not open from another computer | check the program is running (`curl localhost:8000/healthz` on the server prints `ok`); then ask about port 8000 (Step 0, question 5) or use the SSH tunnel |
| Sign-in says too many attempts | wait five minutes; 8 wrong passwords from one address locks it for that long |
| A job says it ran out of memory | the server needs more free RAM, or lower `SEAMOBIO_THREADS`; tell Claude the input size |
| "The server does not have enough free disk space" | free space or move `seamobio-data`; the Lab jobs page shows free space |
| Anything else | copy the last 30 lines of the screen (or `seamobio.log`) and send them to Claude |

# If you prefer Docker (only if the administrator allows it)

Docker gives the same versions everywhere and memory and CPU limits, but **the image build has not been tested yet** (the development machine had no Docker). Use the route above unless Docker is already set up. The tool list inside the image is for x86_64 Linux only.
```
cd docker
cp env.example .env       # then edit .env as in Step 3
docker compose up -d --build     # first time: 10 to 40 minutes
```
It opens at `http://server:8000`; stop with `docker compose down`; it restarts by itself after a reboot if Docker starts at boot. Data is in `docker/seamobio-data/`. Run the same check from Step 5.

# If the server is Windows

The tools are not built for Windows directly. Either install WSL 2 (a Linux inside Windows) and follow the Linux steps inside it, or use Docker Desktop with the Docker route. Both need administrator help. Neither has been tested here.

---

# What was tested, and what was not

All of the following was run on a Linux x86_64 machine, on 13 to 14 December 2026.

**Tested**
- 85 automated checks pass (sign-in, wrong passwords and lockout, path tricks, upload byte-for-byte integrity, the queue, the single-use results link opened by eight clients at once, email to a test mail server, failure messages, a 90 MB upload, real-browser page checks including a phone-sized screen). 70 of them pass from this repository layout without the browser; the check against a running server passes 19 of 19.
- Restart recovery after a forced kill; a memory cap and a time limit giving plain failure messages.
- Scale: a 1 Mb genome at 30x with paired reads finished in 13 seconds.
- The tools against published results (see `docs/seamobio-validation-log.md`): the ModelFinder paper's data (Nature Methods 2017), 34 real Zika genomes against published clock rates, 59 BAliBASE-based alignment sets, the NCBI BLAST website (DNA exact, protein exact once the website's own settings are copied), UGENE's MAFFT alignment (identical), simulated NGS with known variants (46 of 46 found, no false calls), and a real Sanger trace with injected edits (60 of 60 changes found).

**Not tested yet**
- The Docker image build; Windows and macOS; use from a second computer on a real network; a real mail account; https.
- Genomes larger than 1 Mb, NGS inputs above about 100 MB, many people using it at once.
- Real (not simulated) NGS data, MEGA comparisons, the Ebola 1,610-genome data set (found, not yet run).
- The `@reboot` start and wake-from-sleep behaviour described above.

**Known limits**
- One job runs at a time; the others wait (up to 20 waiting).
- One shared lab password, no personal accounts, plain http. Anyone who knows the password and can reach the server can use it and see lab jobs. Do not put it on the public internet in this form.
- Large genomes (for example human) need much more memory than a small server has; they are not supported.

# Not done yet

Public version: https, accounts, blocking of outgoing network access from jobs, advertising, search-engine pages, a proper domain and server. Also: pages for failed jobs and expired links, ETA calibration, an IQ-TREE 3 update of the Tools and Cite pages, and a licence (none has been chosen, so by default all rights are reserved until the owner adds one).

# Cite the tools you use

MAFFT (Katoh and Standley 2013), IQ-TREE 3 and ModelFinder (Kalyaanamoorthy et al. 2017), UFBoot2 (Hoang et al. 2018), BLAST+ (Camacho et al. 2009), Biopython (Cock et al. 2009), fastp (Chen et al. 2018), BWA (Li and Durbin 2009), samtools and bcftools (Danecek et al. 2021). Check the IQ-TREE 3 reference against the IQ-TREE site before you cite it; the Cite page has not been updated for version 3 yet.
