# SEAMOBIO setup and use guide (prototype 0.1, 12 Dec 2026)

For the person who sets SEAMOBIO up on a lab computer, or on any computer you want to work on. No programming needed. Every step is a copy-and-paste command.

## 1. What you need
- A computer that can stay on while people use it: Windows 11, macOS or Linux. 8 GB of RAM runs small and medium jobs; 16 GB is better for large ones.
- Free disk space for the program (about 5 GB) and for results. A job needs roughly two to three times the size of its input files.
- Permission to install software. Do not use an instrument computer (for example the gel doc computer) unless the lab manager agrees.
- Internet access once, for the first start, to download the exact tool versions. If the network blocks it, ask IT to allow `conda.anaconda.org`, or build on another computer.

## 2. Pick one way to run it
| | Docker (recommended) | Without Docker |
|---|---|---|
| Works on | Windows 11, macOS, Linux | Linux, macOS, Windows through WSL 2 |
| Why | Same versions everywhere, memory and CPU limits, safer | Fewer things to install |
| Steps | section 3 | section 4 |

Get the whole repository onto the computer (on GitHub: the green Code button, then Download ZIP, and unzip it; or `git clone`). Keep the folders as they are: `app/` holds the program, `docker/` holds the container files and the pinned tool lists, `data/sequences/` holds sample inputs, `tests/` and `validation/` hold the checks. The step-by-step start-up for a server is in the README at the top of the repository; this guide has the background.

## 3. Docker
1. Install **Docker Desktop** (Windows, macOS) or Docker Engine (Linux). On Windows it needs WSL 2; the installer offers to set it up and asks for a restart. Docker Desktop has licence conditions for organisations, so check the terms for your university.
2. Open a terminal in the repository's `docker` folder.
3. Copy `env.example` to `.env` (Windows: `copy env.example .env`; Mac and Linux: `cp env.example .env`) and open `.env` in a text editor. Set a lab password. Set `SEAMOBIO_BASE_URL` to the address people will type, for example `http://lab-pc:8000`.
4. Run: `docker compose up -d --build` (the first time takes 10 to 40 minutes).
5. Open `http://localhost:8000` on that computer and sign in.
6. Before real use, run one test job: a small FASTA file with Sequence check and Alignment ticked. It should finish in seconds.

Daily use: `docker compose up -d` starts it, `docker compose down` stops it. Jobs that were waiting or running when it stopped begin again by themselves.

## 4. Without Docker (Linux, macOS, WSL 2)
1. Install micromamba using the official instructions (search "micromamba install"). It is a small program that installs the tools.
2. In the repository folder run: `micromamba create -f docker/seamobio-environment.yml` then `micromamba activate seamobio`.
3. Start it (change the password and the name):
```
export SEAMOBIO_PASSWORD='your-lab-password'
export SEAMOBIO_DATA="$HOME/seamobio-data"
export SEAMOBIO_BASE_URL='http://lab-pc:8000'
python app/seamobio_web.py
```
4. Open `http://localhost:8000`. Stop it with Ctrl+C. Windows without WSL 2 is not supported: the tools are not built for it.

## 5. Use it from other computers
- Find the server's name or address. Windows: `ipconfig` (look for IPv4). Mac and Linux: `hostname -I`. Then other lab computers open `http://<address>:8000`.
- Windows may ask to allow the program through the firewall. Allow it for the private (lab) network only.
- If it does not open from another computer, ask IT whether computers on the lab network can reach each other on port 8000. Some university networks block that.
- Keep the server from sleeping: Windows, Settings, System, Power, set "When plugged in, put my device to sleep after" to Never.

## 6. Email the results link (optional)
Leave the email settings empty and the email box does not appear; the link is shown on the job page instead.
To turn it on, put these in `.env` (or export them without Docker):
- `SEAMOBIO_SMTP_HOST`, `SEAMOBIO_SMTP_USER`, `SEAMOBIO_SMTP_PASSWORD`, `SEAMOBIO_SMTP_FROM`, and `SEAMOBIO_SMTP_PORT` (587 for starttls, 465 for ssl with `SEAMOBIO_SMTP_MODE=ssl`).
- Ask your university IT for its outgoing mail (SMTP) settings, or use a Gmail account: host `smtp.gmail.com`, port 587 (TLS) or 465 (SSL), your full address as the user, and an app password as the password. Google's page for sending from an app (checked 12 Dec 2026) says to use an app password and gives a Gmail SMTP limit of 2,000 messages a day; I did not find the figure for a personal account.
- `SEAMOBIO_BASE_URL` must be an address the reader can open; it goes into the email.
- If the mail server is down, the job still finishes and the job page says the email was not sent; use the link on the page.
- The emailed link opens a page with an "Open the results" button. The link is used up by the button, not by a mail program that previews it.

## 7. Questions people ask
**Do I have to keep the tab open?** Only while the files upload (a progress bar shows it). After that the job runs on the server. You can close the tab, switch off your own computer, and come back later: open Lab jobs, or the emailed link.

**Does it work if I run it on my own computer and share the link?** Yes, for people on the same network, while your computer is on, awake and the program is running. Jobs continue if they close the tab. They cannot reach it from home or from outside the university, and a link to `localhost` only works on your own computer. Use your computer's name or address (section 5).

**What if the computer sleeps or restarts?** A sleeping computer pauses everything. A restart or crash stops the running job; when SEAMOBIO starts again it runs that job and the waiting ones again from the start.

**Can the whole world use it?** Not as it is. It is built for a trusted lab network with one shared password. A public site needs https, user accounts, blocking of the server's outgoing network, and a proper always-on server. Free tunnel services exist that give a home computer a public address; I have not set up or checked one, and I would not use one with this version.

**How big can jobs be?** The limit is set in `.env` (default 2 GB per submission, 24 hours per job). Files stream to disk, so the upload does not use the computer's memory. What really limits you is the computer: tested here were a 90 MB FASTA file (checked in about 3 seconds; server memory stayed under 40 MB), twelve such uploads in a row, six at once, and a 1 Mb genome at 30x coverage with paired reads (35 MB each, 100% mapped, finished in 13 seconds). Large genomes (for example human) need much more memory than 8 GB for mapping, so they are not supported on a small computer, and nothing has been tested at that size.

**Who can see my results?** Anyone who knows the lab password can open Lab jobs. Someone with only your emailed link sees that one job, once, in one browser.

**Change the password?** Edit `docker/.env` and run `docker compose up -d` in the `docker` folder. To sign everyone out, delete `secret.key` in the data folder (`docker/seamobio-data/`) and restart.

**Back up?** Copy the `seamobio-data` folder (with Docker it is inside `docker/`). **Update?** Replace the program files and run `docker compose up -d --build`. **Free disk space?** Delete old folders in `seamobio-data/jobs` while it is stopped, or set `SEAMOBIO_RETENTION_DAYS`.

## 8. If something goes wrong
| What you see | What to do |
|---|---|
| Page does not open on the server | `docker compose ps` should show it running; `docker compose logs` shows the last messages |
| Does not open from other computers | firewall prompt, `SEAMOBIO_BASE_URL`, network rules (section 5) |
| "The server does not have enough free disk space" | free space or move `seamobio-data`; the Lab jobs page shows free space |
| A job says it ran out of memory | smaller input, or raise `SEAMOBIO_MEMORY` if the computer has it |
| Job stopped by the time limit | raise `SEAMOBIO_JOB_MINUTES` |
| Email not sent | the job page says why; check the mail settings; the link on the page still works |
| Locked out after wrong passwords | wait five minutes (everyone behind the same address shares the count) |

## 9. Safety, stated honestly
- One shared lab password; there are no personal accounts. The program refuses to start without a password.
- Uploaded files are only read by the analysis tools, never run. Downloads come from a fixed list. All pages are served with strict browser security headers; cookies are HttpOnly and SameSite=Strict.
- The container runs as a normal user with no extra rights, a read-only program folder, and memory, CPU and process limits. It can still reach the network; blocking that is needed before any public use.
- Data are sent unencrypted (http) inside the lab network. Do not put anything on this server that must stay secret from other people on the same network.

## 10. What was tested, and what was not
Tested on the machine where this was built (Linux, the same tool versions as in the lock file): 85 automated checks, including a real browser, an email sent to a test mail server, uploads of 90 MB, crash recovery, and the failure messages. The full list is in the engine readme.
Not tested: the Docker image build (no Docker was available there), Windows and macOS, use from a second computer, a real mail account, https, and very large genomes. Please run one example job on first start and tell me what you see.
