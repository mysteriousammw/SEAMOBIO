# SEAMOBIO on a lab computer: step-by-step guide for someone who has never done this

Use this guide when you are sitting at the lab computer yourself, there is no server administrator, and the computer will act as the server (with its UPS) when it is needed. It assumes nothing. Every grey box is a command to type into a **Terminal** window exactly as written, then press Enter.

How to read it: do Part 1 first (it tells you which computer you have). Then do **Part A** if it is Linux, or **Part B** if it is Windows. Part C is for both.

If any step does not give the expected result, stop and send Claude the text on the screen. Do not try to fix it by guessing.

---

## Part 1. Find out what the computer is

**Linux** (Ubuntu, Linux Mint, Fedora and so on): you see a desktop with a menu or an "Activities" button; there is no Start button with a Windows logo. Press `Ctrl+Alt+T`: a black or dark window (the Terminal) opens.

**Windows**: the Start button has the Windows logo. Press the Windows key and the letter R together, type `winver`, press Enter. Write down the Windows version.

**Write down now** (you will need them):
- Operating system (Linux, Windows 10, Windows 11)
- Memory (RAM). Windows: Settings, System, About, "Installed RAM". Linux: type `free -h` in the Terminal and read the "Total" number.
- Free disk space. Windows: File Explorer, This PC, the C: drive. Linux: type `df -h ~` and read "Avail".

What is needed: at least **8 GB RAM** and **20 GB free disk**. 16 GB RAM is better. The computer must also have internet access of its own (the install downloads about 100 to 200 MB of tools once).

---

## Part A. A Linux computer

### A1. Check the computer
Open a Terminal (`Ctrl+Alt+T`) and type:
```
uname -m
```
It must print `x86_64`. If it prints `aarch64` or `arm64`, stop and tell Claude.

Then check that it can reach the tool downloads (it should print a line containing `200`):
```
curl -sI https://conda.anaconda.org | head -1
```
If it says `curl: command not found`, install it (you need this computer's own password; the screen shows nothing while you type it, that is normal):
```
sudo apt update && sudo apt install -y curl unzip
```
(`apt` is for Ubuntu and Mint. On Fedora, use `sudo dnf install -y curl unzip`.) If the first command still prints no `200`, the internet is blocked for this computer; tell Claude.

### A2. Download SEAMOBIO
1. Open a web browser on this computer and go to: `https://github.com/mysteriousammw/SEAMOBIO`
2. Click the green **Code** button, then **Download ZIP**. It lands in the Downloads folder.
3. In the Terminal:
```
cd ~/Downloads
unzip SEAMOBIO-main.zip
mv SEAMOBIO-main ~/SEAMOBIO
cd ~/SEAMOBIO
chmod +x start.sh stop.sh tests/check-running-server.py
```
(If `unzip` is missing, right-click the ZIP in the file manager and choose Extract Here, then run only the last three lines.) From now on, every command is typed inside `~/SEAMOBIO`. If you open a new Terminal later, first type `cd ~/SEAMOBIO`.

### A3. Install the tools (once, about 15 minutes)
This installs micromamba, a small installer for scientific tools. It needs no administrator password and changes nothing else on the computer.
```
"${SHELL}" <(curl -L micro.mamba.pm/install.sh)
```
Press Enter to accept every question it asks. Then **close the Terminal and open a new one**, and go back with `cd ~/SEAMOBIO`.

Now install the exact tool versions SEAMOBIO was tested with:
```
micromamba create -y -f docker/seamobio-environment.yml
```
This takes 5 to 15 minutes and prints a lot of text. When it ends, check:
```
micromamba run -n seamobio mafft --version
micromamba run -n seamobio iqtree3 --version
```
You must see `v7.526` and `IQ-TREE version 3.1.4`. If not, stop and tell Claude.

### A4. Find this computer's address
```
hostname -I
```
Write down the first number group, something like `192.168.1.25`. This is the address other computers will use. (If the network gives it a different address after a restart, see "Fixing the address" in Part C.)

### A5. Settings
```
cp docker/env.example .env
nano .env
```
This opens a simple text editor. Use the arrow keys. Change:
- the line `SEAMOBIO_PASSWORD=...` to your lab password: letters and numbers only, no spaces. Everyone in the lab will use it.
- the line `SEAMOBIO_BASE_URL=...` to `SEAMOBIO_BASE_URL=http://192.168.1.25:8000` (use the address from A4).

Save with `Ctrl+O`, then Enter. Leave with `Ctrl+X`.

### A6. Start it
```
./start.sh
```
You should see `SEAMOBIO starting on port 8000` and a line starting `SEAMOBIO web 0.1 on http://0.0.0.0:8000`. **Leave this window open.** (To stop: press `Ctrl+C` in it.)

### A7. Check that it works
1. In a browser on this same computer open `http://localhost:8000`. Sign in with the lab password. You should see "Start an analysis".
2. Open a **second** Terminal window (`Ctrl+Alt+T`) and type:
```
cd ~/SEAMOBIO
python3 tests/check-running-server.py http://localhost:8000 --password YOURLABPASSWORD
```
(Replace `YOURLABPASSWORD` with your real password.) It runs four sample jobs and takes one to two minutes. **Every line must say PASS**, and the last line must be `All checks passed. The server works.` If a line says FAIL, copy everything on the screen and send it to Claude.

### A8. Let other lab computers use it
On another computer in the same lab (same network), open `http://192.168.1.25:8000` (your address from A4). Sign in.

If it does not open from the other computer, this computer's firewall may be blocking it. On the lab computer, type:
```
sudo ufw status
```
- If it says `Status: inactive`, the firewall is not the problem; check that both computers are on the same network (not one on Wi-Fi for visitors and the other on the lab cable network).
- If it says `Status: active`, type `sudo ufw allow 8000/tcp` and try again.

### A9. Keep the computer awake and the program running
**Never let it sleep.** A sleeping computer cannot be reached. Open Settings, then Power, and set "Automatic suspend" to Off (and, if shown, "When plugged in" to never). On Ubuntu you can also type:
```
gsettings set org.gnome.settings-daemon.plugins.power sleep-inactive-ac-type 'nothing'
```
(Turning off only the screen is fine.)

**Keep the program running when you close the Terminal.** Stop the foreground one with `Ctrl+C`, then start it in the background instead:
```
nohup ./start.sh > seamobio.log 2>&1 &
```
Now you can close the Terminal. Do **not** log out of the computer (lock the screen instead). To look at what it is doing: `tail -f seamobio.log` (press `Ctrl+C` to leave). To stop it: `./stop.sh`.

### A10. If the power fails
The UPS keeps the computer running through short cuts. If the power fails completely, a running job is lost and starts again from the beginning when SEAMOBIO starts again. Uploaded files, waiting jobs and finished results are kept. To make the program start by itself after the computer boots (the computer must be switched on, either by you or by a BIOS setting called "After power loss" set to "Power on"), type:
```
crontab -e
```
(if it asks which editor, choose `nano`) and add this one line at the very end, then save and leave as before:
```
@reboot cd $HOME/SEAMOBIO && nohup ./start.sh >> seamobio.log 2>&1 &
```
This was tested only by simulating a bare start-up environment, not by actually rebooting, so test it once when convenient: restart the computer, wait two minutes, open `http://localhost:8000`.

---

## Part B. A Windows computer

SEAMOBIO's tools are made for Linux, so on Windows you first add a Linux inside Windows (called **WSL 2**, a standard Windows feature), then follow Part A inside it. **This route has not been tested by Claude** (there was no Windows machine available). Expect to send some screens back for help. It needs Windows 11 version 22H2 or newer for the sharing step below (Windows 10: tell Claude, there is a longer route). You need an account with administrator rights on this computer.

### B1. Install WSL 2
1. Click Start, type `PowerShell`, right-click "Windows PowerShell", choose **Run as administrator**, and answer Yes.
2. Type:
```
wsl --install
```
3. When it finishes, **restart the computer**. After the restart a window called Ubuntu opens by itself and asks you to choose a user name and a password for Linux. Choose simple ones and write the password down.

If you get an error about virtualization, the computer's BIOS has virtualization turned off; tell Claude the computer model and the message.

### B2. Give Linux enough memory and let other computers reach it
1. In File Explorer, open `C:\Users\YOURNAME\` (your Windows user name). Create a text file called `.wslconfig` (the name starts with a dot, and its extension must not be `.txt`; in Notepad choose Save as, "All files", then type the name `.wslconfig`).
2. Put exactly this inside (on an 8 GB computer use `memory=6GB`; on 16 GB use `memory=10GB`):
```
[wsl2]
memory=6GB
networkingMode=mirrored
```
3. In the administrator PowerShell window type these two lines, one at a time, pressing Enter after each (the long code is Microsoft's fixed ID for WSL):
```
Set-NetFirewallHyperVVMSetting -Name '{40E0AC32-46A5-438A-A0B2-2B479E8F2E90}' -DefaultInboundAction Allow
New-NetFirewallRule -DisplayName "SEAMOBIO 8000" -Direction Inbound -Protocol TCP -LocalPort 8000 -Action Allow
```
4. Then type `wsl --shutdown` and Enter, so the new settings are used.

### B3. Install and start SEAMOBIO inside Linux
1. Open **Ubuntu** from the Start menu. You are now in a Terminal.
2. Download the ZIP in the Windows browser exactly as in A2 (it lands in `C:\Users\YOURNAME\Downloads`). Then in the Ubuntu window:
```
sudo apt update && sudo apt install -y curl unzip
cp /mnt/c/Users/YOURNAME/Downloads/SEAMOBIO-main.zip ~
cd ~
unzip SEAMOBIO-main.zip
mv SEAMOBIO-main SEAMOBIO
cd SEAMOBIO
chmod +x start.sh stop.sh tests/check-running-server.py
```
(Replace `YOURNAME` with your Windows user name. `sudo` asks for the Linux password from B1.)
3. Now follow **A3, A5, A6 and A7** exactly. For A4 use the Windows address instead: in a normal Windows PowerShell type `ipconfig` and read the "IPv4 Address" of the network you use.

### B4. Windows settings that matter
- **Never sleep:** Settings, System, Power, set "Screen and sleep" to **Never** when plugged in.
- **Keep the Ubuntu window open** (minimize it, do not close it). On Windows, closing the Ubuntu window may stop the program; this has not been tested, so the safe rule is to leave it open.
- Windows Update may restart the computer by itself. Set "Active hours" or pause updates while a long job is running. A restart stops the Linux and the program; open Ubuntu and run `./start.sh` again.
- Other lab computers open `http://THE-WINDOWS-IPV4-ADDRESS:8000`.

---

## Part C. Both systems

### Using it every day
- **Start:** `cd ~/SEAMOBIO` then `nohup ./start.sh > seamobio.log 2>&1 &`
- **Stop:** `cd ~/SEAMOBIO` then `./stop.sh`
- **Check it is alive:** open `http://localhost:8000/healthz`; it shows `ok`.
- **Results and uploads** are stored in the folder `~/SEAMOBIO/seamobio-data`. Copy that folder to a USB disk to back it up. Do not delete it while the program runs.
- **Sign everyone out / change the password:** edit `.env`, stop, start again.

### Fixing the address
Other computers need this computer's address to stay the same. A home or lab router often gives out a different number after a restart. Ask whoever looks after the lab network (or the router's owner) to "reserve" a fixed address for this computer. Until then, run `hostname -I` (Linux) or `ipconfig` (Windows) after each restart and tell the lab the new address.

### Safety rules while it is just a password-protected lab computer
- Anyone who knows the lab password and can reach the computer can use SEAMOBIO and see all lab jobs. Share the password only inside the lab.
- It uses plain `http`, so the password travels unencrypted on the network. Use it only on the lab's own network, never open it to the internet (do not set up port forwarding on the router).
- Do not upload patient data or anything confidential.

### The real test
After the four-job check passes:
1. In the browser submit a real small FASTA from your own work (alignment and tree) and watch the progress bar.
2. Close the browser tab in the middle of a job, wait a minute, then reopen `http://ADDRESS:8000` and open "Lab jobs": the job must still be running or finished.
3. Ask a colleague to open the site from their own computer.
4. If you have a real Sanger `.ab1` file, run the Sanger report on it.
5. Send Claude what happened, good or bad, including any screen with an error.

### When something goes wrong
| What you see | What to do |
|---|---|
| `command not found: micromamba` | close the Terminal, open a new one, `cd ~/SEAMOBIO`, try again; if it still fails, repeat A3 |
| `No lab password set` | do A5 again |
| The page does not open on another computer | check `http://localhost:8000/healthz` on the lab computer first; if it works there, it is the network or firewall (A8, and for Windows B2 step 3) |
| Wrong password message, or "too many attempts" | wait five minutes and try again; 8 wrong tries lock that address for five minutes |
| A job fails with "out of memory" | the job is too big for this computer; send Claude the file size |
| Anything else | copy the last 30 lines of `seamobio.log` (`tail -30 seamobio.log`) and send them to Claude |
