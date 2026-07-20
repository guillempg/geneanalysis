# Running GeneAnalysis on Windows

This guide explains how to run the **GeneAnalysis** app on a Windows PC. The app
ships as a Docker image, so the only thing you really install is **Docker
Desktop**. Once Docker is running, you download this repository, unzip it, and
double-click a launcher script.

There are five steps:

1. Install Docker Desktop
2. Check that WSL 2 is enabled (and reboot if asked)
3. Start Docker Desktop and wait for the engine to be *running*
4. Download and unzip the GeneAnalysis repository
5. Run `run_geneanalysis.bat`

---

## 1. Install Docker Desktop

1. Open <https://www.docker.com/products/docker-desktop/> in your browser.
2. Click **Download for Windows** (choose the **AMD64** build unless your PC has
   an ARM processor).
3. Run the downloaded installer, **`Docker Desktop Installer.exe`**.
4. On the configuration screen, **leave the option “Use WSL 2 instead of
   Hyper-V” ticked** (this is the default and recommended setting).
5. Click **OK / Install** and wait for it to finish.
6. When the installer finishes it may ask you to **sign out** or **restart**.
   Allow it — see step 2.

> You do **not** need a paid Docker account. Docker Desktop is free for personal
> use, and the GeneAnalysis image is public, so no login is required to run it.

---

## 2. Check that WSL 2 is enabled

Docker Desktop uses **WSL 2** (Windows Subsystem for Linux, version 2) as its
engine on Windows 10 and 11. Modern Docker Desktop installers enable it for you,
but here is how to confirm it.

1. Open **PowerShell** (press the **Start** button, type `PowerShell`, press
   Enter).
2. Run:

   ```powershell
   wsl --status
   ```

   You want to see WSL reporting a **default version of 2**.
3. To see the version of each installed Linux distribution, run:

   ```powershell
   wsl --list --verbose
   ```

   In the table that appears, the **VERSION** column should show **2**.

### If WSL 2 is not installed

Open PowerShell **as Administrator** (right-click PowerShell → *Run as
administrator*) and run:

```powershell
wsl --install
```

This single command enables the required Windows features (“Virtual Machine
Platform” and “Windows Subsystem for Linux”), installs WSL 2, and downloads a
default Linux distribution.

If WSL 2 is installed but an older version 1 distro is set as default, you can
switch the default with:

```powershell
wsl --set-default-version 2
```

---

## 3. Do I need to reboot?

**Yes — plan on one reboot.** A restart is normally required the first time,
because Docker Desktop / WSL 2 turn on Windows virtualization features that only
take effect after rebooting. Specifically:

- If you just ran `wsl --install`, **reboot** so WSL 2 can finish setting up.
- If the Docker Desktop installer shows a **“Restart”** (or “Sign out”) button,
  click it.

After the reboot, continue with step 4 — you should not need to reboot again for
normal use.

---

## 4. Start Docker Desktop (engine “running”)

1. Launch **Docker Desktop** from the Start menu.
2. The first time, accept the service agreement.
3. Wait until the little **whale icon** in the system tray (bottom-right of the
   taskbar) is steady, and the Docker Desktop window shows **“Engine running”**
   (a green indicator at the bottom-left).

You must see **Engine running** before continuing. If it is stuck on
“starting”, give it a minute; if it fails, a reboot (step 3) usually fixes it.

---

## 5. Download the GeneAnalysis repository (ZIP)

1. Open <https://github.com/guillempg/geneanalysis> in your browser.
2. Click the green **`<> Code`** button.
3. In the dropdown, click **Download ZIP**.
4. A file such as **`geneanalysis-master.zip`** is saved to your **Downloads**
   folder.

---

## 6. Unzip it

1. Open your **Downloads** folder and find `geneanalysis-master.zip`.
2. **Right-click** the file → **Extract All…**.
3. Choose where to put it (Downloads is fine) and click **Extract**.
4. You now have a folder named **`geneanalysis-master`** containing the project
   files, including **`run_geneanalysis.bat`**.

---

## 7. Run `run_geneanalysis.bat`

1. Open the extracted **`geneanalysis-master`** folder.
2. Double-click **`run_geneanalysis.bat`**.
   - If Windows SmartScreen shows a blue warning, click **More info → Run
     anyway** (this is expected for an unsigned local script).
3. A black command-prompt window opens and asks you to confirm the **data
   folder** — the folder on your PC that holds your input `.xlsx` files:

   ```
   The current data folder is:
     C:\Users\Guillem\GeneAnalysis\data
   Is this correct? (Y/N):
   ```

   - The path shown is only a **default example**. On most PCs it will **not**
     be correct, so type **`N`**, press Enter, and then type the **full path**
     to the folder where your `.xlsx` data files live (for example
     `C:\Users\<your-name>\Documents\GeneAnalysis\data`), then press Enter.
   - If the shown path is already correct, type **`Y`**.
4. The script then runs the app in Docker. **The first time**, Docker downloads
   the `guillemp/geneanalysis` image, which can take several minutes depending
   on your connection. Subsequent runs are fast because the image is cached.
5. When you see Streamlit report that it is running, open a web browser at:

   <http://localhost:8501>

   The GeneAnalysis app (GEN Explorer, GEN Boxplots, COSMOS) loads there.

### Stopping the app

- Close the command-prompt window, or press **Ctrl + C** in it, to stop the
  app. You can also stop the container from the **Containers** tab in Docker
  Desktop.

---

## Troubleshooting

| Symptom | What to do |
|---|---|
| `docker : The term 'docker' is not recognized` | Docker Desktop is not installed or not on PATH. Reinstall (step 1) and reopen the terminal. |
| The launcher opens and closes immediately | Start it from a terminal to read the error: open PowerShell in the folder and run `.\run_geneanalysis.bat`. |
| “Docker Desktop is starting…” never finishes | Make sure WSL 2 is enabled (step 2) and reboot (step 3). |
| Browser shows nothing at `http://localhost:8501` | Wait for the first-time image download to finish; confirm the terminal says the server is running. |
| App loads but no files appear in the selector | The **data folder** you entered must contain your input **`.xlsx`** files (CSV and other formats are ignored). |

---

*The app reads input files from the folder you point it at in step 7 (mounted
into the container at `/app/data`) and serves the web UI on port `8501`.*
