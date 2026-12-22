# scVizIt Launcher 0.6.3

UTSW BioHPC pilot. The Windows x64 installer uses NSIS. macOS builds are separate for Apple Silicon and Intel. Linux packages target Ubuntu x64 and ARM64. Mac builds use ad hoc bundle signing without Apple notarization. Windows builds are unsigned. Follow institutional software policy and stop if installation is blocked.

## Linux portable download

Choose Linux-arm64.AppImage for Ubuntu on Apple Silicon or Linux-x64.AppImage for an Intel/AMD PC. Keep it in a permanent folder. In Files, right-click the downloaded AppImage, choose Properties, enable Executable as Program, then double-click or choose Run as a Program. No package installation is required. The file remains the launcher. It does not add an applications menu entry automatically.

If your machine lacks FUSE support or local policy restricts executable downloads, ask IT for the matching Debian package installation. The Debian package includes a menu shortcut.

## First run

1. Connect to the UTSW network or VPN. The launcher uses the shared UTSW installation configured in Rust.
2. Enter your own BioHPC username. Verify any new SSH fingerprint independently with BioHPC before trusting it. Sign in through the prompt. The launcher reuses the connection without saving a password.
3. For an existing job, verify its ID and open it. When idle, select the queue, memory and CPUs, launch and wait for readiness. SLURM assigns the host. Your browser connects to a local loopback port.
4. Keep the launcher open. Close or Quit prompts to cancel the displayed job. Disconnect only allows a short reconnection period. New jobs receive a heartbeat every 45 seconds. After 15 minutes without one the running allocation exits on its next check (about 30 seconds). Stale queued jobs skip startup when allocated. A new browser connection may start a fresh Shiny session. Older jobs retain their original timeout.

## Pilot validation

Test install and uninstall on a clean Windows account. Confirm that the login dialog masks passwords, cancel works, a changed host key blocks access, reconnect finds the same job, and the browser opens without a second password when the SSH relay is available. Test both queues with authorized test data. Confirm a second user can launch without access to the developer's home. Save screenshots without account details. Report the OS, version and failed step without secrets or research data.

## Maintainers

The launcher requires the SV3 helper with 0.6.3 managed session support, a readable container and the deployed Shiny application. Keep these on BioHPC. Verify batch module initialization and user-private session storage. Maintain the deployment on lab-owned storage. Check symlinks and scripts for personal dependencies. Assign two maintainers. Verify from a second account before retiring the pilot.

The desktop workflow runs on pushes to scvizit/desktop-pilot. Each platform uploads its installer and checksum independently. Use the Actions run for pilot testing. Before distribution, review and commit dependency locks, sign the builds, notarize macOS and retest. Push the scvizit-v0.6.3 tag on the tested commit to build a draft release. Test those installers before publishing the draft. Record the release URL and private helper path separately in lab documentation. Give the lab control of the release repository or maintain a lab-owned mirror.

Local development requires Node, Rust and Tauri 2 platform prerequisites. Run npm install, then npm run tauri -- build --bundles nsis on Windows, dmg on macOS or deb on Linux. On Mac, bash Build.command builds and opens the local app.
