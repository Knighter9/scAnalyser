# scVizIt Launcher 0.5.0

UTSW BioHPC pilot. The Windows x64 installer uses NSIS. macOS builds are separate for Apple Silicon and Intel. Linux packages target Ubuntu x64 and ARM64. These are unsigned development builds. Follow institutional software policy and stop if installation is blocked.

## First run

1. Connect to the UTSW network or VPN. Under BioHPC installation, enter the full path ending in /bin/scvizit_v3.sh supplied privately by your lab administrator. The launcher remembers the path after connection. Disconnect to edit it.
2. Enter your own BioHPC username. Verify any new SSH fingerprint independently with BioHPC before trusting it. Sign in through the prompt. The launcher reuses the connection without saving a password.
3. For an existing job, verify its ID and open it. When idle, select the queue, memory and CPUs, launch and wait for readiness. SLURM assigns the host. Your browser connects to a local loopback port.
4. Save work before disconnecting. The job can keep running after disconnect, but a new browser connection can create a fresh Shiny session. End session cancels the selected job.

## Pilot validation

Test install and uninstall on a clean Windows account. Confirm that the login dialog masks passwords, cancel works, a changed host key blocks access, reconnect finds the same job, and the browser opens without a second password when the SSH relay is available. Test both queues with authorized test data. Confirm a second user can launch without access to the developer's home. Save screenshots without account details. Report the OS, version and failed step without secrets or research data.

## Maintainers

The launcher requires the SV3 helper with backend fixes from 0.3.1, a readable container and the deployed Shiny application. Keep these on BioHPC. Verify batch module initialization and user-private session storage. Move the helper, application, configuration, resources and actual container to lab-owned storage. Check symlinks and scripts for personal dependencies. Assign two maintainers. Verify from a second account before retiring the pilot.

The desktop workflow runs on pushes to scvizit/desktop-pilot. Each platform uploads its installer and checksum independently. Use the Actions run for pilot testing. Before distribution, review and commit dependency locks, sign the builds, notarize macOS and retest. Publish the tested assets with checksums on a versioned GitHub Release from the reviewed commit. Record the release URL and private helper path separately in lab documentation. Give the lab control of the release repository or maintain a lab-owned mirror.

Local development requires Node, Rust and Tauri 2 platform prerequisites. Run npm install, then npm run tauri -- build --bundles nsis on Windows, dmg on macOS or deb on Linux. On Mac, bash Build.command builds and opens the local app.
