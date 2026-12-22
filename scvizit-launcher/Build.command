#!/bin/bash
if [[ ${1:-} == --verify-dmg ]]; then
    set -euo pipefail
    shopt -s nullglob
    images=(src-tauri/target/release/bundle/dmg/*_0.6.1_*.dmg)
    [[ ${#images[@]} == 1 ]] || { echo "Expected exactly one 0.6.1 disk image"; exit 1; }
    dmg=${images[0]}
    hdiutil verify "$dmg"
    mnt=$(mktemp -d "${TMPDIR:-/tmp}/scvizit-mount.XXXXXXXX")
    hdiutil attach -readonly -nobrowse -mountpoint "$mnt" "$dmg"
    trap 'hdiutil detach "$mnt" && rmdir "$mnt"' EXIT
    app="$mnt/scVizIt Launcher.app"
    codesign --verify --deep --strict --verbose=4 "$app"
    test -s "$app/Contents/_CodeSignature/CodeResources"
    info=$(codesign -dv --verbose=4 "$app" 2>&1)
    echo "$info"
    grep -qx 'Identifier=org.scvizit.launcher.pilot' <<< "$info"
    if grep -Eq 'linker-signed|Sealed Resources=none|Info.plist=not bound' <<< "$info"; then
        echo 'Incomplete bundle signature'; exit 1
    fi
    [[ $(/usr/libexec/PlistBuddy -c 'Print :CFBundleShortVersionString' "$app/Contents/Info.plist") == 0.6.1 ]]
    echo "PASS - verified 0.6.1 bundle inside $dmg"
    exit 0
fi
set -e
cd "$(dirname "$0")"
export PATH="$HOME/.cargo/bin:/opt/homebrew/bin:/usr/local/bin:$PATH"
command -v cargo >/dev/null || { echo "Install Rust with rustup first."; exit 1; }
bash tests/session.sh
node tests/ui.cjs
npm install
npm run build
open "src-tauri/target/release/bundle/macos/scVizIt Launcher.app"
