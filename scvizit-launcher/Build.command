#!/bin/bash
set -e
cd "$(dirname "$0")"
export PATH="$HOME/.cargo/bin:/opt/homebrew/bin:/usr/local/bin:$PATH"
command -v cargo >/dev/null || { echo "Install Rust with rustup first."; exit 1; }
bash tests/session.sh
node tests/ui.cjs
npm install
npm run build
open "src-tauri/target/release/bundle/macos/scVizIt Launcher.app"
