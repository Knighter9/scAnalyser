#!/bin/bash
set -eu
export SCVIZIT_HELPER=/test/bin/scvizit_v3.sh
cd "$(dirname "$0")/.."
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PATH="$tmp:$PATH"
cat > "$tmp/ssh" <<'MOCK'
#!/bin/bash
echo "$*" >>calls
case " $* " in
*" -O cancel "*) exit 0;;
*"bash -c "*)
    [[ ! -e refuse ]] || { echo "Host key verification failed" >&2; exit 1; }
    echo 'SV_RELAY /tmp/scvizit-hop.abc123/route'
    cat >/dev/null;;
*" -O check "*) [[ -e "$2" ]];;
*" -O exit "*) rm -f "$2";;
*" -O forward "*) if [[ ! -e busy ]]; then touch busy; exit 1; fi;;
*" -M "*) while [[ "$1" != -S ]]; do shift; done; touch "$2";;
*"v3.sh pulse 10001 "*) echo "SV3 PULSE 10001";;
*"v3.sh end 10001 "*) echo "$*" > cancelled; echo "SV3 STOPPING 10001";;
*"v3.sh managed 256GBv2 128G 3 "*) echo 'SV3 SUBMITTED 123';;
*"v3.sh status "*) cat fixture;;
*) exit 99;;
esac
MOCK
printf '#!/bin/bash\nexit 0\n' > "$tmp/curl"
chmod +x "$tmp/ssh" "$tmp/curl"
run(){ bash src-tauri/src/session.sh "$tmp" "$1" example01 "${2:-}" 256GBv2:128G:3; }
echo 'SV3 IDLE 10001 COMPLETED 256GBv2:64G:16,512GB:256G:16' > "$tmp/fixture"
[[ $(run connect) == 'IDLE 10001 COMPLETED 256GBv2:64G:16,512GB:256G:16' ]]
[[ $(run start) == 'SUBMITTED 123'* ]]
[[ $(run pulse 10001) == "SV3 PULSE 10001" ]]
echo 'SV3 STARTING 10001 NodeA01 - 256GBv2 64G 4' > "$tmp/fixture"
[[ $(run status) == 'STARTING 10001 NodeA01 '* ]]
echo 'SV3 READY 10001 NodeA01 /tmp/scvizit.Example1/app.sock 256GBv2 64G 4' > "$tmp/fixture"
[[ $(run status) == 'READY 10001 NodeA01 '* ]]
result=$(run open 10001)
[[ "$result" == 'OPEN 10001 NodeA01 '* ]]
[[ $(run open 10001) == "$result" ]]
[[ $(grep -c ' -O forward ' "$tmp/calls") == 2 ]]
grep -q "scvizit 'example01@NodeA01' '/tmp/scvizit.Example1/app.sock'" "$tmp/calls"
grep -q 'BatchMode=yes -o StrictHostKeyChecking=yes' "$tmp/calls"
grep -q '/tmp/scvizit-hop.abc123/route' "$tmp/calls"
[[ ! -e "$tmp/compute" ]]
if run end 777 2>/dev/null; then exit 1; fi
[[ ! -e "$tmp/cancelled" ]]
[[ $(run end 10001) == 'STOPPING 10001' ]]
grep -q 'scvizit_v3.sh end 10001' "$tmp/cancelled"
echo 'SV3 PENDING 222' >> "$tmp/fixture"
if run status 2>/dev/null; then exit 1; fi
echo 'SV3 READY 10002 NodeB02 /tmp/scvizit.Example2/app.sock 512GB 320G 8' > "$tmp/fixture"
if run open 10001 2>/dev/null; then exit 1; fi
[[ $(run open 10002) == 'OPEN 10002 NodeB02 '* ]]
grep -q "scvizit 'example01@NodeB02' '/tmp/scvizit.Example2/app.sock'" "$tmp/calls"
[[ $(grep -c ' -M ' "$tmp/calls") -eq 1 ]]
[[ $(run disconnect) == OFF ]]
[[ ! -f "$tmp/relay" ]]
touch "$tmp/refuse"
run connect >/dev/null
if run open 10002 2>"$tmp/error"; then exit 1; fi
grep -q 'Host key verification failed' "$tmp/error"
[[ ! -f "$tmp/compute" ]]
[[ $(run direct 10002) == 'OPEN 10002 NodeB02 '* ]]
[[ $(run disconnect) == OFF ]]
echo 'PASS - new node and job, stale request, one login master, host verification failure, explicit fallback' 
echo "PASS - discovery, submission, startup, port retry, reuse, cancellation checks, ambiguity, disconnect"
rm "$tmp/refuse"
other(){ bash src-tauri/src/session.sh "$tmp" "$1" testuser2 "${2:-}" 512GB:384G:8; }
echo 'SV3 READY 30001 NodeC03 /tmp/scvizit.Example3/app.sock 512GB 384G 8' > "$tmp/fixture"
other connect >/dev/null
[[ $(other open 30001) == 'OPEN 30001 NodeC03 '* ]]
grep -q "scvizit 'testuser2@NodeC03' '/tmp/scvizit.Example3/app.sock'" "$tmp/calls"
[[ $(other disconnect) == OFF ]]
echo 'PASS - independent account and third assigned node'
