#!/bin/bash
set -eu
umask 077
cd "$1"
action=$2
user=$3
expected=$4
[[ "$user" =~ ^[a-zA-Z][a-zA-Z0-9_]{1,31}$ ]] || { echo "Enter your BioHPC username." >&2; exit 1; }
login="$user@nucleus.biohpc.swmed.edu"
helper=${SCVIZIT_HELPER:?Set SCVIZIT_HELPER}
export SSH_ASKPASS="$PWD/ask" SSH_ASKPASS_REQUIRE=force DISPLAY=:0
ctl="$PWD/login"
comp="$PWD/compute"
opts=(-o StrictHostKeyChecking=ask -o ForwardAgent=no -o ConnectTimeout=18 -o ServerAliveInterval=20 -o ServerAliveCountMax=3 -o NumberOfPasswordPrompts=2)
fail() { echo "$*" >&2; exit 1; }
close_node() {
    if [[ -f relay ]]; then
        local token dest
        token=$(cat relay)
        if [[ -f forward && -f owner ]]; then
            dest="$(cat owner)@nucleus.biohpc.swmed.edu"
            ssh -S "$ctl" -O cancel -L "$(cat forward)" "$dest" >/dev/null 2>&1 || true
        fi
        if [[ "$token" == "$PWD"/hop.* ]]; then
            rm -f "$token/status" "$token/error"
            rmdir "$token" 2>/dev/null || true
        fi
        rm -f relay forward
    fi
    if [[ -f node ]]; then
        ssh -S "$comp" -O exit "$(cat node)" >/dev/null 2>&1 || true
    fi
    rm -f node active compute forward
}
if [[ "$action" == disconnect ]]; then
    close_node
    if [[ -f owner ]]; then
        ssh -S "$ctl" -O exit "$(cat owner)@nucleus.biohpc.swmed.edu" >/dev/null 2>&1 || true
    fi
    rm -f login owner
    echo OFF
    exit
fi
if [[ -f owner && "$(cat owner)" != "$user" ]]; then fail "Disconnect before changing accounts."; fi
if ! ssh -S "$ctl" -O check "$login" >/dev/null 2>&1; then
    [[ "$action" == connect ]] || fail "Login connection closed. Disconnect and reconnect."
    echo "$user" >owner
    ssh "${opts[@]}" -M -S "$ctl" -o ControlPersist=10m -fN "$login" >/dev/null 2>login.err || fail "$(tail -4 login.err)"
fi
remote() { ssh -T -S "$ctl" -o BatchMode=yes -o ProxyCommand=false "$login" "$1"; }
request=status
case "$action" in
start)
    [[ "${5:-}" =~ ^[a-zA-Z0-9_-]+:(64|128|192|256|320|384|448)G:(1|2|3|4|8|12|16)$ ]] || fail "Invalid resource selection."
    request="managed ${5//:/ }";;
pulse)
    [[ "$expected" =~ ^[0-9]+$ ]] || fail "Invalid session."
    remote "$helper pulse $expected"
    exit;;
end)
    [[ "$expected" =~ ^[0-9]+$ ]] || fail "Invalid session."
    request="end $expected";;
esac
reply=$(remote "$helper $request")
line=$(printf '%s\n' "$reply" | grep '^SV3 ' || true)
[[ -n "$line" && "$line" != *$'\n'* ]] || fail "Install the scVizIt v0.3 helper and reconnect."
read -r tag phase id host socket queue memory cpus <<< "$line"
if [[ "$phase" == IDLE ]]; then
    close_node
    echo "IDLE $id $host $socket"
    exit
fi
[[ "$id" =~ ^[0-9]+$ ]] || fail "Invalid job response"
if [[ "$phase" == STOPPING ]]; then close_node; echo "STOPPING $id"; exit; fi
if [[ "$phase" != READY ]]; then close_node; echo "$phase $id ${host:--} - $queue $memory $cpus"; exit; fi
[[ "$host" =~ ^[a-zA-Z0-9][a-zA-Z0-9.-]*$ ]] || fail "Invalid node."
target="$user@$host"
[[ "$socket" =~ ^/tmp/scvizit\.[a-zA-Z0-9]+/app\.sock$ ]] || fail "Unexpected application socket."
# Hold a private stream-local forward on the authenticated login host.
# The relay lives only while the Mac feeds it heartbeats over the login master.
relay_script=$(cat <<'RELAY'
set -eu
umask 077
dest=$1
endpoint=$2
dir=$(mktemp -d /tmp/scvizit-hop.XXXXXXXXXX)
child=
cleanup(){
    if [[ -n "$child" ]]; then
        kill "$child" 2>/dev/null || true
        wait "$child" 2>/dev/null || true
    fi
    rm -f -- "$dir/route"
    rmdir "$dir" || true
}
trap cleanup EXIT
trap "exit 1" HUP INT TERM
ssh -nNT -S none -o BatchMode=yes -o StrictHostKeyChecking=yes -o ForwardAgent=no \
    -o ExitOnForwardFailure=yes -o ConnectTimeout=15 -o ServerAliveInterval=20 \
    -o ServerAliveCountMax=3 -L "$dir/route:$endpoint" "$dest" &
child=$!
for ((k=0;k<200;k++)); do
    kill -0 "$child" 2>/dev/null || exit 1
    if [[ -S "$dir/route" ]]; then
        printf "SV_RELAY %s/route\n" "$dir"
        while IFS= read -r -t 45 ping && [[ "$ping" == keep ]] && kill -0 "$child" 2>/dev/null; do :; done
        exit
    fi
    sleep 0.1
done
echo "Compute connection timed out." >&2
exit 1
RELAY
)
open_relay(){
    # All three arguments are validated before constructing the SSH request.
    local token log command
    token=$(mktemp -d "$PWD/hop.XXXXXXXX")
    echo "$token" >relay
    log="$token/status"
    command="bash -c '$relay_script' scvizit '$target' '$socket'"
    (
      while [[ -d "$token" ]]; do
          echo keep 2>/dev/null || break
          sleep 2
      done | ssh -T -S "$ctl" -o BatchMode=yes -o ProxyCommand=false "$login" "$command" || true
      echo SV_CLOSED
    ) </dev/null >"$log" 2>"$token/error" &
    for ((t=0;t<240;t++)); do
        if grep -q '^SV_CLOSED' "$log" 2>/dev/null; then break; fi
        route=$(awk '$1=="SV_RELAY"{print $2}' "$log" 2>/dev/null || true)
        if [[ "$route" =~ ^/tmp/scvizit-hop\.[a-zA-Z0-9]+/route$ ]]; then
            return 0
        fi
        sleep 0.1
    done
    msg=$(tail -4 "$token/error" 2>/dev/null || true)
    close_node
    fail "BioHPC could not open the private connection to $host. $msg"
}

key="$id $target $socket"
if [[ -f active && "$(cat active)" != "$key "* ]]; then close_node; fi
if [[ "$action" == open || "$action" == direct ]]; then
    [[ "$id" == "$expected" ]] || fail "Session changed. Refresh and try again."
fi
live() {
    [[ -f active && "$(cat active)" == "$key "* ]] || return 1
    if [[ -f relay ]]; then
        local log="$(cat relay)/status"
        [[ -s "$log" ]] && ! grep -q "^SV_CLOSED" "$log"
    else
        ssh -S "$comp" -O check "$target" >/dev/null 2>&1
    fi
}
ready() { curl -q --noproxy '*' --silent --fail --max-time 4 -o /dev/null "http://127.0.0.1:$port/"; }
if [[ "$action" != direct ]] && live; then
    port=$(awk '{print $4}' active)
    if [[ "$action" != open ]] || ready; then echo "OPEN $id $host $port $queue $memory $cpus"; exit; fi
fi
if [[ "$action" != open && "$action" != direct ]]; then echo "READY $id $host - $queue $memory $cpus"; exit; fi
[[ "$id" == "$expected" ]] || fail "Session changed. Refresh and try again."
close_node
if [[ "$action" == open ]]; then
    open_relay
    master=$ctl
    dest=$login
else
    master=$comp
    dest=$target
    route=$socket
    echo "$target" > node
ssh "${opts[@]}" -M -S "$comp" -fN -o "ProxyCommand=/usr/bin/ssh -o BatchMode=yes -o ProxyCommand=false -S $ctl -W %h:%p $login" "$target" >/dev/null 2>compute.err || fail "$(tail -4 compute.err)"
fi
for ((n=0;n<15;n++)); do
    port=$((20000+RANDOM%30000))
    spec="127.0.0.1:$port:$route"
    if ssh -S "$master" -O forward -L "$spec" "$dest" 2>forward.log; then
        echo "$spec" > forward
        for ((i=0;i<10;i++)); do
            if ready && ssh -S "$master" -O check "$dest" >/dev/null 2>&1; then
                echo "$key $port" >active
                echo "OPEN $id $host $port $queue $memory $cpus"
                exit
            fi
            sleep 1
        done
        close_node
        fail "Tunnel opened but Shiny did not answer. Check the pilot log and try again."
    fi
done
close_node
fail "Could not bind a local forwarding port. $(tail -1 forward.log)"
