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
