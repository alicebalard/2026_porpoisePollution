#!/bin/bash
# Plain network I/O - run directly on the login node.
# For a long batch, run inside tmux so it survives a dropped connection:
#   tmux new -s dl
#   ./01_download_batch.sh 1 2 3
#
# Usage: ./01_download_batch.sh <sample_number> [<sample_number> ...]

set -euo pipefail

BASEURL="https://cgr.liv.ac.uk/illum/SSp202318_f2742f8b0765edb5/Raw"
DESTDIR="/myriadfs/home/ucbt021/Scratch/porpoise_data/rawFastq"
RTABLE="$DESTDIR/rtable.tsv"

[ "$#" -ge 1 ] || { echo "Usage: $0 <sample_number> [<sample_number> ...]" >&2; exit 1; }
[ -f "$RTABLE" ] || { echo "Sample table not found: $RTABLE" >&2; exit 1; }

mkdir -p "$DESTDIR"

for NUM in "$@"; do
    MATCHES=$(awk -F'\t' -v n="$NUM" '$5 ~ "^"n"-" {print $5}' "$RTABLE")
    MATCH_COUNT=$(echo "$MATCHES" | grep -c . || true)

    if [ "$MATCH_COUNT" -eq 0 ]; then
        echo "No sample found for number: $NUM" >&2
        exit 1
    elif [ "$MATCH_COUNT" -gt 1 ]; then
        echo "Ambiguous sample number $NUM, matches multiple entries:" >&2
        echo "$MATCHES" >&2
        exit 1
    fi

    SAMPLE_DIR="$MATCHES"
    echo "=== Downloading ${SAMPLE_DIR} (sample ${NUM}) ==="
    wget -P "$DESTDIR" -r --cut-dirs=2 -np -nH -R "index.html*" \
	 "${BASEURL}/Sample_${SAMPLE_DIR}/"
    
done

echo "Batch download complete: $*"
