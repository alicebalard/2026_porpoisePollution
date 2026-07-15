#!/bin/bash
# Plain network I/O - run directly on the login node.
# For a long batch, run inside tmux so it survives a dropped connection:
#   tmux new -s dl
#   ./02_download_batch.sh sample_lists/batch_00
#
# Usage: ./02_download_batch.sh <sample_list_file>

set -euo pipefail

BASEURL="https://cgr.liv.ac.uk/illum/SSp202318_f2742f8b0765edb5/Trimmed"
DESTDIR="/acfs/users/ucbt021/porpoise_data/trimmed"
SAMPLE_LIST=${1:?Usage: $0 <sample_list_file>}

[ -f "$SAMPLE_LIST" ] || { echo "Sample list not found: $SAMPLE_LIST" >&2; exit 1; }

mkdir -p "$DESTDIR"

while read -r SAMPLE_DIR; do
    [ -z "$SAMPLE_DIR" ] && continue
    echo "=== Downloading ${SAMPLE_DIR} ==="
    wget -P "$DESTDIR" -r --cut-dirs=2 -np -nH -R "index.html*" \
        "${BASEURL}/${SAMPLE_DIR}/"
done < "$SAMPLE_LIST"

echo "Batch download complete: $SAMPLE_LIST"
