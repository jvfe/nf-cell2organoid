#!/bin/bash
# Copy a commit of the pipeline to sc2 (~/scratch/nf-cell2organoid, or SC2_DEST relative to the
# sc2 home; pipeline copies belong in scratch, not $HOME), keeping the modification times of
# unchanged files. Nextflow's cache identifies the assets/ tables and bin/ scripts by path, size
# and modification time, so untarring a `git archive` (which stamps every file with the commit
# time) reruns every task. rsync --checksum without -t rewrites only the files whose content
# changed, so only the tasks that depend on them rerun.
#
#   bash docs/benchmark_routes/deploy_sc2.sh [commit]   (default HEAD)
set -euo pipefail
# git archive run in a subdirectory archives only that subdirectory, and --delete would then
# remove the rest of the pipeline on sc2
cd "$(git rev-parse --show-toplevel)"
rev=${1:-HEAD}
dest=${SC2_DEST:-scratch/nf-cell2organoid}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
git archive "$rev" | tar -x -C "$tmp"
rsync -rlp --checksum --delete --itemize-changes --exclude '__pycache__/' \
    -e "ssh -p4422 -o BatchMode=yes" "$tmp/" "jvfcavalcante@sc2.npad.ufrn.br:$dest/" \
    | grep -v '^\.[fd] ' || true
echo "deployed $(git rev-parse --short "$rev")"
