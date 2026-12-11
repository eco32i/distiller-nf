#!/usr/bin/env bash
set -euo pipefail

DISTILLER_DIR=$(pwd)
TMPDATADIR=$(mktemp -d 2>/dev/null || mktemp -d -t 'TMPDATADIR')

if [[ -z "$TMPDATADIR" || ! -d "$TMPDATADIR" ]]; then
    echo "Could not create temp dir"
    exit 1
fi

cleanup() {
    rm -rf "$TMPDATADIR"
    echo "Deleted temp directory $TMPDATADIR"
}
trap cleanup EXIT

cd "${TMPDATADIR}"
wget -qO - https://api.github.com/repos/open2c/distiller-test-data/tarball | tar xvz
cd "$(ls -d ./*/ | head -n 1)"
mv -n ./genome "${DISTILLER_DIR}/test"
mv -n ./fastq "${DISTILLER_DIR}/test"

cd "${DISTILLER_DIR}"
