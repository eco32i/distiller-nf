#!/usr/bin/env bash
set -euo pipefail

cp ../VERSION ./VERSION
cp ../environment.yml ./environment.yml

cleanup() {
    rm -f ./VERSION ./environment.yml
}
trap cleanup EXIT

version=$(sed -nre 's/^[^0-9]*(([0-9]+\.)*[0-9]+).*/\1/p' ../VERSION)
IMAGE_REPO="${IMAGE_REPO:-open2c/distiller_env}"

docker build -t "${IMAGE_REPO}:latest" -t "${IMAGE_REPO}:${version}" .
docker run --rm "${IMAGE_REPO}:latest" dpkg-query -l > ./apt.list
docker run --rm "${IMAGE_REPO}:latest" micromamba list -n base > ./conda.list
docker images "${IMAGE_REPO}"
