#!/bin/bash
# Build the image of this directory's Dockerfile.
#
#   ./build.sh                                             (clones the public repository)
#   RAPIDMACS_SRC=<a clone of RapidMACS> ./build.sh        (takes the source from that clone)
#
# RapidMACS's source is taken from the clone at the commit of the tag v1.3.0, written below, and given to the build
# as the context "rapidmacs". Other settings: TAG (default macs-all-numpy1:rapidmacs-v1.3.0), MACS2_TAG (the stage
# with MACS2 alone, default macs2-bioconda-numpy1:2.2.9.1), NO_CACHE=1 (build every step again).
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd)
COMMIT=66009a06ae029b4f5fc846c7eeedf865ca6a7ee8          # RapidMACS v1.3.0
TAG=${TAG:-macs-all-numpy1:rapidmacs-v1.3.0}; MACS2_TAG=${MACS2_TAG:-macs2-bioconda-numpy1:2.2.9.1}
T=$(mktemp -d); trap 'rm -rf "${T:?}"' EXIT
SRC=${RAPIDMACS_SRC:-}
if [ -z "$SRC" ]; then git clone --quiet https://github.com/morphic-bio/rapidmacs "$T/clone"; SRC=$T/clone; fi
git -C "$SRC" cat-file -e "$COMMIT^{commit}" 2>/dev/null || { echo "$SRC does not have the commit of RapidMACS v1.3.0 ($COMMIT)"; exit 1; }
mkdir "$T/rapidmacs"
git -C "$SRC" archive "$COMMIT" | tar -x -C "$T/rapidmacs"
echo "RapidMACS source: commit $COMMIT of $SRC"
docker build --progress=plain ${NO_CACHE:+--no-cache} --load --build-context rapidmacs="$T/rapidmacs" -f "$H/Dockerfile" -t "$TAG" "$H"
docker build --progress=plain --load --build-context rapidmacs="$T/rapidmacs" -f "$H/Dockerfile" --target macs2 -t "$MACS2_TAG" "$H"
docker image inspect "$TAG" "$MACS2_TAG" --format '{{index .RepoTags 0}} {{.Id}}'
docker run --rm --network none "$TAG" sha256sum /usr/local/bin/rapidmacs
