#!/bin/bash
# Build, check and push the GALBA2 AUGUSTUS image (AUGUSTUS 3.6.0, DIAMOND,
# cdbfasta, Biopython, intervaltree). Run on a machine with Docker and
# `docker login` done (sudo if your user is not in the docker group):
#
#   sudo bash dockerfiles/build_push_augustus.sh            # build + check + push
#   PUSH=0 bash dockerfiles/build_push_augustus.sh          # build + check only
#
# Why this image: bioconda has no AUGUSTUS 3.6.0, and the biocontainer that
# GALBA2 used (augustus:3.5.0) has no intervaltree, so gene_support.tsv could
# not be built.

set -euo pipefail

IMAGE=gaiusaugustus/galba2-augustus
TAG=${TAG:-3.6.0}
PUSH=${PUSH:-1}

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

echo "[$(date)] Building $IMAGE:$TAG"
# Nothing is copied from the build context; dockerfiles/ keeps it small.
docker build -f "$SCRIPT_DIR/Dockerfile.augustus" -t "$IMAGE:$TAG" "$SCRIPT_DIR"

echo "[$(date)] Checking the image"
docker run --rm "$IMAGE:$TAG" bash -c '
    set -e
    augustus --version 2>&1 | grep "3.6.0" || { echo "ERROR: expected AUGUSTUS 3.6.0"; exit 1; }
    etraining 2>&1 | head -1 || true
    echo "diamond $(diamond version)"
    for s in optimize_augustus.pl new_species.pl randomSplit.pl gff2gbSmallDNA.pl \
             filterGenes.pl filterGenesIn.pl filterGenesIn_mRNAname.pl \
             computeFlankingRegion.pl createAugustusJoblist.pl join_aug_pred.pl \
             aa2nonred.pl gtf2gff.pl getAnnoFastaFromJoingenes.py; do
        command -v "$s" > /dev/null || { echo "ERROR: $s not in PATH"; exit 1; }
    done
    perl -c "$(command -v aa2nonred.pl)"
    perl -c "$(command -v optimize_augustus.pl)"
    command -v cdbfasta cdbyank
    n=$(ls /opt/Augustus/config/species | wc -l)
    echo "species: $n"; [ "$n" -gt 100 ]
    python3 -c "import Bio, intervaltree; from importlib.metadata import version; print(\"biopython\", Bio.__version__, \"intervaltree\", version(\"intervaltree\"))"
'

if [ "$PUSH" = "1" ]; then
    echo "[$(date)] Pushing $IMAGE:$TAG"
    docker push "$IMAGE:$TAG"
    echo "[$(date)] Done."
else
    echo "[$(date)] Built without pushing (PUSH=0)."
fi
