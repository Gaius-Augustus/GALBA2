# shellcheck shell=bash
# Snapshot and restore of an AUGUSTUS species directory, so that a rule which
# changes the parameter files in place starts every attempt from the same
# state (GitHub issue #6).
# Source it in a rule's shell block:  source scripts/species_snapshot.sh
#
# optimize_augustus.pl and etraining change <species>_parameters.cfg, the
# *_probs.pbl files and <species>_weightmatrix.txt in
# AUGUSTUS_CONFIG_PATH/species/<species>/ in place.  A job killed partway
# (node or storage failure) leaves them in an intermediate state:
# optimize_augustus.pl writes the meta parameter values it is testing into the
# parameter file, writes exon-tmp<k>.pbl, intron-tmp<k>.pbl, igenic-tmp<k>.pbl
# next to it, and adds one <species>_parameters.cfg.orig<N> per run (it stops
# at 19).  Without a restore, Snakemake's retry starts from that state
# (observed: 29.5 % test-set accuracy before optimization instead of 72 %).
#
# Both functions leave entries whose names start with "." or end in ".backup"
# alone: .species_created (create_new_species) and
# <species>_parameters.cfg.backup (train_augustus) are Snakemake outputs that
# no AUGUSTUS tool writes.
#
# species_snapshot SPECIES_DIR SNAPSHOT_DIR
#   Replace SNAPSHOT_DIR with a copy of the files in SPECIES_DIR
#   (subdirectories are not copied).  The copy is made in SNAPSHOT_DIR.tmp and
#   then renamed, so a job killed while copying leaves no snapshot rather
#   than a partial one.
#
# species_restore SNAPSHOT_DIR SPECIES_DIR
#   Make SPECIES_DIR equal to SNAPSHOT_DIR: copy every snapshot file back and
#   remove the files and directories the snapshot does not have.  The
#   snapshot itself is not changed, so an interrupted restore can be repeated.

_species_untouched() {
    case $1 in
        .*|*.backup) return 0 ;;
    esac
    return 1
}

species_snapshot() {
    local src=${1%/} snap=${2%/} tmp f name
    local cfg=${src##*/}_parameters.cfg
    if [ ! -f "$src/$cfg" ]; then
        echo "ERROR: species_snapshot: $src/$cfg not found" >&2
        return 1
    fi
    tmp=$snap.tmp
    rm -rf -- "$tmp"
    mkdir -p -- "$tmp" || return 1
    for f in "$src"/*; do
        [ -f "$f" ] || continue
        name=${f##*/}
        _species_untouched "$name" && continue
        cp -p -- "$f" "$tmp/$name" || return 1
    done
    rm -rf -- "$snap"
    mv -- "$tmp" "$snap"
}

species_restore() {
    local snap=${1%/} dst=${2%/} f name
    local cfg=${dst##*/}_parameters.cfg
    if [ ! -f "$snap/$cfg" ]; then
        echo "ERROR: species_restore: $snap has no $cfg" >&2
        return 1
    fi
    mkdir -p -- "$dst" || return 1
    for f in "$dst"/*; do
        [ -e "$f" ] || [ -L "$f" ] || continue
        name=${f##*/}
        _species_untouched "$name" && continue
        # Regular files the snapshot has are overwritten below.
        [ -f "$f" ] && [ ! -L "$f" ] && [ -f "$snap/$name" ] && continue
        rm -rf -- "$f" || return 1
    done
    for f in "$snap"/*; do
        [ -f "$f" ] || continue
        cp -p -- "$f" "$dst/${f##*/}" || return 1
    done
}
