"""Tests for scripts/species_snapshot.sh: species_snapshot SPECIES_DIR SNAPSHOT_DIR
and species_restore SNAPSHOT_DIR SPECIES_DIR.

train_augustus snapshots the trained species directory, optimize_augustus
restores it at the start of every attempt, so a retry of a killed attempt does
not start from the parameters that attempt left behind (GitHub issue #6).
Each case sources the helper into `bash` with `set -euo pipefail`, as the
rules do.
"""

import os
import subprocess
from pathlib import Path

HELPER = os.path.normpath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts", "species_snapshot.sh")
)
SPECIES = "toy_galba"
PARAM_FILES = {
    f"{SPECIES}_parameters.cfg": "stopCodonExcludedFromCDS true\n/IntronModel/d 250\n",
    f"{SPECIES}_exon_probs.pbl": "exon trained\n",
    f"{SPECIES}_igenic_probs.pbl": "igenic trained\n",
    f"{SPECIES}_intron_probs.pbl": "intron trained\n",
    f"{SPECIES}_weightmatrix.txt": "weights trained\n",
    f"{SPECIES}_metapars.cfg": "/IntronModel/d \"100\"-\"950\"\n",
}
SNAKEMAKE_FILES = {
    ".species_created": "",
    f"{SPECIES}_parameters.cfg.backup": "stopCodonExcludedFromCDS false\n",
}


def _bash(cmd):
    return subprocess.run(
        ["bash", "-c", f"set -euo pipefail; source {HELPER!r}; {cmd}"],
        capture_output=True,
        text=True,
    )


def _snapshot(species_dir, snap):
    return _bash(f"species_snapshot {str(species_dir)!r} {str(snap)!r}")


def _restore(snap, species_dir):
    return _bash(f"species_restore {str(snap)!r} {str(species_dir)!r}")


def _species(tmp_path):
    d = tmp_path / "species" / SPECIES
    d.mkdir(parents=True)
    for name, text in {**PARAM_FILES, **SNAKEMAKE_FILES}.items():
        (d / name).write_text(text)
    return d


def _contents(d):
    return {p.name: p.read_text() for p in d.iterdir() if p.is_file()}


def _interrupted_optimize(d):
    """What a killed optimize_augustus.pl attempt leaves in the species dir."""
    (d / f"{SPECIES}_parameters.cfg").write_text("stopCodonExcludedFromCDS true\n/IntronModel/d 950\n")
    (d / f"{SPECIES}_exon_probs.pbl").write_text("exon from 7 of 8 buckets\n")
    (d / f"{SPECIES}_parameters.cfg.orig1").write_text("copy\n")
    (d / "exon-tmp3.pbl").write_text("tmp\n")
    (d / "intron-tmp3.pbl").write_text("tmp\n")
    tmp_opt = d / f"tmp_opt_{SPECIES}"
    tmp_opt.mkdir()
    (tmp_opt / "curtrain").write_text("LOCUS\n")


def test_snapshot_copies_parameter_files_only(tmp_path):
    d = _species(tmp_path)
    (d / f"tmp_opt_{SPECIES}").mkdir()
    snap = Path(f"{d}.pre_optimize")
    proc = _snapshot(d, snap)
    assert proc.returncode == 0, proc.stderr
    assert _contents(snap) == PARAM_FILES
    assert [p.name for p in snap.iterdir() if p.is_dir()] == []
    assert not Path(f"{snap}.tmp").exists()


def test_restore_undoes_interrupted_optimize(tmp_path):
    d = _species(tmp_path)
    snap = Path(f"{d}.pre_optimize")
    assert _snapshot(d, snap).returncode == 0
    mtimes = {n: (d / n).stat().st_mtime_ns for n in SNAKEMAKE_FILES}

    _interrupted_optimize(d)
    proc = _restore(snap, d)
    assert proc.returncode == 0, proc.stderr

    assert _contents(d) == {**PARAM_FILES, **SNAKEMAKE_FILES}
    assert sorted(p.name for p in d.iterdir()) == sorted({**PARAM_FILES, **SNAKEMAKE_FILES})
    # Snakemake outputs are not rewritten
    assert {n: (d / n).stat().st_mtime_ns for n in SNAKEMAKE_FILES} == mtimes
    # the snapshot is unchanged, so every retry restores the same state
    assert _contents(snap) == PARAM_FILES


def test_restore_twice_is_idempotent(tmp_path):
    d = _species(tmp_path)
    snap = Path(f"{d}.pre_optimize")
    assert _snapshot(d, snap).returncode == 0
    for _ in range(2):
        _interrupted_optimize(d)
        proc = _restore(snap, d)
        assert proc.returncode == 0, proc.stderr
        assert _contents(d) == {**PARAM_FILES, **SNAKEMAKE_FILES}


def test_restore_brings_back_deleted_file(tmp_path):
    d = _species(tmp_path)
    snap = Path(f"{d}.pre_optimize")
    assert _snapshot(d, snap).returncode == 0
    (d / f"{SPECIES}_weightmatrix.txt").unlink()
    assert _restore(snap, d).returncode == 0
    assert _contents(d) == {**PARAM_FILES, **SNAKEMAKE_FILES}


def test_restore_replaces_symlink_with_file(tmp_path):
    d = _species(tmp_path)
    snap = Path(f"{d}.pre_optimize")
    assert _snapshot(d, snap).returncode == 0
    elsewhere = tmp_path / "elsewhere.pbl"
    elsewhere.write_text("not ours\n")
    target = d / f"{SPECIES}_exon_probs.pbl"
    target.unlink()
    target.symlink_to(elsewhere)
    (d / "dangling").symlink_to(tmp_path / "missing")

    assert _restore(snap, d).returncode == 0
    assert not target.is_symlink()
    assert target.read_text() == PARAM_FILES[target.name]
    assert elsewhere.read_text() == "not ours\n"
    assert not os.path.lexists(d / "dangling")


def test_snapshot_replaces_old_snapshot_and_stale_tmp(tmp_path):
    d = _species(tmp_path)
    snap = Path(f"{d}.pre_optimize")
    snap.mkdir()
    (snap / "old_file").write_text("old\n")
    stale_tmp = Path(f"{snap}.tmp")
    stale_tmp.mkdir()
    (stale_tmp / "partial").write_text("partial\n")

    proc = _snapshot(d, snap)
    assert proc.returncode == 0, proc.stderr
    assert _contents(snap) == PARAM_FILES
    assert not stale_tmp.exists()


def test_snapshot_without_parameter_file_fails_and_keeps_old_snapshot(tmp_path):
    d = _species(tmp_path)
    snap = Path(f"{d}.pre_optimize")
    assert _snapshot(d, snap).returncode == 0
    (d / f"{SPECIES}_parameters.cfg").unlink()

    proc = _snapshot(d, snap)
    assert proc.returncode != 0
    assert "not found" in proc.stderr
    assert _contents(snap) == PARAM_FILES


def test_restore_from_missing_snapshot_fails_without_touching_species(tmp_path):
    d = _species(tmp_path)
    _interrupted_optimize(d)
    before = _contents(d)
    proc = _restore(tmp_path / "no_such_snapshot", d)
    assert proc.returncode != 0
    assert _contents(d) == before
    assert (d / f"tmp_opt_{SPECIES}").is_dir()


def test_trailing_slashes(tmp_path):
    d = _species(tmp_path)
    snap = Path(f"{d}.pre_optimize")
    assert _snapshot(f"{d}/", f"{snap}/").returncode == 0
    _interrupted_optimize(d)
    assert _restore(f"{snap}/", f"{d}/").returncode == 0
    assert _contents(d) == {**PARAM_FILES, **SNAKEMAKE_FILES}
