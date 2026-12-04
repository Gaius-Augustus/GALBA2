# GALBA2 v0.9.1-beta: release notes

Release date: 2026-12-04
Previous release: [v0.9.0-beta](https://github.com/Gaius-Augustus/GALBA2/releases/tag/v0.9.0-beta)

Gene predictions are unchanged by this release. It is about add-on mode
(`addon = 1`, new in v0.9.0-beta) on runs made with older GALBA2 versions.

## Bug fixes

- Runs up to v0.6.0-beta made the rRNA genes with barrnap. In an add-on run
  with `run_ncrna = 1` pybarrnap predicts them again, but
  `software_versions.tsv` kept the line of barrnap beside pybarrnap. The
  line and the citation of barrnap are now taken out in this case. Without
  `run_ncrna = 1` both stay; the citation key `barrnap` is back in
  `scripts/report_citations.sh` for this.
- `software_versions.tsv` had pybarrnap 0.5.1 as `5.1`. The version is now
  read correctly.

## Runs of older versions in add-on mode

- The file names in `results/` are the same since v0.3.0-beta. See the
  README section "Add-on mode for finished runs".
- Runs of v0.1.0-beta and v0.2.0-beta have no
  `results/genome_masked.fa.gz`. If GALBA2 masked their genome, name a
  genome in the `genome_masked` column of `samples.csv` for the ncRNA
  annotation. pybarrnap, tRNAscan-SE and Infernal give the same output with
  and without soft-masking.
- The gene set is not touched, so fixes of the gene prediction that came
  after the version of the run are not in it. They need a new run.

## Compatibility

- Of the rules of the full pipeline only `run_barrnap` changed (how it reads
  the pybarrnap version). In a run directory that still has its intermediate
  files, a plain Snakemake call runs the rRNA step and what follows from it
  again. miniprot and AUGUSTUS do not run again because of this release.
- In add-on mode a new GALBA2 version makes Snakemake run the add-on steps
  again for samples that already have `results/.addon_done`;
  `--rerun-triggers mtime` avoids this.

## Tested

- Unit tests: 152 passed, 28 of them in `tests/test_addon_mode.py`.
- The add-on run with these fixes ran on toy data in BRAKER4, which has the
  same code for them. In GALBA2 they are covered by unit tests and dry runs.
  Not run on a cluster for this release.
