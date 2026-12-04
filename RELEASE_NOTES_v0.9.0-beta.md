# GALBA2 v0.9.0-beta: release notes

Release date: 2026-12-04
Previous release: [v0.8.0-beta](https://github.com/Gaius-Augustus/GALBA2/releases/tag/v0.8.0-beta)

Gene predictions are unchanged by this release. No rule of the full pipeline
changed its code, params or inputs, so Snakemake does not recompute finished
samples because of it. The add-on mode is ported from BRAKER4 (commit
47e503a, v0.8.8-beta).

## New features

- Add-on mode for finished runs. It adds ncRNA annotation, FANTASIA-Lite,
  the GFF3 export for ENA, `gene_support.tsv` and a new report to the gene
  set in `output/<sample>/results/`, without running anything else:

  ```ini
  [PARAMS]
  addon = 1
  ```

  or `GALBA2_ADDON=1`. Call Snakemake in the directory of the finished run,
  with its `config.ini` and `samples.csv`, and switch on the steps you want
  (`run_ncrna = 1`, `enable = 1` in `[fantasia]`, `ena_locus_tag_prefix` in
  `samples.csv`). In this mode the rule files of repeat masking, miniprot,
  AUGUSTUS training and prediction, postprocessing and QC are not loaded, so
  these steps cannot start, whatever changed since the run was made. See the
  README section "Add-on mode for finished runs".
- The gene set files in `results/` are not changed. New files replace older
  versions of the same files. `software_versions.tsv` keeps the versions of
  the gene prediction and gets a line `GALBA2 add-on run`.
- `gene_support.tsv` is computed in every add-on run from `galba.gtf.gz`
  and `hintsfile.gff.gz` of `results/`. Runs made up to v0.7.0-beta have no
  such file, and the ENA export needs it. The rule runs in the AUGUSTUS
  image for its Python module intervaltree; it does not call AUGUSTUS.
- In a run directory whose intermediate files were removed, the report
  takes the methods text of the gene prediction from the existing
  `galba_report.html`. That report is kept as
  `results/quality_control/galba_report.before_addon.html`.

## Bug fixes

- The pixi `test` environment lacked intervaltree, so `pixi run test`
  stopped while collecting `tests/test_gene_support_summary.py` (added in
  v0.8.0-beta). `pixi.toml` and `pixi.lock` now have it.

## Known limitations

- All samples in `samples.csv` must be finished (`results/.done`). Keep
  `addon = 1` for every later call in such a directory.
- The genome named in `samples.csv` must still be at its path. A genome
  that GALBA2 masked itself is read from `results/genome_masked.fa.gz`.
- Tested locally on the toy data and with unit tests (148 tests, 24 of them
  new in `tests/test_addon_mode.py`). Not run on a cluster for this release.
  - Add-on run on a finished toy run reduced to `results/`, with ncRNA
    annotation, ENA export and report: 12 jobs, gene set files
    byte-identical.
  - FANTASIA-Lite was not run in add-on mode.
