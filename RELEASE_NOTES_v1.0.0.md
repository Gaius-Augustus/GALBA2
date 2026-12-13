# GALBA2 v1.0.0: release notes

Release date: 2026-12-13
Previous release: [v0.9.2-beta](https://github.com/Gaius-Augustus/GALBA2/releases/tag/v0.9.2-beta)

First stable release, archived on Zenodo. The code is that of v0.9.2-beta;
gene predictions are unchanged.

## Changes

- Version 1.0.0 (`Snakefile`, `pipeline_version` in the report and in
  `software_versions.tsv`).
- `config.ini` and the test scenario configs pin
  `galba_tools_image = docker://katharinahoff/galba2-tools:v0.5.0` instead of
  `:latest`. Both tags point to the same image (digest `sha256:4baa53edfb48…`),
  so the software in the container does not change. The README table names
  the pinned tag.

## Compatibility

- A `config.ini` of your own that sets `galba_tools_image` to `:latest` keeps
  working; for reproducible runs, set it to `v0.5.0`.
