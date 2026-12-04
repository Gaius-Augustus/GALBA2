# GALBA2 v0.8.0-beta — Release Notes

Release date: 2026-12-04
Previous release: [v0.7.0-beta](https://github.com/Gaius-Augustus/GALBA2/releases/tag/v0.7.0-beta)

Gene predictions are unchanged by this release: with AUGUSTUS 3.6.0 the toy
scenario gives a `galba.gtf` byte-identical to the v0.7.0-beta run with
AUGUSTUS 3.5.0 (258 genes). Most changes are ported from BRAKER4 (up to
BRAKER4 commit a9efba7, v0.8.6-beta).

## Action needed when updating

- **FANTASIA users must pull a new image.** The rule now uses the Apptainer
  image that FANTASIA-Lite publishes on GHCR and refuses images older than
  FANTASIA-Lite 1.1, including `katharinahoff/fantasia_for_brain:lite.v1.0.0`:

  ```bash
  singularity pull fantasia_lite.sif \
      oras://ghcr.io/cbbio/fantasia-lite:sha-a36aed33328658c50a037e947c0c6bcb377996c8
  ```

  The ProtT5 cache and the lookup bundle of v0.7.0-beta usually still fit;
  see the README section "FANTASIA-Lite setup" for how to check.
- The first run pulls the new AUGUSTUS image
  (`gaiusaugustus/galba2-augustus:3.6.0`) and `dfam/tetools:2.01`. Runs
  started with v0.7.0-beta may rerun the AUGUSTUS rules because the image
  changed.

## New features

- **AUGUSTUS 3.6.0** in an own image, `gaiusaugustus/galba2-augustus:3.6.0`
  (`dockerfiles/Dockerfile.augustus`: AUGUSTUS v3.6.0, DIAMOND 2.1.13,
  cdbfasta, Biopython, intervaltree), because bioconda has no AUGUSTUS
  3.6.0. It replaces `quay.io/biocontainers/augustus:3.5.0` for all
  AUGUSTUS, DIAMOND and postprocessing rules.
- **FANTASIA-Lite 1.2** (GHCR image, commit a36aed3, CUDA 12.8,
  PyTorch 2.7.1). `fantasia_annotate` uses the embedder of the image as it is
  (GALBA2 no longer bind-mounts a patched `generate_embeddings.py`), reads the
  ProtT5 revision pinned in the image and stops before ProtT5 starts if the
  image is too old or the cache lacks that revision. It runs with
  `--cleanenv`, as FANTASIA-Lite's own HPC launcher. `run_metadata.yaml` and
  `model_provenance.yaml` are copied to `results/quality_control/fantasia/`.
  Lookup bundle: Zenodo record 21485626 (DOI 10.5281/zenodo.19742925, same
  files as record 17720428). Validated in BRAKER4 on CPU and on an A100.
- **ENA GFF3 export:**
  - optional `samples.csv` column `ena_assembly_report` (NCBI
    `GCA_*_assembly_report.txt`): sequences are written under their GenBank
    accessions, every annotated sequence must be in the assembly with its
    registered length, and the GCA accession goes to the report for the
    manifest's `PRIMARY_ID`;
  - complete CDS below 25 aa are kept only with hint support in
    `gene_support.tsv` (ENA accepts them only with evidence);
  - partial models in biological orientation, as the ENA GFF3 page specifies
    (read this way by gff3tools from 6.0.0 on);
  - locus tag numbering configurable with `ena_locus_tag_start`,
    `ena_locus_tag_step` and `ena_locus_tag_digits` in `[PARAMS]`
    (defaults unchanged: `PREFIX_000010`, `PREFIX_000020`, ...);
  - `scripts/gff3_to_ena.py` also converts GFF3 files not written by GALBA2
    (keeps product, note, inference and experiment of the input;
    `--inference-program PROGRAM[:VERSION]`);
  - stops on coordinates below 1 and on children on another sequence than
    their transcript; turns round start > end and joins values cut at an
    unencoded `;`; keeps `pseudo=true` and `pseudogene`.
- **`gene_support.tsv`** is written again (`results/gene_support.tsv`):
  introns and exons of each transcript supported by miniprothint and
  compleasm hints. The old AUGUSTUS image had no intervaltree, so the rule
  was not requested.

## Bug fixes

- **`optimize_augustus` retried from half-optimized parameters** (#6): a
  retried job started from the species files a killed attempt had left
  (29.5 % test accuracy instead of 72 % in the report). `train_augustus` now
  writes a snapshot of the trained species, and `optimize_augustus` restores
  it at the start of every attempt (`scripts/species_snapshot.sh`).
- **TRF masking** (`run_masking`, BRAKER4 45bdce2, 71cf77f):
  - TRF always ran on the whole genome as one chunk, because
    `splitMfasta.pl` named the chunks `genome.fa.masked.split.N.fa`; they are
    renamed, and TRF runs on the chunks in parallel;
  - `parseTrfOutput.py` crashed on long satellites (csv field limit), which
    `|| true` hid, so TRF masking was silently incomplete;
  - with 10 or more chunks the masked genome came out in another sequence
    order (`genome.split.10` sorted before `genome.split.2`).
- **RepeatModeler stopped at the end with "Could not determine FamDB
  version"** and no `-families.fa` when the host environment had
  `FAMDB_DIR` or similar settings (BRAKER4 #101). `run_masking` unsets them
  and the host's Python paths and checks `famdb.py info` before
  RepeatModeler starts. Default `tetools_image` pinned to
  `dfam/tetools:2.01` (was `latest`).
- **`gene_support.tsv` evidence classes** (BRAKER4 1bef8fc): `src=C` hints
  (miniprothint protein chains) counted as RNA-Seq and protein support; they
  count as protein only, compleasm hints as protein, and evidence types
  without hints are NA. GALBA2 has no RNA-Seq hints, so those columns are NA.
- **SLURM profile:** `latency-wait: 120`, so jobs whose output files appear
  late on shared file systems are not reported as failed.

## Documentation

- README: FANTASIA-Lite setup (image, ProtT5 cache, lookup bundle with
  checksums); ENA export options and `scripts/gff3_to_ena.py` for other
  GFF3 files; `ena_locus_tag_*`; container table (AUGUSTUS 3.6.0 image,
  tetools 2.01); RepeatModeler host environment.

## Known limitations

- Tested locally on the toy data and with unit tests (124 tests). Not
  re-run on a cluster for this release.
  - Toy pipeline with AUGUSTUS 3.6.0 and `optimize_augustus`: 31 of 31 steps,
    257 genes, test-set accuracy 75.3 % after training and 81.1 % after
    optimization, species snapshot written by `train_augustus`.
  - Toy pipeline without optimization: `galba.gtf` byte-identical to
    v0.7.0-beta (AUGUSTUS 3.5.0).
  - Masking with `dfam/tetools:2.01`: the FamDB check passes (Dfam 4.0).
    RepeatModeler finds no repeat families in the 1 MB toy genome, so
    `run_masking` stops there by design; the TRF part of the rule was run
    separately in the same image on the toy genome in 16 chunks (parallel
    TRF, no parser crash, sequence order kept).
- FANTASIA-Lite 1.2 was run end to end in BRAKER4 (same image and rule),
  in GALBA2 only with Snakemake dry runs.
- The ENA GFF3 has not been validated with Webin-CLI against a real GALBA2
  submission; BRAKER4 validated the same script with gff3tools 5.5.1 and
  main. Run `webin-cli -validate` first.
