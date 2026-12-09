# GALBA2 v0.9.2-beta: release notes

Release date: 2026-12-09
Previous release: [v0.9.1-beta](https://github.com/Gaius-Augustus/GALBA2/releases/tag/v0.9.1-beta)

Gene predictions are unchanged by this release. It makes the Infernal step
of the ncRNA annotation (`run_ncrna = 1`) usable on large, repeat-rich
genomes. Ported from BRAKER4 v0.8.10-beta.

## Infernal cmscan in chunks

- One cmscan job over a whole human genome needs about 90 hours: it searches
  about 37 Mb per hour on 48 cores, because the Alu copies of 7SL RNA pass
  the filters of the Rfam family Metazoa_SRP. That is longer than many SLURM
  partitions allow.
- cmscan now runs in chunks of whole sequences, one job (`run_cmscan`) per
  chunk, so the chunks run on several nodes at once. The number of chunks is
  the size of the genome file divided by `cmscan_chunk_size`, rounded up, and
  at most `cmscan_max_chunks`. The human genome gives 13 chunks of about
  7 hours each.
- A genome up to `cmscan_chunk_size` (default 250,000,000 bp) is searched in
  one job, as before.
- Sequences are never cut. `logs/<sample>/ncrna/cmscan_chunks.log` lists the
  chunks and warns when one sequence is longer than four times
  `cmscan_chunk_size`.
- cmscan searches every sequence on its own, so `ncrna/infernal.tblout` has
  the same hits as one search over the whole genome, and the steps after it
  are unchanged.
- This also applies in add-on mode (`addon = 1`).
- `cmpress` of a `Rfam.cm` without index now runs under a file lock, as in
  BRAKER4, so parallel chunk jobs do not index it at the same time.

## New settings

| Setting | Environment variable | Default |
|---|---|---|
| `cmscan_chunk_size` | `GALBA2_CMSCAN_CHUNK_SIZE` | 250000000 |
| `cmscan_max_chunks` | `GALBA2_CMSCAN_MAX_CHUNKS` | 50 |

## Compatibility

- No new container: `run_cmscan` uses the same Infernal 1.1.5 image. The
  planning and merging steps run in the Python of the Snakemake environment,
  like `convert_infernal_to_gff3`.
- The Infernal rules changed. In a run directory that still has its
  intermediate files, or in add-on mode on a sample that already has
  `results/.addon_done`, Snakemake runs cmscan and the steps after it again.
  `--rerun-triggers mtime` avoids this.

## Tested

- Unit tests: 167 passed.
- Add-on run with Snakemake and the Infernal 1.1.5 image on the BRAKER4 test
  genome in 4 chunks: `ncRNAs_infernal.gff3` identical to that of one search
  over the whole genome, one Infernal line in `software_versions.tsv`.
- Not yet run under SLURM on a large genome.
