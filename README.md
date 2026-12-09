<p align="center"><img src="img/logo.png" width="280" height="280" alt="GALBA2 logo"></p>

<p align="center">
  <a href="https://github.com/Gaius-Augustus/GALBA2/releases"><img src="https://img.shields.io/github/v/release/Gaius-Augustus/GALBA2?include_prereleases&sort=semver" alt="Release"></a>
  <a href="LICENSE"><img src="https://img.shields.io/github/license/Gaius-Augustus/GALBA2" alt="License"></a>
  <img src="https://img.shields.io/badge/snakemake-%E2%89%A57.0-brightgreen" alt="Snakemake &ge; 7.0">
  <img src="https://img.shields.io/badge/container-singularity-orange" alt="Singularity">
  <a href="https://github.com/Gaius-Augustus/GALBA2/commits/main"><img src="https://img.shields.io/github/last-commit/Gaius-Augustus/GALBA2" alt="Last commit"></a>
  <a href="https://github.com/Gaius-Augustus/GALBA2/issues"><img src="https://img.shields.io/github/issues/Gaius-Augustus/GALBA2" alt="Open issues"></a>
  <a href="https://github.com/Gaius-Augustus/GALBA2/stargazers"><img src="https://img.shields.io/github/stars/Gaius-Augustus/GALBA2?style=flat" alt="Stars"></a>
</p>

# GALBA2 — protein homology based genome annotation in Snakemake

Author: Katharina J. Hoff

Contact for Repository
========================

Katharina J. Hoff, University of Greifswald, Germany, katharina.hoff@uni-greifswald.de, +49 3834 420 4624

> **Migrating from GALBA (`galba.pl`)?** The fastest path to your first GALBA2 run is the dedicated step-by-step tutorial: **[MIGRATING_FROM_GALBA.md](MIGRATING_FROM_GALBA.md)**. It maps every `galba.pl` flag you already use to the equivalent `samples.csv` column or `config.ini` parameter, and walks through the translation with concrete examples.

Contents
========

-   [What is GALBA2?](#what-is-galba2)
-   [Keys to successful gene prediction](#keys-to-successful-gene-prediction)
-   [Protein database preparation](#protein-database-preparation)
-   [Installation](#installation)
    -   [Snakemake](#snakemake)
    -   [Singularity](#singularity)
-   [Running GALBA2](#running-galba2)
    -   [Preparing input files](#preparing-input-files)
        -   [samples.csv](#samplescsv)
        -   [config.ini](#configini)
    -   [Running locally](#running-locally)
    -   [Running on an HPC cluster with SLURM](#running-on-an-hpc-cluster-with-slurm)
    -   [Description of selected configuration options](#description-of-selected-configuration-options)
-   [Output of GALBA2](#output-of-galba2)
-   [Example data](#example-data)
-   [Bug reporting](#bug-reporting)
-   [Citing GALBA2 and software called by GALBA2](#citing-galba2-and-software-called-by-galba2)
-   [License](#license)

What is GALBA2?
================

GALBA2 is a Snakemake pipeline for genome annotation by protein homology, built on the [BRAKER4](https://github.com/Gaius-Augustus/BRAKER4) framework. It is designed for cases where no RNA-Seq data is available, but a database of protein sequences from related species exists. GALBA has only one prediction mode: miniprot aligns proteins to the genome, miniprothint extracts training genes and hints, AUGUSTUS is trained on those genes and then predicts with the protein-derived hints. There is no separate "EP" or "ETP" mode as in BRAKER.

GALBA2 is particularly useful for:

-   **Novel species** without RNA-Seq data, where a protein database from related species is available.
-   **Large-scale annotation projects** where dozens of genomes need to be annotated with the same protein database.
-   **Species with high-quality protein databases** (e.g. from OrthoDB) but no transcriptome evidence.

GALBA2 is a rewrite of the original [GALBA](https://github.com/Gaius-Augustus/GALBA) Perl pipeline (`galba.pl`, ~275 KB) as a Snakemake workflow. All bioinformatics tools run inside Singularity containers, so you do not install miniprot, AUGUSTUS, DIAMOND, or their dependencies on your system. Compared to `galba.pl`, GALBA2 adds:

-   **CSV-based multi-sample input** — annotate many genomes in a single run via `samples.csv`.
-   **Automatic resume** — re-run the same command after a failure and Snakemake picks up where it left off.
-   **Modular rules** in separate `.smk` files for easier debugging and extension.
-   **HPC-ready SLURM executor** — each rule can submit as a separate cluster job.
-   **Node-local scratch** — AUGUSTUS prediction and optimization, BUSCO, compleasm and FANTASIA-Lite work on the compute node's local disk (`[paths] tmp_dir`) and copy only the kept files back, so slow network file systems do not dominate the runtime.
-   **Built-in repeat masking** — RepeatModeler2 + RepeatMasker (default) or Red (REpeat Detector; ~10× faster, no library), selectable via `masking_tool` in `config.ini`. Skipped automatically when you provide a pre-masked genome via `genome_masked` in `samples.csv`.
-   **Integrated QC and postprocessing** — GFF3 conversion (AGAT), DIAMOND filtering against the input proteins, BUSCO/compleasm completeness assessment, optional evaluation against a reference annotation (gffcompare).
-   **Optional CNN splice-site scoring** with minisplice (`use_minisplice = 1`).
-   **Optional non-coding RNA annotation** with pybarrnap (rRNA), tRNAscan-SE (tRNA), and Infernal against Rfam (snoRNA/snRNA/miRNA/ribozymes), merged into `galba_with_ncRNA.gff3` when `run_ncrna = 1`.
-   **Optional functional GO annotation** with FANTASIA-Lite (`run_fantasia = 1`; on a GPU, or on CPU cores with `device = cpu`).
-   **Optional GFF3 for ENA submission** — set `ena_locus_tag_prefix` in `samples.csv` to get a GFF3 for ENA decoupled annotation submission (see [ENA GFF3 export](#ena-gff3-export-for-decoupled-annotation-submission)).
-   **Optional OMArk proteome QC** (`run_omark = 1`).
-   **Auto-generated HTML report** with embedded plots, run-specific methods text, and a BibTeX file containing only the tools that were actually used.

<p align="center">
  <img src="img/pipeline_overview.png" alt="GALBA2 pipeline overview" width="85%">
  <br>
  <em>Figure&nbsp;1. Overview of the GALBA2 pipeline. Solid borders mark required steps; dashed borders mark optional steps.</em>
</p>

Benchmark accuracy vs native galba.pl
======================================

To verify that GALBA2 reproduces the gene-prediction accuracy of the original `galba.pl` Perl pipeline, we run the same *Arabidopsis thaliana* genome (TAIR10 assembly, ~121 Mb) through both pipelines with matched configurations and score the resulting gene sets against the Phytozome Araport11 reference annotation using `gffcompare` v0.12.6 at the CDS level (`--strict-match -e 3 -T`).

**Inputs (identical for all pipelines):** TAIR10 genome FASTA (pre-softmasked), Viridiplantae proteins from OrthoDB v12 (~467 MB). All pipelines run with `optimize_augustus.pl` enabled. BRAKER4 EP (which uses ProtHint + GeneMark-EP+ instead of miniprot) is included as an additional reference point.

<table>
  <thead>
    <tr>
      <th rowspan="2">Pipeline</th>
      <th rowspan="2">Genes / loci</th>
      <th colspan="3" align="center">Locus</th>
      <th colspan="3" align="center">Exon</th>
      <th colspan="3" align="center">Base</th>
    </tr>
    <tr>
      <th>Sn</th><th>Pr</th><th>F1</th>
      <th>Sn</th><th>Pr</th><th>F1</th>
      <th>Sn</th><th>Pr</th><th>F1</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><code>galba.pl</code> (native Perl)</td>
      <td align="right">31,979 / 30,626</td>
      <td align="right">70.0</td><td align="right">63.4</td><td align="right">66.5</td>
      <td align="right">80.1</td><td align="right"><b>85.3</b></td><td align="right"><b>82.6</b></td>
      <td align="right">94.1</td><td align="right"><b>84.6</b></td><td align="right"><b>89.1</b></td>
    </tr>
    <tr>
      <td>GALBA2 (default)</td>
      <td align="right">32,333 / 30,747</td>
      <td align="right">70.4</td><td align="right">63.4</td><td align="right">66.7</td>
      <td align="right">80.8</td><td align="right">84.3</td><td align="right">82.5</td>
      <td align="right">94.7</td><td align="right">84.1</td><td align="right"><b>89.1</b></td>
    </tr>
    <tr>
      <td>GALBA2 + minisplice</td>
      <td align="right">32,172 / 30,642</td>
      <td align="right">70.2</td><td align="right"><b>63.5</b></td><td align="right">66.7</td>
      <td align="right">80.5</td><td align="right">84.1</td><td align="right">82.3</td>
      <td align="right">94.5</td><td align="right">83.9</td><td align="right">88.9</td>
    </tr>
    <tr>
      <td>BRAKER4 EP (reference)</td>
      <td align="right">34,834 / &mdash;</td>
      <td align="right"><b>77.0</b></td><td align="right">61.8</td><td align="right"><b>68.6</b></td>
      <td align="right"><b>83.2</b></td><td align="right">80.4</td><td align="right">81.8</td>
      <td align="right"><b>96.1</b></td><td align="right">80.4</td><td align="right">87.6</td>
    </tr>
  </tbody>
</table>

Sn = Sensitivity (% of reference features recovered). Pr = Precision (% of predicted features matching reference). F1 = harmonic mean of Sn and Pr (`2·Sn·Pr / (Sn+Pr)`). Higher is better. Bold marks the best value per metric column across all four pipelines.

**Reading the table.**

- **GALBA2 vs `galba.pl`** — GALBA2 matches the original Perl pipeline within measurement noise at every level: locus Sn/Pr 70.4/63.4 vs 70.0/63.4, exon Sn/Pr 80.8/84.3 vs 80.1/85.3, base Sn/Pr 94.7/84.1 vs 94.1/84.6. GALBA2 is marginally more sensitive (+0.4 locus Sn, +0.7 exon Sn, +0.6 base Sn); `galba.pl` is marginally more precise at the exon and base levels (+1.0 exon Pr, +0.5 base Pr). The two pipelines are interchangeable from an accuracy standpoint — GALBA2's reason for existing is the Snakemake-based execution model (multi-sample input, automatic resume, SLURM-native scheduling, containerised tools), not a change in prediction behaviour.
- **`+ minisplice`** — enabling CNN splice-site scoring (`use_minisplice = 1`, Yang et al., 2025) on this *A. thaliana* benchmark left locus-level accuracy essentially unchanged (Sn 70.2 / Pr 63.5 vs 70.4 / 63.4). For closely related protein evidence, minisplice is therefore off by default; it may still help on distant homologs or more repetitive genomes where miniprot's splice-site signal is weaker.
- **GALBA2 vs BRAKER4 EP** — GALBA2 has higher precision across all levels (locus 63.4 vs 61.8, exon 84.3 vs 80.4, base 84.1 vs 80.4); BRAKER4 EP has higher sensitivity (locus 77.0 vs 70.4) because ProtHint + GeneMark-EP+ cast a wider net, at the cost of more false positives. When closely related protein evidence is available, GALBA2 provides the more favourable balance.

**Where GALBA shines.** The *A. thaliana* genome (~121 Mb) is small. On larger genomes — which are common for many animal, plant, and fungal species — GALBA's miniprot-based approach scales much better than BRAKER2's ProtHint + GeneMark-EP+ pipeline. On genomes of 1 Gb and above, GALBA consistently outperforms BRAKER2 EP mode in both accuracy and runtime, because miniprot handles large, repeat-rich genomes more robustly than the Spaln/DIAMOND-based ProtHint alignment. If you are annotating a large genome with protein evidence only, GALBA2 is the recommended tool.

Keys to successful gene prediction
====================================

-   Use a high quality genome assembly. If you have a huge number of very short scaffolds, those will increase runtime but not prediction accuracy.

-   Use simple scaffold names in the genome file (e.g. `>contig1`). Complex headers can cause parsing issues. GALBA2 cuts each header at the first space and stops if a sequence name then occurs more than once. Lines starting with `;` before the first sequence (FASTA comments, e.g. a FAIR-bioHeaders metadata block) are dropped.

-   The genome should be soft-masked for repeats. Soft-masking (lowercase letters for repeats) leads to better results than hard-masking (replacing with `N`). If you leave the `genome_masked` column in `samples.csv` empty, GALBA2 will mask the genome itself — by default using RepeatModeler2 + RepeatMasker, or using Red (REpeat Detector; Girgis, 2015) when you set `masking_tool = red` in `config.ini`. Red is ~10x faster and ~90x smaller as a container (~13 MB vs ~1.2 GB) at the cost of no repeat-family classification; it is a good default when you do not need the classified repeat library.

-   Always check gene prediction results before further usage. You can use a genome browser for visual inspection of gene models in context with protein alignments.

Protein database preparation
=============================

GALBA2 requires protein sequences from **closely related species** — this is different from BRAKER, which uses large OrthoDB partitions with distant homologs. GALBA relies on miniprot to produce high-quality spliced alignments, which works best with closely related proteins that share high sequence identity with the target genome.

**Recommended protein sources:**

-   Annotated proteomes from **4 or more closely related species** (e.g. from the same family or order). The more species, the better the coverage, but all should be reasonably close relatives.
-   Each protein must have a **unique identifier** in the FASTA header. If you combine proteomes from multiple species, ensure there are no duplicate IDs.
-   **Do NOT use large OrthoDB partitions** (e.g. all of Viridiplantae or Metazoa). These contain proteins from very distant species that produce poor miniprot alignments and lead to unreliable training genes. For such cases, use [BRAKER4](https://github.com/Gaius-Augustus/BRAKER4) instead, which uses ProtHint/GeneMark and handles distant homologs.

**Example:** To annotate a new grass species, combine the proteomes of *Oryza sativa*, *Zea mays*, *Sorghum bicolor*, and *Brachypodium distachyon* into a single FASTA file:

```bash
cat rice_proteins.fa maize_proteins.fa sorghum_proteins.fa brachy_proteins.fa > close_relatives.fa
```

Then specify it in `samples.csv`:

```csv
sample_name,genome,genome_masked,protein_fasta,busco_lineage,reference_gtf
my_grass,genome.fa,,close_relatives.fa,poales_odb12,
```

You can also provide multiple files colon-separated:

```csv
protein_fasta
rice_proteins.fa:maize_proteins.fa:sorghum_proteins.fa
```

Decompressing is optional: gzipped files (`close_relatives.fa.gz`) also work, GALBA2 decompresses them before miniprot and the DIAMOND filter.

Installation
============

**Platform requirement:** GALBA2 requires **Linux on x86_64 (amd64)**. It relies on GNU coreutils (`readlink -f`), GNU grep (`grep -P`), and Singularity/Apptainer, and the containers it pulls are built for linux/amd64. On Windows, use WSL2 on an x86_64 machine. Apple Silicon Macs (M1 to M4) cannot run GALBA2, also not in a Linux VM, because such a VM runs arm64 Linux; use an x86_64 Linux server, cluster or cloud instance.

GALBA2 requires two things on your system: Snakemake and Singularity. All bioinformatics tools (miniprot, miniprothint, AUGUSTUS, DIAMOND, etc.) run inside the container. You do not need to install them.

Snakemake
---------

We recommend [pixi](https://pixi.sh). The repository ships a `pixi.toml` and a `pixi.lock`, so everyone gets the same versions of Snakemake, the SLURM executor plugin, and pandas. pixi is a single binary and needs no root access, so it also works on HPC login nodes.

```
curl -fsSL https://pixi.sh/install.sh | bash   # once; or: conda install -c conda-forge pixi
cd /path/to/GALBA2
pixi install
pixi shell                                     # activates the environment
```

`pixi shell` puts `snakemake` on your `PATH`. Alternatively, prefix single commands with `pixi run --manifest-path /path/to/GALBA2/pixi.toml`.

If you prefer pip, `requirements.txt` carries the same pins:

```
python3 -m venv snakemake_env
source snakemake_env/bin/activate
pip install -r requirements.txt
```

GALBA2 supports SLURM as its HPC executor. The Snakemake SLURM executor plugin (`snakemake-executor-plugin-slurm==2.6.0`) is part of both the pixi environment and `requirements.txt`. Other schedulers (SGE, PBS, LSF) are not supported — if your cluster uses a different scheduler, run without `--executor slurm` and submit the Snakemake process itself as a single job, letting it execute rules locally within that allocation.

### Unit tests

The unit tests in `tests/` need pytest, intervaltree, biopython, and matplotlib on the host. The pixi `test` environment has them:

```
pixi run test
```

Singularity
-----------

Singularity (or Apptainer, its open-source successor) must be installed on your system. On most HPC clusters, it is already available as a module:

```
module load singularity
```

GALBA2 will automatically pull the container image and convert it to a Singularity image on the first run.

**Container image:**

| Container | Image | Size | Used for |
| --- | --- | --- | --- |
| GALBA2 tools | `katharinahoff/galba2-tools:latest` | 112 MB | miniprot, miniprot_boundary_scorer, miniprothint, compleasm, matplotlib, BioPython — protein alignment, hint generation, completeness assessment, report plots |
| AUGUSTUS | `gaiusaugustus/galba2-augustus:3.6.0` | 160 MB (compressed) | AUGUSTUS 3.6.0, etraining, DIAMOND 2.1.13, cdbfasta, all Perl training/prediction scripts, Biopython, intervaltree — training, prediction, postprocessing, gene support summary. Built from `dockerfiles/Dockerfile.augustus` (bioconda has no AUGUSTUS 3.6.0) |
| AGAT | `quay.io/biocontainers/agat:1.4.1--pl5321hdfd78af_0` | 370 MB | GTF-to-GFF3 conversion |
| TE Tools | `dfam/tetools:2.01` | 1.2 GB | RepeatModeler2 + RepeatMasker + TRF (only when `masking_tool = repeatmasker`) |
| Red | `quay.io/biocontainers/red:2018.09.10` | 13 MB | Fast repeat detection (only when `masking_tool = red`) |
| BUSCO | `ezlabgva/busco:v6.0.0_cv1` | 801 MB | BUSCO completeness assessment (optional) |
| pybarrnap | `quay.io/biocontainers/pybarrnap:0.5.1--pyhdfd78af_0` | 115 MB | rRNA prediction (only when `run_ncrna = 1`) |
| tRNAscan-SE | `quay.io/biocontainers/trnascan-se:2.0.12--pl5321h031d066_0` | 32 MB | tRNA prediction (only when `run_ncrna = 1`) |
| Infernal | `quay.io/biocontainers/infernal:1.1.5--pl5321h031d066_2` | 28 MB | Rfam scan for snoRNA/snRNA/miRNA (only when `run_ncrna = 1`) |
| OMArk | `quay.io/biocontainers/omark:0.4.1--pyh7e72e81_0` | 455 MB | OMArk proteome quality assessment (optional, only when `run_omark = 1`) |
| gffcompare | `quay.io/biocontainers/gffcompare:0.12.10--h9948957_0` | 11 MB | Evaluation against a reference annotation (optional) |
| FANTASIA-Lite | `oras://ghcr.io/cbbio/fantasia-lite:sha-a36aed33328658c50a037e947c0c6bcb377996c8` | 6.5 GB | Functional GO annotation via ProtT5 embeddings (optional; GPU, or CPU with `device = cpu`). The Apptainer SIF published by [FANTASIA-Lite](https://github.com/CBBIO/FANTASIA-Lite) (1.2.0 plus the FAISS lookup backend, commit a36aed3); pulled once by hand, not by Snakemake (see [FANTASIA-Lite setup](#fantasia-lite-setup)) |

A standard GALBA2 run (no masking, no BUSCO) pulls only the GALBA2 tools + AUGUSTUS + AGAT containers: **~730 MB** total.

**Singularity bind paths:** Singularity containers can only see directories that are explicitly bound. GALBA2 passes `--singularity-args "-B /home"` by default. If your data resides outside `/home` (e.g. in `/scratch`, `/data`, or `/gpfs`), you must add those paths:

```
--singularity-args "-B /home -B /scratch -B /data"
```

**Node-local scratch (`[paths] tmp_dir`):** Several rules write thousands of small files (AUGUSTUS prediction and optimization, BUSCO, compleasm) or many intermediates (FANTASIA-Lite chunks). On network file systems with slow small-file writes this can dominate the runtime. These rules therefore work in a private directory on the node-local disk, copy only the files GALBA2 keeps to `output/<sample>/`, and remove the scratch directory when the job ends, also on failure.

- The scratch root is `[paths] tmp_dir` in `config.ini` (or the environment variable `GALBA2_TMP_DIR`). Empty (the default) means each job's `$TMPDIR`, else `/tmp`.
- Before it starts, each job checks the free space under the root (see the table). With less free space, or when the root is not writable, the job works in `output/<sample>/` as GALBA2 did before and writes a line starting with `WARNING: working in` to its log. A job that got scratch logs `scratch directory: <path>`.
- Singularity binds `/tmp` and `$HOME` by default. Any other `tmp_dir` is added to `SINGULARITY_BIND`/`APPTAINER_BIND` automatically. The path must exist on every compute node.
- Check the node-local space of a partition with `srun -p <partition> -N1 -n1 df -h /tmp`. Several jobs can share a node, and the free-space check runs when each job starts.

G = genome FASTA, H = hints file. NEED is the free space a job requires, in GB, rounded up, including 5 GB headroom.

| Rule | On scratch | Copied back | NEED |
|---|---|---|---|
| `run_augustus_hints` | genome split, per-chunk hints, job scripts and GFFs | job list, joined predictions | 3 x (G + H) + 5 |
| `optimize_augustus` | `optimize_augustus.pl` buckets | nothing (parameters live in the AUGUSTUS config) | 20 |
| `busco_genome`, `busco_proteins` | BUSCO run dir | `short_summary*.txt` | 20 / 10 |
| `run_compleasm` | compleasm work dir | `summary.txt` | 5 x G + 5 |
| `fantasia_annotate` | FANTASIA-Lite chunk dirs | nothing | 10 |

**`TMPDIR`:** With `[paths] tmp_dir` empty, each job uses its `$TMPDIR` as the scratch root; Snakemake sets it from the `tmpdir` resource. Many SLURM clusters set `TMPDIR=/local/scratch/$USER` (or similar) per allocation. If that path is not writable inside the Singularity container, the jobs still run but work in `output/<sample>/` (look for the `WARNING: working in` line), and `TMPDIR` is pointed to that directory for tools that write their own temporary files, such as GNU `sort` (`WARNING: TMPDIR=... is not writable`). Either set `[paths] tmp_dir` to a node-local path that exists on every node (GALBA2 binds it into the containers), or set the default `tmpdir` resource in your SLURM profile and add the same path to `--singularity-args`:

```yaml
# profiles/slurm/config.yaml
default-resources:
  tmpdir: "/path/you/can/write"   # e.g. /scratch/$USER/tmp
```

```
--singularity-args "-B /home -B /scratch -B /path/you/can/write"
```

The commented `default-resources` block in [profiles/slurm/config.yaml](profiles/slurm/config.yaml) shows the exact shape.

Running GALBA2
===============

Preparing input files
---------------------

GALBA2 requires two configuration files in your working directory: `samples.csv` and `config.ini`.

### samples.csv

This CSV file defines your input samples. Each row is one genome to annotate.

```csv
sample_name,genome,genome_masked,protein_fasta,busco_lineage,reference_gtf
```

**Columns:**

| Column | Required | Description |
|--------|----------|-------------|
| `sample_name` | yes | Unique identifier. Output goes to `output/{sample_name}/`. |
| `genome` | yes | Path to genome FASTA file. |
| `genome_masked` | no | Path to soft-masked genome. If empty, the unmasked genome is used directly. |
| `protein_fasta` | **yes** | Protein sequences in FASTA format, plain or gzipped (`.gz`). Multiple files can be colon-separated. We recommend OrthoDB. |
| `busco_lineage` | **yes** | BUSCO lineage for QC (e.g. `eukaryota_odb12`, `arthropoda_odb12`). |
| `reference_gtf` | no | Reference annotation for gffcompare evaluation. Optional. |
| `ena_locus_tag_prefix` | no | Turns on the ENA GFF3 export (see [ENA GFF3 export](#ena-gff3-export-for-decoupled-annotation-submission)). The locus_tag prefix registered with ENA: 3-12 upper-case letters or digits, starting with a letter. |
| `ena_taxid` | no | NCBI taxonomy ID of the species, written as `##species` in the ENA GFF3. |
| `ena_seqid_map` | no | Tab-separated file without header: GALBA2 sequence name, tab, ENA sequence name or accession. Needed when the assembly was submitted to ENA under other names, or when a sequence name contains a `.` that is not a version suffix. GALBA2 sequence names are the first word of the FASTA headers. |
| `ena_assembly_report` | no | NCBI assembly report of the assembly submitted to ENA (`GCA_*_assembly_report.txt`, from the NCBI Assembly FTP directory). Sequences are written under their GenBank accessions (unless `ena_seqid_map` names them), every annotated sequence must be in the assembly under one of its names, and its length must equal the registered length. The GCA accession goes into `galba.ena.report.txt`. |

The four `ena_*` columns are optional and can be appended after `reference_gtf` in the header.

**Example: annotating two genomes in one run**

```csv
sample_name,genome,genome_masked,protein_fasta,busco_lineage,reference_gtf
fly,fly_genome.fa,,orthodb_arthropoda.fa,arthropoda_odb12,
plant,plant_genome.fa,plant_masked.fa,orthodb_viridiplantae.fa,viridiplantae_odb12,reference.gtf
```

You can also combine multiple protein sources by colon-separating them:

```csv
sample_name,genome,genome_masked,protein_fasta,busco_lineage,reference_gtf
my_species,genome.fa,,orthodb.fa:close_relative.fa,eukaryota_odb12,
```

### config.ini

This file contains pipeline parameters. Place it in the same directory as your `samples.csv`.

```ini
[paths]
samples_file = samples.csv
augustus_config_path = augustus_config
; tmp_dir = /path/on/every/node                        # optional node-local scratch root, see "Node-local scratch" above
; busco_download_path = shared_data/busco_downloads      # optional, see "Pre-downloading BUSCO data" below
; compleasm_download_path = shared_data/busco_downloads/lineages  # optional, defaults to {busco_download_path}/lineages

[containers]
galba_tools_image = docker://katharinahoff/galba2-tools:v0.5.0    # miniprot, miniprothint, compleasm
augustus_image = docker://gaiusaugustus/galba2-augustus:3.6.0  # AUGUSTUS 3.6.0, DIAMOND

[PARAMS]
skip_optimize_augustus = 0          # set to 1 to skip AUGUSTUS optimization (saves time)
disable_diamond_filter = 0         # set to 1 to skip DIAMOND filtering of predictions
skip_busco = 0                     # set to 1 to skip the BUSCO pipeline
run_omark = 0                      # set to 1 to run OMArk (requires LUCA.h5 database)
run_ncrna = 0                      # set to 1 to annotate ncRNAs (rRNA, tRNA, snoRNA, miRNA)
cmscan_chunk_size = 250000000      # Infernal cmscan: target bp per parallel job; smaller genomes run in one job (run_ncrna = 1)
cmscan_max_chunks = 50             # Infernal cmscan: at most this many parallel jobs per sample (run_ncrna = 1)
translation_table = 1              # only table 1 (standard code) is currently supported
ena_locus_tag_start = 10           # ENA export: number of the first locus tag
ena_locus_tag_step = 10            # ENA export: step between locus tag numbers
ena_locus_tag_digits = 0           # ENA export: digits of the locus tag number (0 = as many as needed, at least 6)
allow_hinted_splicesites = gcag,atac # non-canonical splice sites for AUGUSTUS
augustus_chunksize = 3000000        # genome chunk size (bp) for parallel AUGUSTUS prediction
augustus_overlap = 500000           # overlap (bp) between adjacent AUGUSTUS chunks
no_cleanup = 0                     # set to 1 to keep all intermediate files (debugging only)
addon = 0                          # set to 1 to add ncRNA, FANTASIA, ENA export and report to finished runs; nothing else runs
use_dev_shm = 0                    # set to 1 to use /dev/shm as scratch for masking and AUGUSTUS

[OMARK]
# omamer_db = /path/to/LUCA.h5      # OMAmer database for OMArk (used only when run_omark = 1)

[SLURM_ARGS]
cpus_per_task = 48
mem_of_node = 120000                # memory in MB
max_runtime = 4320                  # runtime in minutes (72 hours)
```

A ready-to-use template with all keys and per-option comments is shipped as [`config.ini.example`](config.ini.example). Copy it to your working directory and rename it:

```bash
cp /path/to/GALBA2/config.ini.example config.ini
```

Then edit the values as needed. The template keeps all comments on separate lines for compatibility with strict INI parsers; GALBA2 itself also accepts inline comments (`key = value  # comment`).

Every value in `[PARAMS]` and `[SLURM_ARGS]` can also be overridden via an environment variable named `GALBA2_<KEY_UPPER>`, e.g. `GALBA2_MAX_RUNTIME=240` or `GALBA2_SKIP_OPTIMIZE_AUGUSTUS=1`. Environment variables win over the file. The path of the file itself can be overridden with `GALBA2_CONFIG=/path/to/another.ini`.

Running locally
---------------

For running GALBA2 on a local workstation or a single compute node:

```
snakemake --cores 8 --use-singularity \
    --singularity-prefix .singularity_cache \
    --singularity-args "-B /home"
```

Adjust `--cores` to the number of CPU cores available.

Running on an HPC cluster with SLURM
--------------------------------------

For running on a SLURM-managed cluster:

```
snakemake \
    --executor slurm \
    --default-resources slurm_partition=batch mem_mb=120000 \
    --cores 48 \
    --jobs 48 \
    --use-singularity \
    --singularity-prefix .singularity_cache \
    --singularity-args "-B /home -B /scratch"
```

We recommend running the Snakemake master process in a `screen` or `tmux` session, or submitting it as a long-running SLURM job.

**Clusters where this does not work (single-allocation mode):** `--executor slurm` needs a place from which Snakemake can call `sbatch` for days. Some clusters forbid long-running processes on the login node, and on some of them compute nodes cannot submit jobs either (`sbatch` fails inside a job, for example with `sbatch: error: fetch_config: DNS SRV lookup failed`, or no job ever appears in the queue). In that case, run the whole pipeline inside one SLURM job, without `--executor slurm`. Snakemake then runs every rule on the cores of that one node:

```bash
#!/bin/bash
#SBATCH --job-name=galba2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=120G
#SBATCH --time=3-00:00:00

cd /path/to/your/run_directory        # contains config.ini and samples.csv
snakemake \
    --snakefile /path/to/GALBA2/Snakefile \
    --cores "$SLURM_CPUS_PER_TASK" \
    --use-singularity \
    --singularity-prefix .singularity_cache \
    --singularity-args "-B /home -B /scratch" \
    --rerun-incomplete
```

Set `[SLURM_ARGS] cpus_per_task` and `mem_of_node` in `config.ini` to the values of the allocation. If Singularity/Apptainer exists only on the compute nodes, this is also the mode to use. A job that hits the time limit can be resubmitted with the same script; finished rules are not repeated. With several samples, all of them share the one node, so submit one such job per sample (separate run directories) if you want them to run side by side.

Description of selected configuration options
----------------------------------------------

| Option | Default | Description |
|--------|---------|-------------|
| `skip_optimize_augustus` | 0 | Skip `optimize_augustus.pl`. Saves hours on large genomes. **Do not enable for production runs** — optimization improves accuracy. |
| `disable_diamond_filter` | 0 | Skip DIAMOND filtering of AUGUSTUS predictions against input proteins. The filter removes gene predictions that have no sequence similarity match in the protein database. Disabling produces more genes but also more false positives. |
| `skip_busco` | 0 | Skip the BUSCO completeness assessment (slow). compleasm still runs. |
| `run_omark` | 0 | Run OMArk proteome quality assessment. Requires the LUCA.h5 OMAmer database (~8.8 GB). Download with `bash scripts/download_data.sh --omark`. Set the database path via `[OMARK] omamer_db = /path/to/LUCA.h5` in `config.ini` (or the `GALBA2_OMAMER_DB` environment variable). If unset, GALBA2 auto-discovers LUCA.h5 in `shared_data/` or sibling BRAKER4/BRAKER-as-snakemake repos. |
| `masking_tool` | repeatmasker | Repeat masking tool: `repeatmasker` (RepeatModeler2 + RepeatMasker, thorough but slow) or `red` (Red repeat detector, much faster). Only used when `genome_masked` column is empty. `run_masking` uses the RepeatModeler/RepeatMasker/FamDB setup of the container: it unsets `FAMDB_DIR`, `RMBLAST_DIR` and the other `*_DIR` variables and the Python paths that Singularity passes in from the host, and checks `famdb.py info` before RepeatModeler starts. Otherwise a RepeatMasker module or conda environment on the host could make RepeatClassifier stop at the very end with "Could not determine FamDB version" and no `-families.fa` (BRAKER4 #101); the output of `famdb.py info` is in `logs/<sample>/masking/masking.log`. |
| `use_minisplice` | 0 | Use minisplice CNN splice site scores to improve miniprot alignment. Requires miniprot >= 0.14 and a pre-trained minisplice model (see [minisplice](https://github.com/lh3/minisplice)). Experimental. |
| `run_ncrna` | 0 | Annotate non-coding RNAs: rRNA (pybarrnap), tRNA (tRNAscan-SE), snoRNA/snRNA/miRNA (Infernal + Rfam). Requires Rfam database (~315 MB, downloaded by `scripts/download_data.sh`). |
| `cmscan_chunk_size`, `cmscan_max_chunks` | 250000000, 50 | Infernal cmscan is the slowest ncRNA step, and on repeat-rich genomes it is very slow: on the human genome it searches about 37 Mb per hour on 48 cores, because the Alu copies of 7SL RNA pass the filters of the Rfam family Metazoa_SRP, so one job over the whole genome would need about 90 hours. GALBA2 therefore runs one `run_cmscan` job per chunk of whole sequences, so the chunks run on several nodes at once. The number of chunks is the size of the genome file divided by `cmscan_chunk_size`, rounded up, at most `cmscan_max_chunks`; a genome up to `cmscan_chunk_size` bp is searched in one job (the human genome gives 13 chunks). Sequences are never cut, and `logs/<sample>/ncrna/cmscan_chunks.log` warns when one sequence is longer than four times `cmscan_chunk_size`. cmscan searches every sequence on its own, so the merged `ncrna/infernal.tblout` has the same hits as one search over the whole genome. Environment variables `GALBA2_CMSCAN_CHUNK_SIZE`, `GALBA2_CMSCAN_MAX_CHUNKS`; they also apply in add-on mode. |
| `run_fantasia` | 0 | Run FANTASIA-Lite functional GO annotation. Requires a pre-staged container, ProtT5 cache, and V1 lookup bundle, and by default an NVIDIA GPU (`device = gpu`, validated on an A100). Without a GPU, set `device = cpu` in `[fantasia]` (or `GALBA2_FANTASIA_DEVICE=cpu`): `fantasia_annotate` then runs `fantasia_pipeline.py --device cpu` without `--nv`, on the `[fantasia]` partition with `cpus_per_task` threads and no GPU request, and `fantasia_gpu_check` does not run; this is much slower, so point `partition` at a CPU partition and allow a longer `max_runtime`. Set `sif`, `hf_cache_dir`, and `lookup_dir` in the `[fantasia]` section of `config.ini`; see [FANTASIA-Lite setup](#fantasia-lite-setup). `run.log`, `run_metadata.yaml` and `model_provenance.yaml` of FANTASIA-Lite are written to `output/<sample>/fantasia/`; the two YAML files are also copied to `results/quality_control/fantasia/`. |
| `translation_table` | 1 | NCBI genetic code table. **Currently only table 1 (standard code) is supported** because miniprot does not support alternative genetic codes. Support for additional tables is planned for a future release. |
| `ena_locus_tag_start`, `ena_locus_tag_step`, `ena_locus_tag_digits` | 10, 10, 0 | Numbering of the locus tags in the ENA GFF3 export (samples with `ena_locus_tag_prefix`). Genes are numbered in genome order from `ena_locus_tag_start` in steps of `ena_locus_tag_step`, zero-padded to `ena_locus_tag_digits` digits (`0` = as many as needed, at least 6). The defaults give `PREFIX_000010`, `PREFIX_000020`, ...; a step of 10 leaves room for genes added later. `1`, `1`, `5` give `PREFIX_00001`, `PREFIX_00002`, ... The export stops if the numbers do not fit into the given digits. Environment variables `GALBA2_ENA_LOCUS_TAG_START`, `GALBA2_ENA_LOCUS_TAG_STEP`, `GALBA2_ENA_LOCUS_TAG_DIGITS`. |
| `no_cleanup` | 0 | Keep all intermediate files. Useful for debugging. |
| `addon` | 0 | Add-on run on finished samples: adds ncRNA annotation, FANTASIA-Lite, the ENA export, `gene_support.tsv` and a new report to the gene set in `results/`. The rules of masking, miniprot, AUGUSTUS and QC are not loaded. See [Add-on mode for finished runs](#add-on-mode-for-finished-runs). |
| `use_dev_shm` | 0 | Use `/dev/shm` (shared memory) instead of the node-local disk as the scratch root of `run_masking`, `optimize_augustus` and `run_augustus_hints`. With `use_dev_shm = 0`, `run_masking` and `run_red_masking` work in `[paths] tmp_dir` when it is set and in `/tmp` otherwise; RepeatModeler2 can need tens of GB there for a large genome, and the free space is written to `logs/<sample>/masking/masking.log`. All other rules use `[paths] tmp_dir` (see "Node-local scratch" above). If `/dev/shm` has too little free space, `optimize_augustus` and `run_augustus_hints` work in `output/<sample>/` instead. |

### Add-on mode for finished runs

With `addon = 1` (or `GALBA2_ADDON=1`) GALBA2 runs on samples that are already finished. The gene set in `output/{sample}/results/` stays as it is, and only these steps run:

-   ncRNA annotation, with `run_ncrna = 1`
-   FANTASIA-Lite, with `enable = 1` in `[fantasia]`
-   the GFF3 export for ENA, for samples with `ena_locus_tag_prefix` in `samples.csv`
-   `gene_support.tsv`, which runs made up to 0.7.0-beta do not have
-   the report, with the plots in `results/quality_control/`

Use it for runs that were made without these steps, or made before a fix in one of them. A plain Snakemake call in the directory of a finished run does not do this. The intermediate files are gone, so Snakemake either finds nothing to do or starts the sample again from the miniprot alignment, AUGUSTUS training and prediction included.

In add-on mode the Snakefile does not load the rule files of repeat masking, miniprot, AUGUSTUS training and prediction, postprocessing and QC. These steps cannot start, whatever has changed since the run was made (rules, container images, parameters). If a file that an add-on step needs is missing, the run stops with an error.

Call Snakemake in the directory of the finished run, with the `config.ini` and `samples.csv` of that run. Add the `ena_*` columns to `samples.csv` if you want the ENA export. All samples in `samples.csv` must be finished (`results/.done`); take the others out for this call.

```
GALBA2_ADDON=1 GALBA2_RUN_NCRNA=1 GALBA2_RUN_FANTASIA=1 \
    snakemake --snakefile /path/to/GALBA2/Snakefile --cores 48 --use-singularity -n
```

Look at the job list of the dry run before the real call. It contains `addon_restore_gene_set`, `addon_collect`, `gene_support_summary`, the rules of the steps you switched on, and the rules that prepare the genome. `gene_support_summary` runs in the AUGUSTUS image because that image has the Python module it needs. It does not call AUGUSTUS.

Taken from `results/` without change: `galba.gtf.gz`, `galba.gff3.gz`, `galba.aa.gz`, `galba.codingseq.gz`, `hintsfile.gff.gz`, the QC summaries, the training summary, and `genome_masked.fa.gz` if GALBA2 masked the genome itself. The genome named in `samples.csv` must still be at its path, because its headers are cleaned again for the ENA export and, with `genome_masked`, for the ncRNA tools.

New files replace older versions of the same files in `results/`. Nothing else is removed there. `gene_support.tsv` is computed from `galba.gtf.gz` and `hintsfile.gff.gz`. `software_versions.tsv` keeps the versions of the gene prediction, gets the versions of the programs that ran again, and a line `GALBA2 add-on run` with the version of the add-on call.

The methods text of the report is counted from intermediate files. In a cleaned directory the text about the gene prediction is copied from the existing `galba_report.html`, and so is the text of every later step that did not run again. The last sentence of the methods text names the add-on run and its version. The report of the finished run is kept as `results/quality_control/galba_report.before_addon.html`.

A run directory made with `no_cleanup = 1` keeps all its files after the add-on run. In a cleaned directory the files of the add-on run outside `results/` are removed again, unless `no_cleanup = 1` is set.

Runs of older GALBA2 versions can be used. The file names in `results/` are the same since 0.3.0-beta. Runs of 0.1.0-beta and 0.2.0-beta have no `results/genome_masked.fa.gz`; if GALBA2 masked their genome, name a genome in the `genome_masked` column of `samples.csv` for the ncRNA annotation (pybarrnap, tRNAscan-SE and Infernal give the same output with and without soft-masking). In runs up to 0.6.0-beta the rRNA genes come from barrnap; with `run_ncrna = 1` pybarrnap predicts them again, and the version and the citation of barrnap are taken out of `software_versions.tsv` and the report. The gene set is not touched, so fixes of the gene prediction that came after the old version are not in it. They need a new run.

The target of the mode is `output/{sample}/results/.addon_done`. A second call with the same GALBA2 version and the same settings does nothing for samples that have it. After an update of GALBA2 or a changed setting, Snakemake runs the add-on steps again (and only those); `--rerun-triggers mtime` avoids this. Delete the file to run the add-on steps of a sample again. Keep `addon = 1` for every later call in such a directory. Without it Snakemake either finds nothing to do or starts the sample again.

### FANTASIA-Lite setup

Needed only with `[fantasia] enable = 1`. GALBA2 uses the same image and data as BRAKER4 (0.8.5-beta and later), so a copy staged for BRAKER4 can be reused.

1.  **Pull the FANTASIA-Lite container** (6.5 GB, the Apptainer image that FANTASIA-Lite publishes on GHCR; Singularity >= 3.x and Apptainer pull `oras://` URIs). It is *not* downloaded by Snakemake:

    ```bash
    singularity pull fantasia_lite.sif \
        oras://ghcr.io/cbbio/fantasia-lite:sha-a36aed33328658c50a037e947c0c6bcb377996c8
    echo "4b92c9c3859d9407e862088f4f524669f772b5a3f6aabb38af4158e56f6b1545  fantasia_lite.sif" | sha256sum -c -
    ```

    Images older than FANTASIA-Lite 1.1 (code under `/opt/fantasia-lite/`, such as `katharinahoff/fantasia_for_brain:lite.v1.0.0`, which GALBA2 used up to 0.7.0-beta) are refused by `fantasia_annotate` with a message naming the image to pull.

2.  **Pre-cache the ProtT5 weights** (~5 GB). FANTASIA-Lite runs offline (`HF_HUB_OFFLINE=1`) and loads the ProtT5 revision pinned in the image (`973be27c52ee6474de9c945952a8008aeb2a1a73` in commit a36aed3), so exactly that snapshot must be in the cache:

    ```bash
    HF=/path/to/huggingface_cache
    singularity exec --cleanenv -B "$HF" fantasia_lite.sif \
        env HF_HOME="$HF" /opt/fantasia/venv/bin/python -c \
        "from transformers import T5Tokenizer, T5EncoderModel; \
         r = '973be27c52ee6474de9c945952a8008aeb2a1a73'; \
         T5Tokenizer.from_pretrained('Rostlab/prot_t5_xl_uniref50', revision=r); \
         T5EncoderModel.from_pretrained('Rostlab/prot_t5_xl_uniref50', revision=r)"
    ```

    `hf_cache_dir` may be this `HF_HOME` directory (models under `hub/`) or the `hub/` directory itself. A cache staged for GALBA2 0.7.0-beta or earlier usually already holds this revision (it was `main` of the model repository); `fantasia_annotate` checks for `models--Rostlab--prot_t5_xl_uniref50/snapshots/<revision>/` before it starts.

3.  **Download the lookup bundle** (~1.8 GB, FANTASIA-Lite V1 lookup bundle 1.0.1, Zenodo record 21485626, concept DOI [10.5281/zenodo.19742925](https://doi.org/10.5281/zenodo.19742925)). The container does not bundle the lookup data; it is bind-mounted read-only at runtime:

    ```bash
    mkdir -p /path/to/fantasia_v1_lookup && cd /path/to/fantasia_v1_lookup
    for f in lookup_table.npz annotations.json accessions.json; do
        wget "https://zenodo.org/records/21485626/files/$f"
    done
    md5sum -c - <<'MD5'
    7ca1ec067808aecde036aa628eb34b5b  lookup_table.npz
    63bf7f93b39f3041366048e17b33a3e7  annotations.json
    f8e93af95f07f7a2c197eeaae82887cc  accessions.json
    MD5
    ```

    A bundle extracted from Zenodo record 17720428 (GALBA2 0.7.0-beta and earlier) has the same three files; if the `md5sum -c` above passes in that directory, it needs no new download.

GALBA2 checks at config-parse time that `sif`, `hf_cache_dir` and `lookup_dir` exist, and `fantasia_annotate` checks the image version and the ProtT5 snapshot before ProtT5 starts.

### Downloading shared databases

GALBA2 ships a helper script to download shared databases:

```bash
# Download compleasm/BUSCO lineage cache directories
bash scripts/download_data.sh

# Also download the OMAmer database for OMArk
bash scripts/download_data.sh --omark

# Use a custom location (shared with BRAKER4 or other pipelines)
bash scripts/download_data.sh --shared-data /data/shared_databases
```

The script auto-discovers existing shared_data directories in sibling BRAKER4 or BRAKER-as-snakemake repositories to avoid redundant downloads.

### Pre-downloading BUSCO and compleasm data (offline / firewalled clusters)

By default, both BUSCO and compleasm download their lineage datasets and a `file_versions.tsv` manifest from `https://busco-data*.ezlab.org/` on the fly. On clusters without outbound internet access — or when the ezlab mirror is temporarily unreachable — this causes the pipeline to fail with messages like:

```
ERROR: Cannot reach https://busco-data2.ezlab.org/v5/data/file_versions.tsv
ERROR: BUSCO analysis failed!
```

GALBA2 uses lineage data from the ezlab mirror in two places — `busco` (at `busco_download_path`) and `compleasm` (at `compleasm_download_path`). Both must see the lineage on disk for a fully offline run. To avoid downloading the same data twice, GALBA2 defaults `compleasm_download_path` to `{busco_download_path}/lineages/` so that a single extracted tarball serves both tools.

GALBA2 detects pre-downloaded data automatically:

- If `{busco_download_path}/lineages/{busco_lineage}/dataset.cfg` exists, the BUSCO rules add `--offline` and skip the `file_versions.tsv` check. The `dataset.cfg` test matters — it tells a full BUSCO lineage apart from a compleasm-only download, which stores fewer files in the same location.
- If `{compleasm_download_path}/{busco_lineage}/` exists, compleasm reuses it via `-L` without contacting the mirror.

Each rule logs which path it took at the top of its log file.

**How to pre-download the data:**

1. Pick one shared directory for BUSCO and point `config.ini` at it in the `[paths]` section:

    ```ini
    busco_download_path = /data/shared/busco_downloads
    # compleasm_download_path  defaults to /data/shared/busco_downloads/lineages
    ```

    If unset, GALBA2 uses `<repo>/shared_data/busco_downloads/` and `<repo>/shared_data/busco_downloads/lineages/`.

2. On a machine with internet access, populate the cache once per lineage. Either let `busco` do it for you (recommended — it lays out the directory exactly the way both tools expect):

    ```bash
    busco --download fungi_odb12      --download_path /data/shared/busco_downloads
    busco --download eukaryota_odb12  --download_path /data/shared/busco_downloads
    # …repeat for every lineage in your samples.csv
    ```

    Or fetch the tarball with `wget`/`curl` and unpack it into the `lineages/` subdirectory:

    ```bash
    mkdir -p /data/shared/busco_downloads/lineages
    cd /data/shared/busco_downloads/lineages
    wget https://busco-data.ezlab.org/v5/data/lineages/fungi_odb12.2024-11-14.tar.gz
    tar -xzf fungi_odb12.2024-11-14.tar.gz
    # The extracted directory must be named exactly "fungi_odb12" (no date suffix).
    ```

3. The resulting layout serves both tools from the same files:

    ```text
    /data/shared/busco_downloads/
    └── lineages/                    <-- compleasm reads from here (-L)
        ├── fungi_odb12/             <-- BUSCO reads from here (--offline)
        │   ├── dataset.cfg
        │   ├── hmms/
        │   └── …
        └── eukaryota_odb12/
            └── …
    ```

4. Run GALBA2 as usual. If a lineage is missing, GALBA2 falls back to the normal online download — so this is safe to enable on internet-connected machines too, and new lineages added later will just be fetched on first use.

If you prefer to keep the two caches separate (e.g. an existing compleasm cache you do not want to move), set `compleasm_download_path` explicitly in `[paths]` and populate it independently — compleasm uses a flat layout (`{compleasm_download_path}/{lineage}/`, no `lineages/` subdirectory).

Output of GALBA2
=================

GALBA2 collects all important output files in `output/{sample}/results/`:

| File | Description |
|------|-------------|
| `galba.gtf.gz` | Gene predictions in GTF format |
| `galba.gff3.gz` | Gene predictions in GFF3 format |
| `galba.aa.gz` | Predicted protein sequences |
| `galba.codingseq.gz` | Predicted coding sequences |
| `galba_with_ncRNA.gff3.gz` | Gene predictions + ncRNA annotations (only when `run_ncrna = 1`) |
| `galba.go.gff3.gz` | GO-term decorated GFF3 (only when `run_fantasia = 1`) |
| `hintsfile.gff.gz` | Protein-derived hints used for prediction |
| `gene_support.tsv` | Per transcript: introns and exons supported by protein hints (miniprothint, compleasm); RNA-Seq columns are NA, as GALBA2 has no RNA-Seq hints |
| `galba_report.html` | Pipeline report with statistics |
| `galba_citations.bib` | BibTeX citations for tools used |
| `software_versions.tsv` | Versions of all tools used |
| `ena/` | ENA GFF3 export (only if `ena_locus_tag_prefix` is set): `galba.ena.gff3` for the Webin-CLI manifest (uncompressed), `galba.ena.ids.tsv` (GALBA2 gene/transcript ID to locus_tag), `galba.ena.report.txt` (counts, and every feature left out or changed, with the reason) |
| `quality_control/` | BUSCO/compleasm completeness, gene set statistics, training summary |

### ENA GFF3 export for decoupled annotation submission

If `ena_locus_tag_prefix` is set for a sample in `samples.csv`, the `export_ena_gff3` rule converts the final GFF3 (`galba_with_ncRNA.gff3` when `run_ncrna = 1`, else `galba.gff3`) into a GFF3 for ENA decoupled annotation submission (`scripts/gff3_to_ena.py`, run with the host Python, no container). Output is in `results/ena/` (see above).

The export:

-   keeps only INSDC qualifiers (`locus_tag`, `product`, `transl_table`, `inference`, `codon_start`, `partial`, `pseudo`, `note`, `Dbxref`); every protein has the product `hypothetical protein` and an `inference` of `ab initio prediction:AUGUSTUS:<version>`;
-   leaves out complete CDS shorter than 25 amino acids unless their transcript has hint support in `gene_support.tsv` (at least one intron or exon supported). ENA accepts such short CDS only with evidence; the ones kept carry the `inference` above. The others are listed in `galba.ena.report.txt`. Partial CDS are not affected;
-   assigns locus tags `PREFIX_000010`, `PREFIX_000020`, ... in genome order, on each gene and all its parts (numbering set by `ena_locus_tag_start`, `ena_locus_tag_step` and `ena_locus_tag_digits`, see above);
-   drops `start_codon`, `stop_codon` and `intron` rows, and includes the stop codon in the CDS;
-   marks models without a start or stop codon in the genome as `partial`, in biological orientation as the ENA GFF3 page specifies (`start` is the 5' end, on the minus strand the higher coordinate). ENA's validator gff3tools reads it this way from version 6.0.0 on; gff3tools 5.5.1, bundled with Webin-CLI 11.0.0, accepts the file but adds partial markers of its own on minus-strand partial CDS;
-   names tRNAs `tRNA-Xxx` and leaves out features ENA rejects: tRNAs outside 50-150 bp, tRNAs inside a CDS, and rRNAs overlapping a CDS or another rRNA on the same strand. They are listed in `galba.ena.report.txt`.
-   with `ena_assembly_report`, writes each sequence under its GenBank accession and stops if a sequence with features is missing from the assembly or differs in length from it (the annotation must be made on the submitted sequences);
-   stops on coordinates below 1 and on features whose parent is on another sequence; turns round start > end and joins a value cut at an unencoded `;` back together, and counts both in the report;
-   keeps `pseudo=true` from the input (and gene type `pseudogene`): such a CDS is written as `pseudo`, without `product` and `transl_table`.

`scripts/gff3_to_ena.py` (shared with BRAKER4) also converts GFF3 files that GALBA2 did not write (standard library only, no GALBA2 installation needed). It needs the GFF3 and the genome FASTA; `--assembly-report` checks the sequences against the submitted assembly. For such files it keeps `product` and `note` of the input CDS (or `product` of the mRNA) and uses `hypothetical protein` only where there is none, keeps `inference` and `experiment` of the input CDS (they count as evidence for complete CDS below 25 amino acids), and takes the program for `inference` from `--inference-program PROGRAM[:VERSION]` when the source column is `.`:

```bash
python3 scripts/gff3_to_ena.py --gff3 annotation.gff3 --genome GCA_x_genomic.fna \
    --locus-tag-prefix PREFIX --taxid 1234 --assembly-report GCA_x_assembly_report.txt \
    --locus-tag-start 1 --locus-tag-step 1 --locus-tag-digits 5 \
    --inference-program PROGRAM:VERSION -o annotation.ena.gff3 --report annotation.ena.report.txt
```

Submission is done by you:

1. Register the locus_tag prefix with ENA.
2. Submit the assembly first (Webin-CLI `-context genome`); the annotation refers to its sequences.
3. Write a manifest with `ANALYSIS_TYPE DECOUPLED_ANNOTATION`, `PRIMARY_ID` set to the assembly's GCA accession (the `assembly_accession` line of `galba.ena.report.txt` when `ena_assembly_report` is set), and `GFF3` set to `galba.ena.gff3`.
4. Run `webin-cli -context annotation` with `-validate` first, then with `-submit`.

Format details: https://ena-docs.readthedocs.io/en/latest/submit/gff3.html

Example data
=============

GALBA2 ships with a small toy dataset in `test_data/` (a ~1 MB genome and ~119 KB protein set from the original GALBA test suite). To run the toy test locally:

```bash
cd test_scenarios_local/scenario_01_toy
bash run_test.sh
```

Additional local scenarios under `test_scenarios_local/`:

-   `scenario_02_red/` — toy dataset with Red repeat masking.
-   `scenario_03_busco_online/` — BUSCO with online lineage download.
-   `scenario_04_busco_offline/` — BUSCO with a pre-downloaded lineage (`--offline`).

For HPC benchmarks, see `test_scenarios/scenario_benchmark_athaliana*/`, which annotate the full *A. thaliana* genome with Viridiplantae proteins from OrthoDB.

Bug reporting
==============

Please report bugs and feature requests at https://github.com/Gaius-Augustus/GALBA2/issues

Before reporting a bug, please check:

-   Is your genome file in valid FASTA format with simple headers?
-   Is your protein database a multi-FASTA file with many representative proteins per family?
-   Do you have sufficient disk space? GALBA2 needs several GB for intermediate files.
-   Check the Snakemake log in `.snakemake/log/` for error details.
-   *Snakemake says the directory is locked and won't start!* Run with `--unlock` to clear the lock. If that does not help, delete the `.snakemake/` directory in your working directory and re-run — it holds only Snakemake metadata (locks, job tracking), not your output files.

Citing GALBA2 and software called by GALBA2
=============================================

Since GALBA2 is a pipeline that calls many bioinformatics tools, publication of results requires citing the tools that were actually used. **The HTML report (`galba_report.html`) automatically generates a complete, run-specific citation list and BibTeX file.** Use these for your publication — they include only the tools that were relevant to your particular run configuration.

The report and BibTeX file are located in:

```
output/{sample_name}/results/galba_report.html
output/{sample_name}/results/galba_citations.bib
```

Usage of AI
===========

The development of GALBA2 was assisted by AI tools:

-   **Claude** (Anthropic) was used for code generation and pipeline architecture. Most Snakemake rules, helper scripts, and the overall workflow design were developed in collaboration with Claude.
-   **Gemini** (Google) was used to generate the GALBA2 logo.

All AI-generated code was reviewed and tested by the authors. The pipeline was validated end-to-end on test data and the *A. thaliana* benchmark genome.

License
=======

See [LICENSE](LICENSE) for details.
