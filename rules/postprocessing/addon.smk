"""
Add-on mode for finished runs ([PARAMS] addon = 1, GALBA2_ADDON=1).
Ported from BRAKER4 (rules/postprocessing/addon.smk, 47e503a).

A finished run keeps only output/{sample}/results/ (collect_results removes
the intermediate files). A plain Snakemake call with ncRNA annotation,
FANTASIA-Lite or the ENA export switched on afterwards either does nothing
or starts the sample again from the miniprot alignment. In add-on mode the
gene set is taken from results/ instead, and only these steps run:

  - ncRNA annotation        (run_ncrna = 1)
  - FANTASIA-Lite           ([fantasia] enable = 1)
  - GFF3 for ENA submission (ena_locus_tag_prefix in samples.csv)
  - gene_support.tsv        (always; runs made up to 0.7.0-beta have none)
  - the report and the plots of results/quality_control

The Snakefile includes no rule file of repeat masking, miniprot, AUGUSTUS
training or prediction, postprocessing or QC in this mode. These steps
cannot run, whatever changed in rules, container images or parameters since
the run was made; a file that is missing ends the run with an error.

What is taken from results/ unchanged: galba.gtf, galba.gff3, galba.aa,
galba.codingseq, hintsfile.gff, the QC summaries, and genome_masked.fa when
GALBA2 masked the genome itself. genome.fa (header cleaning) and a
genome_masked of samples.csv are written again from the files named there.

gene_support.tsv is computed from galba.gtf and hintsfile.gff of results/
by gene_support_summary. That rule runs in the AUGUSTUS image for its
Python with intervaltree; it does not call AUGUSTUS.

The report describes the gene prediction steps from intermediate files.
Where they are gone, that part of the methods text, and every later part
this run made no new files for, is taken from the report of the finished
run (generate_report.py --previous-report). The first add-on run keeps that
report as results/quality_control/galba_report.before_addon.html.

Target: output/{sample}/results/.addon_done. Remove it to run the add-on
steps of a sample again.
"""

_ADDON_GENE_SET = {
    "gtf": "galba.gtf",
    "gff3": "galba.gff3",
    "aa": "galba.aa",
    "codingseq": "galba.codingseq",
    "hints": "hintsfile.gff",
}


def addon_results_file(sample, name):
    """A file in output/<sample>/results/, gzipped or plain; None without one."""
    for path in (f"output/{sample}/results/{name}.gz", f"output/{sample}/results/{name}"):
        if os.path.exists(path):
            return path
    return None


def check_addon_samples():
    """Stop before the DAG is built when a sample is not a finished run."""
    problems = []
    for sample in SAMPLES:
        results = f"output/{sample}/results"
        if not os.path.exists(f"{results}/.done"):
            problems.append(f"{sample}: {results}/.done not found, the run did not finish")
            continue
        missing = [name for name in _ADDON_GENE_SET.values()
                   if addon_results_file(sample, name) is None]
        if missing:
            problems.append(f"{sample}: not in {results}/: {', '.join(missing)}")
        # the ncRNA tools read the masked genome
        if (config.get('run_ncrna', False)
                and get_masked_genome(sample).endswith("preprocessing/genome.fa.masked")
                and not os.path.exists(get_masked_genome(sample))
                and addon_results_file(sample, "genome_masked.fa") is None):
            problems.append(
                f"{sample}: GALBA2 masked this genome, but {results}/genome_masked.fa.gz is gone; "
                "give the masked genome in the genome_masked column of samples.csv")
    if problems:
        raise ValueError(
            "addon = 1 runs on finished samples only (output/<sample>/results/). "
            "Take the other samples out of samples.csv for this call:\n  "
            + "\n  ".join(problems))


check_addon_samples()


def _addon_restore_inputs(wildcards):
    sample = wildcards.sample
    inputs = {"done": f"output/{sample}/results/.done"}
    for key, name in _ADDON_GENE_SET.items():
        inputs[key] = (addon_results_file(sample, name)
                       or f"output/{sample}/results/{name}.gz")
    return inputs


rule addon_restore_gene_set:
    """Put the gene set of a finished run back where the add-on rules read it.

    Also starts output/{sample}/software_versions.tsv with the versions of the
    finished run: the ENA export reads the program versions for /inference
    from it, and it runs after gene_support_summary, which reads galba.gtf.
    """
    input:
        unpack(_addon_restore_inputs)
    output:
        gtf="output/{sample}/galba.gtf",
        gff3="output/{sample}/galba.gff3",
        aa="output/{sample}/galba.aa",
        codingseq="output/{sample}/galba.codingseq",
        hints="output/{sample}/hintsfile.gff"
    log:
        "logs/{sample}/addon/restore_gene_set.log"
    benchmark:
        "benchmarks/{sample}/addon_restore_gene_set/addon_restore_gene_set.txt"
    threads: 1
    resources:
        mem_mb=mem_single_thread,
        runtime=int(config['slurm_args']['max_runtime'])
    shell:
        r"""
        set -euo pipefail
        restore() {{
            case "$1" in
                *.gz) gzip -dc "$1" > "$2" ;;
                *)    cp "$1" "$2" ;;
            esac
            echo "[INFO] $1 -> $2" >> {log}
        }}
        : > {log}
        restore {input.gtf} {output.gtf}
        restore {input.gff3} {output.gff3}
        restore {input.aa} {output.aa}
        restore {input.codingseq} {output.codingseq}
        restore {input.hints} {output.hints}

        # versions of the finished run first, then what this run has recorded
        VERSIONS_FILE=output/{wildcards.sample}/software_versions.tsv
        PREVIOUS=output/{wildcards.sample}/results/software_versions.tsv
        if [ -f "$PREVIOUS" ]; then
            (
            if command -v flock &>/dev/null; then flock 9; fi
            touch "$VERSIONS_FILE"
            cat "$PREVIOUS" "$VERSIONS_FILE" > "$VERSIONS_FILE.addon_tmp"
            mv "$VERSIONS_FILE.addon_tmp" "$VERSIONS_FILE"
            ) 9>"$VERSIONS_FILE.lock"
        fi
        """


rule addon_restore_masked_genome:
    """The genome GALBA2 masked in the finished run (results/genome_masked.fa.gz).

    Only for samples without genome_masked in samples.csv whose genome the
    pipeline masked; the masking rules are not included in add-on mode.
    """
    input:
        genome=lambda w: (addon_results_file(w.sample, "genome_masked.fa")
                          or f"output/{w.sample}/results/genome_masked.fa.gz")
    output:
        masked="output/{sample}/preprocessing/genome.fa.masked"
    log:
        "logs/{sample}/addon/restore_masked_genome.log"
    benchmark:
        "benchmarks/{sample}/addon_restore_masked_genome/addon_restore_masked_genome.txt"
    threads: 1
    resources:
        mem_mb=mem_single_thread,
        runtime=int(config['slurm_args']['max_runtime'])
    shell:
        r"""
        set -euo pipefail
        case "{input.genome}" in
            *.gz) gzip -dc "{input.genome}" > "{output.masked}" ;;
            *)    cp "{input.genome}" "{output.masked}" ;;
        esac
        echo "[INFO] {input.genome} -> {output.masked}" > {log}
        """


def _addon_collect_inputs(wildcards):
    """The restored gene set and what the add-on steps of this call make."""
    sample = wildcards.sample
    inputs = {
        "done": f"output/{sample}/results/.done",
        "gene_support": f"output/{sample}/gene_support.tsv",
    }
    for key, name in _ADDON_GENE_SET.items():
        inputs[key] = f"output/{sample}/{name}"

    if config.get('run_ncrna', False):
        inputs["gff3_ncrna"] = f"output/{sample}/galba_with_ncRNA.gff3"
        inputs["trna"] = f"output/{sample}/ncrna/tRNAs.gff3"
        inputs["infernal"] = f"output/{sample}/ncrna/ncRNAs_infernal.gff3"

    if config.get('run_fantasia', False):
        inputs["fantasia_results"] = f"output/{sample}/fantasia/results.csv"
        inputs["fantasia_summary"] = f"output/{sample}/fantasia/fantasia_summary.txt"
        inputs["fantasia_plot"] = f"output/{sample}/fantasia/fantasia_go_categories.png"
        inputs["fantasia_go_terms"] = f"output/{sample}/fantasia/fantasia_go_terms.tsv"
        inputs["fantasia_go_gff3"] = f"output/{sample}/fantasia/galba.go.gff3"

    if get_ena_settings(sample)["locus_tag_prefix"]:
        inputs["ena_gff3"] = f"output/{sample}/galba.ena.gff3"

    return inputs


rule addon_collect:
    """Add the new files to results/ and write the report again.

    Nothing of the finished run is removed from results/. Files this call
    made replace their older versions; the QC summaries, the training
    summary and the gene set stay as they are.

    Cleanup: only in a run directory whose intermediate files were already
    removed (no augustus.hints.gtf). There everything outside results/ was
    written by this call and is removed again, unless no_cleanup = 1.
    """
    input:
        unpack(_addon_collect_inputs)
    output:
        done="output/{sample}/results/.addon_done"
    log:
        "logs/{sample}/addon/collect.log"
    benchmark:
        "benchmarks/{sample}/addon_collect/addon_collect.txt"
    params:
        sample="{sample}",
        outdir="output/{sample}",
        resultsdir="output/{sample}/results",
        no_cleanup=config.get('no_cleanup', False),
        pipeline_version=config['pipeline_version'],
        ncrna_rerun=bool(config.get('run_ncrna', False)),
        steps=lambda w: ", ".join(
            (["ncRNA annotation"] if config.get('run_ncrna', False) else [])
            + (["functional annotation with FANTASIA-Lite"] if config.get('run_fantasia', False) else [])
            + (["GFF3 export for ENA"] if get_ena_settings(w.sample)["locus_tag_prefix"] else []))
    threads: 1
    resources:
        mem_mb=0 if config['slurm_args'].get('skip_mem') else 4000,
        runtime=int(config['slurm_args']['max_runtime'])
    container:
        GALBA_TOOLS_CONTAINER
    shell:
        r"""
        set -euo pipefail

        RESULTS="{params.resultsdir}"
        OUTDIR="{params.outdir}"
        QC="$RESULTS/quality_control"
        mkdir -p "$QC" "$(dirname {log})"
        exec > >(tee {log}) 2>&1

        echo "[INFO] Add-on run for sample {params.sample} (steps: {params.steps})"

        # Intermediate files of the gene prediction still there (no_cleanup run)?
        HAVE_INTERMEDIATES=false
        if [ -e "$OUTDIR/augustus.hints.gtf" ]; then
            HAVE_INTERMEDIATES=true
        fi

        # --- Hint support per transcript (computed in every add-on run) ---
        cp "$OUTDIR/gene_support.tsv" "$RESULTS/"

        # --- ncRNA annotations (if run_ncrna=1) ---
        if [ -f "$OUTDIR/galba_with_ncRNA.gff3" ]; then
            cp "$OUTDIR/galba_with_ncRNA.gff3" "$RESULTS/"
        fi
        if [ -d "$OUTDIR/ncrna" ]; then
            mkdir -p "$RESULTS/ncrna"
            for f in "$OUTDIR"/ncrna/tRNAs.gff3 "$OUTDIR"/ncrna/ncRNAs_infernal.gff3 \
                     "$OUTDIR"/ncrna/tRNAs.txt "$OUTDIR"/ncrna/infernal.tblout; do
                if [ -f "$f" ]; then
                    cp "$f" "$RESULTS/ncrna/"
                fi
            done
            echo "[INFO] Collected ncRNA annotations"
        fi

        # --- FANTASIA-Lite functional annotation (if run_fantasia=1) ---
        if [ -d "$OUTDIR/fantasia" ]; then
            mkdir -p "$QC/fantasia"
            for f in "$OUTDIR"/fantasia/results.csv \
                     "$OUTDIR"/fantasia/fantasia_summary.txt \
                     "$OUTDIR"/fantasia/fantasia_go_categories.png \
                     "$OUTDIR"/fantasia/failed_sequences.csv \
                     "$OUTDIR"/fantasia/model_provenance.yaml \
                     "$OUTDIR"/fantasia/run_metadata.yaml; do
                if [ -f "$f" ]; then
                    cp "$f" "$QC/fantasia/"
                fi
            done
            if [ -d "$OUTDIR/fantasia/topgo" ]; then
                cp -r "$OUTDIR/fantasia/topgo" "$QC/fantasia/"
            fi
            for f in "$OUTDIR"/fantasia/galba.go.gff3 \
                     "$OUTDIR"/fantasia/fantasia_go_terms.tsv; do
                if [ -f "$f" ]; then
                    cp "$f" "$RESULTS/"
                fi
            done
            echo "[INFO] Collected FANTASIA-Lite functional annotation"
        fi

        # --- GFF3 for ENA (if ena_locus_tag_prefix is set), left uncompressed ---
        if [ -f "$OUTDIR/galba.ena.gff3" ]; then
            mkdir -p "$RESULTS/ena"
            for f in galba.ena.gff3 galba.ena.ids.tsv galba.ena.report.txt; do
                cp "$OUTDIR/$f" "$RESULTS/ena/"
            done
            echo "[INFO] Collected ENA GFF3"
        fi

        # --- Software versions ---
        # addon_restore_gene_set put the versions of the finished run first.
        # A program that ran again has its new version (last line counts);
        # the barrnap line of an old run goes when pybarrnap made new rRNA genes;
        # GALBA2 pipeline and Snakemake stay those of the gene prediction,
        # and the version of this call is recorded as "GALBA2 add-on run".
        if [ -f "$OUTDIR/software_versions.tsv" ]; then
            awk -F'\t' -v addon="{params.pipeline_version}" -v rerun="{params.ncrna_rerun}" '
                NF < 2 {{ next }}
                $1 == "GALBA2 add-on run" {{ next }}
                rerun == "True" && $1 == "barrnap" {{ next }}
                ($1 == "GALBA2 pipeline" || $1 == "Snakemake") && ($1 in v) {{ next }}
                {{ name = $1; sub(/^[^\t]*\t/, ""); v[name] = $0 }}
                END {{
                    v["GALBA2 add-on run"] = addon
                    for (name in v) printf "%s\t%s\n", name, v[name]
                }}' "$OUTDIR/software_versions.tsv" | sort -f > "$RESULTS/software_versions.tsv.addon_tmp"
            mv "$RESULTS/software_versions.tsv.addon_tmp" "$RESULTS/software_versions.tsv"
            echo "[INFO] Collected software versions"
        fi

        # --- Citations of the finished run ---
        # report_citations.txt/.bib were removed with the intermediate files;
        # the keys in galba_citations.bib name what was cited.
        # cite() skips the keys listed in .cited_keys. The cleanup of the
        # finished run left that hidden file but removed the citation files,
        # so it is written again from the entries that are really there.
        sed -n 's/^@[A-Za-z]*{{\([^,]*\),.*/\1/p' "$OUTDIR/report_citations.bib" 2>/dev/null \
            > "$OUTDIR/.cited_keys" || true
        source {script_dir}/report_citations.sh
        if [ -f "$RESULTS/galba_citations.bib" ]; then
            for key in $(sed -n 's/^@[A-Za-z]*{{\([^,]*\),.*/\1/p' "$RESULTS/galba_citations.bib"); do
                # barrnap made the rRNA genes up to 0.6.0-beta; a new ncRNA
                # annotation replaces them, and run_barrnap cites pybarrnap
                if [ "$key" = "barrnap" ] && [ "{params.ncrna_rerun}" = "True" ]; then
                    continue
                fi
                cite "$key" "$OUTDIR" || true
            done
        fi

        export PATH=/opt/conda/bin:$PATH
        export PYTHONNOUSERSITE=1

        # --- Training summary: only from the intermediate files, else kept ---
        if [ "$HAVE_INTERMEDIATES" = "true" ]; then
            python3 {script_dir}/training_summary.py \
                -d "$OUTDIR" \
                -o "$QC" \
                2>/dev/null || echo "[WARNING] Training summary generation failed (non-fatal)"
        fi

        # --- Gene set statistics and plots ---
        python3 {script_dir}/gene_set_statistics.py \
            -g "$OUTDIR/galba.gtf" \
            -o "$QC" \
            -s "$OUTDIR/gene_support.tsv" \
            2>/dev/null || echo "[WARNING] Gene set statistics generation failed (non-fatal)"

        python3 {script_dir}/completeness_plot.py \
            -d "$QC" \
            -o "$QC/completeness.png" \
            2>/dev/null || echo "[WARNING] Completeness plot generation failed (non-fatal)"

        # --- HTML report ---
        # The report of the finished run is kept once; the current report is
        # the source of the methods text that cannot be written again.
        PREVIOUS_ARG=""
        if [ -f "$RESULTS/galba_report.html" ]; then
            if [ ! -f "$QC/galba_report.before_addon.html" ]; then
                cp "$RESULTS/galba_report.html" "$QC/galba_report.before_addon.html"
            fi
            PREVIOUS_ARG="--previous-report $RESULTS/galba_report.html"
        elif [ "$HAVE_INTERMEDIATES" != "true" ]; then
            echo "[WARNING] No galba_report.html of the finished run: the report cannot describe the gene prediction steps"
        fi
        echo "[INFO] Generating HTML report..."
        python3 {script_dir}/generate_report.py \
            -d "$OUTDIR" \
            -o "$RESULTS" \
            -s "{params.sample}" \
            --addon-version "{params.pipeline_version}" \
            --addon-steps "{params.steps}" \
            $PREVIOUS_ARG

        # --- Gzip the files this call copied ---
        for f in "$RESULTS"/galba_with_ncRNA.gff3 \
                 "$RESULTS"/galba.go.gff3 \
                 "$RESULTS"/fantasia_go_terms.tsv \
                 "$QC"/fantasia/results.csv; do
            if [ -f "$f" ]; then
                gzip -f "$f"
            fi
        done

        # --- Cleanup ---
        if [ "{params.no_cleanup}" = "True" ]; then
            echo "[INFO] Skipping cleanup (no_cleanup=1 in config.ini)"
        elif [ "$HAVE_INTERMEDIATES" = "true" ]; then
            echo "[INFO] Intermediate files of the gene prediction are present in $OUTDIR: nothing is removed"
        else
            echo "[INFO] Removing the files of the add-on run outside $RESULTS..."
            for item in "$OUTDIR"/* "$OUTDIR"/.citations.lock "$OUTDIR"/.cited_keys; do
                [ -e "$item" ] || continue
                basename=$(basename "$item")
                if [ "$basename" = "results" ]; then
                    continue
                fi
                rm -rf "$item"
            done
        fi

        touch "$RESULTS/.addon_done"
        echo "[INFO] Add-on results are in $RESULTS"
        """
