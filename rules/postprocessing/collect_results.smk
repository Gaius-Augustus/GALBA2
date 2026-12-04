"""
Collect final results into a clean directory and remove intermediate files.

The results directory contains everything a user needs:
- Gene predictions (GTF, GFF3, protein and CDS sequences)
- GFF3 for ENA submission (ena/, samples with ena_locus_tag_prefix)
- Quality control reports (BUSCO, compleasm, OMArk, gffcompare)
- Evidence support summary
"""


def _get_collect_inputs(wildcards):
    """Get all final output files that must exist before collection."""
    sample = wildcards.sample
    inputs = {
        "gtf": f"output/{sample}/galba.gtf",
        "aa": f"output/{sample}/galba.aa",
        "codingseq": f"output/{sample}/galba.codingseq",
        "gff3": f"output/{sample}/galba.gff3",
        # gene_support requires intervaltree which is not in the GALBA container
        # "gene_support": f"output/{sample}/gene_support.tsv",
        "headers_fixed": f"output/{sample}/preprocessing/.headers_fixed"
    }

    if not config.get('skip_busco', False):
        inputs["busco_summary"] = f"output/{sample}/busco/busco_summary.txt"

    inputs["compleasm"] = f"output/{sample}/compleasm_proteins/summary.txt"
    inputs["compleasm_genome"] = f"output/{sample}/compleasm_genome_out/summary.txt"

    if config.get('run_omark', False):
        inputs["omark"] = f"output/{sample}/omark/omark_summary.txt"

    types = detect_data_types(sample)
    if types.get('has_reference_gtf'):
        inputs["gffcompare"] = f"output/{sample}/gffcompare/gffcompare.stats"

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


rule collect_results:
    """Collect important output files and clean up intermediates."""
    input:
        unpack(_get_collect_inputs)
    output:
        done="output/{sample}/results/.done"
    benchmark:
        "benchmarks/{sample}/collect_results/collect_results.txt"
    params:
        sample="{sample}",
        outdir="output/{sample}",
        resultsdir="output/{sample}/results",
        no_cleanup=config.get('no_cleanup', False)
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

        mkdir -p "$RESULTS"
        mkdir -p "$RESULTS/quality_control"

        echo "[INFO] Collecting results for sample {params.sample}..."

        # --- Copy genome if pipeline modified it (masking or header cleaning) ---
        COPY_GENOME=false
        if [ -f "$OUTDIR/preprocessing/.masking_complete" ]; then
            COPY_GENOME=true
        fi
        if [ -f "$OUTDIR/preprocessing/.headers_fixed" ] && grep -q "yes" "$OUTDIR/preprocessing/.headers_fixed" 2>/dev/null; then
            COPY_GENOME=true
        fi
        # Copy the masked genome if masking was performed
        if [ -f "$OUTDIR/preprocessing/genome.fa.masked" ]; then
            cp "$OUTDIR/preprocessing/genome.fa.masked" "$RESULTS/genome_masked.fa"
            echo "[INFO] Including masked genome in results"
        fi
        if [ "$COPY_GENOME" = "true" ] && [ -f "$OUTDIR/genome.fa" ]; then
            cp "$OUTDIR/genome.fa" "$RESULTS/"
            echo "[INFO] Including cleaned genome in results"
        fi

        # --- Core gene predictions (copy first, gzip AFTER report generation) ---
        for f in galba.gtf galba.gff3 galba.aa galba.codingseq \
                 galba.longest.gtf galba.longest.aa; do
            if [ -f "$OUTDIR/$f" ]; then
                cp "$OUTDIR/$f" "$RESULTS/"
            fi
        done

        # --- Evidence support ---
        cp "$OUTDIR/gene_support.tsv" "$RESULTS/" 2>/dev/null || true
        cp "$OUTDIR/hintsfile.gff"    "$RESULTS/" 2>/dev/null || true

        # --- Quality control ---

        # BUSCO
        if [ -f "$OUTDIR/busco/busco_summary.txt" ]; then
            cp "$OUTDIR/busco/busco_summary.txt" "$RESULTS/quality_control/"
        fi
        if [ -d "$OUTDIR/busco" ]; then
            for bmode in genome proteins; do
                if [ -d "$OUTDIR/busco/$bmode" ]; then
                    summary=$(find "$OUTDIR/busco/$bmode" -name "short_summary*.txt" 2>/dev/null | head -1 || true)
                    if [ -n "$summary" ] && [ -f "$summary" ]; then
                        cp "$summary" "$RESULTS/quality_control/busco_${{bmode}}_short_summary.txt"
                    fi
                fi
            done
        fi

        # Compleasm (proteome)
        if [ -f "$OUTDIR/compleasm_proteins/summary.txt" ]; then
            cp "$OUTDIR/compleasm_proteins/summary.txt" "$RESULTS/quality_control/compleasm_summary.txt"
        fi

        # Compleasm (genome)
        if [ -f "$OUTDIR/compleasm_genome_out/summary.txt" ]; then
            mkdir -p "$RESULTS/quality_control/compleasm_genome_out"
            cp "$OUTDIR/compleasm_genome_out/summary.txt" "$RESULTS/quality_control/compleasm_genome_out/summary.txt"
        fi

        # OMArk
        if [ -d "$OUTDIR/omark" ]; then
            if [ -f "$OUTDIR/omark/omark_summary.txt" ]; then
                cp "$OUTDIR/omark/omark_summary.txt" "$RESULTS/quality_control/"
            fi
            for f in "$OUTDIR"/omark/*_detailed_summary.txt "$OUTDIR"/omark/*.sum "$OUTDIR"/omark/*.tax; do
                if [ -f "$f" ]; then
                    cp "$f" "$RESULTS/quality_control/"
                fi
            done
        fi

        # gffcompare
        if [ -d "$OUTDIR/gffcompare" ]; then
            cp "$OUTDIR/gffcompare/gffcompare.stats" "$RESULTS/quality_control/" 2>/dev/null || true
        fi

        # ncRNA annotations (if run_ncrna=1)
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
        if [ -f "$OUTDIR/galba_with_ncRNA.gff3" ]; then
            cp "$OUTDIR/galba_with_ncRNA.gff3" "$RESULTS/"
        fi

        # GFF3 for ENA decoupled annotation (if ena_locus_tag_prefix is set).
        # Left uncompressed: it is the file named in the Webin-CLI manifest.
        if [ -f "$OUTDIR/galba.ena.gff3" ]; then
            mkdir -p "$RESULTS/ena"
            for f in galba.ena.gff3 galba.ena.ids.tsv galba.ena.report.txt; do
                cp "$OUTDIR/$f" "$RESULTS/ena/"
            done
            echo "[INFO] Collected ENA GFF3"
        fi

        # FANTASIA-Lite functional annotation
        if [ -d "$OUTDIR/fantasia" ]; then
            mkdir -p "$RESULTS/quality_control/fantasia"
            for f in "$OUTDIR"/fantasia/results.csv \
                     "$OUTDIR"/fantasia/fantasia_summary.txt \
                     "$OUTDIR"/fantasia/fantasia_go_categories.png \
                     "$OUTDIR"/fantasia/failed_sequences.csv \
                     "$OUTDIR"/fantasia/model_provenance.yaml \
                     "$OUTDIR"/fantasia/run_metadata.yaml; do
                if [ -f "$f" ]; then
                    cp "$f" "$RESULTS/quality_control/fantasia/"
                fi
            done
            if [ -d "$OUTDIR/fantasia/topgo" ]; then
                cp -r "$OUTDIR/fantasia/topgo" "$RESULTS/quality_control/fantasia/"
            fi
            for f in "$OUTDIR"/fantasia/galba.go.gff3 \
                     "$OUTDIR"/fantasia/fantasia_go_terms.tsv; do
                if [ -f "$f" ]; then
                    cp "$f" "$RESULTS/"
                fi
            done
            echo "[INFO] Collected FANTASIA-Lite functional annotation"
        fi

        # --- Software versions ---
        if [ -f "$OUTDIR/software_versions.tsv" ]; then
            awk -F'\t' '!seen[$1]++' "$OUTDIR/software_versions.tsv" | sort -f > "$RESULTS/software_versions.tsv"
        fi

        # --- Training summary ---
        echo "[INFO] Generating training summary..."
        export PATH=/opt/conda/bin:$PATH
        export PYTHONNOUSERSITE=1
        python3 {script_dir}/training_summary.py \
            -d "$OUTDIR" \
            -o "$RESULTS/quality_control" \
            2>/dev/null || echo "[WARNING] Training summary generation failed (non-fatal)"

        # --- Gene set statistics ---
        echo "[INFO] Generating gene set statistics..."
        SUPPORT_ARG=""
        if [ -f "$OUTDIR/gene_support.tsv" ]; then
            SUPPORT_ARG="-s $OUTDIR/gene_support.tsv"
        fi
        python3 {script_dir}/gene_set_statistics.py \
            -g "$OUTDIR/galba.gtf" \
            -o "$RESULTS/quality_control" \
            $SUPPORT_ARG \
            2>/dev/null || echo "[WARNING] Gene set statistics generation failed (non-fatal)"

        # --- Completeness plot ---
        python3 {script_dir}/completeness_plot.py \
            -d "$RESULTS/quality_control" \
            -o "$RESULTS/quality_control/completeness.png" \
            2>/dev/null || echo "[WARNING] Completeness plot generation failed (non-fatal)"

        # --- Generate HTML report ---
        python3 {script_dir}/generate_report.py \
            -d "$OUTDIR" \
            -o "$RESULTS" \
            -s "{params.sample}" \
            2>/dev/null || echo "[WARNING] HTML report generation failed (non-fatal)"

        # --- Gzip large result files ---
        echo "[INFO] Compressing result files..."
        for f in "$RESULTS"/galba.gtf "$RESULTS"/galba.gff3 \
                 "$RESULTS"/galba_with_ncRNA.gff3 \
                 "$RESULTS"/galba.go.gff3 "$RESULTS"/fantasia_go_terms.tsv \
                 "$RESULTS"/galba.aa "$RESULTS"/galba.codingseq \
                 "$RESULTS"/galba.longest.gtf "$RESULTS"/galba.longest.aa \
                 "$RESULTS"/hintsfile.gff "$RESULTS"/genome.fa "$RESULTS"/genome_masked.fa \
                 "$RESULTS"/quality_control/fantasia/results.csv; do
            if [ -f "$f" ]; then
                gzip -f "$f"
            fi
        done

        # --- Clean up intermediate files ---
        if [ "{params.no_cleanup}" = "True" ]; then
            echo "[INFO] Skipping cleanup (no_cleanup=1 in config.ini)"
        else
            echo "[INFO] Removing intermediate files..."
            for item in "$OUTDIR"/*; do
                basename=$(basename "$item")
                if [ "$basename" = "results" ]; then
                    continue
                fi
                rm -rf "$item"
            done
            rm -f "$(pwd)"/*.agat.log "$(pwd)"/busco_*.log 2>/dev/null || true
        fi

        touch "$RESULTS/.done"

        echo "[INFO] Results collected in $RESULTS:"
        find "$RESULTS" -type f -not -name '.done' | sort | while read f; do
            size=$(du -h "$f" | cut -f1)
            rel=$(echo "$f" | sed "s|$RESULTS/||")
            echo "  $size  $rel"
        done
        """
