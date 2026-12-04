"""
Compute per-gene evidence support summary.

For each transcript in galba.gtf, checks how many introns and exons
are supported by hints from the hintsfile, split by evidence source
(RNA-Seq vs protein).

Output: TSV with per-transcript support statistics.
Container: AUGUSTUS_CONTAINER (gaiusaugustus/galba2-augustus, has intervaltree;
the biocontainers AUGUSTUS image used up to 0.7.0-beta did not, so the rule
was not requested then).

Note: the image has no /opt/conda; python3 is the system python with
intervaltree. The PATH=/opt/conda/bin:$PATH line in the shell is harmless.
"""


rule gene_support_summary:
    """Compute per-gene evidence support from hints file."""
    input:
        gtf="output/{sample}/galba.gtf",
        hints="output/{sample}/hintsfile.gff"
    output:
        tsv="output/{sample}/gene_support.tsv"
    log:
        "logs/{sample}/gene_support/gene_support.log"
    benchmark:
        "benchmarks/{sample}/gene_support/gene_support.txt"
    params:
        script=os.path.join(script_dir, "gene_support_summary.py")
    threads: 1
    resources:
        mem_mb=mem_single_thread,
        runtime=int(config['slurm_args']['max_runtime'])
    container:
        AUGUSTUS_CONTAINER
    shell:
        r"""
        set -euo pipefail
        export PATH=/opt/conda/bin:$PATH
        export PYTHONNOUSERSITE=1
        python3 {params.script} \
            -g {input.gtf} \
            -H {input.hints} \
            -o {output.tsv} \
            2> {log}

        # Report
        REPORT_DIR=output/{wildcards.sample}
        N_SUPPORTED=$(awk -F'\\t' 'NR>1 && ($4+$5)>0' {output.tsv} | wc -l || echo 0)
        N_TOTAL=$(awk -F'\\t' 'NR>1' {output.tsv} | wc -l || echo 0)
        """
