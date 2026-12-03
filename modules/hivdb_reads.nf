process HIVDB_READS {

    tag "${sample}"

    cpus 1

    publishDir "${params.outdir}/08_hivdb/reads",
        mode: 'copy',
        overwrite: true

    input:
    tuple val(sample), path(codfreq)

    output:
    tuple val(sample), path("${sample}.reads.json"),
        emit: reports

    script:
    """
    set -euo pipefail

    echo "============================================================"
    echo " STANFORD HIVDB BY-READS"
    echo "============================================================"
    echo ""
    echo "Sample: ${sample}"
    echo "CodFreq: ${codfreq}"
    echo ""
    echo "Parameters:"
    echo "  Minimum prevalence:       ${params.reads_min_prevalence}"
    echo "  Maximum mixture rate:     ${params.reads_mixture_rate}"
    echo "  Minimum codon reads:      ${params.reads_min_codon_reads}"
    echo "  Minimum position reads:   ${params.reads_min_position_reads}"
    echo ""

    cp -L "${codfreq}" input.codfreq

    micromamba run -n report sierrapy seqreads \
        -p ${params.reads_min_prevalence} \
        -m ${params.reads_mixture_rate} \
        -d ${params.reads_min_codon_reads} \
        -D ${params.reads_min_position_reads} \
        input.codfreq

    if [[ ! -s input.report.json ]]; then
        echo "ERROR: SierraPy did not produce input.report.json"
        ls -lah
        exit 1
    fi

    micromamba run -n report python -m json.tool \
        input.report.json >/dev/null

    mv input.report.json "${sample}.reads.json"

    echo ""
    echo "HIVdb By-Reads result:"
    ls -lh "${sample}.reads.json"
    echo ""
    """
}
