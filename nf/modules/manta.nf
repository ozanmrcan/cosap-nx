/*
 * Manta structural variant calling (COSAP's manta), same commands as COSAP's
 * MantaVariantCaller: configManta.py on the tumor, then runWorkflow.py in local mode.
 * With a bed file it calls only in those regions, in exome mode (--callRegions --exome).
 *
 * COSAP always runs tumor-only and keeps tumorSV. Here a normal, when given, goes in
 * with --normalBam and the main output is somaticSV instead.
 *
 * Main output (<name>.vcf.gz): tumorSV (tumor-only) or somaticSV (tumor + normal).
 * Also published: Manta's candidateSV, candidateSmallIndels and, with a normal,
 * diploidSV, as <file>_<name>.vcf.gz.
 */
process MANTA {
    tag "${meta.id}"
    container 'quay.io/biocontainers/manta:1.6.0--h9ee0642_1'  // manta 1.6.0, same version as COSAP's szarate/manta:v1.6.0
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/vcf/manta", mode: 'copy'

    input:
    tuple val(meta), path(bam_files), path(bed)
    path fasta
    path ref_index

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi"), emit: vcf
    path "{candidateSV,candidateSmallIndels,diploidSV}_${meta.id}.vcf.gz{,.tbi}", emit: other

    script:
    // Files come normal first, then tumor
    def bams = bam_files.findAll { it.name.endsWith('.bam') }
    def tumor = bams[-1]
    def normal = meta.normal ? bams[0] : null
    def main_vcf = normal ? 'somaticSV' : 'tumorSV'
    def extra = normal ? ['candidateSV', 'candidateSmallIndels', 'diploidSV'] : ['candidateSV', 'candidateSmallIndels']
    // --callRegions needs a bgzipped, tabix-indexed bed; COSAP passes the bed as it is
    def regions = bed ? "--callRegions ${bed}.gz --exome" : ''
    def index_bed = bed ? """
    LIBEXEC=\$(dirname \$(readlink -f \$(which configManta.py)))/../libexec
    sort -k1,1 -k2,2n ${bed} | \$LIBEXEC/bgzip -c > ${bed}.gz
    \$LIBEXEC/tabix -p bed ${bed}.gz
    """ : ''
    """
    ${index_bed}

    configManta.py \\
        --tumorBam=${tumor} \\
        ${normal ? "--normalBam=${normal}" : ''} \\
        --referenceFasta=${fasta} \\
        --runDir=manta_run \\
        ${regions}

    manta_run/runWorkflow.py -m local -j ${task.cpus}

    mv manta_run/results/variants/${main_vcf}.vcf.gz ${meta.id}.vcf.gz
    mv manta_run/results/variants/${main_vcf}.vcf.gz.tbi ${meta.id}.vcf.gz.tbi
    for f in ${extra.join(' ')}; do
        mv manta_run/results/variants/\$f.vcf.gz \${f}_${meta.id}.vcf.gz
        mv manta_run/results/variants/\$f.vcf.gz.tbi \${f}_${meta.id}.vcf.gz.tbi
    done
    """

    stub:
    def extra = meta.normal ? ['candidateSV', 'candidateSmallIndels', 'diploidSV'] : ['candidateSV', 'candidateSmallIndels']
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi
    for f in ${extra.join(' ')}; do touch \${f}_${meta.id}.vcf.gz \${f}_${meta.id}.vcf.gz.tbi; done
    """
}
