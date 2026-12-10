/*
 * CNV with CNVkit (COSAP's cnvkit), same commands as COSAP's CNVKit:
 * cnvkit.py batch on tumor + normal, then cnvkit.py genemetrics on the .cnr.
 * Needs a normal, references.cnvkit_annotation (refFlat) and references.cnvkit_access.
 * The bed file is the targets; without one it runs with --method wgs (COSAP passes
 * a bare --targets there, which cnvkit refuses).
 * cnv_<name>.txt is the gene metrics table, like COSAP's output; batch's files
 * (.cnr, .cns, .call.cns, coverages, reference.cnn) go in <name>/.
 */
process CNVKIT {
    tag "${meta.id}"
    container 'quay.io/biocontainers/cnvkit:0.9.14--pyhdfd78af_0'  // COSAP doesn't pin it, latest bioconda
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/cnv/cnvkit", mode: 'copy'

    input:
    tuple val(meta), path(bam_files), path(bed)
    path fasta
    path ref_index
    path annotation
    path access

    output:
    tuple val(meta), path("cnv_${meta.id}.txt"), path("${meta.id}")

    script:
    // Files come normal first, then tumor
    def bams = bam_files.findAll { it.name.endsWith('.bam') }
    def targets = bed ? "--targets ${bed}" : '--method wgs'
    """
    mkdir -p ${meta.id}
    cnvkit.py batch ${bams[1]} --normal ${bams[0]} ${targets} \\
        --annotate ${annotation} --fasta ${fasta} --access ${access} \\
        --output-reference ${meta.id}/reference.cnn --output-dir ${meta.id}
    cnvkit.py genemetrics ${meta.id}/*.cnr > cnv_${meta.id}.txt
    """

    stub:
    """
    mkdir ${meta.id}
    touch cnv_${meta.id}.txt ${meta.id}/reference.cnn
    """
}
