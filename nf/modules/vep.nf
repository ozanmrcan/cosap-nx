/*
 * Variant annotation with Ensembl VEP (COSAP's vep), same command as COSAP's VepAnnotator:
 * vep --cache --offline --tab -e on the caller's VCF, with the reference fasta.
 * Needs references.vep_cache, the cache directory (holding homo_sapiens/<version>_<assembly>/);
 * COSAP points --dir at its ensembl-vep folder and --dir_cache at its cache/, here both are the cache.
 * annotated_<name>.tsv like COSAP's output, VEP writes its stats page next to it (_summary.html).
 */
process VEP {
    tag "${meta.id}"
    container 'ensemblorg/ensembl-vep:release_116.3'  // COSAP doesn't pin it
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/annotation/vep", mode: 'copy'

    input:
    tuple val(meta), path(vcf_files)
    path fasta
    path ref_index
    path vep_cache

    output:
    tuple val(meta), path("annotated_${meta.id}.tsv"), path("annotated_${meta.id}.tsv_summary.html")

    script:
    // The caller's VCF, its index isn't needed
    def vcf = vcf_files.find { it.name.endsWith('.vcf.gz') || it.name.endsWith('.vcf') }
    """
    vep -v --fa ${fasta} -i ${vcf} -o annotated_${meta.id}.tsv \\
        --dir ${vep_cache} --dir_cache ${vep_cache} --fasta ${fasta} \\
        --cache --offline --tab -e --fork ${task.cpus} --force_overwrite --show_ref_allele
    """

    stub:
    """
    touch annotated_${meta.id}.tsv annotated_${meta.id}.tsv_summary.html
    """
}
