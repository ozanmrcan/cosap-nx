/*
 * MSI with MSIsensor-pro (COSAP's msisensor), same command as COSAP's MSISensorPro:
 * msisensor-pro msi on normal + tumor with the microsatellite list.
 * Needs a normal and references.msisensor_microsatellites (from msisensor-pro scan on the reference).
 * msi_<name>.txt is the summary (sites, unstable sites, %), like COSAP's output;
 * msisensor-pro writes _all, _dis and _unstable next to it.
 */
process MSISENSORPRO {
    tag "${meta.id}"
    container 'quay.io/biocontainers/msisensor-pro:1.3.0--hd979922_1'  // COSAP doesn't pin it, same version as COSAP's docker image
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/msi/msisensor", mode: 'copy'

    input:
    tuple val(meta), path(bam_files)
    path microsatellites

    output:
    tuple val(meta), path("msi_${meta.id}.txt"), path("msi_${meta.id}.txt_{all,dis,unstable}")

    script:
    // Files come normal first, then tumor
    def bams = bam_files.findAll { it.name.endsWith('.bam') }
    """
    msisensor-pro msi -d ${microsatellites} -n ${bams[0]} -t ${bams[1]} -o msi_${meta.id}.txt
    """

    stub:
    """
    touch msi_${meta.id}.txt msi_${meta.id}.txt_all msi_${meta.id}.txt_dis msi_${meta.id}.txt_unstable
    """
}
