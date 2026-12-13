#!/usr/bin/env nextflow

/*
 * COSAP-NX
 *
 * Reads a pipeline JSON where every stage lists named steps, and every step
 * names the step(s) it reads from as "stage/name". Stages run in a fixed order,
 * each stage can hold any number of steps.
 *
 * Tools with a real process: fastp, bwa, bwa2, bowtie2, markduplicates, bqsr, mosdepth, qualimap, deepvariant, haplotypecaller, varscan_germline, mutect2, varscan, somaticsniper, strelka, vardict, muse, octopus, manta, msisensor, cnvkit, genefuse, vep.
 * Everything else uses the placeholder STEP process and only runs with -stub-run.
 */

nextflow.enable.dsl = 2

import groovy.json.JsonOutput

include { FASTP           } from './modules/fastp'
include { BWA             } from './modules/bwa'
include { BWA2            } from './modules/bwa2'
include { BOWTIE2         } from './modules/bowtie2'
include { MARKDUPLICATES  } from './modules/markduplicates'
include { BQSR            } from './modules/bqsr'
include { MOSDEPTH        } from './modules/mosdepth'
include { QUALIMAP        } from './modules/qualimap'
include { DEEPVARIANT     } from './modules/deepvariant'
include { HAPLOTYPECALLER } from './modules/haplotypecaller'
include { VARSCAN_GERMLINE } from './modules/varscan_germline'
include { MUTECT2         } from './modules/mutect2'
include { VARSCAN         } from './modules/varscan'
include { SOMATICSNIPER   } from './modules/somaticsniper'
include { STRELKA         } from './modules/strelka'
include { MANTA           } from './modules/manta'
include { VARDICT         } from './modules/vardict'
include { MUSE            } from './modules/muse'
include { OCTOPUS         } from './modules/octopus'
include { MSISENSORPRO    } from './modules/msisensorpro'
include { CNVKIT          } from './modules/cnvkit'
include { GENEFUSE        } from './modules/genefuse'
include { VEP             } from './modules/vep'

include { STEP as TRIM_STUB     } from './modules/step'
include { STEP as MAPPING_STUB  } from './modules/step'
include { STEP as MDUP_STUB     } from './modules/step'
include { STEP as CALIBRATE_STUB } from './modules/step'
include { STEP as QC_STUB       } from './modules/step'
include { STEP as CALLING_STUB  } from './modules/step'
include { STEP as MSI_STUB      } from './modules/step'
include { STEP as CNV_STUB      } from './modules/step'
include { STEP as GENEFUSION_STUB } from './modules/step'
include { STEP as ANNOTATION_STUB } from './modules/step'

// Inputs of a step by role: [input: 'trim/normal'] or [normal: '...', tumor: '...']
def stepInputs(spec) {
    spec.subMap(['input', 'normal', 'tumor']).findAll { it.value }
}

def stageSteps(stage) {
    params.containsKey(stage) ? params[stage] : [:]
}

/*
 * Finds the steps of a stage that read from the outputs seen so far.
 * Outputs come in as [ref, meta, files]. A step with two inputs (normal + tumor)
 * waits until both have arrived. Emits [meta, files] ready for the process,
 * files ordered normal first, then tumor.
 */
def link(stage, done) {
    def steps = stageSteps(stage)

    done
        .flatMap { ref, meta, files ->
            def hits = []
            steps.each { name, spec ->
                def ins = stepInputs(spec)
                ins.each { role, r ->
                    if (r == ref) {
                        hits << [groupKey(name, ins.size()), role, meta, files]
                    }
                }
            }
            hits
        }
        .groupTuple()
        .map { key, roles, metas, files ->
            def name = key.toString()
            def spec = steps[name]
            def up = [roles, metas].transpose().collectEntries()
            def upFiles = [roles, files].transpose().collectEntries()

            def meta = [
                id     : name,
                stage  : stage,
                library: spec.library,
                params : spec.params ?: [:],
                cpus   : spec.cpus,
                memory : spec.memory,
                spark  : spec.spark,
                duplicate_handling_method: spec.duplicate_handling_method,
                bed_file: spec.bed_file,
                gvcf   : spec.gvcf ?: false,
                // labels carried forward, the comparator needs mapper + caller
                sample : up.input?.sample ?: up.normal?.sample ?: up.tumor?.sample,
                normal : up.normal?.sample,
                tumor  : up.tumor?.sample,
                mapper : stage == 'mapping' ? spec.library : (up.input ?: up.normal ?: up.tumor).mapper,
                caller : stage == 'variant_calling' ? spec.library : null,
            ]
            def ordered = ['input', 'normal', 'tumor'].findAll { upFiles[it] }.collect { upFiles[it] }
            [meta, ordered.flatten()]
        }
}

// Process output [meta, file, file, ...] -> [ref, meta, files] so later stages can find it
def asRef(ch) {
    ch.map { row -> ["${row[0].stage}/${row[0].id}".toString(), row[0], row[1..-1].flatten()] }
}

// Input files of one entry in "inputs": FASTQ pair, or BAM + index
def inputFiles(name, s) {
    if (s.type == 'fastq') {
        return [file(s.r1, checkIfExists: !workflow.stubRun), file(s.r2, checkIfExists: !workflow.stubRun)]
    }
    if (s.type == 'bam') {
        def bai = [file("${s.bam}.bai"), file(s.bam.toString().replaceAll(/\.bam$/, '.bai'))].find { it.exists() }
        if (!bai && !workflow.stubRun) error "inputs/${name}: no index found for ${s.bam}"
        return [file(s.bam, checkIfExists: !workflow.stubRun)] + (bai ? [bai] : [])
    }
    error "inputs/${name}: unknown input type '${s.type}'"
}

workflow {
    def STAGES = ['trim', 'mapping', 'mdup', 'calibrate', 'quality_control', 'variant_calling', 'msi', 'cnv', 'genefusion', 'annotation']
    // Tools with a real process, per stage
    def TOOLS = [trim: ['fastp'], mapping: ['bwa', 'bwa2', 'bowtie', 'bowtie2'], mdup: ['markduplicates'], calibrate: ['bqsr'],
                 quality_control: ['mosdepth', 'qualimap'],
                 variant_calling: ['deepvariant', 'haplotypecaller', 'varscan_germline', 'mutect', 'mutect2', 'varscan', 'varscan2', 'somaticsniper', 'strelka', 'vardict', 'vardictjava', 'muse', 'octopus', 'manta'],
                 msi: ['msisensor'], cnv: ['cnvkit'], genefusion: ['genefuse'], annotation: ['vep']]
    // Stages that write reports only: nothing can read them
    def TERMINAL = [quality_control: 'a QC step', msi: 'an MSI step', cnv: 'a CNV step', genefusion: 'a gene fusion step',
                    annotation: 'an annotation step']
    // Callers that call only in bed_file's regions; the others would ignore it, so it's an error for them
    def BED_CALLERS = ['mutect', 'mutect2', 'varscan', 'varscan2', 'vardict', 'vardictjava', 'manta']

    // Check the graph before running anything
    def known = params.inputs.keySet().collect { "inputs/${it}".toString() }
    STAGES.each { stage -> stageSteps(stage).each { name, spec -> known << "${stage}/${name}".toString() } }

    STAGES.each { stage ->
        stageSteps(stage).each { name, spec ->
            stepInputs(spec).each { role, ref ->
                if (!(ref in known)) error "${stage}/${name}: ${role} '${ref}' is not a step in this pipeline"
                // QC, MSI, CNV, gene fusion and annotation write reports only; QC, MSI and CNV read BAMs only
                def terminal = TERMINAL.find { ref.startsWith("${it.key}/") }
                if (terminal) error "${stage}/${name}: ${role} '${ref}' is ${terminal.value}, nothing can read its output"
                def rawFastq = ref.startsWith('inputs/') && params.inputs[ref - 'inputs/'].type == 'fastq'
                def fastq = ref.startsWith('trim/') || rawFastq
                // GeneFuse reads the raw FASTQ pair, like COSAP
                if (stage == 'genefusion') {
                    if (!rawFastq) error "${stage}/${name}: ${role} '${ref}' is not a FASTQ input, gene fusion needs the raw FASTQ pair"
                } else if (stage == 'annotation') {
                    // Annotation reads a caller's VCF, not a gVCF
                    if (!ref.startsWith('variant_calling/')) error "${stage}/${name}: ${role} '${ref}' is not a VCF, annotation needs a variant_calling step"
                    if (stageSteps('variant_calling')[ref - 'variant_calling/']?.gvcf) error "${stage}/${name}: ${role} '${ref}' writes a gVCF, annotation needs a VCF"
                } else if (stage in TERMINAL && (fastq || ref.startsWith('variant_calling/'))) {
                    error "${stage}/${name}: ${role} '${ref}' is not a BAM, ${[msi: 'MSI', cnv: 'CNV'][stage] ?: 'QC'} needs a mapping, mdup or calibrate step or a BAM input"
                }
            }
            if (!workflow.stubRun && !(spec.library in (TOOLS[stage] ?: []))) {
                error "${stage}/${name}: '${spec.library ?: stage}' is not supported yet (only runs with -stub-run)"
            }
            if (spec.library in ['varscan', 'varscan2'] && !(spec.normal && spec.tumor)) {
                error "${stage}/${name}: VarScan somatic needs a normal (germline) and a tumor"
            }
            if (spec.library == 'somaticsniper' && !(spec.normal && spec.tumor)) {
                error "${stage}/${name}: SomaticSniper needs a normal (germline) and a tumor"
            }
            if (spec.library == 'strelka' && !(spec.normal && spec.tumor)) {
                error "${stage}/${name}: Strelka needs a normal (germline) and a tumor"
            }
            if (spec.library in ['vardict', 'vardictjava'] && !(spec.normal && spec.tumor)) {
                error "${stage}/${name}: VarDict needs a normal (germline) and a tumor"
            }
            if (spec.library in ['vardict', 'vardictjava'] && !spec.bed_file) {
                error "${stage}/${name}: VarDict needs a bed_file"
            }
            if (spec.library == 'muse' && !(spec.normal && spec.tumor)) {
                error "${stage}/${name}: MuSE needs a normal (germline) and a tumor"
            }
            if (spec.library == 'muse' && !params.references.dbsnp) {
                error "${stage}/${name}: MuSE needs dbSNP, add references.dbsnp"
            }
            if (spec.library == 'octopus' && !(spec.normal && spec.tumor)) {
                error "${stage}/${name}: Octopus needs a normal (germline) and a tumor"
            }
            if (spec.library == 'manta' && !spec.tumor) {
                error "${stage}/${name}: Manta needs a tumor"
            }
            if (spec.library == 'msisensor' && !(spec.normal && spec.tumor)) {
                error "${stage}/${name}: MSIsensor-pro needs a normal and a tumor"
            }
            if (spec.library == 'msisensor' && !params.references.msisensor_microsatellites) {
                error "${stage}/${name}: MSIsensor-pro needs a microsatellite list, add references.msisensor_microsatellites"
            }
            if (spec.library == 'cnvkit' && !(spec.normal && spec.tumor)) {
                error "${stage}/${name}: CNVkit needs a normal and a tumor"
            }
            if (spec.library == 'cnvkit' && !(params.references.cnvkit_annotation && params.references.cnvkit_access)) {
                error "${stage}/${name}: CNVkit needs an annotation and an access file, add references.cnvkit_annotation and references.cnvkit_access"
            }
            if (spec.library == 'genefuse' && !params.references.genefuse_cancer_gene_list) {
                error "${stage}/${name}: GeneFuse needs a gene list, add references.genefuse_cancer_gene_list"
            }
            if (spec.library == 'vep' && !params.references.vep_cache) {
                error "${stage}/${name}: VEP needs a cache directory, add references.vep_cache"
            }
            if (stage == 'variant_calling' && spec.bed_file && spec.library in TOOLS[stage] && !(spec.library in BED_CALLERS)) {
                error "${stage}/${name}: ${spec.library} does not support bed_file, only ${BED_CALLERS.join(', ')} do"
            }
        }
    }

    if (stageSteps('calibrate') && !params.references.known_sites) {
        error "calibrate: BQSR needs known sites, add references.known_sites"
    }

    // Reference fasta plus everything next to it (.fai, .dict, bwa/bowtie2 index)
    def fasta_path = file(params.references.fasta, checkIfExists: !workflow.stubRun)
    def fasta = Channel.value(fasta_path)
    def ref_index = Channel.value(
        files("${fasta_path}.*") + files("${fasta_path.parent}/${fasta_path.baseName}.dict")
    )
    // Known sites for BQSR (dbSNP, Mills, 1000G...) with their .tbi/.idx
    def known_sites = Channel.value(
        (params.references.known_sites ?: []).collectMany { vcf ->
            [file(vcf, checkIfExists: !workflow.stubRun)] + files("${vcf}.{tbi,idx}")
        }
    )

    // dbSNP for MuSE with its .tbi
    def dbsnp = Channel.value(
        params.references.dbsnp ? [file(params.references.dbsnp, checkIfExists: !workflow.stubRun)] + files("${params.references.dbsnp}.tbi") : []
    )

    // Microsatellite list for MSIsensor-pro
    def microsatellites = Channel.value(
        params.references.msisensor_microsatellites ? file(params.references.msisensor_microsatellites, checkIfExists: !workflow.stubRun) : []
    )

    // refFlat annotation and access regions for CNVkit
    def cnvkit_annotation = Channel.value(
        params.references.cnvkit_annotation ? file(params.references.cnvkit_annotation, checkIfExists: !workflow.stubRun) : []
    )
    def cnvkit_access = Channel.value(
        params.references.cnvkit_access ? file(params.references.cnvkit_access, checkIfExists: !workflow.stubRun) : []
    )

    // Gene list for GeneFuse
    def gene_list = Channel.value(
        params.references.genefuse_cancer_gene_list ? file(params.references.genefuse_cancer_gene_list, checkIfExists: !workflow.stubRun) : []
    )

    // Cache directory for VEP
    def vep_cache = Channel.value(
        params.references.vep_cache ? file(params.references.vep_cache, checkIfExists: !workflow.stubRun) : []
    )

    def done = Channel.fromList(
        params.inputs.collect { name, s ->
            ["inputs/${name}".toString(), [sample: name], inputFiles(name, s)]
        }
    )

    def trim = link('trim', done).branch { meta, files ->
        fastp: meta.library == 'fastp'
        other: true
    }
    def trimmed = FASTP(trim.fastp).reads
        .mix(TRIM_STUB(trim.other))
    done = done.mix(asRef(trimmed))

    def mapping = link('mapping', done).branch { meta, files ->
        bwa    : meta.library == 'bwa'
        bwa2   : meta.library == 'bwa2'
        bowtie2: meta.library in ['bowtie', 'bowtie2']
        other  : true
    }
    def mapped = BWA(mapping.bwa, fasta, ref_index)
        .mix(BWA2(mapping.bwa2, fasta, ref_index))
        .mix(BOWTIE2(mapping.bowtie2, fasta, ref_index))
        .mix(MAPPING_STUB(mapping.other))
    done = done.mix(asRef(mapped))

    // Picard or Spark is picked inside the module by meta.spark, like COSAP
    def mdup = link('mdup', done).branch { meta, files ->
        markduplicates: meta.library == 'markduplicates'
        other         : true
    }
    def marked = MARKDUPLICATES(mdup.markduplicates).bam
        .mix(MDUP_STUB(mdup.other))
    done = done.mix(asRef(marked))

    def calibrate = link('calibrate', done).branch { meta, files ->
        bqsr : meta.library == 'bqsr'
        other: true
    }
    // The bed file is optional, [] when not given
    def bqsr_in = calibrate.bqsr.map { meta, files -> [meta, files, meta.bed_file ? file(meta.bed_file) : []] }
    def calibrated = BQSR(bqsr_in, fasta, ref_index, known_sites).bam
        .mix(CALIBRATE_STUB(calibrate.other))
    done = done.mix(asRef(calibrated))

    // QC reports are terminal, nothing reads them, so they don't go back into done
    def qc = link('quality_control', done).branch { meta, files ->
        mosdepth: meta.library == 'mosdepth'
        qualimap: meta.library == 'qualimap'
        other   : true
    }
    def withBed = { meta, files -> [meta, files, meta.bed_file ? file(meta.bed_file) : []] }
    MOSDEPTH(qc.mosdepth.map(withBed))
    QUALIMAP(qc.qualimap.map(withBed))
    QC_STUB(qc.other)

    def calling = link('variant_calling', done).branch { meta, files ->
        deepvariant     : meta.library == 'deepvariant'
        haplotypecaller : meta.library == 'haplotypecaller'
        varscan_germline: meta.library == 'varscan_germline'
        mutect2         : meta.library in ['mutect', 'mutect2']   // COSAP takes both names
        varscan         : meta.library in ['varscan', 'varscan2']
        somaticsniper   : meta.library == 'somaticsniper'
        strelka         : meta.library == 'strelka'
        vardict         : meta.library in ['vardict', 'vardictjava']
        muse            : meta.library == 'muse'
        octopus         : meta.library == 'octopus'
        manta           : meta.library == 'manta'
        other           : true
    }
    DEEPVARIANT(calling.deepvariant, fasta, ref_index)
    def called = DEEPVARIANT.out[0]
        .mix(HAPLOTYPECALLER(calling.haplotypecaller, fasta, ref_index))
        .mix(VARSCAN_GERMLINE(calling.varscan_germline, fasta, ref_index))
        .mix(MUTECT2(calling.mutect2.map(withBed), fasta, ref_index).vcf)
        .mix(VARSCAN(calling.varscan.map(withBed), fasta, ref_index).vcf)
        .mix(SOMATICSNIPER(calling.somaticsniper, fasta, ref_index))
        .mix(STRELKA(calling.strelka, fasta, ref_index).vcf)
        .mix(VARDICT(calling.vardict.map(withBed), fasta, ref_index).vcf)
        .mix(MUSE(calling.muse, fasta, ref_index, dbsnp))
        .mix(OCTOPUS(calling.octopus, fasta, ref_index).vcf)
        .mix(MANTA(calling.manta.map(withBed), fasta, ref_index).vcf)
        .mix(CALLING_STUB(calling.other))
    done = done.mix(asRef(called))

    // results/variants.json: every VCF with its labels, for VariantComparator.from_results().
    // gVCFs are left out, they can't be compared as calls.
    called
        .map { row -> [row[0], row[1..-1].flatten()[0]] }
        .filter { meta, vcf -> !vcf.name.endsWith('.g.vcf.gz') }
        .map { meta, vcf ->
            def tool = [mutect: 'mutect2', varscan2: 'varscan'][meta.library] ?: meta.library
            def dir = tool in TOOLS.variant_calling ? "vcf/${tool}" : 'variant_calling'
            [name: meta.id, path: "${params.outdir}/${dir}/${vcf.name}".toString(),
             caller: meta.library, mapper: meta.mapper ?: 'bam', sample: meta.sample]
        }
        .toSortedList { a, b -> a.name <=> b.name }
        .subscribe { list ->
            file(params.outdir).mkdirs()
            file("${params.outdir}/variants.json").text = JsonOutput.prettyPrint(JsonOutput.toJson(list))
        }

    // MSI reports are terminal too
    def msi = link('msi', done).branch { meta, files ->
        msisensor: meta.library == 'msisensor'
        other    : true
    }
    MSISENSORPRO(msi.msisensor, microsatellites)
    MSI_STUB(msi.other)

    // CNV reports are terminal too
    def cnv = link('cnv', done).branch { meta, files ->
        cnvkit: meta.library == 'cnvkit'
        other : true
    }
    CNVKIT(cnv.cnvkit.map(withBed), fasta, ref_index, cnvkit_annotation, cnvkit_access)
    CNV_STUB(cnv.other)

    // Gene fusion reports are terminal too
    def genefusion = link('genefusion', done).branch { meta, files ->
        genefuse: meta.library == 'genefuse'
        other   : true
    }
    GENEFUSE(genefusion.genefuse, fasta, ref_index, gene_list)
    GENEFUSION_STUB(genefusion.other)

    // Annotations are terminal too
    def annotation = link('annotation', done).branch { meta, files ->
        vep  : meta.library == 'vep'
        other: true
    }
    VEP(annotation.vep, fasta, ref_index, vep_cache)
    ANNOTATION_STUB(annotation.other)
}
