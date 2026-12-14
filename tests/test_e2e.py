import json
import shutil
import subprocess
from pathlib import Path

import pytest

from conftest import TRUTH_VCF
from cosap_nx import (MDUP, BamReader, FastqReader, Mapper, Pipeline, PipelineRunner, QualityController, Recalibrator,
                      Trimmer, VariantCaller)

# One full Nextflow run on the chr20 inputs in ../data. Run with: pytest -m slow

INPUTS = Path(__file__).parent.parent.parent / "data"
REF = INPUTS / "refs" / "ucsc.hg19.chr20.unittest.fasta"
BAM = INPUTS / "bam" / "NA12878_S1.chr20.10_10p1mb.bam"
FASTQ_R1 = INPUTS / "fastq" / "NA12878_chr20_R1.fastq.gz"
FASTQ_R2 = INPUTS / "fastq" / "NA12878_chr20_R2.fastq.gz"
# All reads of BAM above, pulled out with samtools fastq. The BAM itself is from bwa 0.6.1
# and MarkDuplicates can't read it, so these go through our BWA first.
DUP_R1 = INPUTS / "fastq" / "NA12878_chr20_10p1mb_R1.fastq.gz"
DUP_R2 = INPUTS / "fastq" / "NA12878_chr20_10p1mb_R2.fastq.gz"
SAMPLE = "NA12878_chr20"
# chr20 slices of COSAP's hg19 known sites, for BQSR
KNOWN_SITES = [
    INPUTS / "refs" / "known_sites" / f"{name}.hg19.chr20.vcf.gz"
    for name in ["Mills_and_1000G_gold_standard.indels", "dbsnp_138", "1000G_phase1.snps.high_confidence"]
]
BED = INPUTS / "bed" / "test_nist.b37_chr20_100kbp_at_10mb.bed"

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(not REF.exists(), reason=f"chr20 inputs not found in {INPUTS}"),
    pytest.mark.skipif(not shutil.which("docker"), reason="docker not found"),
    pytest.mark.skipif(not shutil.which("nextflow"), reason="nextflow not found"),
]


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    """
    BAM -> DeepVariant/HaplotypeCaller/VarScan, FASTQ -> BWA/BWA2 -> DeepVariant/HaplotypeCaller,
    FASTQ -> fastp -> BWA -> HaplotypeCaller, FASTQ -> BWA -> MDUP (Picard/Spark) and
    FASTQ -> BWA -> BQSR (with and without bed), the 3x3 FASTQ 10p1mb -> BWA/BWA2/Bowtie2 ->
    DeepVariant/HaplotypeCaller/VarScan, COSAP's default chain
    FASTQ 10p1mb -> BWA -> MDUP -> BQSR -> HaplotypeCaller, and mosdepth/qualimap QC
    (with and without bed) on the BAM and the BWA output, in one run.
    """
    bam = BamReader(str(BAM), name=f"{SAMPLE}_bam")
    reads = [
        FastqReader(str(FASTQ_R1), read=1, name=SAMPLE),
        FastqReader(str(FASTQ_R2), read=2, name=SAMPLE),
    ]
    bwa = Mapper(library="bwa", input_step=reads, params={"read_groups": {"SM": SAMPLE}})
    bwa2 = Mapper(library="bwa2", input_step=reads, params={"read_groups": {"SM": SAMPLE}})
    # Own sample name, otherwise it would share the bwa_haplotypecaller label in the comparison
    trimmed = Trimmer(input_step=[
        FastqReader(str(FASTQ_R1), read=1, name=f"{SAMPLE}_fastp"),
        FastqReader(str(FASTQ_R2), read=2, name=f"{SAMPLE}_fastp"),
    ])
    fastp_bwa = Mapper(library="bwa", input_step=trimmed, params={"read_groups": {"SM": SAMPLE}})
    # Enough coverage for VarScan (needs 8 reads at a site), so the 3x3 runs on these reads
    dup_reads = [
        FastqReader(str(DUP_R1), read=1, name=f"{SAMPLE}_10p1mb"),
        FastqReader(str(DUP_R2), read=2, name=f"{SAMPLE}_10p1mb"),
    ]
    dup_bwa = Mapper(library="bwa", params={"read_groups": {"SM": SAMPLE}}, input_step=dup_reads)
    dup_bwa2 = Mapper(library="bwa2", params={"read_groups": {"SM": SAMPLE}}, input_step=dup_reads)
    dup_bowtie2 = Mapper(library="bowtie2", params={"read_groups": {"SM": SAMPLE}}, input_step=dup_reads)
    # Same reads under their own name again, so the two HaplotypeCaller labels don't clash
    chain_bwa = Mapper(library="bwa", params={"read_groups": {"SM": SAMPLE}}, input_step=[
        FastqReader(str(DUP_R1), read=1, name=f"{SAMPLE}_10p1mb_chain"),
        FastqReader(str(DUP_R2), read=2, name=f"{SAMPLE}_10p1mb_chain"),
    ])
    chain = Recalibrator(input_step=MDUP(input_step=chain_bwa))

    pipeline = (
        Pipeline(ref_fasta=str(REF), known_sites=[str(p) for p in KNOWN_SITES])
        .add(VariantCaller(library="deepvariant", germline=bam, params={"model_type": "WGS"}))
        .add(VariantCaller(library="haplotypecaller", germline=bam))
        .add(VariantCaller(library="varscan_germline", germline=bam))
        .add(VariantCaller(library="deepvariant", germline=bwa, params={"model_type": "WGS"}))
        .add(VariantCaller(library="haplotypecaller", germline=bwa))
        .add(VariantCaller(library="deepvariant", germline=bwa2, params={"model_type": "WGS"}))
        .add(VariantCaller(library="haplotypecaller", germline=bwa2))
        .add(VariantCaller(library="haplotypecaller", germline=fastp_bwa))
        .add(MDUP(input_step=dup_bwa, name="spark"))
        .add(MDUP(input_step=dup_bwa, name="picard", spark=False))
        .add(MDUP(input_step=dup_bwa, name="picard_mark", spark=False, duplicate_handling_method="mark"))
        .add(Recalibrator(input_step=dup_bwa, name="bqsr"))
        .add(Recalibrator(input_step=dup_bwa, name="bqsr_bed", bed_file=str(BED)))
        .add(VariantCaller(library="deepvariant", germline=dup_bwa, params={"model_type": "WGS"}))
        .add(VariantCaller(library="haplotypecaller", germline=dup_bwa))
        .add(VariantCaller(library="varscan_germline", germline=dup_bwa))
        .add(VariantCaller(library="deepvariant", germline=dup_bwa2, params={"model_type": "WGS"}))
        .add(VariantCaller(library="haplotypecaller", germline=dup_bwa2))
        .add(VariantCaller(library="varscan_germline", germline=dup_bwa2))
        .add(VariantCaller(library="deepvariant", germline=dup_bowtie2, params={"model_type": "WGS"}))
        .add(VariantCaller(library="haplotypecaller", germline=dup_bowtie2))
        .add(VariantCaller(library="varscan_germline", germline=dup_bowtie2))
        .add(VariantCaller(library="haplotypecaller", germline=chain))
        .add(QualityController(library="mosdepth", input_step=bam))
        .add(QualityController(library="mosdepth", input_step=bam, bed_file=str(BED), name="mosdepth_bed"))
        .add(QualityController(library="qualimap", input_step=dup_bwa))
        .add(QualityController(library="qualimap", input_step=bam, bed_file=str(BED), name="qualimap_bed"))
    )
    workdir = tmp_path_factory.mktemp("work")
    params = pipeline.build(workdir=str(workdir), cpus=8, memory="12 GB")
    return PipelineRunner().run_pipeline(params, resume=False, compare=True, truth_vcf=str(TRUTH_VCF))


def count_records(vcf, pass_only=False):
    cmd = ["bcftools", "view", "-H", str(vcf)]
    if pass_only:
        cmd[2:2] = ["-f", "PASS"]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return len(out.splitlines())


def count_reads(bam, flag=None):
    cmd = ["samtools", "view", "-c", str(bam)]
    if flag:
        cmd[3:3] = ["-f", flag]
    return int(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout)


def dup_metrics(path):
    # The table row under the LIBRARY header, same layout for Picard and Spark
    lines = path.read_text().splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith("LIBRARY"))
    return dict(zip(lines[i].split("\t"), lines[i + 1].split("\t")))


def f1_vs_truth(results, sample, pipeline):
    # Written by run_pipeline(compare=True)
    metrics = results / "comparison" / sample / "metrics_vs_truth.json"
    return json.loads(metrics.read_text())[pipeline]["f1"]


def test_bam_deepvariant(results):
    vcf = results / "vcf" / "deepvariant" / f"{SAMPLE}_bam_deepvariant.vcf.gz"

    assert count_records(vcf) == 288
    assert count_records(vcf, pass_only=True) == 238
    assert f1_vs_truth(results, f"{SAMPLE}_bam", "bam_deepvariant") == 0.9374


def test_bam_haplotypecaller(results):
    vcf = results / "vcf" / "haplotypecaller" / f"{SAMPLE}_bam_haplotypecaller.vcf.gz"

    assert count_records(vcf) == 247
    assert f1_vs_truth(results, f"{SAMPLE}_bam", "bam_haplotypecaller") == 0.9325


def test_bam_varscan_germline(results):
    # SNPs only: nearly all misses are the truth set's 34 indels
    vcf = results / "vcf" / "varscan_germline" / f"{SAMPLE}_bam_varscan_germline.vcf.gz"

    assert count_records(vcf) == 210
    assert f1_vs_truth(results, f"{SAMPLE}_bam", "bam_varscan_germline") == 0.8684


def test_fastq_deepvariant(results):
    vcf = results / "vcf" / "deepvariant" / f"{SAMPLE}_bwa_deepvariant.vcf.gz"

    assert (results / "bam" / "bwa" / f"{SAMPLE}_bwa.bam").exists()
    assert count_records(vcf) == 24
    assert count_records(vcf, pass_only=True) == 23


def test_fastq_haplotypecaller(results):
    vcf = results / "vcf" / "haplotypecaller" / f"{SAMPLE}_bwa_haplotypecaller.vcf.gz"

    assert count_records(vcf) == 16


def test_fastq_bwa2_deepvariant(results):
    vcf = results / "vcf" / "deepvariant" / f"{SAMPLE}_bwa2_deepvariant.vcf.gz"

    assert (results / "bam" / "bwa2" / f"{SAMPLE}_bwa2.bam").exists()
    assert count_records(vcf) == 24


def test_fastq_bwa2_haplotypecaller(results):
    vcf = results / "vcf" / "haplotypecaller" / f"{SAMPLE}_bwa2_haplotypecaller.vcf.gz"

    assert count_records(vcf) == 16


def test_fastp_haplotypecaller(results):
    # fastp drops most of the 382 reads, the same 16 sites are called with less depth
    vcf = results / "vcf" / "haplotypecaller" / f"{SAMPLE}_fastp_bwa_haplotypecaller.vcf.gz"

    assert (results / "fastq" / "fastp" / f"trimmed_{SAMPLE}_fastp_1.fastq.gz").exists()
    assert count_records(vcf) == 16
    assert f1_vs_truth(results, f"{SAMPLE}_fastp", "bwa_haplotypecaller") == 0.1004


def test_markduplicates(results):
    mdup = results / "bam" / "mdup"

    # Picard and Spark find the same duplicates
    picard = dup_metrics(mdup / "mdup_picard.bam_metrics")
    assert picard == dup_metrics(mdup / "mdup_spark.bam_metrics")
    assert picard["READ_PAIR_DUPLICATES"] == "99"
    assert picard["UNPAIRED_READ_DUPLICATES"] == "23"

    # Spark also removes the 23 unmapped mates of the unpaired duplicates
    assert count_reads(mdup / "mdup_picard.bam") == 51480
    assert count_reads(mdup / "mdup_spark.bam") == 51457

    # Mark only: nothing removed, 99 * 2 + 23 reads flagged
    assert count_reads(mdup / "mdup_picard_mark.bam") == 51701
    assert count_reads(mdup / "mdup_picard_mark.bam", flag="1024") == 221


def test_bqsr(results):
    calibrated = results / "bam" / "calibrate"

    assert (calibrated / "calibration_table_bqsr.table").exists()
    assert count_reads(calibrated / "calibrated_bqsr.bam") == 51701
    # With a bed file ApplyBQSR only writes the reads inside it
    assert count_reads(calibrated / "calibrated_bqsr_bed.bam") == 4725


def test_comparison_per_sample(results):
    # The FASTQ sample has the 2x2: bwa/bwa2 x deepvariant/haplotypecaller
    overlap = json.loads((results / "comparison" / SAMPLE / "overlap_summary.json").read_text())

    assert len(overlap) == 6
    assert overlap["bwa2_deepvariant_vs_bwa_deepvariant"]["jaccard_similarity"] == 1.0


def test_preprocessing_chain(results):
    plain = results / "vcf" / "haplotypecaller" / f"{SAMPLE}_10p1mb_bwa_haplotypecaller.vcf.gz"
    chain = results / "vcf" / "haplotypecaller" / f"{SAMPLE}_10p1mb_chain_bwa_haplotypecaller.vcf.gz"

    assert (results / "bam" / "calibrate" / f"calibrated_{SAMPLE}_10p1mb_chain_bwa.bam").exists()
    assert count_records(plain) == 249
    assert f1_vs_truth(results, f"{SAMPLE}_10p1mb", "bwa_haplotypecaller") == 0.9328
    # MDUP + BQSR find the one truth indel plain misses (10008921 C>CA) and add one false positive
    assert count_records(chain) == 251
    assert f1_vs_truth(results, f"{SAMPLE}_10p1mb_chain", "bwa_haplotypecaller") == 0.9331


def test_matrix_3x3(results):
    # FASTQ 10p1mb -> bwa/bwa2/bowtie2 x deepvariant/haplotypecaller/varscan_germline, all scored vs truth
    comparison = results / "comparison" / f"{SAMPLE}_10p1mb"
    overlap = json.loads((comparison / "overlap_summary.json").read_text())
    f1 = {name: m["f1"] for name, m in json.loads((comparison / "metrics_vs_truth.json").read_text()).items()}

    assert len(overlap) == 36
    # BWA-MEM2 gives the same calls as BWA here; VarScan calls SNPs only, so it misses the 34 truth indels
    assert f1 == {
        "bwa_deepvariant": 0.9283, "bwa_haplotypecaller": 0.9328, "bwa_varscan_germline": 0.8785,
        "bwa2_deepvariant": 0.9283, "bwa2_haplotypecaller": 0.9328, "bwa2_varscan_germline": 0.8785,
        "bowtie2_deepvariant": 0.9328, "bowtie2_haplotypecaller": 0.9487, "bowtie2_varscan_germline": 0.8526,
    }
    assert overlap["bwa2_varscan_germline_vs_bwa_varscan_germline"]["jaccard_similarity"] == 1.0
    assert count_records(results / "vcf" / "varscan_germline" / f"{SAMPLE}_10p1mb_bwa_varscan_germline.vcf.gz") == 205


def mosdepth_summary(path):
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    return {row[0]: dict(zip(rows[0], row)) for row in rows[1:]}


def qualimap_value(path, key):
    line = next(line for line in path.read_text().splitlines() if line.strip().startswith(f"{key} = "))
    return line.split(" = ")[1].split()[0].replace(",", "")


def test_mosdepth(results):
    qc = results / "bamqc" / "mosdepth"

    # The BAM covers 100 kb of chr20, so the mean over the whole chromosome is low
    summary = mosdepth_summary(qc / f"{SAMPLE}_bam.mosdepth.summary.txt")
    assert summary["total"]["bases"] == "5185835"
    assert summary["total"]["mean"] == "0.08"
    # With the bed it also reports the regions
    summary = mosdepth_summary(qc / "mosdepth_bed.mosdepth.summary.txt")
    assert summary["total_region"]["mean"] == "49.38"
    assert (qc / "mosdepth_bed.regions.bed.gz").exists()


def test_qualimap(results):
    qc = results / "bamqc" / "qualimap"

    # Same counts as samtools on our BWA output: qualimap's reads are the primary ones
    report = qc / f"{SAMPLE}_10p1mb_bwa" / "genome_results.txt"
    assert (qc / f"{SAMPLE}_10p1mb_bwa" / "qualimapReport.html").exists()
    bam = results / "bam" / "bwa" / f"{SAMPLE}_10p1mb_bwa.bam"
    assert count_reads(bam) == 51701
    assert int(qualimap_value(report, "number of reads")) == 51701 - count_reads(bam, flag="2048") == 51678
    assert qualimap_value(report, "number of supplementary alignments") == "23"
    # With the bed, the reads inside the regions
    report = qc / "qualimap_bed" / "genome_results.txt"
    assert qualimap_value(report, "number of reads") == "52035"
    assert qualimap_value(report, "regions size") == "8999"
    assert qualimap_value(report, "mean coverageData") == "49.5101X"
