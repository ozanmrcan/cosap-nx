import json
import shutil
import subprocess
from pathlib import Path

import pytest

from cosap_nx import BamReader, MSICaller, Pipeline, PipelineRunner, VariantCaller

# One full Nextflow run of Mutect2, VarScan somatic, SomaticSniper, Strelka, VarDict, MuSE and MSIsensor-pro on a real tumor/normal pair. Run with: pytest -m slow
#
# SEQC2 somatic reference (Fang et al. 2021): HCC1395 breast cancer cell line (tumor) and
# HCC1395BL (normal, same patient), WGS from Fudan (WGS_FD_T_1 / WGS_FD_N_1), cut to
# chr17:79-81 Mb on a chr17-only GRCh38 reference. The truth set is their high-confidence
# somatic SNVs + indels (v1.2.1) in that region: 105 SNVs and 2 indels.

INPUTS = Path(__file__).parent.parent.parent / "data"
REF = INPUTS / "refs" / "Homo_sapiens_assembly38.chr17.fasta"
TUMOR = INPUTS / "bam" / "seqc2" / "WGS_FD_T_1.chr17_79_81mb.bam"
NORMAL = INPUTS / "bam" / "seqc2" / "WGS_FD_N_1.chr17_79_81mb.bam"
TRUTH_VCF = INPUTS / "benchmark" / "seqc2" / "seqc2_somatic_truth_v1.2.1.chr17_79_81mb.vcf.gz"
# High-confidence regions of the truth set, calls outside it can't be scored
HC_BED = INPUTS / "benchmark" / "seqc2" / "High-Confidence_Regions_v1.2.chr17_79_81mb.bed"
# GATK bundle's hg38 dbSNP 138 (COSAP's) in chr17:79-81 Mb, for MuSE
DBSNP = INPUTS / "refs" / "known_sites" / "Homo_sapiens_assembly38.dbsnp138.chr17_79_81mb.vcf.gz"
# msisensor-pro scan of the chr17 reference, for MSIsensor-pro
MICROSATELLITES = INPUTS / "refs" / "msisensor" / "Homo_sapiens_assembly38.chr17.list"

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(not TUMOR.exists(), reason=f"SEQC2 inputs not found in {INPUTS}"),
    pytest.mark.skipif(not shutil.which("docker"), reason="docker not found"),
    pytest.mark.skipif(not shutil.which("nextflow"), reason="nextflow not found"),
]


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    """Mutect2 tumor + normal, tumor-only, and tumor + normal with a bed file; VarScan with and without the bed; SomaticSniper; Strelka; VarDict; MuSE; MSIsensor-pro."""
    normal = BamReader(str(NORMAL), name="seqc2_normal")
    tumor = BamReader(str(TUMOR), name="seqc2_tumor")

    pipeline = (
        Pipeline(ref_fasta=str(REF), dbsnp=str(DBSNP), msisensor_microsatellites=str(MICROSATELLITES))
        .add(VariantCaller(library="mutect2", germline=normal, tumor=tumor))
        .add(VariantCaller(library="mutect2", tumor=tumor))
        .add(VariantCaller(library="mutect2", germline=normal, tumor=tumor, bed_file=str(HC_BED), name="paired_bed"))
        .add(VariantCaller(library="varscan", germline=normal, tumor=tumor))
        .add(VariantCaller(library="varscan", germline=normal, tumor=tumor, bed_file=str(HC_BED), name="varscan_bed"))
        .add(VariantCaller(library="somaticsniper", germline=normal, tumor=tumor))
        .add(VariantCaller(library="strelka", germline=normal, tumor=tumor))
        .add(VariantCaller(library="vardict", germline=normal, tumor=tumor, bed_file=str(HC_BED)))
        .add(VariantCaller(library="muse", germline=normal, tumor=tumor))
        .add(MSICaller(library="msisensor", normal=normal, tumor=tumor))
    )
    workdir = tmp_path_factory.mktemp("work")
    params = pipeline.build(workdir=str(workdir), cpus=8, memory="12 GB")
    return PipelineRunner().run_pipeline(params, resume=False)


def count_records(vcf, pass_only=False):
    cmd = ["bcftools", "view", "-H", str(vcf)]
    if pass_only:
        cmd[2:2] = ["-f", "PASS"]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return len(out.splitlines())


def score(vcf, tmp_path):
    # PASS (or unfiltered) calls inside the high-confidence regions against the truth set: (TP, FP, FN)
    calls = tmp_path / "pass.vcf.gz"
    subprocess.run(["bcftools", "view", "-f", "PASS,.", "-R", str(HC_BED), str(vcf), "-Oz", "-o", str(calls), "--write-index"],
                   check=True, capture_output=True)
    out = subprocess.run(["bcftools", "isec", "-n", "+1", "-c", "none", str(calls), str(TRUTH_VCF)],
                         capture_output=True, text=True, check=True).stdout
    flags = [line.split("\t")[-1] for line in out.splitlines()]
    return flags.count("11"), flags.count("10"), flags.count("01")


def test_mutect2_paired(results, tmp_path):
    vcf = results / "vcf" / "mutect2" / "seqc2_normal_seqc2_tumor_mutect2.vcf.gz"

    assert count_records(vcf, pass_only=True) == 113
    assert score(vcf, tmp_path) == (104, 3, 3)


def test_mutect2_split(results):
    # COSAP's SelectVariants split of the PASS calls
    out = results / "vcf" / "mutect2"
    name = "seqc2_normal_seqc2_tumor_mutect2"

    assert count_records(out / f"unfiltered_{name}.vcf.gz") == count_records(out / f"{name}.vcf.gz")
    assert count_records(out / f"snp_{name}.vcf.gz") == 107
    assert count_records(out / f"indel_{name}.vcf.gz") == 5
    assert count_records(out / f"other_variants_{name}.vcf.gz") == 1


def test_mutect2_tumor_only(results, tmp_path):
    # Without the normal (and no germline resource or panel of normals, like COSAP)
    # the germline variants come out as somatic: recall stays, precision drops
    vcf = results / "vcf" / "mutect2" / "seqc2_tumor_mutect2.vcf.gz"

    assert score(vcf, tmp_path) == (101, 2362, 6)


def test_mutect2_bed(results, tmp_path):
    # Calling only inside the high-confidence regions finds the same calls there,
    # and the 6 PASS calls outside them are gone
    vcf = results / "vcf" / "mutect2" / "paired_bed.vcf.gz"

    assert count_records(vcf, pass_only=True) == 107
    assert score(vcf, tmp_path) == (104, 3, 3)


def test_varscan_paired(results, tmp_path):
    # Main file: SNPs + indels that processSomatic marks Somatic. All of VarScan's records are PASS.
    vcf = results / "vcf" / "varscan" / "seqc2_normal_seqc2_tumor_varscan.vcf.gz"

    assert count_records(vcf) == 246
    assert score(vcf, tmp_path) == (100, 92, 7)


def test_varscan_files(results, tmp_path):
    out = results / "vcf" / "varscan"
    name = "seqc2_normal_seqc2_tumor_varscan"

    # The main file is the two .Somatic files together
    assert count_records(out / f"snp_{name}.Somatic.vcf.gz") == 220
    assert count_records(out / f"indel_{name}.Somatic.vcf.gz") == 26
    # COSAP's step output, the raw SNP file, has germline and LOH sites too
    assert count_records(out / f"snp_{name}.vcf.gz") == 4488
    assert score(out / f"snp_{name}.vcf.gz", tmp_path) == (99, 3984, 8)
    # processSomatic's high-confidence subset
    assert score(out / f"snp_{name}.Somatic.hc.vcf.gz", tmp_path) == (95, 25, 12)


def test_varscan_bed(results, tmp_path):
    # mpileup only inside the high-confidence regions: same calls there
    vcf = results / "vcf" / "varscan" / "varscan_bed.vcf.gz"

    assert count_records(vcf) == 192
    assert score(vcf, tmp_path) == (100, 92, 7)


def test_somaticsniper_paired(results, tmp_path):
    # SomaticSniper leaves FILTER empty, every record counts
    vcf = results / "vcf" / "somaticsniper" / "seqc2_normal_seqc2_tumor_somaticsniper.vcf.gz"

    assert count_records(vcf) == 250
    assert score(vcf, tmp_path) == (97, 95, 10)


def test_strelka_paired(results, tmp_path):
    # SNVs + indels; almost every other record is LowEVS
    vcf = results / "vcf" / "strelka" / "seqc2_normal_seqc2_tumor_strelka.vcf.gz"

    assert count_records(vcf) == 3013
    assert count_records(vcf, pass_only=True) == 109
    assert score(vcf, tmp_path) == (101, 3, 6)


def test_strelka_split(results):
    # Strelka's own SNV and indel files
    out = results / "vcf" / "strelka"
    name = "seqc2_normal_seqc2_tumor_strelka"

    assert count_records(out / f"snp_{name}.vcf.gz") == 2687
    assert count_records(out / f"indel_{name}.vcf.gz") == 326


def test_vardict_paired(results, tmp_path):
    # Records VarDict marks StrongSomatic or LikelySomatic, in the high-confidence regions (VarDict needs a bed)
    vcf = results / "vcf" / "vardict" / "seqc2_normal_seqc2_tumor_vardict.vcf.gz"

    assert count_records(vcf) == 510
    assert count_records(vcf, pass_only=True) == 244
    assert score(vcf, tmp_path) == (102, 141, 5)


def test_vardict_all(results, tmp_path):
    # COSAP's step output, var2vcf's whole file, has the germline and LOH sites too, mostly PASS
    vcf = results / "vcf" / "vardict" / "all_seqc2_normal_seqc2_tumor_vardict.vcf.gz"

    assert count_records(vcf) == 5109
    assert score(vcf, tmp_path) == (102, 4489, 5)


def test_muse_paired(results, tmp_path):
    # SNVs only, so both truth indels are missed. The non-PASS records are MuSE's Tier1-5.
    vcf = results / "vcf" / "muse" / "seqc2_normal_seqc2_tumor_muse.vcf.gz"

    assert count_records(vcf) == 112
    assert count_records(vcf, pass_only=True) == 98
    assert score(vcf, tmp_path) == (96, 0, 11)


def test_msisensor(results):
    # No MSI truth for HCC1395, only a sanity check: it is microsatellite-stable, so a low score.
    # 1754 listed sites in chr17:79-81 Mb, 1352 with enough coverage in both BAMs.
    out = results / "msi" / "msisensor"
    name = "msi_seqc2_normal_seqc2_tumor_msisensor.txt"

    assert all((out / f"{name}{suffix}").exists() for suffix in ["", "_all", "_dis", "_unstable"])
    header, row = (out / name).read_text().splitlines()
    assert header.split() == ["Total_Number_of_Sites", "Number_of_Unstable_Sites", "%"]
    sites, unstable, percent = row.split()
    assert (int(sites), int(unstable), float(percent)) == (1352, 49, 3.62)
    assert float(percent) < 10


def test_variants_json(results):
    entries = json.loads((results / "variants.json").read_text())

    assert sorted((e["name"], e["sample"], e["mapper"]) for e in entries) == [
        ("paired_bed", "seqc2_normal", "bam"),
        ("seqc2_normal_seqc2_tumor_muse", "seqc2_normal", "bam"),
        ("seqc2_normal_seqc2_tumor_mutect2", "seqc2_normal", "bam"),
        ("seqc2_normal_seqc2_tumor_somaticsniper", "seqc2_normal", "bam"),
        ("seqc2_normal_seqc2_tumor_strelka", "seqc2_normal", "bam"),
        ("seqc2_normal_seqc2_tumor_vardict", "seqc2_normal", "bam"),
        ("seqc2_normal_seqc2_tumor_varscan", "seqc2_normal", "bam"),
        ("seqc2_tumor_mutect2", "seqc2_tumor", "bam"),
        ("varscan_bed", "seqc2_normal", "bam"),
    ]
