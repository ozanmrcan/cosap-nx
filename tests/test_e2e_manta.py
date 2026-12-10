import json
import subprocess

import pytest

from cosap_nx import BamReader, Pipeline, PipelineRunner, VariantCaller
import test_e2e_somatic
from test_e2e_somatic import HC_BED, INPUTS, REF, count_records

# Manta on the same SEQC2 tumor/normal pair as test_e2e_somatic.py. Run with: pytest -m slow
#
# The slice's header has chr17 only, but some reads keep SA tags pointing at other
# chromosomes, and Manta stops on those. The .sv.bam copies are the same reads with the
# non-chr17 SA entries removed (samtools view -h | awk | samtools view -b).
NORMAL = INPUTS / "bam" / "seqc2" / "WGS_FD_N_1.chr17_79_81mb.sv.bam"
TUMOR = INPUTS / "bam" / "seqc2" / "WGS_FD_T_1.chr17_79_81mb.sv.bam"

# Truth: the SEQC2 high-confidence somatic SV set (Talsania et al. 2022, Genome Biology,
# Additional file 4 / Table S4, 1788 SVs), cut to the SVs with a breakpoint in chr17:79-81 Mb:
# 10 SVs, mostly small long-read-only deletions and insertions, and translocations to chr2
# that the chr17-only slice can't show.
SV_TRUTH = INPUTS / "benchmark" / "seqc2" / "sv" / "talsania2022_high_confidence_sv.chr17_79_81mb.tsv"
# A call matches a truth breakpoint within this many bp (truvari's default refdist)
SLOP = 500

pytestmark = test_e2e_somatic.pytestmark + [
    pytest.mark.skipif(not TUMOR.exists() or not SV_TRUTH.exists(), reason="Manta-ready SEQC2 BAMs or SV truth not found"),
]


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    """Manta tumor + normal, tumor-only, and tumor + normal with a bed file."""
    normal = BamReader(str(NORMAL), name="seqc2_normal")
    tumor = BamReader(str(TUMOR), name="seqc2_tumor")

    pipeline = (
        Pipeline(ref_fasta=str(REF))
        .add(VariantCaller(library="manta", germline=normal, tumor=tumor))
        .add(VariantCaller(library="manta", tumor=tumor))
        .add(VariantCaller(library="manta", germline=normal, tumor=tumor, bed_file=str(HC_BED), name="manta_bed"))
    )
    workdir = tmp_path_factory.mktemp("work")
    params = pipeline.build(workdir=str(workdir), cpus=8, memory="12 GB")
    return PipelineRunner().run_pipeline(params, resume=False)


def breakpoints(vcf, pass_only=True):
    # chr17 positions of every record (and END for DEL/DUP/INV), PASS only by default
    cmd = ["bcftools", "query", "-f", "%CHROM\t%POS\t%INFO/END\n", str(vcf)]
    if pass_only:
        cmd[2:2] = ["-i", 'FILTER="PASS"']
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    points = []
    for line in out.splitlines():
        chrom, pos, end = line.split("\t")
        points.append(int(pos))
        if end != ".":
            points.append(int(end))
    return points


def recovered(vcf):
    # Truth SVs with a chr17 breakpoint within SLOP of a PASS call
    calls = breakpoints(vcf)
    found = []
    for line in SV_TRUTH.read_text().splitlines()[1:]:
        sv_id, chrom1, pos1, chrom2, pos2 = line.split("\t")[:5]
        truth = [int(p) for c, p in [(chrom1, pos1), (chrom2, pos2)] if c == "chr17"]
        if any(abs(t - c) <= SLOP for t in truth for c in calls):
            found.append(sv_id)
    return found


def test_manta_paired(results):
    # No somatic SV passes in the window: the truth SVs here are mostly small long-read-only
    # calls, and the translocations' chr2 side isn't in the slice
    vcf = results / "vcf" / "manta" / "seqc2_normal_seqc2_tumor_manta.vcf.gz"

    assert count_records(vcf) == 0
    assert recovered(vcf) == []


def test_manta_paired_other(results):
    # Germline SVs of the pair, and the candidates the somatic and diploid calls come from
    out = results / "vcf" / "manta"
    name = "seqc2_normal_seqc2_tumor_manta"

    assert count_records(out / f"diploidSV_{name}.vcf.gz") == 12
    assert count_records(out / f"diploidSV_{name}.vcf.gz", pass_only=True) == 10
    assert count_records(out / f"candidateSV_{name}.vcf.gz") == 147
    assert count_records(out / f"candidateSmallIndels_{name}.vcf.gz") == 119


def test_manta_tumor_only(results):
    # COSAP's mode: tumorSV, germline SVs included. Its tandem duplication at 80,024,312
    # sits on the truth's 616 bp somatic insertion at 80,024,463.
    vcf = results / "vcf" / "manta" / "seqc2_tumor_manta.vcf.gz"

    assert count_records(vcf) == 19
    assert count_records(vcf, pass_only=True) == 18
    assert recovered(vcf) == ["chr17_80024463_chr17_80024463_+-"]
    assert not (results / "vcf" / "manta" / "diploidSV_seqc2_tumor_manta.vcf.gz").exists()


def test_manta_bed(results):
    # The bed goes in bgzipped as --callRegions, in exome mode like COSAP
    vcf = results / "vcf" / "manta" / "manta_bed.vcf.gz"
    header = subprocess.run(["bcftools", "view", "-h", str(vcf)], capture_output=True, text=True, check=True).stdout

    assert f"--callRegions {HC_BED.name}.gz --exome" in header
    assert count_records(vcf) == 0
    assert count_records(results / "vcf" / "manta" / "diploidSV_manta_bed.vcf.gz") == 12


def test_variants_json(results):
    entries = json.loads((results / "variants.json").read_text())

    assert sorted((e["name"], e["caller"], e["sample"]) for e in entries) == [
        ("manta_bed", "manta", "seqc2_normal"),
        ("seqc2_normal_seqc2_tumor_manta", "manta", "seqc2_normal"),
        ("seqc2_tumor_manta", "manta", "seqc2_tumor"),
    ]
