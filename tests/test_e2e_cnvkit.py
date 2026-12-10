import csv

import pytest

from cosap_nx import BamReader, CNVCaller, Pipeline, PipelineRunner
import test_e2e_somatic
from test_e2e_somatic import INPUTS, NORMAL, REF, TUMOR

# CNVkit on the same SEQC2 tumor/normal pair as test_e2e_somatic.py. Run with: pytest -m slow
#
# No CNV truth for a 2 Mb slice, so this is only a sanity check (like MSIsensor-pro):
# both modes run, the outputs are there, and the numbers below are pinned.

# UCSC hg38 refFlat.txt cut to chr17, and cnvkit.py access -s 5000 on the chr17 reference
# (COSAP's cnvkit_hg38_refFlat.txt and cnvkit_hg38_access-5kb.bed)
ANNOTATION = INPUTS / "refs" / "cnvkit" / "cnvkit_hg38_refFlat.chr17.txt"
ACCESS = INPUTS / "refs" / "cnvkit" / "cnvkit_hg38_access-5kb.chr17.bed"

pytestmark = test_e2e_somatic.pytestmark + [
    pytest.mark.skipif(not ANNOTATION.exists() or not ACCESS.exists(), reason="CNVkit reference files not found"),
]


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    """CNVkit with the slice as targets, and in WGS mode."""
    workdir = tmp_path_factory.mktemp("work")
    bed = workdir / "chr17_79_81mb.bed"
    bed.write_text("chr17\t79000000\t81000000\n")
    normal = BamReader(str(NORMAL), name="seqc2_normal")
    tumor = BamReader(str(TUMOR), name="seqc2_tumor")

    pipeline = (
        Pipeline(ref_fasta=str(REF), cnvkit_annotation=str(ANNOTATION), cnvkit_access=str(ACCESS))
        .add(CNVCaller(library="cnvkit", normal=normal, tumor=tumor, bed_file=str(bed)))
        .add(CNVCaller(library="cnvkit", normal=normal, tumor=tumor, name="cnvkit_wgs"))
    )
    params = pipeline.build(workdir=str(workdir), cpus=8, memory="12 GB")
    return PipelineRunner().run_pipeline(params, resume=False)


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_cnvkit_targets(results):
    # Bed as targets (CNVkit's default hybrid mode): 752 bins in the slice, 4 segments, all copy number 2.
    # The 6 genes genemetrics reports are small shifts (|log2| < 0.4), no real gain or loss.
    out = results / "cnv" / "cnvkit"
    name = "seqc2_normal_seqc2_tumor_cnvkit"
    batch = out / name
    assert (batch / "reference.cnn").exists()

    assert len(rows(batch / "WGS_FD_T_1.chr17_79_81mb.cnr")) == 752
    segments = rows(batch / "WGS_FD_T_1.chr17_79_81mb.call.cns")
    assert len(segments) == 4
    assert {s["cn"] for s in segments} == {"2"}

    genes = {g["gene"]: float(g["log2"]) for g in rows(out / f"cnv_{name}.txt")}
    assert sorted(genes) == ["C1QTNF1-AS1", "CARD14", "CHMP6", "GAA", "LOC400627", "SGSH"]
    assert genes["GAA"] == pytest.approx(0.2162, abs=1e-3)
    assert genes["C1QTNF1-AS1"] == pytest.approx(-0.2034, abs=1e-3)
    assert all(abs(v) < 0.4 for v in genes.values())


def test_cnvkit_wgs(results):
    # No bed: --method wgs with the access file as targets, 50 kb bins over the slice, one flat segment
    out = results / "cnv" / "cnvkit"
    batch = out / "cnvkit_wgs"
    assert (batch / "reference.cnn").exists()

    assert len(rows(batch / "WGS_FD_T_1.chr17_79_81mb.cnr")) == 40
    segments = rows(batch / "WGS_FD_T_1.chr17_79_81mb.call.cns")
    assert len(segments) == 1 and segments[0]["cn"] == "2"
    assert rows(out / "cnv_cnvkit_wgs.txt") == []
