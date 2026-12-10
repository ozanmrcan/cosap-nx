import csv

import pytest

from cosap_nx import Annotator, BamReader, Pipeline, PipelineRunner, VariantCaller
import test_e2e_somatic
from test_e2e_somatic import INPUTS, NORMAL, REF, TUMOR

# VEP on the Mutect2 calls of the SEQC2 tumor/normal pair (same pair as test_e2e_somatic.py),
# both in one run: BAMs -> Mutect2 -> VEP. Run with: pytest -m slow
#
# Ensembl VEP 116 GRCh38 indexed cache, only chromosome 17 unpacked (info.txt + 17/).
VEP_CACHE = INPUTS / "refs" / "vep"

pytestmark = test_e2e_somatic.pytestmark + [
    pytest.mark.skipif(not (VEP_CACHE / "homo_sapiens" / "116_GRCh38" / "17").exists(), reason="VEP cache not found"),
]


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    normal = BamReader(str(NORMAL), name="seqc2_normal")
    tumor = BamReader(str(TUMOR), name="seqc2_tumor")
    mutect = VariantCaller(library="mutect2", germline=normal, tumor=tumor)

    pipeline = Pipeline(ref_fasta=str(REF), vep_cache=str(VEP_CACHE)).add(Annotator(input_step=mutect, library="vep"))
    workdir = tmp_path_factory.mktemp("work")
    params = pipeline.build(workdir=str(workdir), cpus=4, memory="8 GB")
    return PipelineRunner().run_pipeline(params, resume=False)


def rows(path):
    """VEP's --tab output: ## header lines, then a #Uploaded_variation header row."""
    with open(path) as f:
        lines = [line for line in f if not line.startswith("##")]
    lines[0] = lines[0].lstrip("#")
    return list(csv.DictReader(lines, delimiter="\t"))


@pytest.fixture(scope="module")
def table(results):
    out = results / "annotation" / "vep"
    name = "seqc2_normal_seqc2_tumor_mutect2_vep"
    assert (out / f"annotated_{name}.tsv_summary.html").exists()
    return rows(out / f"annotated_{name}.tsv")


def canonical(table, location):
    """The rows of a variant on canonical transcripts, by gene."""
    return {r["SYMBOL"]: r for r in table if r["Location"] == location and r["CANONICAL"] == "YES"}


def test_every_call_annotated(table):
    # Every one of Mutect2's 167 records (PASS and filtered, VEP reads them all), one row per
    # variant and overlapping transcript or regulatory feature
    assert len({r["Uploaded_variation"] for r in table}) == 167
    assert len(table) == 3498
    genes = {r["SYMBOL"] for r in table} - {"-"}
    assert {"TBC1D16", "RBFOX3", "CCDC40", "RPTOR", "RNF213", "GAA", "CARD14"} <= genes


def test_stop_gained(table):
    # SEQC2 truth SNV chr17:80050160 G>T is the only HIGH-impact call: a stop in CCDC40
    # (MANE Select NM_017950.4, exon 7/20, c.1036G>T p.Glu346Ter)
    high = {r["Uploaded_variation"] for r in table if r["IMPACT"] == "HIGH"}
    assert high == {"chr17_80050160_G/T"}
    row = canonical(table, "chr17:80050160")["CCDC40"]
    assert row["Consequence"] == "stop_gained"
    assert row["MANE_SELECT"] == "NM_017950.4"
    assert row["EXON"] == "7/20"
    assert row["Amino_acids"] == "E/*"
    assert row["HGVSc"].endswith(":c.1036G>T")
    assert row["HGVSp"].endswith(":p.Glu346Ter")
    assert row["REF_ALLELE"] == "G"


@pytest.mark.parametrize("location, gene, intron, rsid", [
    ("chr17:79986834", "TBC1D16", "3/11", "rs185939904"),
    ("chr17:80294163", "RNF213", "8/67", "rs752475961"),
    ("chr17:79268334", "RBFOX3", "3/14", ""),  # truth deletion CA>C, VEP's position is the deleted base
])
def test_truth_variants(table, location, gene, intron, rsid):
    # Intronic SEQC2 truth variants, with the dbSNP IDs the truth VCF also lists
    row = canonical(table, location)[gene]
    assert row["Consequence"] == "intron_variant"
    assert row["INTRON"] == intron
    assert row["IMPACT"] == "MODIFIER"
    if rsid:
        assert rsid in row["Existing_variation"].split(",")
