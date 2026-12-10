import pytest

from cosap_nx import BamReader, Pipeline, PipelineRunner, VariantCaller
import test_e2e_somatic
from test_e2e_somatic import NORMAL, REF, TUMOR, count_records, score

# Octopus on the same SEQC2 tumor/normal pair as test_e2e_somatic.py. Run with: pytest -m long
# Kept apart because it takes about 35 min: Octopus works through the 2 Mb on one core,
# whatever --threads says.

# Same skips as the somatic tests, but marked long instead of slow
pytestmark = [pytest.mark.long] + [m for m in test_e2e_somatic.pytestmark if m.name == "skipif"]


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    normal = BamReader(str(NORMAL), name="seqc2_normal")
    tumor = BamReader(str(TUMOR), name="seqc2_tumor")

    pipeline = Pipeline(ref_fasta=str(REF)).add(VariantCaller(library="octopus", germline=normal, tumor=tumor))
    workdir = tmp_path_factory.mktemp("work")
    params = pipeline.build(workdir=str(workdir), cpus=4, memory="8 GB")
    return PipelineRunner().run_pipeline(params, resume=False)


def test_octopus_paired(results, tmp_path):
    # Records Octopus flags SOMATIC, with their FILTER
    vcf = results / "vcf" / "octopus" / "seqc2_normal_seqc2_tumor_octopus.vcf.gz"

    assert count_records(vcf) == 194
    assert count_records(vcf, pass_only=True) == 126
    assert score(vcf, tmp_path) == (104, 17, 3)


def test_octopus_all(results, tmp_path):
    # COSAP's step output, Octopus's whole file, has the germline calls too
    vcf = results / "vcf" / "octopus" / "all_seqc2_normal_seqc2_tumor_octopus.vcf.gz"

    assert count_records(vcf) == 4876
    assert count_records(vcf, pass_only=True) == 2087
    assert score(vcf, tmp_path) == (104, 1846, 3)
