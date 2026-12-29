import csv, os, shutil, sys
import pytest
sys.path.insert(0, os.path.dirname(__file__))
from brulee import cli, core
from simulate import simulate


def test_reverse_complement_and_coding_check():
    assert core.rc("ACGTN") == "NACGT" and core.coding_ok("GCA" * 77) and not core.coding_ok("GCA" * 76 + "TAA") and not core.coding_ok("GCA" * 77 + "G") and not core.coding_ok("GCA" * 150)


def test_assign_stops_at_the_rank_the_identity_supports():
    a = "x;d__Archaea;p__P;c__C;o__O;f__F;g__G;s__A"; b = a[:-1] + "B"
    assert core.assign(99, [a])[0][6] == "A" and core.assign(95, [a])[0][5:] == ["G", "unknown"] and core.assign(70, [a])[0][1] == "unknown"
    assert core.assign(100, [a, b]) == (["Archaea", "P", "C", "O", "F", "G", "unknown"], ["A", "B"])


def test_sample_names(tmp_path):
    for f in ("a_S1_L001_R1_001.fastq.gz", "a_S1_L001_R2_001.fastq.gz", "b_1.fastq", "b_2.fastq"): (tmp_path / f).write_text("")
    assert sorted(core.find_samples(str(tmp_path), "illumina")) == ["a", "b"]


@pytest.mark.parametrize("folder,platform", [("ill250", "illumina"), ("nano", "nanopore")])
def test_simulated_community(tmp_path, folder, platform):
    if platform == "illumina" and not shutil.which("Rscript"): pytest.skip("R not installed")
    simulate(str(tmp_path / "sim"), depth=1500, nano_depth=1500); cli.main(["run", "--reads", str(tmp_path / "sim" / folder), "--platform", platform, "--out", str(tmp_path / "o")])
    t = list(csv.DictReader(open(tmp_path / "o" / "species_table.tsv"), delimiter="\t")); fecal = {r["species"]: int(r["fecal"]) for r in t}
    assert max(fecal, key=fecal.get) == "Methanocatella_smithii"; r = {x["sample"]: x for x in csv.DictReader(open(tmp_path / "o" / "read_summary.tsv"), delimiter="\t")}; assert int(r["fecal"]["archaea"]) > 800
