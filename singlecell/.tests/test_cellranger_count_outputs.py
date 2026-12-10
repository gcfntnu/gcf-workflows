"""Exercise native singleplex count outputs and the workflow's existing paths."""

import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

from test_reference_selection import plan


SCRIPT = Path(__file__).resolve().parents[1] / "rules/quant/scripts/cellranger_count_outputs.py"
FILES = {
    "web_summary.html": "web_summary.html",
    "cloupe.cloupe": "sample_cloupe.cloupe",
    "possorted_genome_bam.bam": "sample_alignments.bam",
    "molecule_info.h5": "sample_molecule_info.h5",
    "metrics_summary.csv": "metrics_summary.csv",
}


def run_adapter(outs, check=True):
    return subprocess.run([sys.executable, str(SCRIPT), str(outs)], text=True, capture_output=True, check=check)


def write_sample(outs, sample_id):
    sample = outs / "per_sample_outs" / sample_id
    sample.mkdir(parents=True)
    for name in FILES.values():
        (sample / name).write_text(f"{sample_id}/{name}")
    return sample


@pytest.fixture
def samtools(tmp_path, monkeypatch):
    executable = shutil.which("samtools")
    assert executable, "Install samtools to exercise the singleplex BAM merge"
    # Reproduce the vendor's bin/cellranger and lib/bin/samtools layout.
    bindir = tmp_path / "vendor/bin"
    bindir.mkdir(parents=True)
    (bindir / "cellranger").touch(mode=0o755)
    vendor_tools = tmp_path / "vendor/lib/bin"
    vendor_tools.mkdir(parents=True)
    (vendor_tools / "samtools").symlink_to(executable)
    monkeypatch.setenv("PATH", os.pathsep.join((str(bindir), os.environ["PATH"])))
    return executable


def write_bam(samtools, bam, name, pos, index):
    header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n@RG\tID:lib\tSM:one\n@PG\tID:aligner\tPN:aligner\n"
    record = f"{name}\t0\tchr1\t{pos}\t60\t1M\t*\t0\t0\tA\tI\tRG:Z:lib\tPG:Z:aligner\n"
    subprocess.run([samtools, "view", "--no-PG", "-b", "-o", bam, "-"], input=header + record, text=True, check=True)
    subprocess.run([samtools, "index", "-c" if index == "csi" else "-b", bam], check=True)


@pytest.mark.parametrize("index", ["bai", "csi"])
def test_v11_singleplex_paths_after_staging(tmp_path, samtools, index):
    final_rel = Path("data/tmp/singlecell/quant/cellranger/libA/outs")
    log = plan(tmp_path, "mus_musculus", target=str(final_rel / "metrics_summary.csv"))
    commands = [line.removeprefix("Shell command: ") for line in log.splitlines() if line.startswith("Shell command: ")]
    count, = [cmd for cmd in commands if "cellranger count " in cmd]
    stage, = [cmd for cmd in commands if "cellranger_count_metrics.py" in cmd]
    outs = tmp_path / "_tmp_libA/outs"
    sample = write_sample(outs, "synthetic")
    metrics = ("Category,Library Type,Grouped By,Group Name,Metric Name,Metric Value\n"
               "Library,Gene Expression,Physical library ID,GEX_1,Number of reads,123\n"
               "Library,Gene Expression,Physical library ID,GEX_1,Cells,7\n")
    (sample / "metrics_summary.csv").write_text(metrics)
    write_bam(samtools, sample / "sample_alignments.bam", "assigned", 10, index)
    write_bam(samtools, outs / "unassigned_alignments.bam", "unassigned", 1, index)
    (outs / "raw_molecule_info.h5").write_text("whole library")
    (outs / "raw_feature_bc_matrix.h5").write_text("raw")
    (outs / "filtered_feature_bc_matrix.h5").write_text("filtered")
    # Execute the two lightweight steps from the expanded rules on the mock count output.
    layout = count.split(" && ")[-1]
    assert "cellranger_count_outputs.py" in layout
    final = tmp_path / final_rel
    final.mkdir(parents=True)
    for command in (layout, stage):
        subprocess.run(["bash", "-euc", command], cwd=tmp_path, check=True)
    assert not outs.exists()
    for name, native in FILES.items():
        if name not in ("metrics_summary.csv", "possorted_genome_bam.bam"):
            assert (final / name).samefile(final / "per_sample_outs" / "synthetic" / native)
    assert (final / "per_sample_outs/synthetic/metrics_summary.csv").read_text() == metrics
    with (final / "metrics_summary.csv").open() as handle:
        row, = csv.DictReader(handle)
    assert row["Number of Reads"] == "123" and row["Estimated Number of Cells"] == "7"
    bam = final / "possorted_genome_bam.bam"
    assert (final / f"possorted_genome_bam.bam.{index}").is_file()
    # A region fetch exercises the merged index; records keep their read/program groups.
    records = subprocess.check_output([samtools, "view", bam, "chr1:1-20"], text=True).splitlines()
    assert [line.split("\t")[0] for line in records] == ["unassigned", "assigned"]
    assert all("RG:Z:lib" in line and "PG:Z:aligner" in line for line in records)
    header = subprocess.check_output([samtools, "view", "--no-PG", "-H", bam], text=True)
    assert header.count("@RG") == 1 and header.count("@PG") == 1
    assert (final / "raw_feature_bc_matrix.h5").read_text() == "raw"
    assert (final / "filtered_feature_bc_matrix.h5").read_text() == "filtered"


def test_legacy_flat_outputs_keep_contents(tmp_path):
    outs = tmp_path / "outs"
    outs.mkdir()
    for name in FILES:
        (outs / name).write_text(f"flat/{name}")
    run_adapter(outs)
    assert {f.name: f.read_text() for f in outs.iterdir()} == {name: f"flat/{name}" for name in FILES}


def test_missing_sample_output_and_ambiguous_layout(tmp_path):
    outs = tmp_path / "outs"
    sample = write_sample(outs, "one")
    (sample / "sample_molecule_info.h5").unlink()
    result = run_adapter(outs, check=False)
    assert result.returncode != 0 and "sample_molecule_info.h5" in result.stderr
    write_sample(outs, "two")
    result = run_adapter(outs, check=False)
    assert result.returncode != 0 and "Expected one singleplex sample" in result.stderr


def test_missing_unassigned_bam_fails(tmp_path):
    outs = tmp_path / "outs"
    write_sample(outs, "one")
    result = run_adapter(outs, check=False)
    assert result.returncode != 0 and "unassigned_alignments.bam" in result.stderr
