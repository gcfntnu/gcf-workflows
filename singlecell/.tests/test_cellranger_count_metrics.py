"""Exercise the reporting CSV CLI using synthetic Cell Ranger count output."""

import csv
from pathlib import Path
import subprocess
import sys

import pytest


SCRIPT = Path(__file__).resolve().parents[1] / "rules/quant/scripts/cellranger_count_metrics.py"
COLUMNS = ["Category", "Library Type", "Grouped By", "Group Name", "Metric Name", "Metric Value"]
GEX = "Gene Expression"


def library(metric, value):
    return ("Library", GEX, "Physical library ID", "GEX_1", metric, value)


def sample(metric, value):
    return ("Cells", GEX, "", "", metric, value)


def fastq(metric, value):
    return ("Library", GEX, "Fastq ID", "libA", metric, value)


def write_source(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(COLUMNS)
        writer.writerows(rows)


def run(source, output, check=True):
    return subprocess.run([sys.executable, str(SCRIPT), str(source), str(output)], check=check, capture_output=True, text=True)


def test_v11_gex_scopes_and_percentage_units(tmp_path):
    source = tmp_path / "native.csv"
    write_source(source, [
        library("Number of reads", "4,321"), library("Cells", 12), library("Mean reads per cell", "360.25"),
        sample("Median UMI counts per cell", 98), sample("Median genes per cell", 21), sample("Total genes detected", 81),
        library("Valid barcodes", 0.5), library("Sequencing saturation", 0), fastq("Q30 barcodes", 0.987),
        fastq("Q30 RNA read", 1), library("Mapped to genome", "99.9%"), library("Confidently mapped to genome", 0.98),
        library("Confidently mapped to transcriptome", 0.75), library("Confidently mapped to exonic regions", 0.65),
        library("Confidently mapped to intronic regions", 0.25), library("Confidently mapped to intergenic regions", 0.08),
        # Similarly named metrics describe a different denominator or library.
        sample("Cells", 9), sample("Confidently mapped to genome", 0.01), fastq("Number of reads", 876),
        ("Library", "Antibody Capture", "Physical library ID", "AB_1", "Number of reads", 700),
    ])
    source_bytes = source.read_bytes()
    output = tmp_path / "metrics_summary.csv"
    output.symlink_to(source)
    run(source, output)
    assert source.read_bytes() == source_bytes
    assert not output.is_symlink()
    with output.open() as handle:
        row, = csv.DictReader(handle)
    expected = {
        "Number of Reads": 4321, "Estimated Number of Cells": 12, "Mean Reads per Cell": 360.25,
        "Median UMI Counts per Cell": 98, "Median Genes per Cell": 21, "Total Genes Detected": 81,
        "Valid Barcodes": 50, "Sequencing Saturation": 0, "Q30 Bases in Barcode": 98.7, "Q30 Bases in RNA Read": 100,
        "Reads Mapped to Genome": 99.9, "Reads Mapped Confidently to Genome": 98, "Reads Mapped Confidently to Transcriptome": 75,
        "Reads Mapped Confidently to Exonic Regions": 65, "Reads Mapped Confidently to Intronic Regions": 25,
        "Reads Mapped Confidently to Intergenic Regions": 8,
    }
    assert {name: float(value.removesuffix("%")) for name, value in row.items()} == expected


def test_single_explicit_genome_reports_its_medians(tmp_path):
    source, output = tmp_path / "native.csv", tmp_path / "wide.csv"
    write_source(source, [
        library("Number of reads", 1000), library("Cells", 21),
        ("Cells", GEX, "Genome", "mouse", "Cells", 19),
        ("Cells", GEX, "Genome", "mouse", "Median genes per cell", 500),
        ("Cells", GEX, "Genome", "mouse", "Median UMI counts per cell", 700),
    ])
    run(source, output)
    with output.open() as handle:
        row, = csv.DictReader(handle)
    assert row["Estimated Number of Cells"] == "21"
    assert row["Median Genes per Cell"] == "500"
    assert row["Median UMI Counts per Cell"] == "700"


def test_mixed_genomes_and_undefined_measurements(tmp_path):
    source = tmp_path / "native.csv"
    write_source(source, [
        library("Number of reads", 210), library("Cells", 100), library("Sequencing saturation", "NaN"),
        fastq("Q30 barcodes", "---"),
        ("Cells", GEX, "Genome", "human", "Total genes detected", 91),
        ("Cells", GEX, "Genome", "mouse", "Total genes detected", 76),
        ("Cells", GEX, "Genome", "human", "Cells", 61), ("Cells", GEX, "Genome", "mouse", "Cells", 41),
    ])
    output = tmp_path / "wide.csv"
    run(source, output)
    with output.open() as handle:
        row, = csv.DictReader(handle)
    assert {name: value for name, value in row.items() if value} == {"Number of Reads": "210", "Estimated Number of Cells": "100"}


@pytest.mark.parametrize(("rows", "error"), [
    ([library("Number of reads", 913), sample("Cells", 200)], "Estimated Number of Cells"),
    ([library("Cells", 0), fastq("Number of reads", 180)], "Number of Reads"),
    ([library("Cells", 0), library("Number of reads", 100), library("Valid barcodes", 95)], "fraction"),
    ([library("Cells", 1), library("Number of reads", 1), library("Number of reads", 2)], "multiple GEX values"),
    ([library("Cells", 1), library("Number of reads", "1,00")], "Invalid number grouping"),
])
def test_malformed_or_ambiguous_metrics_fail_before_writing(tmp_path, rows, error):
    source, output = tmp_path / "native.csv", tmp_path / "wide.csv"
    write_source(source, rows)
    result = run(source, output, check=False)
    assert result.returncode != 0 and error in result.stderr
    assert not output.exists()


def test_legacy_wide_summary_preserved_byte_for_byte(tmp_path):
    source, output = tmp_path / "v10.csv", tmp_path / "wide.csv"
    source.write_bytes(b'Estimated Number of Cells,Number of Reads,Extra metric\r\n0,"1,050",1.31%\r\n')
    run(source, output)
    assert output.read_bytes() == source.read_bytes()
