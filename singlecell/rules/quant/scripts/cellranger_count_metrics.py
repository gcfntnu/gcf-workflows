"""Write the wide GCF report CSV from one Cell Ranger GEX library's metrics."""

import argparse
from collections import defaultdict
import csv
from decimal import Decimal, InvalidOperation
import os
from pathlib import Path
import re
import shutil
from tempfile import NamedTemporaryFile


FIELDS = {"Category", "Library Type", "Grouped By", "Group Name", "Metric Name", "Metric Value"}
REQUIRED = {"Estimated Number of Cells", "Number of Reads"}

# One count is one physical GEX library. The "Cells" table's homonymous rows
# describe cell-associated reads or one genome, not the whole library.
LIBRARY = ("Library", "Physical library ID")
SAMPLE = ("Cells", "")
FASTQ = ("Library", "Fastq ID")
COUNTS = {
    (*LIBRARY, "Number of reads"): "Number of Reads",
    (*LIBRARY, "Cells"): "Estimated Number of Cells",
    (*LIBRARY, "Mean reads per cell"): "Mean Reads per Cell",
    (*SAMPLE, "Median UMI counts per cell"): "Median UMI Counts per Cell",
    (*SAMPLE, "Median genes per cell"): "Median Genes per Cell",
    (*SAMPLE, "Total genes detected"): "Total Genes Detected",
}
FRACTIONS = {
    (*LIBRARY, "Valid barcodes"): "Valid Barcodes",
    (*LIBRARY, "Sequencing saturation"): "Sequencing Saturation",
    (*FASTQ, "Q30 barcodes"): "Q30 Bases in Barcode",
    (*FASTQ, "Q30 RNA read"): "Q30 Bases in RNA Read",
    (*LIBRARY, "Mapped to genome"): "Reads Mapped to Genome",
    (*LIBRARY, "Confidently mapped to genome"): "Reads Mapped Confidently to Genome",
    (*LIBRARY, "Confidently mapped to transcriptome"): "Reads Mapped Confidently to Transcriptome",
    (*LIBRARY, "Confidently mapped to exonic regions"): "Reads Mapped Confidently to Exonic Regions",
    (*LIBRARY, "Confidently mapped to intronic regions"): "Reads Mapped Confidently to Intronic Regions",
    (*LIBRARY, "Confidently mapped to intergenic regions"): "Reads Mapped Confidently to Intergenic Regions",
}
REPORT = COUNTS | FRACTIONS


def report_value(key, raw):
    number = raw.strip()
    explicit_percent = number.endswith("%")
    number = number.removesuffix("%").strip()
    if number.lower() in {"", "-", "---", "na", "n/a", "nan"}:
        return ""
    if "," in number and not re.fullmatch(r"[0-9]{1,3}(,[0-9]{3})+(\.[0-9]+)?", number):
        raise ValueError(f"Invalid number grouping for Cell Ranger metric {key[-1]!r}: {raw!r}")
    try:
        value = Decimal(number.replace(",", ""))
    except InvalidOperation as exc:
        raise ValueError(f"Invalid Cell Ranger metric {key[-1]!r}: {raw!r}") from exc
    if not value.is_finite() or value < 0:
        raise ValueError(f"Invalid Cell Ranger metric {key[-1]!r}: {raw!r}")
    if key in FRACTIONS:
        percent = value if explicit_percent else value * 100
        if percent > 100:
            raise ValueError(f"Expected a fraction or an explicit percentage for {key[-1]!r}, got {raw!r}")
        return f"{percent:f}%"
    if explicit_percent:
        raise ValueError(f"Unexpected percentage for {key[-1]!r}: {raw!r}")
    if REPORT[key] in {"Number of Reads", "Estimated Number of Cells", "Total Genes Detected"} and value != value.to_integral_value():
        raise ValueError(f"Expected a whole count for {key[-1]!r}, got {raw!r}")
    return f"{value:f}"


def read_metrics(source):
    with source.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle)
        fields = set(rows.fieldnames or ())
        if REQUIRED <= fields:
            first = next(rows, None)
            if first is None or next(rows, None) is not None or None in first or None in first.values():
                raise ValueError(f"{source}: expected one complete wide metrics row")
            return None  # Already the historical wide file. Copy the original bytes.
        if missing := FIELDS - fields:
            raise ValueError(f"{source}: missing Cell Ranger CSV columns: {', '.join(sorted(missing))}")
        values = {}
        by_genome = defaultdict(dict)
        for row in rows:
            if row["Library Type"] != "Gene Expression":
                continue
            scope = (row["Category"], row["Grouped By"])
            destination = values
            if scope == ("Cells", "Genome"):
                destination = by_genome[row["Group Name"]]
                scope = SAMPLE
            key = (*scope, row["Metric Name"])
            if key not in REPORT:
                continue
            column = REPORT[key]
            if column in destination:
                raise ValueError(f"{source}: multiple GEX values for {column!r} in a single-library report")
            destination[column] = report_value(key, row["Metric Value"])
        # A single-genome summary applies to the whole sample. A median taken
        # separately for each genome cannot be combined into a sample median.
        if len(by_genome) == 1:
            genome_values, = by_genome.values()
            values = genome_values | values
        for name in sorted(REQUIRED):
            if not values.get(name):
                raise ValueError(f"{source}: missing required GEX metric {name!r}")
        return values


def convert(source, output):
    values = read_metrics(source)
    # The copied pipestance may have a symlink at output pointing to its native
    # per-sample metrics. Replace that directory entry without modifying its target.
    with NamedTemporaryFile(mode="w", dir=output.parent, delete=False, newline="") as handle:
        temp = Path(handle.name)
    try:
        if values is None:
            shutil.copyfile(source, temp)
        else:
            with temp.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=REPORT.values())
                writer.writeheader()
                writer.writerow(values)
        shutil.copymode(source, temp)
        os.replace(temp, output)
    finally:
        temp.unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    convert(args.input, args.output)
