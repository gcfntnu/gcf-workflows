"""Expose the singleplex Cell Ranger count outputs used by the workflow."""

import argparse
from pathlib import Path
import shutil
import subprocess


def restore_library_bam(outs: Path, sample: Path, threads: int) -> None:
    sample_bam = sample / "sample_alignments.bam"
    unassigned_bam = outs / "unassigned_alignments.bam"
    for partition in (sample_bam, unassigned_bam):
        if not partition.is_file():
            raise FileNotFoundError(f"Missing Cell Ranger count BAM partition: {partition}")
    # Cell Ranger emits CSI for long chromosomes. Preserve that index format.
    suffix = ".csi" if Path(f"{sample_bam}.csi").is_file() else ".bai"
    if not Path(f"{sample_bam}{suffix}").is_file():
        raise FileNotFoundError(f"Missing Cell Ranger count BAM index (.bai or .csi): {sample_bam}")

    # The image contains the samtools distributed with Cell Ranger.
    executable = shutil.which("cellranger")
    if executable is None:
        raise FileNotFoundError("Cannot locate Cell Ranger's bundled samtools without cellranger on PATH")
    samtools = Path(executable).resolve().parents[1] / "lib/bin/samtools"
    full_bam = outs / "possorted_genome_bam.bam"
    # Both coordinate-sorted partitions have the same RG/PG definitions. -c/-p
    # retain their identifiers across both inputs. Write the index in one pass.
    subprocess.run([samtools, "merge", "-c", "-p", "--no-PG", "-@", str(max(0, threads - 1)), "--write-index",
                    f"{full_bam}##idx##{full_bam}{suffix}", sample_bam, unassigned_bam], check=True)


def link_singleplex_outputs(outs: Path, threads: int) -> None:
    per_sample = outs / "per_sample_outs"
    if not per_sample.exists():
        # Earlier Cell Ranger count runs already produce the workflow's flat layout.
        return

    samples = [p for p in per_sample.iterdir() if p.is_dir()]
    if len(samples) != 1:
        raise ValueError(f"Expected one singleplex sample in {per_sample}, found {len(samples)}")
    sample = samples[0]
    # The v11 matrices at outs/ already have the expected names. The filtered
    # matrix is concatenated over the single sample in this invocation.
    files = {
        "web_summary.html": "web_summary.html",
        "cloupe.cloupe": "sample_cloupe.cloupe",
        "molecule_info.h5": "sample_molecule_info.h5",
        "metrics_summary.csv": "metrics_summary.csv",
    }
    for name, native in files.items():
        src = sample / native
        if not src.is_file():
            raise FileNotFoundError(f"Missing Cell Ranger count output: {src}")
        dest = outs / name
        if dest.is_symlink() and dest.resolve() == src.resolve():
            continue
        dest.symlink_to(src.relative_to(outs))
    restore_library_bam(outs, sample, threads)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outs", type=Path)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    link_singleplex_outputs(args.outs, args.threads)
