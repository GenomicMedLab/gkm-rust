"""Benchmark vcf annotation performance"""

import argparse
import subprocess
import time
from pathlib import Path


def run_rust_vcf(input_file: Path, assembly: str, skip_ref: bool) -> None:
    print(f"Running GKM-Rust annotation on {input_file}")
    output_path = (
        input_file.parent / f".rust_{input_file.name.split('.')[0]}_out.vcf.gz"
    )
    start = time.perf_counter()
    args = (
        "./target/release/vrs",
        "annotate-vcf",
        input_file,
        "-o",
        output_path,
        "--assembly",
        assembly,
    )
    if skip_ref:
        args = (*args, "--skip-ref")

    subprocess.run(
        args,
        check=True,
    )
    end = time.perf_counter()
    print(f"GKM-Rust elapsed time: {end - start:.4f} seconds")


def run_python_vcf(input_file: Path, assembly: str, skip_ref: bool) -> None:
    print(f"Running VRS-Python annotation on {input_file}")
    output_path = (
        input_file.parent / f".python_{input_file.name.split('.')[0]}_out.vcf.gz"
    )
    start = time.perf_counter()
    args = (
        "vrs-annotate",
        "vcf",
        input_file,
        "--vcf-out",
        output_path,
        "--assembly",
        assembly,
        "--dataproxy-uri",
        "seqrepo+file:///usr/local/share/seqrepo/2024-12-20/",
    )
    if skip_ref:
        args = (*args, "--skip-ref")
    subprocess.run(
        args,
        check=True,
    )
    end = time.perf_counter()

    print(f"VRS-Python elapsed time: {end - start:.4f} seconds")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("filename", help="Input file to process")
    parser.add_argument(
        "-s", "--skip-ref", action="store_true", help="Skip computation of REF"
    )
    parser.add_argument(
        "-a",
        "--assembly",
        type=str,
        default="GRCh38",
        help="Name of reference assembly",
    )
    args = parser.parse_args()
    input_file = Path(args.filename).absolute()

    run_rust_vcf(input_file, args.assembly, args.skip_ref)
    run_python_vcf(input_file, args.assembly, args.skip_ref)


if __name__ == "__main__":
    main()
