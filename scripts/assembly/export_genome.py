#!/usr/bin/env python3
"""Copy the native assembly FASTA to the delivery directory under a sample-specific name."""
import argparse
import filecmp
import os
import re
import shlex
import shutil
from pathlib import Path
from tempfile import NamedTemporaryFile

ROOT = Path(__file__).resolve().parents[2]


def forced_k(log, prefix, option):
    # Read the original command, since the current configuration may have changed.
    if log.is_file():
        with log.open() as handle:
            for line in handle:
                if not line.startswith(prefix):
                    continue
                args = shlex.split(line[len(prefix):])
                for i, arg in enumerate(args):
                    if arg == option:
                        value = args[i + 1]
                    elif arg.startswith(option + "="):
                        value = arg.split("=", 1)[1]
                    elif option == "-k" and arg.startswith("-k"):
                        value = arg[2:]
                    else:
                        continue
                    if value.isdecimal():
                        return "_k" + value
                break
    return ""


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog=(
        "Example: python scripts/assembly/export_genome.py "
        "results/02_assembly/test01/unicycler results/04_complete_genome"))
    parser.add_argument("assembly_dir", type=Path, help="Native <sample>/<method> directory, relative to the project root or absolute")
    parser.add_argument("delivery_dir", type=Path, help="Destination, relative to the project root or absolute")
    args = parser.parse_args()

    # 1. Select the final native FASTA and identify the assembly route.
    directory = ROOT / args.assembly_dir
    sample, method = directory.parent.name, directory.name
    filename = "assembly.fasta"
    suffix = "." + method
    if method == "spades":
        filename = "contigs.fasta"
        suffix += forced_k(directory / "params.txt", "Command line:", "-k")
    elif method == "unicycler":
        suffix = forced_k(directory / "unicycler.log", "Command:", "--kmers")
    elif re.fullmatch(r"unicycler_k[1-9][0-9]*", method):
        suffix = method.removeprefix("unicycler")
    elif method not in ("flye", "flye_hifi"):
        parser.error(f"Unknown assembly route: {directory}")
    source = directory / filename
    with source.open("rb") as handle:
        if handle.read(1) != b">":
            parser.error(f"Expected a FASTA header in {source}")

    # 2. Publish a complete, independent copy without replacing another delivery.
    delivery = ROOT / args.delivery_dir
    delivery.mkdir(parents=True, exist_ok=True)
    target = delivery / f"{sample}{suffix}.fasta"
    with NamedTemporaryFile(dir=delivery, prefix=".export-") as tmp:
        shutil.copyfile(source, tmp.name)
        shutil.copymode(source, tmp.name)
        try:
            os.link(tmp.name, target)
        except FileExistsError:
            if not filecmp.cmp(source, target, shallow=False):
                parser.error(f"Delivery differs from {source}. Archive the existing file first: {target}")
    print(target)


if __name__ == "__main__":
    main()
