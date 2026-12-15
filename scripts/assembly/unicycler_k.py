"""Read Unicycler's scored k table and prepare its native 0.5.1 restart graph."""
import argparse
import filecmp
import hashlib
import json
import random
import re
import tempfile
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def raw_graph(directory, k):
    return directory / f"001_spades_graph_k{k:03}.gfa"


def selection(directory):
    lines = (directory / "unicycler.log").read_text().splitlines()
    headers = [i for i, line in enumerate(lines)
               if line.startswith("K-mer") and "Contigs" in line and "Score" in line]
    if len(headers) != 1:
        raise ValueError("Expected one native SPAdes graph score table")
    candidates, selected = [], []
    for line in lines[headers[0] + 1:]:
        fields = line.split()
        if not fields:
            break
        if not fields[0].isdigit():
            raise ValueError(f"Unrecognized k table row: {line}")
        k = int(fields[0])
        candidates.append(k)
        if line.rstrip().endswith("best"):
            selected.append(k)
    if len(selected) != 1 or candidates != sorted(set(candidates)):
        raise ValueError("Cannot identify an unambiguous automatic k and candidate list")
    for line in lines[:headers[0]]:
        if line.startswith("K-mer range:"):
            declared = [int(value) for value in line.split(":", 1)[1].split(",")]
            if declared != candidates:
                raise ValueError("Incomplete score table for the reported k range")
    index = candidates.index(selected[0]) + 1
    next_k = candidates[index] if index < len(candidates) else None
    graphs = [raw_graph(directory, selected[0]), directory / "002_depth_filter.gfa"]
    if next_k is not None:
        graphs.append(raw_graph(directory, next_k))
    return {"candidates": candidates, "auto": selected[0], "next": next_k,
            "graphs": {p.name: digest(p) for p in graphs if p.is_file()}}


def checkpoint(directory, output, record, options):
    from unicycler.assembly_graph import AssemblyGraph
    from unicycler.assembly_graph_copy_depth import determine_copy_depth
    from unicycler.version import __version__

    if __version__ != "0.5.1":
        raise ValueError(f"Checkpoint format verified for Unicycler 0.5.1, found {__version__}")
    graph_args = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    graph_args.add_argument("--depth_filter", type=float, default=0.25)
    graph_args.add_argument("--largest_component", action="store_true")
    settings, _ = graph_args.parse_known_args(options)
    native = directory / "002_depth_filter.gfa"
    for path in (native, raw_graph(directory, record["auto"]), raw_graph(directory, record["next"])):
        if not path.is_file() or digest(path) != record["graphs"].get(path.name):
            raise ValueError(f"Missing or changed automatic-run graph: {path}")
    with native.open() as stream:
        inserts = [line.split()[1:] for line in stream if line.startswith("i\t")]
    if len(inserts) != 1:
        raise ValueError(f"Expected insert size statistics in {native}")
    mean, deviation = map(float, inserts[0])
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        candidate = Path(tmp) / native.name
        for k in (record["auto"], record["next"]):
            random.seed(0)
            graph = AssemblyGraph(str(raw_graph(directory, k)), k, mean, deviation)
            graph.clean(settings.depth_filter, settings.largest_component)
            if not graph.segments:
                raise ValueError(f"No usable segments at k={k}")
            determine_copy_depth(graph)
            graph.save_to_gfa(str(candidate), save_copy_depth_info=True, newline=True,
                              include_insert_size=True)
            if k == record["auto"] and not filecmp.cmp(candidate, native, shallow=False):
                raise ValueError("Reconstructed auto checkpoint differs from the native graph")
        candidate.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["record", "next", "checkpoint"])
    parser.add_argument("auto_dir", type=Path)
    parser.add_argument("--output", type=Path)
    args, options = parser.parse_known_args()
    path = args.auto_dir / "k_selection.json"
    if args.action == "record":
        path.write_text(json.dumps(selection(args.auto_dir), indent=2) + "\n")
        return
    record = json.loads(path.read_text())
    if args.action == "next":
        print(record["next"] or "none")
    else:
        if not record["next"] or not args.output:
            parser.error("A next k and an output checkpoint are required")
        checkpoint(args.auto_dir, args.output, record, options)


if __name__ == "__main__":
    main()
