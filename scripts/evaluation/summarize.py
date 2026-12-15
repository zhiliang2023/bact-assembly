"""Combine reference-free QUAST metrics with exact N counts and assembler topology."""
import argparse
import csv
import os
from pathlib import Path

# 1. Read QUAST metrics (same minimum length for the selected assemblies).
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("comparison", type=Path)
parser.add_argument("min_contig_bp", type=int)
parser.add_argument("--flye-info", type=Path)
parser.add_argument("--hybrid-graph", type=Path)
parser.add_argument("--assembly", nargs=2, metavar=("LABEL", "FASTA"), action="append", required=True)
args = parser.parse_args()
fastas = {label: Path(fasta) for label, fasta in args.assembly}
repo_root = Path(__file__).resolve().parents[2]
comparison = args.comparison
with (comparison / "quast/report.tsv").open() as stream:
    metrics = {key: values for key, *values in csv.reader(stream, delimiter="\t")}
methods = metrics["Assembly"]
if methods != list(fastas):
    raise ValueError(f"Requested assemblies {list(fastas)} differ from the QUAST report {methods}")
columns = ["# contigs", "Total length", "Largest contig", "N50", "L50", "GC (%)"]

# 2. Identify hybrid segments with a co-oriented end-to-start edge.
hybrid_loops = set()
if args.hybrid_graph:
    with args.hybrid_graph.open() as stream:
        for line in stream:
            edge = line.rstrip().split("\t")
            if edge[0] == "L" and edge[1] == edge[3] and edge[2] == edge[4]:
                hybrid_loops.add(edge[1])
flye_circles = set()
if args.flye_info:
    with args.flye_info.open() as stream:
        flye_circles = {row["#seq_name"] for row in csv.DictReader(stream, delimiter="\t")
                        if row["circ."] == "Y"}

# 3. Count FASTA bases at the QUAST threshold and cross-check reported lengths.
rows = []
for index, method in enumerate(methods):
    fasta = fastas[method]
    sequences = {}
    with fasta.open() as stream:
        for line in stream:
            if line.startswith(">"):
                header = line[1:].strip()
                sequences[header] = bytearray()
            else:
                sequences[header].extend(line.strip().upper().encode())
    retained = {h: seq for h, seq in sequences.items() if len(seq) >= args.min_contig_bp}
    n_count = sum(seq.count(b"N") for seq in retained.values())
    if (sum(map(len, retained.values())) != int(metrics["Total length"][index])
            or len(retained) != int(metrics["# contigs"][index])):
        raise ValueError(f"{method}: FASTA and QUAST disagree at the {args.min_contig_bp} bp threshold")
    circular = []
    for header in retained:
        name = header.split()[0]
        if method == "hybrid" and name in hybrid_loops and "circular=true" in header.split():
            circular.append(name)
        if method in {"nanopore", "hifi"} and name in flye_circles:
            circular.append(name)
    evidence = ",".join(circular) or ("NA" if method == "illumina" else "none reported")
    rows.append([method, *[metrics[column][index] for column in columns], n_count,
                 "NA", "NA", evidence, os.path.relpath(fasta, repo_root)])

with (comparison / "summary.tsv").open("w") as stream:
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(["assembly", *columns, "N bases", "completeness (%)", "contamination (%)",
                     "assembler-supported circular IDs", "fasta_path"])
    writer.writerows(rows)
