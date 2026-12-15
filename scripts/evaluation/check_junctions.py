"""Map raw ONT reads against a rotated copy of each circular hybrid segment."""
import argparse
import csv
import subprocess
import tempfile
from pathlib import Path

from Bio import SeqIO

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("hybrid_fasta", type=Path)
parser.add_argument("ont")
parser.add_argument("output", type=Path)
parser.add_argument("threads")
parser.add_argument("flank_bp", type=int)
parser.add_argument("min_mapq", type=int)
parser.add_argument("--preset", default="map-ont", help="minimap2 read mapping preset")
args = parser.parse_args()

# 1. Move each reported circular junction into the middle of its segment.
# Include linear and competing segments in the mapping reference.
junctions = {}
records = list(SeqIO.parse(args.hybrid_fasta, "fasta"))
with tempfile.TemporaryDirectory() as tmp:
    reference = Path(tmp) / "rotated.fasta"
    for record in records:
        if "circular=true" in record.description.split():
            pivot = len(record) // 2
            record.seq = record.seq[pivot:] + record.seq[:pivot]
            junctions[record.id] = len(record) - pivot
    SeqIO.write(records, reference, "fasta")

    # 2. Keep primary mappings spanning the requested distance on both sides.
    with args.output.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["segment", "read", "strand", "target_start_0", "target_end", "mapq"])
        command = ["minimap2", "-x", args.preset, "-c", "-t", args.threads, str(reference), args.ont]
        print(" ".join(command), flush=True)
        with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as process:
            for line in process.stdout:
                fields = line.rstrip().split("\t")
                target = fields[5]
                if target not in junctions or "tp:A:P" not in fields or int(fields[11]) < args.min_mapq:
                    continue
                start, end = map(int, fields[7:9])
                join = junctions[target]
                if start <= join - args.flank_bp and end >= join + args.flank_bp:
                    writer.writerow([target, fields[0], fields[4], start, end, fields[11]])
            if process.wait():
                raise RuntimeError("minimap2 failed")
