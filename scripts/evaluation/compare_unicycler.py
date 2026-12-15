"""Compare two Unicycler assemblies and count read support at resolvable differences."""
import argparse
import csv
import re
from statistics import median
import subprocess
import tempfile
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import edlib
import pysam
from Bio import SeqIO
from Bio.Seq import reverse_complement


@dataclass
class Segment:
    name: str
    sequence: str
    circular: bool
    strand: str = "+"
    offset: int = 0

    def orient(self, strand, offset):
        seq = self.sequence if strand == "+" else reverse_complement(self.sequence)
        return Segment(self.name, seq[offset:] + seq[:offset], self.circular, strand, offset)

    def boundary(self, pos):
        n = len(self.sequence)
        oriented = self.offset + pos
        original = oriented if self.strand == "+" else n - oriented
        return original % n if self.circular else original


def load(path):
    segments = {}
    for r in SeqIO.parse(path, "fasta"):
        if r.id in segments or not r.seq:
            raise ValueError(f"Duplicate or empty segment {r.id} in {path}")
        segments[r.id] = Segment(r.id, str(r.seq).upper(), "circular=true" in r.description.split())
    if not segments:
        raise ValueError(f"No sequences in {path}")
    return segments


def shared_anchor(a, b):
    """Find a unique shared word and its orientation, allowing a circular origin shift."""
    width = min(61, len(a.sequence), len(b.sequence))
    if width < 15:
        return None
    seq = a.sequence
    circle = seq + seq[:width-1] if a.circular else seq
    # Sample anchors throughout the contig, including the middle and both ends.
    for i in range(0, len(seq) - width + 1, max(1, (len(seq) - width) // 12)):
        word = seq[i:i+width]
        if "N" in word or circle.find(word, i+1) != -1 or circle.find(word) != i:
            continue
        target = b.sequence + b.sequence[:width-1] if b.circular else b.sequence
        hits = []
        for strand, key in (("+", word), ("-", reverse_complement(word))):
            first = target.find(key)
            if first >= 0:
                if target.find(key, first+1) >= 0:
                    break
                j = first if strand == "+" else (len(b.sequence) - first - width) % len(b.sequence)
                hits.append((strand, j))
        else:
            if len(hits) == 1:
                strand, j = hits[0]
                return strand, i, j
    return None


def align_segments(auto, other):
    # Pair conservatively. Shared repeats or changes in contig count can prevent unique pairing.
    matches = defaultdict(list)
    owners = defaultdict(list)
    for a in auto.values():
        for b in other.values():
            anchor = shared_anchor(a, b)
            if anchor:
                matches[a.name].append((b, anchor))
                owners[b.name].append(a.name)
    pairs, sites, paired = [], [], set()
    for a in list(auto.values()):
        hits = matches[a.name]
        if len(hits) != 1 or len(owners[hits[0][0].name]) != 1:
            pairs.append((a.name, ",".join(b.name for b, _ in hits), "unresolved_pair"))
            continue
        b, (strand, i, j) = hits[0]
        paired.add(b.name)
        if a.circular != b.circular:
            pairs.append((a.name, b.name, "different_topology"))
            continue
        a = auto[a.name] = a.orient("+", i if a.circular else 0)
        b = other[b.name] = b.orient(strand, j if b.circular else 0)
        if a.sequence == b.sequence:
            pairs.append((a.name, b.name, "identical"))
            continue
        # Bound edit-distance work for divergent or rearranged contigs.
        aln = edlib.align(b.sequence, a.sequence, mode="NW", task="path", k=5000)
        if aln["editDistance"] < 0:
            pairs.append((a.name, b.name, "unresolved_over_5000_edits"))
            continue
        pairs.append((a.name, b.name, "aligned"))
        x = y = 0
        blocks = []
        for size, op in re.findall(r"(\d+)([=XID])", aln["cigar"]):
            size = int(size)
            end_x = x + (size if op != "I" else 0)
            end_y = y + (size if op != "D" else 0)
            if op != "=":
                # An optimal edit path may scatter one insertion across short exact matches.
                if blocks and x - blocks[-1][2] < 31:
                    blocks[-1][2:] = [end_x, end_y]
                else:
                    blocks.append([x, y, end_x, end_y])
            x, y = end_x, end_y
        for x, y, end_x, end_y in blocks:
            while x < end_x and y < end_y and a.sequence[x] == b.sequence[y]:
                x += 1
                y += 1
            while x < end_x and y < end_y and a.sequence[end_x-1] == b.sequence[end_y-1]:
                end_x -= 1
                end_y -= 1
            sites.append((a, b, x, y, end_x, end_y))
    pairs.extend(("", b, "unresolved_next_contig") for b in other if b not in paired)
    return pairs, sites


def read_votes(reference, libraries, targets, preset, args):
    """Map to one complete assembly, collecting fragment or read votes per locus."""
    votes = defaultdict(dict)
    ordered = {name: sorted(items, key=lambda t: t[1]) for name, items in targets.items()}
    starts = {name: [t[1] for t in items] for name, items in ordered.items()}
    command = ["minimap2", "-ax", preset, "-t", str(args.threads), str(reference), *libraries]
    with subprocess.Popen(command, stdout=subprocess.PIPE) as proc:
        with pysam.AlignmentFile(proc.stdout, "r") as sam:
            for read in sam:
                if (read.is_unmapped or read.is_secondary or read.is_supplementary
                        or read.mapping_quality < args.min_mapq):
                    continue
                name = read.reference_name
                if name not in starts:
                    continue
                first = bisect_left(starts[name], read.reference_start)
                last = bisect_left(starts[name], read.reference_end, lo=first)
                hits = [t for t in ordered[name][first:last] if read.reference_end > t[2]]
                if not hits:
                    continue
                aligned = {pos: q for q, pos in read.get_aligned_pairs(matches_only=True)}
                for idx, left, right, allele_a, allele_b in hits:
                    if left not in aligned or right not in aligned:
                        continue
                    q1, q2 = aligned[left], aligned[right]
                    seq = read.query_sequence[q1:q2+1].upper()
                    if preset == "sr":
                        if read.query_qualities is None or read.query_qualities[q1] < 20:
                            continue
                        vote = 1 if seq == allele_a else -1 if seq == allele_b else 0
                    else:
                        da = edlib.align(seq, allele_a)["editDistance"]
                        db = edlib.align(seq, allele_b)["editDistance"]
                        vote = db - da
                    name = read.query_name
                    if preset == "sr" and name.endswith(("/1", "/2")):
                        name = name[:-2]
                    previous = votes[idx].get(name, vote)
                    votes[idx][name] = vote if previous == vote else 0
        if proc.wait() != 0:
            raise RuntimeError(f"minimap2 failed for {reference} ({preset})")
    return votes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("auto", "next", "r1", "r2", "ont", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--min-mapq", type=int, required=True)
    parser.add_argument("--flank", type=int, required=True)
    args = parser.parse_args()
    if args.flank < 1 or args.threads < 1 or args.min_mapq < 0:
        parser.error("Invalid flank, threads or mapping quality")
    auto, other = load(args.auto), load(args.next)
    pairs, sites = align_segments(auto, other)
    args.output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output) as tmp:
        tmp = Path(tmp)
        rows = []
        targets = {preset: [defaultdict(list), defaultdict(list)] for preset in ("sr", "map-ont")}
        for idx, (a, b, x, y, end_x, end_y) in enumerate(sites):
            seq_a, seq_b = a.sequence[x:end_x], b.sequence[y:end_y]
            snp = len(seq_a) == len(seq_b) == 1
            preset, flank = ("sr", 0) if snp else ("map-ont", args.flank)
            view_a = a.sequence[max(0, x-flank):end_x+flank]
            view_b = b.sequence[max(0, y-flank):end_y+flank]
            eligible = (snp or (min(x, y) >= flank and end_x+flank <= len(a.sequence)
                                and end_y+flank <= len(b.sequence) and view_a[:flank] == view_b[:flank]
                                and view_a[-flank:] == view_b[-flank:]))
            if eligible:
                for side, (s, start, end) in enumerate(((a, x, end_x), (b, y, end_y))):
                    targets[preset][side][s.name].append((idx, start-flank, end+flank-1, view_a, view_b))
            rows.append([a.name, a.boundary(x), a.boundary(end_x), b.name, b.strand, b.boundary(y),
                         b.boundary(end_y), seq_a or "-", seq_b or "-", preset, 0, 0, 0, "", "",
                         "no_informative_reads" if eligible else "unresolved_flanks"])

        for side, records in enumerate((auto, other)):
            with (tmp / f"{side}.fa").open("w") as stream:
                for segment in records.values():
                    stream.write(f">{segment.name}\n{segment.sequence}\n")
        for preset, sides in targets.items():
            if not sides[0]:
                continue
            libraries = [args.r1, args.r2] if preset == "sr" else [args.ont]
            first, second = [read_votes(tmp / f"{i}.fa", libraries, targets_i, preset, args)
                             for i, targets_i in enumerate(sides)]
            for idx in first.keys() & second.keys():
                margins = [[], []]
                for name in first[idx].keys() & second[idx].keys():
                    a, b = first[idx][name], second[idx][name]
                    col = 10 if min(a, b) > 0 else 11 if max(a, b) < 0 else 12
                    if preset == "map-ont" and col != 12:
                        margins[col-10].append(min(abs(a), abs(b)))
                    rows[idx][col] += 1
                    rows[idx][-1] = "observed"
                for side, values in enumerate(margins):
                    if values:
                        rows[idx][13+side] = median(values)
        with (tmp / "contigs.tsv").open("w") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["auto_contig", "next_contig", "comparison"])
            writer.writerows(pairs)
        with (tmp / "differences.tsv").open("w") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["auto_contig", "auto_from0", "auto_to0", "next_contig", "next_strand",
                             "next_from0", "next_to0", "auto_seq", "next_seq", "mapping_preset",
                             "support_auto", "support_next", "tie_other_conflict", "auto_median_edit_advantage",
                             "next_median_edit_advantage", "evidence"])
            writer.writerows(rows)
        for filename in ("contigs.tsv", "differences.tsv"):
            (tmp / filename).replace(args.output / filename)


if __name__ == "__main__":
    main()
