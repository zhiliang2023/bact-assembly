"""Check four-line Illumina FASTQ records and ordered mate IDs."""
import gzip
import sys
from itertools import zip_longest


def read_ids(path, mate):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as stream:
        for n, lines in enumerate(zip_longest(*[iter(stream)] * 4), 1):
            header, sequence, plus, quality = lines
            if (quality is None or not header.startswith(b"@") or not plus.startswith(b"+")
                    or not sequence.strip() or len(sequence.rstrip()) != len(quality.rstrip())):
                raise ValueError(f"{path}: invalid FASTQ record {n}")
            name, *fields = header.strip().split()
            if name.endswith((b"/1", b"/2")):
                if name[-1:] != mate:
                    raise ValueError(f"{path}: wrong mate at record {n}")
                name = name[:-2]
            if fields and fields[0].startswith((b"1:", b"2:")) and fields[0][:1] != mate:
                raise ValueError(f"{path}: wrong mate at record {n}")
            yield name


pairs = 0
for pairs, (first, second) in enumerate(zip_longest(read_ids(sys.argv[1], b"1"),
                                                    read_ids(sys.argv[2], b"2")), 1):
    if first != second:
        raise ValueError(f"Mate ID mismatch at record {pairs}")
if not pairs:
    raise ValueError("Empty paired input")
print(f"{pairs:,} ordered mate IDs verified")
