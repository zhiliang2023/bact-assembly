"""Test k selection and mapping evidence on small, known sequences."""
import csv
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from Bio.Seq import reverse_complement

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/assembly"))
from unicycler_k import selection


class UnicyclerRoutes(unittest.TestCase):
    def test_adjacent_and_maximum(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            log = folder / "unicycler.log"
            header = "K-mer range: 51, 71, 99\nK-mer Contigs Dead ends Score\n"
            for chosen, expected in [(51, 71), (71, 99), (99, None)]:
                table = [f"{k} 10 0 0.05" + (" <-best" if k == chosen else "") for k in (51, 71, 99)]
                log.write_text(header + "\n".join(table) + "\n\n")
                self.assertEqual(selection(folder)["next"], expected)
            log.write_text(header + "51 10 0 0.05 <-best\n\n")
            with self.assertRaises(ValueError):
                selection(folder)

    def test_circular_comparison_and_fragment_votes(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            rng = random.Random(91)
            auto = "".join(rng.choices("ACGT", k=9000))
            allele = "C" if auto[2500] != "C" else "T"
            other = auto[:2500] + allele + auto[2501:5400] + auto[5500:]
            for name, seq in [("auto", auto), ("next", reverse_complement(other[900:] + other[:900]))]:
                (folder / name).write_text(f">chrom circular=true\n{seq}\n")

            def fastq(name, sequences):
                with (folder / name).open("w") as f:
                    for i, seq in enumerate(sequences):
                        f.write(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")

            fragments = [auto, auto, auto, other]
            fastq("r1", [s[2400:2550] for s in fragments])
            fastq("r2", [reverse_complement(s[2450:2600]) for s in fragments])
            fastq("ont", [s[4000:7000] for s in (auto, auto, other)])
            command = [sys.executable, ROOT / "scripts/evaluation/compare_unicycler.py",
                       *[folder / f for f in ("auto", "next", "r1", "r2", "ont")],
                       folder, "--threads", "1", "--min-mapq", "30", "--flank", "500"]
            subprocess.run(command, check=True, stderr=subprocess.PIPE)
            with (folder / "differences.tsv").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(rows), 2)
            snp, deletion = rows
            self.assertEqual((snp["auto_from0"], snp["next_strand"], snp["support_auto"],
                              snp["support_next"]), ("2500", "-", "3", "1"))
            self.assertEqual((len(deletion["auto_seq"]), deletion["support_auto"],
                              deletion["support_next"]), (100, "2", "1"))


if __name__ == "__main__":
    unittest.main()
