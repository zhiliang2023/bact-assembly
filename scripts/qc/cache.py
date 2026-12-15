"""Record the inputs, settings and products of a successful QC step."""
import argparse
import hashlib
import json
import os
import sys
import tempfile
from pathlib import Path


def fingerprint(path):
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256")
    return [str(path.resolve()), digest.hexdigest()]


def products(paths):
    records = []
    for path in paths:
        files = sorted(p for p in path.rglob("*") if p.is_file()) if path.is_dir() else [path]
        if not files or any(not p.is_file() or not p.stat().st_size for p in files):
            raise ValueError(f"Missing or empty QC output: {path}")
        records.extend(fingerprint(p) for p in files)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    signature = commands.add_parser("signature")
    signature.add_argument("--input", nargs="+", type=Path, required=True)
    signature.add_argument("settings", nargs=argparse.REMAINDER)
    for name in ("check", "record"):
        command = commands.add_parser(name)
        command.add_argument("marker", type=Path)
        command.add_argument("signature")
        command.add_argument("outputs", type=Path, nargs="+")
    args = parser.parse_args()

    if args.action == "signature":
        inputs = [fingerprint(path) for path in args.input]
        print(json.dumps({"inputs": inputs, "settings": args.settings}, sort_keys=True))
        return 0

    signature = json.loads(args.signature)
    if args.action == "check":
        try:
            previous = json.loads(args.marker.read_text())
            return 0 if (previous["signature"] == signature
                         and previous["outputs"] == products(args.outputs)) else 1
        except (FileNotFoundError, KeyError, TypeError, ValueError):
            return 1

    record = {"signature": signature, "outputs": products(args.outputs)}
    with tempfile.NamedTemporaryFile(mode="w", dir=args.marker.parent, delete=False) as stream:
        json.dump(record, stream, indent=2)
        stream.write("\n")
    os.replace(stream.name, args.marker)
    return 0


if __name__ == "__main__":
    sys.exit(main())
