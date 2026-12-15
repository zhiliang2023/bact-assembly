"""Run with the target environment's Python after installing CheckM2 1.1.0 on macOS."""
import os
import sys
from importlib.metadata import version
from importlib.util import find_spec
from pathlib import Path
from tempfile import NamedTemporaryFile

if sys.platform != "darwin":
    sys.exit(0)
if version("CheckM2") != "1.1.0":
    sys.exit("This macOS fix applies only to CheckM2 1.1.0.")

# Spawn unpickles bound methods by name. Double-underscore callbacks are name-mangled.
source = Path(find_spec("checkm2.predictQuality").origin)
original = source.read_bytes()
updated = original
for name in (b"set_up_prodigal_thread", b"reportProgress", b"set_up_metadata_thread", b"report_progress_metadata"):
    for prefix in (b"def ", b"self."):
        old = prefix + b"__" + name
        new = prefix + b"_" + name
        if updated.count(old) + updated.count(new) != 1:
            sys.exit(f"Unexpected CheckM2 source for {name.decode()}")
        updated = updated.replace(old, new)

# Replace this environment's copy without changing the shared Conda package cache.
if updated != original:
    with NamedTemporaryFile(dir=source.parent, delete=False) as tmp:
        tmp.write(updated)
    os.chmod(tmp.name, source.stat().st_mode)
    os.replace(tmp.name, source)
