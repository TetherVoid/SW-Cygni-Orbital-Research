"""Check archived empirical outputs; this is not a scientific validation."""
from hashlib import sha256
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
failed = False
for line in (root / "first.sha256").read_text(encoding="utf-8").splitlines():
    if not line.strip():
        continue
    expected, filename = line.split(maxsplit=1)
    path = root / filename
    if not path.is_file():
        print(f"{filename}: MISSING")
        failed = True
        continue
    matches = sha256(path.read_bytes()).hexdigest() == expected
    print(f"{filename}: {'OK' if matches else 'MISMATCH'}")
    failed |= not matches
sys.exit(int(failed))
