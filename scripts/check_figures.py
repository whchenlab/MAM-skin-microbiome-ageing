"""Compare rendered PNG files with the five approved submission PNG files."""
import argparse
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    with path.open("rb") as handle:
        h = sha256()
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
        return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-dir", type=Path, help="Also validate the archived PNGs")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results/v0.20")
    options = parser.parse_args()
    rows = (ROOT / "environment/submission_png.sha256").read_text().splitlines()
    if len(rows) != 5:
        raise SystemExit("Expected five reference hashes")
    failures = 0
    for row in rows:
        expected, name = row.split()
        for folder in [options.output_dir, options.reference_dir]:
            if folder is None:
                continue
            p = folder / name
            ok = p.is_file() and digest(p) == expected
            failures += int(not ok)
            print("PASS" if ok else "CHECK", p)
    if failures:
        raise SystemExit("Check data, rendering libraries, fonts and Poppler version")


if __name__ == "__main__":
    main()
