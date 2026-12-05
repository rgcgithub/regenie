"""Run with python3 test/check_mcc_sparse.py /path/to/regenie."""

import csv
import math
import random
import subprocess
import sys
import tempfile
from pathlib import Path


def write_fixture(path):
    size = 256
    rare = [int(index < 8) for index in range(size)]
    common = [index % 3 for index in range(size)]
    ids = [f"person{index}" for index in range(size)]
    (path / "input.fam").write_text(
        "".join(f"FID {person} 0 0 1 -9\n" for person in ids)
    )
    (path / "input.bim").write_text("1 rare 0 10 A G\n1 common 0 20 A G\n")

    code = {2: 0b00, 1: 0b10, 0: 0b11}
    bed = bytearray([0x6c, 0x1b, 0x01])
    for genotypes in (rare, common):
        for start in range(0, size, 4):
            bed.append(sum(code[genotypes[start + i]] << (2 * i) for i in range(4)))
    (path / "input.bed").write_bytes(bed)

    rng = random.Random(349)
    rows = zip(ids, rare, common)
    (path / "traits.txt").write_text(
        "FID IID t\n"
        + "".join(
            f"FID {person} {1 + 3 * r + 0.4 * c + rng.gauss(0, 1):.12g}\n"
            for person, r, c in rows
        )
    )
    (path / "covs.txt").write_text(
        "FID IID cov\n"
        + "".join(f"FID {person} {(index % 7) / 2:.12g}\n"
                  for index, person in enumerate(ids))
    )
    (path / "pred.list").write_text(f"t {path / 'pred.txt'}\n")
    (path / "pred.txt").write_text(
        "FID_IID " + " ".join(f"FID_{person}" for person in ids)
        + "\n1 " + " ".join(["0"] * size) + "\n"
    )


def check_mcc(binary):
    with tempfile.TemporaryDirectory() as tmpdir:
        path = Path(tmpdir)
        write_fixture(path)
        subprocess.run(
            [binary, "--step", "2", "--bed", "input", "--pred", "pred.list",
             "--phenoFile", "traits.txt", "--covarFile", "covs.txt",
             "--bsize", "8", "--threads", "1", "--minMAC", "3", "--mcc",
             "--mcc-thr", "0.01", "--out", "mcc"],
            cwd=path,
            stdin=subprocess.DEVNULL,
            check=True,
        )
        with (path / "mcc_t.regenie").open() as results:
            rows = {row["ID"]: row for row in csv.DictReader(results, delimiter=" ")}

    # Reference estimates from v3.6 for this deterministic fixture.
    reference = {
        "rare": (2.52524, 0.387061, 43.3565, 10.165),
        "common": (0.227281, 0.0813283, 7.75688, 2.28432),
    }
    for variant, values in reference.items():
        for column, expected in zip(("BETA", "SE", "CHISQ", "LOG10P"), values):
            actual = float(rows[variant][column])
            assert math.isclose(actual, expected, rel_tol=1e-4), rows[variant]


if __name__ == "__main__":
    check_mcc(str(Path(sys.argv[1]).resolve()))
