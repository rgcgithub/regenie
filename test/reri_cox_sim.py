#!/usr/bin/env python3
"""Check regenie --t2e --interaction E --reri against reference Cox fits on simulated data.

Simulates time-to-event data (4 variants, a covariate set and a 0/1 covariate E, true G x E
effect on variants 1 and 2), runs regenie step 2 and refits covariates + E + G + GxE with
  - lifelines CoxPHFitter (Efron ties; the simulated times have no ties), and
  - a small numpy Cox fit with Breslow ties (regenie's ties handling), on tied times.
RERI = HR11 - HR10 - HR01 + 1 and its delta-method SE are recomputed from the reference fit.
The variants cover: a common allele, ALLELE1 = major allele (flipped), a rare allele, and a
variant with no events among E=1 carriers (unpenalized GxE estimate is huge; --firth is finite).

Usage: python test/reri_cox_sim.py --regenie /path/to/regenie [--workdir DIR] [--n 4000]
Needs numpy, pandas and lifelines. Exit status is 1 if any comparison exceeds --tol.
"""
import argparse, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
from lifelines import CoxPHFitter

VARIANTS = {  # name: frequency of the bim column-5 allele "A"
    "v1_common": 0.30, "v2_major": 0.75, "v3_rare": 0.03, "v4_zero_cell": 0.02}
BETA = dict(age=0.2, sex=0.3, pc1=0.15, E=0.5, G=0.3, GE=0.4)  # true log HRs (v1 and v2)


def simulate(n, rng):
    """Returns genotypes (n x 4, counts of allele A), covariates and the event data."""
    geno = np.column_stack([rng.binomial(2, f, n) for f in VARIANTS.values()])
    cov = pd.DataFrame({"age": rng.normal(size=n), "sex": rng.integers(0, 2, n),
                        "pc1": rng.normal(size=n), "E": rng.binomial(1, 0.4, n)})
    # variant 4: 20 carriers, all of the E=1 carriers censored (no events in the G>0, E=1 cell)
    carriers = np.flatnonzero(geno[:, 3] > 0)
    geno[:, 3] = 0
    geno[carriers[:20], 3] = 1
    lin = (BETA["age"] * cov.age + BETA["sex"] * cov.sex + BETA["pc1"] * cov.pc1 + BETA["E"] * cov.E
           + BETA["G"] * geno[:, 0] + BETA["GE"] * geno[:, 0] * cov.E
           + 0.25 * geno[:, 1] - 0.3 * geno[:, 1] * cov.E)  # variant 2 is a second causal variant
    t_event = rng.exponential(1 / (0.02 * np.exp(lin)))
    t_cens = np.minimum(rng.exponential(60, n), 80)
    time = np.minimum(t_event, t_cens)
    event = (t_event <= t_cens).astype(int)
    cell = (geno[:, 3] > 0) & (cov.E.values == 1)
    event[cell] = 0
    return geno, cov, pd.DataFrame({"time": time, "event": event})


def write_plink(prefix, geno):
    n = geno.shape[0]
    code = np.array([0b00, 0b10, 0b11])  # PLINK 2-bit codes for 2, 1, 0 copies of the A1 allele
    with open(f"{prefix}.bed", "wb") as f:
        f.write(bytes([0x6C, 0x1B, 0x01]))
        for j in range(geno.shape[1]):
            c = code[2 - geno[:, j]]
            c = np.concatenate([c, np.zeros(-n % 4, dtype=int)]).reshape(-1, 4)
            f.write((c[:, 0] | c[:, 1] << 2 | c[:, 2] << 4 | c[:, 3] << 6).astype(np.uint8).tobytes())
    pd.DataFrame({"c": 1, "id": list(VARIANTS), "cm": 0, "pos": np.arange(1, len(VARIANTS) + 1) * 1000,
                  "a1": "A", "a2": "C"}).to_csv(f"{prefix}.bim", sep="\t", header=False, index=False)
    pd.DataFrame({"f": [f"s{i}" for i in range(n)], "i": [f"s{i}" for i in range(n)],
                  "p": 0, "m": 0, "s": 0, "ph": -9}).to_csv(f"{prefix}.fam", sep=" ", header=False, index=False)


def breslow_cox(X, time, event, iters=50):
    """Newton fit of the Cox partial likelihood with Breslow ties; returns (beta, covariance)."""
    o = np.argsort(time)
    X, time, event = X[o], time[o], event[o].astype(bool)
    first = np.searchsorted(time, time)  # start of each tie group = start of its risk set
    beta = np.zeros(X.shape[1])
    for _ in range(iters):
        w = np.exp(X @ beta)
        rev = lambda a: np.cumsum(a[::-1], axis=0)[::-1][first]
        S0, S1 = rev(w), rev(w[:, None] * X)
        S2 = rev(w[:, None, None] * X[:, :, None] * X[:, None, :])
        m = S1 / S0[:, None]
        grad = (X - m)[event].sum(0)
        info = (S2 / S0[:, None, None] - m[:, :, None] * m[:, None, :])[event].sum(0)
        step = np.linalg.solve(info, grad)
        beta += step
        if np.abs(step).max() < 1e-10:
            break
    return beta, np.linalg.inv(info)


def reri(b, V):
    """b, V for (E, G, GE): RERI with a delta-method SE."""
    h01, h10, h11 = np.exp(b[0]), np.exp(b[1]), np.exp(b.sum())
    grad = np.array([h11 - h01, h11 - h10, h11])
    return h11 - h10 - h01 + 1, np.sqrt(grad @ V @ grad)


def reference(df, x, tied):
    """Reference (E, G, GE) coefficients, covariance and RERI (+ ALLELE0 version) for a variant."""
    d = df.assign(G=x, GE=x * df.E)
    cols = ["age", "sex", "pc1", "E", "G", "GE"]
    if tied:
        b, V = breslow_cox(d[cols].values, d.time.values, d.event.values)
        b, V = b[3:], V[3:, 3:]
    else:
        f = CoxPHFitter().fit(d[cols + ["time", "event"]], "time", "event")
        b, V = f.params_.values[3:], f.variance_matrix_.values[3:, 3:]
    A = np.array([[1, 0, 2], [0, -1, 0], [0, 0, -1]])  # ALLELE1 -> ALLELE0 (G0 = 2 - G1)
    return b, V, reri(b, V), reri(A @ b, A @ V @ A.T)


def run_regenie(exe, wd, tag, extra):
    cmd = [exe, "--step", "2", "--t2e", "--bed", f"{wd}/geno", "--phenoFile", f"{wd}/pheno_{tag}.txt",
           "--phenoColList", "time", "--eventColList", "event", "--covarFile", f"{wd}/covar.txt",
           "--covarColList", "age,sex,pc1", "--interaction", "E", "--reri", "--ignore-pred", "--bsize", "100",
           "--out", f"{wd}/out_{tag}"] + extra
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"regenie failed:\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    return pd.read_csv(f"{wd}/out_{tag}_time.regenie", sep=r"\s+")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regenie", required=True)
    ap.add_argument("--workdir", default="reri_cox_sim_out")
    ap.add_argument("--n", type=int, default=4000)
    ap.add_argument("--tol", type=float, default=1e-3, help="relative tolerance")
    a = ap.parse_args()
    wd = Path(a.workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)

    geno, cov, ev = simulate(a.n, np.random.default_rng(1))
    write_plink(wd / "geno", geno)
    ids = pd.DataFrame({"FID": [f"s{i}" for i in range(a.n)], "IID": [f"s{i}" for i in range(a.n)]})
    pd.concat([ids, cov], axis=1).to_csv(wd / "covar.txt", sep=" ", index=False)
    ev_tied = ev.assign(time=np.ceil(ev.time / 2))  # coarse grid: many ties
    for tag, e in (("notie", ev), ("tied", ev_tied)):
        pd.concat([ids, e], axis=1).to_csv(wd / f"pheno_{tag}.txt", sep=" ", index=False)

    bad = 0
    print(f"{'scenario':8} {'variant':13} {'A1FREQ':>6} {'row':>13} {'regenie':>11} {'reference':>11} {'rel.diff':>9}")
    for tag, tied in (("notie", False), ("tied", True)):
        out = run_regenie(a.regenie, wd, tag, [])
        df = pd.concat([cov, (ev_tied if tied else ev)], axis=1)
        for j, name in enumerate(VARIANTS):
            if name == "v4_zero_cell":
                continue  # checked below
            rows = out[out.ID == name].set_index("TEST")
            a1 = rows.ALLELE1.iloc[0]
            x = geno[:, j] if a1 == "A" else 2 - geno[:, j]  # dosage of regenie's ALLELE1
            b, V, r1, r0 = reference(df, x, tied)
            checks = {"ADD-INT_E": (b[0], np.sqrt(V[0, 0])), "ADD-INT_SNP": (b[1], np.sqrt(V[1, 1])),
                      "ADD-INT_SNPxE": (b[2], np.sqrt(V[2, 2])),
                      "ADD-INT_RERI": r1, "ADD-INT_RERI_A0": r0}
            for row, (rb, rse) in checks.items():
                rg = rows.loc[row]
                for what, mine, ref in (("BETA", rg.BETA, rb), ("SE", rg.SE, rse)):
                    rel = abs(mine - ref) / max(abs(ref), 1e-8)
                    bad += rel > a.tol
                    print(f"{tag:8} {name:13} {rg.A1FREQ:6.3f} {row[8:] + ' ' + what:>13} {mine:11.5f} {ref:11.5f} {rel:9.1e}")

    # variant 4: no events among E=1 carriers -> unpenalized Cox diverges, Firth stays finite
    for label, extra in (("MLE", []), ("Firth", ["--firth"])):
        out = run_regenie(a.regenie, wd, "notie", extra)
        r = out[(out.ID == "v4_zero_cell") & out.TEST.str.startswith("ADD-INT")].set_index("TEST")
        print(f"\nzero-event cell, {label}: " + (r[["BETA", "SE"]].round(3).to_string() if len(r) else "no interaction rows (fit failed)"))
        if label == "Firth" and not (len(r) and np.isfinite(r.BETA).all() and (r.BETA.abs() < 30).all()):
            bad += 1
            print("FAIL: Firth fit should give finite estimates")
    print("\nFAILED" if bad else "\nOK: all comparisons within tolerance")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
