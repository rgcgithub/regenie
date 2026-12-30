#!/usr/bin/env python3
"""Check regenie --print-cell-counts against an independent recomputation on simulated data.

Simulates a pgen with dosages (written through a VCF and plink2), phenotypes (binary,
quantitative, time-to-event; some missing) and covariates (age, sex, a 0/1 covariate E; some
missing), runs regenie step 2 with --interaction E --print-cell-counts for each trait type and
recomputes, with pandas, for every variant, trait and (outcome, E) cell:
  G0/G1/G2 = samples with dosage < 0.5 / in [0.5, 1.5) / >= 1.5, MISS = missing genotype,
  DS = sum of the dosages of the non-missing samples,
over the samples regenie analyses (non-missing trait and covariates), in regenie's ALLELE1 coding.

Variants: common (random dosages, some missing), a zero cell (carriers only when E = 0),
dosages just below/above the class boundaries (0.49, 0.51, 1.49, 1.51), and ALLELE1 = major.
Also checks that the main output (.regenie) is byte-identical with and without the flag, and
that --print-cell-counts is refused for a continuous covariate.

Usage: python test/cell_counts_sim.py --regenie /path/to/regenie --plink2 /path/to/plink2 [--workdir DIR]
Needs numpy and pandas. Exit status is 1 if anything differs.
"""
import argparse, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd

N = 3000
BOUNDARY = [0.49, 0.51, 1.49, 1.51]  # dosages put in one cell of the boundary variant
COVARS = ["age", "sex", "E"]


def simulate(rng):
    ids = [f"s{i}" for i in range(N)]
    cov = pd.DataFrame({"age": rng.normal(size=N), "sex": rng.integers(0, 2, N).astype(float),
                        "E": rng.binomial(1, 0.35, N).astype(float)})
    cov.loc[rng.choice(N, 30, replace=False), "age"] = np.nan  # dropped from the analysis
    E = cov.E.values
    ds = {}
    ds["v_common"] = rng.binomial(2, 0.25, N).astype(float)
    ds["v_common"][rng.choice(N, 60, replace=False)] = np.nan  # missing genotypes
    ds["v_zerocell"] = np.where((rng.random(N) < 0.08) & (E == 0), 1.0, 0.0)  # no carriers when E = 1
    ds["v_boundary"] = np.zeros(N)
    cell = np.flatnonzero(E == 1)[:40]  # these samples sit in the E = 1 cells of whatever outcome they have
    ds["v_boundary"][cell[:4]] = BOUNDARY
    ds["v_boundary"][cell[4:7]] = 1.0
    ds["v_major"] = rng.binomial(2, 0.8, N).astype(float)  # ALLELE1 (ALT) is the major allele
    lin = 0.4 * ds["v_common"].copy()
    lin = np.nan_to_num(lin) + 0.5 * E + 0.3 * cov.age.fillna(0)
    t_ev = rng.exponential(1 / (0.02 * np.exp(lin)))
    t_ce = np.minimum(rng.exponential(60, N), 80)
    pheno = pd.DataFrame({"y": rng.binomial(1, 1 / (1 + np.exp(-(lin - 1.2)))).astype(float),
                          "q": lin + rng.normal(size=N),
                          "time": np.minimum(t_ev, t_ce), "event": (t_ev <= t_ce).astype(float)})
    pheno.loc[rng.choice(N, 40, replace=False), "y"] = np.nan
    pheno.loc[rng.choice(N, 40, replace=False), "q"] = np.nan
    # no missing times: regenie's Cox null fit fails when time and covariate missingness differ (also without the flag)
    return ids, cov, pheno, ds


def write_pgen(wd, ids, ds, plink2):
    names = list(ds)
    with open(wd / "geno.vcf", "w") as f:
        f.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
                "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"DS\">\n"
                "##contig=<ID=1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n")
        for j, name in enumerate(names):
            cols = []
            for d in ds[name]:
                cols.append("./.:." if np.isnan(d) else f"{'0/0' if d < 0.5 else '0/1' if d < 1.5 else '1/1'}:{d:.4f}")
            f.write(f"1\t{(j + 1) * 1000}\t{name}\tC\tA\t.\t.\t.\tGT:DS\t" + "\t".join(cols) + "\n")
    subprocess.run([plink2, "--vcf", str(wd / "geno.vcf"), "dosage=DS", "--double-id", "--make-pgen", "--out", str(wd / "geno")],
                   check=True, capture_output=True)


def run_regenie(exe, wd, tag, trait, extra):
    cmd = [exe, "--step", "2", "--pgen", f"{wd}/geno", "--phenoFile", f"{wd}/pheno.txt",
           "--covarFile", f"{wd}/covar.txt", "--covarColList", "age,sex", "--interaction", "E",
           "--ignore-pred", "--bsize", "100", "--out", f"{wd}/out_{tag}"] + trait + extra
    return subprocess.run(cmd, capture_output=True, text=True)


def expected(trait, ids, cov, pheno, ds, a1_is_alt, name):
    """Counts per cell for one variant, as a dict column -> value."""
    col = {"y": "y", "q": "q", "t": "time"}[trait]
    ok = cov.notna().all(axis=1) & pheno[col].notna()
    d = ds[name] if a1_is_alt else 2 - ds[name]
    groups = {"ALL": ok} if trait == "q" else (
        {"CASE": ok & (pheno.y == 1), "CTRL": ok & (pheno.y == 0)} if trait == "y" else
        {"EVENT": ok & (pheno.event == 1), "CENS": ok & (pheno.event == 0)})
    out = {}
    for g, m in groups.items():
        for e in (0, 1):
            s = m & (cov.E == e)
            v = d[s.values]
            nm = np.isnan(v)
            v = v[~nm]
            for k, n in enumerate(("G0", "G1", "G2")):
                out[f"{g}_E{e}_{n}"] = int((np.where(v >= 1.5, 2, np.where(v >= 0.5, 1, 0)) == k).sum())
            out[f"{g}_E{e}_MISS"] = int(nm.sum())
            out[f"{g}_E{e}_DS"] = round(float(v.sum()), 3)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regenie", required=True)
    ap.add_argument("--plink2", default="plink2")
    ap.add_argument("--workdir", default="cell_counts_sim_out")
    a = ap.parse_args()
    wd = Path(a.workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)

    ids, cov, pheno, ds = simulate(np.random.default_rng(7))
    write_pgen(wd, ids, ds, a.plink2)
    idc = pd.DataFrame({"FID": ids, "IID": ids})
    pd.concat([idc, cov], axis=1).to_csv(wd / "covar.txt", sep=" ", index=False, na_rep="NA")
    pd.concat([idc, pheno], axis=1).to_csv(wd / "pheno.txt", sep=" ", index=False, na_rep="NA")
    # also a continuous covariate, to check the refusal
    pd.concat([idc, cov.assign(E=np.random.default_rng(1).normal(size=N))], axis=1).to_csv(
        wd / "covar_cont.txt", sep=" ", index=False, na_rep="NA")

    bad = 0
    traits = {"y": ("--bt", ["--phenoColList", "y"], "y"),
              "q": ("--qt", ["--phenoColList", "q"], "q"),
              "t": ("--t2e", ["--phenoColList", "time", "--eventColList", "event", "--reri"], "time")}
    for key, (flag, cols, pname) in traits.items():
        trait = [flag] + cols
        off = run_regenie(a.regenie, wd, f"{key}_off", trait, [])
        on = run_regenie(a.regenie, wd, f"{key}_on", trait, ["--print-cell-counts"])
        if off.returncode or on.returncode:
            sys.exit(f"regenie failed ({key}):\n{(off.stdout + off.stderr)[-1500:]}\n{(on.stdout + on.stderr)[-1500:]}")
        same = (wd / f"out_{key}_off_{pname}.regenie").read_bytes() == (wd / f"out_{key}_on_{pname}.regenie").read_bytes()
        absent = not list(wd.glob(f"out_{key}_off_*.cellcounts"))
        print(f"[{key}] main output identical with/without the flag: {same}; no counts file without the flag: {absent}")
        bad += (not same) + (not absent)

        cc = pd.read_csv(wd / f"out_{key}_on_{pname}.cellcounts", sep=r"\s+").set_index("ID")
        n_bad = 0
        for name in ds:
            a1_is_alt = cc.loc[name, "ALLELE1"] == "A"
            exp = expected(key, ids, cov, pheno, ds, a1_is_alt, name)
            for c, v in exp.items():
                got = cc.loc[name, c]
                if abs(got - v) > (5e-3 if c.endswith("_DS") else 0):
                    n_bad += 1
                    print(f"  MISMATCH {key} {name} {c}: regenie {got} expected {v}")
        print(f"[{key}] {len(cc)} variants x {len(exp)} counts compared, {n_bad} mismatches")
        bad += n_bad

    # spot checks that the design variants really test what they claim
    cc = pd.read_csv(wd / "out_y_on_y.cellcounts", sep=r"\s+").set_index("ID")
    zero = cc.loc["v_zerocell"]
    zc = [c for c in cc.columns if "_E1_" in c and c.endswith(("_G1", "_G2"))]
    print("zero cell: carriers in E=1 cells =", int(zero[zc].sum()), "(expect 0)")
    bad += int(zero[zc].sum()) != 0
    flipped = cc.loc["v_major"]
    print("major ALLELE1:", flipped.ALLELE1, "G2 count dominates:", int(flipped.filter(like="_G2").sum()) > int(flipped.filter(like="_G0").sum()))

    r = subprocess.run([a.regenie, "--step", "2", "--pgen", f"{wd}/geno", "--phenoFile", f"{wd}/pheno.txt",
                        "--covarFile", f"{wd}/covar_cont.txt", "--covarColList", "age,sex", "--interaction", "E",
                        "--bt", "--phenoColList", "y", "--ignore-pred", "--bsize", "100", "--print-cell-counts",
                        "--out", f"{wd}/out_cont"], capture_output=True, text=True)
    refused = r.returncode != 0 and "0/1" in (r.stdout + r.stderr)
    print("continuous E refused with a 0/1 message:", refused)
    bad += not refused

    print("\nFAILED" if bad else "\nOK: all checks passed")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
