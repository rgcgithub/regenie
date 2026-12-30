# regenie 4.1.3.1 with --reri

Patch of regenie v4.1.3.1 (MIT license). Changes:

1. New option `--reri` (step 2, `--bt` or `--t2e`, `--interaction <E>` with E coded 0/1).
   It implies `--no-condtl` and adds two rows per variant:
   - `ADD-INT_RERI`    : RERI per copy of ALLELE1
   - `ADD-INT_RERI_A0` : RERI per copy of ALLELE0
   RERI = OR11 - OR10 - OR01 + 1 from the E + G + GxE model; SE by the delta method;
   CHISQ = (RERI/SE)^2. With Firth, the covariance is the Wald matrix at the Firth estimates.
   With `--t2e` the model is a Cox model (covariates + E + G + GxE, one fit per variant) and the
   ORs are hazard ratios: RERI = HR11 - HR10 - HR01 + 1. This HR-based RERI is the usual
   approximation, not an exact risk-ratio identity. Rows: `ADD-INT_<E>`, `ADD-INT_SNP`,
   `ADD-INT_SNPx<E>`, `ADD-INT_RERI`, `ADD-INT_RERI_A0`. `--firth` penalizes every variant's fit.

       regenie --step 2 --t2e --pgen chunk --phenoFile pheno.txt --phenoColList age_onset \
         --eventColList onset --covarFile covar.txt --covarColList sex,PC1,PC2 \
         --interaction E --reri --firth --pred step1_pred.list --out out
2. Fix for binary traits with --no-condtl: when ALLELE1 is the major allele, regenie fits
   the minor allele. The `ADD-INT_<E>` beta was printed with the wrong sign (non-Firth) or
   for the other allele (Firth). It is now the E effect for ALLELE1, like the other rows.
   `--print-vcov` output is also for ALLELE1 now.
3. New option `--print-cell-counts` (step 2, `--interaction <E>` with E coded 0/1): writes
   `<out>_<pheno>.cellcounts` with, per variant, the genotype-class counts (dosage <0.5, <1.5,
   >=1.5), missing counts and dosage sums for each (outcome, E) cell; see the top-level README.
   The `.regenie` output is unchanged. All other output rows are unchanged too.

## Build and push (public repository)

Run from the repository root; the image is built from the patch in this directory (`regenie-4.1.3.1-reri.patch`, i.e. `git diff 65ec67f -- CMakeLists.txt src`; regenerate it after changing `src/`).

    docker build --platform linux/amd64 -t manu148/regenie-reri:4.1.3.1-reri3-counts reri/
    docker login
    docker push manu148/regenie-reri:4.1.3.1-reri3-counts

`.github/workflows/docker.yml` does the same on `workflow_dispatch` or on a `v*`/`reri-*` tag (secrets `DOCKERHUB_USERNAME`, `DOCKERHUB_TOKEN`).

## Apptainer

    apptainer pull regenie-reri.sif docker://manu148/regenie-reri:4.1.3.1-reri3-counts
    apptainer exec regenie-reri.sif regenie --version

## All of Us (dsub)

    us-central1-docker.pkg.dev/all-of-us-rw-prod/aou-rw-gar-remote-repo-docker-prod/manu148/regenie-reri:4.1.3.1-reri3-counts
