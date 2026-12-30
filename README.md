[![build](https://github.com/rgcgithub/regenie/actions/workflows/test.yml/badge.svg)](https://github.com/rgcgithub/regenie/actions/workflows/test.yml)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/rgcgithub/regenie?logo=Github)
[![install with conda](https://img.shields.io/badge/install%20with-conda-brightgreen.svg)](https://anaconda.org/bioconda/regenie)
[![Github All Releases](https://img.shields.io/github/downloads/rgcgithub/regenie/total.svg)]()
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**regenie** is a C++ program for whole genome regression modelling of large [genome-wide association studies](https://en.wikipedia.org/wiki/Genome-wide_association_study).

It is developed and supported by a team of scientists at the Regeneron Genetics Center.

The method has the following properties

- It works on quantitative, binary, and time-to-event traits, including binary traits with unbalanced case-control ratios and time-to-event traits with low event rates
- It can handle population structure and relatedness
- It can process multiple phenotypes at once efficiently
- It is fast and memory efficient 🔥
- For binary traits, it supports Firth logistic regression and an SPA test
- For time-to-event traits, it supports Firth cox regression
- It can perform gene/region-based tests, interaction tests and conditional analyses
- It supports the [BGEN](https://www.well.ox.ac.uk/~gav/bgen_format/), [PLINK](https://www.cog-genomics.org/plink/1.9/formats#bed) bed/bim/fam and [PLINK2](https://www.cog-genomics.org/plink/2.0/formats#pgen) pgen/pvar/psam genetic data formats
- It is ideally suited for implementation in [Apache Spark](https://spark.apache.org/) (see [GLOW](https://projectglow.io/))
- It can be installed with [Conda](https://anaconda.org/bioconda/regenie)

Full documentation for the **regenie** can be found [here](https://rgcgithub.github.io/regenie/).

## This fork: `--reri` (relative excess risk due to interaction)

This branch is regenie v4.1.3.1 plus an additive-scale interaction output for binary (`--bt`) and time-to-event (`--t2e`, Cox) traits (version string `4.1.3.1.gz-reri`). The Docker build is in `reri/` (image `manu148/regenie-reri:4.1.3.1-reri3-counts`); the diff against upstream is `reri/regenie-4.1.3.1-reri.patch`.

### What changed relative to upstream regenie

1. **New option `--reri`** (step 2). It needs a binary trait (`--bt`) or a time-to-event trait (`--t2e`) and `--interaction <E>` with a single covariate E coded 0/1. It implies `--no-condtl` and adds two rows per variant to the interaction output, next to the usual rows (`ADD-INT_SNP`, `ADD-INT_SNPx<E>`, `ADD-INT_2DF`):
   - `ADD-INT_RERI`: RERI per copy of ALLELE1
   - `ADD-INT_RERI_A0`: RERI per copy of ALLELE0

   Regenie stops with an error if the trait is not binary or time-to-event, E is not a single 0/1 covariate, or E is categorical or a SNP/PRS.
2. **Cox models (`--t2e`).** For each variant regenie fits one Cox model `covariates + b_E*E + b_G*G + b_GE*(G x E)` (G is the ALLELE1 dosage, step 1 predictions as offset, Breslow ties as in regenie's Cox score test) and prints `ADD-INT_<E>`, `ADD-INT_SNP`, `ADD-INT_SNPx<E>` (log hazard ratios, model-based Wald SEs) and the two RERI rows (no `ADD-INT_2DF` row). With `--firth` the partial likelihood is Firth-penalized for every variant (unless `--coxnofirth`); SEs come from the unpenalized information at the penalized estimates. Without `--firth`, a huge |BETA| with a huge SE means separation (e.g. no events in a G x E cell): use `--firth` for rare variants. `--print-vcov` and `--approx` are ignored for `--t2e`, and every variant gets a full Cox fit. Plain `--t2e --interaction` without `--reri` is still an error.
3. **`--print-cell-counts`** (step 2, with `--interaction <E>`, E coded 0/1). Writes a companion file `<out>_<pheno>.cellcounts` (`.gz` with `--gz`) with one row per variant that is tested, and leaves the `.regenie` output byte-identical. See below.
4. **Allele-coding fix for binary traits with `--no-condtl`.** When ALLELE1 is the major allele, regenie fits the minor allele internally. `ADD-INT_<E>` was then printed with the wrong sign (non-Firth) or for the other allele (Firth). It is now the E effect for ALLELE1, like the other rows, and `--print-vcov` output is also for ALLELE1. All other output rows are unchanged.

### How RERI is computed

Regenie fits the logistic model `logit P(Y=1) = covariates + b_E*E + b_G*G + b_GE*(G x E)` (for `--t2e`, the Cox model with the same linear predictor), where G is the dosage of ALLELE1 and E is 0/1. Set `OR01 = exp(b_E)`, `OR10 = exp(b_G)` and `OR11 = exp(b_E + b_G + b_GE)`, the odds ratios against the G = 0, E = 0 group for one copy of ALLELE1. Then

    RERI = OR11 - OR10 - OR01 + 1

RERI = 0 means no interaction on the additive scale (the joint excess odds ratio equals the sum of the two single excesses). The usual `ADD-INT_SNPx<E>` row tests `b_GE = 0`, i.e. interaction on the multiplicative (odds-ratio) scale. The two can disagree. RERI > 0 means the combined effect exceeds additivity.

The SE comes from the delta method: with gradient `g = (OR11 - OR01, OR11 - OR10, OR11)` over `(b_E, b_G, b_GE)` and their covariance matrix V, `Var(RERI) = g' V g`. The test statistic is `CHISQ = (RERI/SE)^2` on 1 df, and `LOG10P` follows from it. For `--bt`, regenie's usual robust covariance is used; with `--firth`, V is the Wald covariance at the Firth estimates. For `--t2e`, V is the model-based inverse information of the Cox fit. If any coefficient is extreme (|b| >= 30) or the variance is not positive, BETA/SE are written as -1.

Notes:
- RERI is on the odds-ratio scale (it approximates a risk-ratio RERI only for rare outcomes). For `--t2e` the same formula is applied to hazard ratios (`HR11 - HR10 - HR01 + 1`). This is the usual approximation: HR-based RERI is not an exact risk-ratio identity, and it depends on the follow-up time over which the hazards are proportional.
- It is per copy of the allele (additive coding of G), not for a homozygous genotype.
- `ADD-INT_RERI_A0` is the same quantity with ALLELE0 as the effect allele (G0 = 2 - G1).
- Testing `RERI = 0` is not the same as testing `b_GE = 0`; run both if you want both scales.

### Example

    regenie --step 2 --bt --pgen chunk --phenoFile pheno.txt --phenoCol Y \
      --covarFile covar.txt --covarColList age,sex,PC1,PC2 \
      --interaction E --reri --firth --approx --pThresh 0.05 \
      --pred step1_pred.list --out out

E must be a column of the covariate file but not listed in `--covarColList`. The RERI rows appear in the `TEST` column of the output file.

Time-to-event (Cox) version, e.g. age at onset with an event indicator (1 = event, 0 = censored):

    regenie --step 2 --t2e --pgen chunk --phenoFile pheno.txt \
      --phenoColList age_onset --eventColList onset \
      --covarFile covar.txt --covarColList sex,PC1,PC2 \
      --interaction E --reri --firth --pred step1_pred.list --out out

Without step 1 predictions use `--ignore-pred`. The output file is `out_age_onset.regenie`. `test/reri_cox_sim.py` checks this against reference Cox fits on simulated data.

### Cell counts for the interaction test (`--print-cell-counts`)

Sparse cells make interaction estimates (and RERI in particular) unstable, so regenie can report the counts it used. The file has `CHROM GENPOS ID ALLELE0 ALLELE1` and then, for each cell, five columns named `<OUTCOME>_E<e>_<col>`:

- `OUTCOME` is `CASE`/`CTRL` for `--bt`, `EVENT`/`CENS` for `--t2e` (use it with `--reri`), and `ALL` for `--qt` (no outcome axis: 2 cells instead of 4). `E0`/`E1` are the two levels of the interaction covariate.
- `G0`, `G1`, `G2`: samples whose ALLELE1 dosage is `< 0.5`, in `[0.5, 1.5)` and `>= 1.5`. These are the same cut-offs regenie uses for its genotype counts (`--htp`). Dosage 0.49 is class 0, 0.51 is class 1, 1.49 is class 1, 1.51 is class 2.
- `MISS`: samples with a missing genotype. Regenie mean-imputes these into the model, so they are in the analysed N but not in `G0`/`G1`/`G2`; `G0+G1+G2+MISS` summed over the cells is the number of samples analysed for that trait.
- `DS`: sum of the dosages of the non-missing samples in the cell (3 decimals). It tells clean heterozygotes from dosages clustered near a cut-off.

The counts are for the same samples as the test (after the trait, covariate and `--keep`/`--remove` masks) and the raw genotypes before mean-imputation, in ALLELE1 coding as in the `.regenie` file. A variant that is filtered out of the main output (MAC, INFO, ...) has no row; a variant whose test fails or is skipped for one trait still has one. X chromosome non-PAR variants use the same cut-offs on the stored dosage, without sex-specific handling. The covariate must be a single 0/1 column: regenie stops with an error for categorical or continuous covariates, `--interaction-snp`, `--interaction-prs`, `--build-mask` and set-based tests. The file is a companion rather than extra columns in `.regenie` because the interaction output has several rows per variant (6 in a `--t2e --reri` run) and the counts belong to the variant, and because the `.regenie` column set is parsed downstream.

    regenie --step 2 --bt --pgen chunk --phenoFile pheno.txt --phenoColList Y \
      --covarFile covar.txt --covarColList age,sex,PC1 --interaction E \
      --reri --print-cell-counts --pred step1_pred.list --out out
    # -> out_Y.regenie and out_Y.cellcounts

`test/cell_counts_sim.py` checks the counts against an independent recomputation on simulated pgen dosages.

## Citation 
Mbatchou, J., Barnard, L., Backman, J. et al. Computationally efficient whole-genome regression for quantitative and binary traits. Nat Genet 53, 1097–1103 (2021). https://doi.org/10.1038/s41588-021-00870-7

## License

**regenie** is distributed under an [MIT license](https://github.com/rgcgithub/regenie/blob/master/LICENSE).

## Contact
If you have any questions about regenie please contact

- <jonathan.marchini@regeneron.com>
- <joelle.mbatchou@regeneron.com>

If you want to submit a issue concerning the software please do so
using the **regenie** [Github repository](https://github.com/rgcgithub/regenie/issues).


## Version history
[Version 4.1](https://github.com/rgcgithub/regenie/releases/tag/v4.1) (Timing reduction for single variant association tests; New option --htp to output summary statistics in the [HTP](https://rgcgithub.github.io/remeta/file_formats/#-htp) format; New option --skip-dosage-comp to skip dosage compensation for males in non-PAR chrX regions; Various bug fixes)

[Version 4.0](https://github.com/rgcgithub/regenie/releases/tag/v4.0) (New options `--t2e` and `--eventColList` for time-to-event analysis to specify time-to-event analysis and the event phenotype name, respectively; Fix algorithm used to fit logistic Firth model when using `--write-null-firth` to match closer to the approach used in step 2)

[Version 3.6](https://github.com/rgcgithub/regenie/releases/tag/v3.6) (Bug fix for the approximate Firth test when ultra-rare variants [MAC below 50] are being tested; Address convergence failures & speed-up exact Firth by using warm starts based on null model with just covariates)

[Version 3.5](https://github.com/rgcgithub/regenie/releases/tag/v3.5) (Added CHR/POS columns to snplist output file when using `--write-mask-snplist`; Genotype counts are now reported in the sumstats file when using `--no-split`; Improved efficiency of LOOCV scheme in ridge level 0; Detect carriage return in fam/psam/bim/pvar/sample files; Minor bug fixes)

[Version 3.4.1](https://github.com/rgcgithub/regenie/releases/tag/v3.4.1) (Reduction in memory usage for LD computation when writing to text files; Fix bug rejecting valid PVAR files)

[Version 3.4](https://github.com/rgcgithub/regenie/releases/tag/v3.4) (Reduction in memory usage for LD computation with dosages; Minor bug fixes for LD computation; Bug fix for when carriage returns are in optional input files)

[Version 3.3](https://github.com/rgcgithub/regenie/releases/tag/v3.3) (Faster implementation of approximate Firth LRT; New strategy for approximate Firth LRT with ultra-rare variants; Relaxed convergence criterion of Firth LRT from 1E-4 to 2.5E-4)

[Version 3.2.9](https://github.com/rgcgithub/regenie/releases/tag/v3.2.9) (Switch to robust version of ACAT to handle very small p-values; Bug fix for Step1 when sex chromosome was included in the analysis; Allow for 64 domains when using the 4-column annotation file)

[Version 3.2.8](https://github.com/rgcgithub/regenie/releases/tag/v3.2.8) (New option `--bgi` to specify custom index bgi file accompagnying BGEN file; Relax matching criteria between BGEN and index bgi files to use CPRA instead of variant ID)

[Version 3.2.7](https://github.com/rgcgithub/regenie/releases/tag/v3.2.7) (New option `--force-mac-filter` to apply different MAC filter to subset of SNPs; Extend maximum number of domains to 32 for 4-column anno-file; Update PGEN library)

[Version 3.2.6](https://github.com/rgcgithub/regenie/releases/tag/v3.2.6) (Relax tolerance parameter for null unpenalized logistic regression from 1e-8 to 1e-6; Minor bug fixes)

[Version 3.2.5.3](https://github.com/rgcgithub/regenie/releases/tag/v3.2.5.3) (Fix inflation issue when testing main effect of SNP in GxE model; Minor bug fixes)

[Version 3.2.5](https://github.com/rgcgithub/regenie/releases/tag/v3.2.5) (Use pseudo-data representation algorithm as default in step 2 single variant tests; Use ACAT to get SBAT p-value across POS/NEG models; Bug fix for ACATV when set has a single variant with zero weight)

[Version 3.2.4](https://github.com/rgcgithub/regenie/releases/tag/v3.2.4) (Relaxed the requirement on the minimum number of unique values for QTs to 3; Various bug fixes)

[Version 3.2.3](https://github.com/rgcgithub/regenie/releases/tag/v3.2.3) (Address convergence issues in Firth regression; Various bug fixes)

[Version 3.2.2](https://github.com/rgcgithub/regenie/releases/tag/v3.2.2) (New columns in sumstats file (N_CASES/N_CONTROLS) to output the number of cases/controls when using `--af-cc`; Various bug fixes)

[Version 3.2.1](https://github.com/rgcgithub/regenie/releases/tag/v3.2.1) (New option `--lovo-snplist` to only consider a subset of LOVO masks; Improve efficiency of LOVO for large sets to reduce memory usage; Bug fix for SPA with numerical overflow; For SKAT/ACAT tests with Firth correction, don't include SKAT weights when running Firth on single variants)

[Version 3.2](https://github.com/rgcgithub/regenie/releases/tag/v3.2) (Bug fix for SKAT/SKATO when testing on binary traits using Firth/SPA; Switched name of NNLS joint test to SBAT test altering name of corresponding options and applied Bonferroni correction before reporting its p-value [correcting for minP of 2 tests])

[Version 3.1.4](https://github.com/rgcgithub/regenie/releases/tag/v3.1.4) (New option `--par-region` to specify build to determine bounds for chrX PAR regions; new option `--force-qt` to force QT runs for traits with fewer than 10 values [otherwise will throw an error]; phenotype imputation for missing values is now applied after RINTing when using `--apply-rint`; several bug fixes)

[Version 3.1.2](https://github.com/rgcgithub/regenie/releases/tag/v3.1.2) (Reduction in memory usage for SKAT/SKATO tests; Bug fix for LOVO with SKAT/ACAT tests; Improvements for null Firth logistic algorithm to address reported convergence issues)

[Version 3.1.1](https://github.com/rgcgithub/regenie/releases/tag/v3.1.1) (Reduction in memory usage for SKAT/SKATO tests; Improvements for logistic regressions algorithms to address reported convergence issues)

[Version 3.1](https://github.com/rgcgithub/regenie/releases/tag/v3.1) (Fixed bug in SKAT/SKATO tests when applying Firth/SPA correction; Improved SPA implementation by computing both tail probabilities; New option `--set-singletons` to specify variants to consider as singletons for burden masks; New option `--l1-phenoList` to run level 1 models in Step 1 in parallel across phenotypes; Several bug fixes)

[Version 3.0.3](https://github.com/rgcgithub/regenie/releases/tag/v3.0.3) (Skip BTs where null model fit failed; Bug fix for BURDEN-ACAT; Bug fix when nan/inf values are in phenotype/covariate file)

[Version 3.0.1](https://github.com/rgcgithub/regenie/releases/tag/v3.0.1) (Improve ridge logistic regression in Step 1; Add compilation with Cmake)

[Version 3.0](https://github.com/rgcgithub/regenie/releases/tag/v3.0) (New gene-based tests: SKAT, SKATO, ACATV, ACATO and NNLS [Non-Negative Least Square test]; New GxE and GxG interaction testing functionality; New conditional analysis functionality; see [release page](https://github.com/rgcgithub/regenie/releases/tag/v3.0) for minor additions)

For past releases, see [here](RELEASE_LOG.md).
