# Estimating variance components by predictivity

Use one earlier reference population and one later validation cohort per call.
The estimator follows [Misztal and Gowane (2025), *Genetics* 230, iyaf066](https://doi.org/10.1093/genetics/iyaf066)
for heritabilities, average accuracies and directional genetic correlations.
The residual decomposition, weighting of deregressed proofs (DRPs) and optional
independent group estimate are extensions to the paper.
These estimates describe the validation cohort and can change over time.

## Run 15 traits from a temperament control file

[variance_components_mix99.jl](../examples/variance_components_mix99.jl) reads the
[temperament .clim](../examples/temperament/temperament.clim) and a separate
headerless file of DRPs and effective record contributions (ERCs). From the
repository root, try the self-contained demo or substitute your own paths.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. examples/variance_components_mix99.jl --demo demo.tsv

OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. examples/variance_components_mix99.jl \
    --mix99 /path/to/temperament.clim traits.txt estimates.tsv --validation validation_ids.txt
```

The demo generates temporary files for 3,000 genotyped animals and 64 markers.
Each animal has 14 of the 15 traits recorded, with ERCs from 0.5 to 4.
The simulated proof errors for traits 1 and 2 have correlation 0.40.
The demo holds out 600 animals, then estimates each trait pair on its own
overlap. It writes one header and 225 ordered trait pairs to `demo.tsv`.

### Input files

The driver resolves `PEDFILE`, `INBRFILE`, `SNPFILE` and `CENTERFILE` relative
to the control file. It reads `FIRST` and `LAST` from `SNPMATRIX` and uses the
[temperament readers](temperament.md#run-the-hol-model) for pedigree, inbreeding,
allele frequencies and fixed-width or whitespace-delimited genotypes.
The original temperament `DATAFILE`, `PARFILE`, binary inverse and model
statements are unused. The same `TEMPERAMENT_SNP_ROWS`, `TEMPERAMENT_GT_METHOD`
and `TEMPERAMENT_KERNEL` settings apply.

Supply one space-separated row per animal in `traits.txt`, with exactly
31 fields and no header. Multiple spaces are fine. IDs can appear in any order.

| Columns | Contents |
|---|---|
| 1 | Unique positive integer animal ID in the pedigree |
| 2–16 | DRPs for traits 1–15, in order |
| 17–31 | ERCs for traits 1–15, in the same order |

In this row, trait 1 has DRP 1.2 and ERC 0.5. Trait 2 has DRP 0.4 and ERC 1.

```text
10001 1.2 0.4 2.3 1.7 3.1 0.2 1.6 0.8 2.1 3.2 1.9 2.5 0.3 1.1 0.7 0.5 1 4 2 0.8 1 5 1 2 1 3 1 1 2 1
```

Use ERCs directly as relative residual precisions. Fractional ERCs are valid.
A missing DRP or ERC (`-999999`, `NA` or `NaN`) or a zero ERC excludes only
that animal's record for that trait, in either cohort. A zero DRP is valid.
Other negative ERCs, infinities and unrecognized text cause an error.

Validation animals need at least one usable DRP. For a time slice,
put one animal ID per line in `validation_ids.txt` without a header and include
only the intended reference and validation cohorts in `traits.txt`. IDs absent
from the phenotype file cause an error. Rows without usable DRPs are ignored.
Omit `--validation validation_ids.txt` for a random holdout of 20% of genotyped
animals with at least one usable DRP (seed 42, minimum three). This random
split measures within-population predictivity and cannot establish a time trend.

The driver excludes the entire holdout from every reference fit and predicts
each trait once. It passes the matching records for each pair to the
[array estimator](#from-existing-predictions), using the same animals for
both directions. For example, an animal recorded only for traits 1 and 3
contributes to their individual estimates and their correlation. No phenotype
is imputed.

### Model and output

Each reference fit uses an intercept and a single-step animal effect with
the temperament blend of 0.30. The starting genetic variance is 0.30 and
the residual variance is 0.70 at one ERC. A proof with ERC 4 therefore has
residual precision `4 / 0.70`. Append `--unweighted` for a sensitivity check
that sets every usable ERC to one in both reference and validation while
retaining exactly the same eligible records.

The driver estimates Me once at 98% from all supplied genotype rows before
building the shared genomic operator. For a large panel, append
`--me-sample 20000` to estimate Me from a reproducible sample of 20,000
animals, or `--me 15000` to reuse an estimate. These numbers are illustrative.
[Check memory and sampling considerations](#estimating-me-from-genotypes)
before running on a full HOL panel.

In the output TSV, `trait_i` identifies the observed trait and `trait_j`
identifies the EBV used to predict it. `N_i` counts genotyped reference animals
with a usable DRP for trait i. **`n_validation` counts validation animals
with usable proofs for both traits.** The driver recomputes `h2_i`, `accuracy_i`,
predictivity and covariance scales on that overlap. They can differ across
rows for the same trait. Use the diagonal rows for single-trait estimates
based on all available validation records for that trait. The diagonal
covariance entries are variances. Off-diagonal rows give `directional_rg`,
the symmetric `genetic_correlation` averaged across directions and
`residual_correlation`.

The last three columns help assess the estimates.

| Column | Meaning |
|---|---|
| `effective_n` | Kish effective validation size after weighting. Compare with `n_validation` to see how much a few animals dominate. |
| `residual_multiplier` | Factor converting unit-ERC residual covariance to its contribution to the weighted DRP covariance. |
| `rg_ratio` | Signed geometric mean of the directional genetic correlations. It cancels the accuracy terms and is `NaN` for opposite signs. Use it as a sensitivity check. |

A pair with fewer than three shared observations, no genotyped reference
records for either trait, constant data or nonpositive within-trait predictivity
keeps its count and reports `NaN` estimates. Other pairs are still evaluated.
Check the global `admissible` flag before fitting. It is false if estimates
are missing or a genetic or residual covariance or correlation matrix fails
the positive-definiteness check. Combining estimates
from different subsets can produce an indefinite matrix even when every
pair is individually valid. If recording depends on the phenotype, the
overlap may also be unrepresentative.

### Using the correlations in a multi-trait DRP model

`residual_correlation` describes **errors in the DRPs**. Recovering the
original phenotypic residual correlation would require information about
which records contributed to each proof. The example assumes a common
within-animal proof-error correlation across ERC levels and independent
proof errors across animals. Pedigree evaluations can share information
between relatives. Check that deregression removed parent-average information
and, where feasible, generate reference proofs before the validation records
entered the evaluation. Holding out IDs here cannot undo information already
shared in the source proofs.

After checking `admissible`, use the two correlation matrices with your
model's genetic and unit-ERC residual standard deviations. For an animal with
vectors of DRPs `y` and matching ERCs `w` (missing DRPs coded as `NaN`),
form the precision block in observed trait order.

```julia
using LinearAlgebra
G = Diagonal(genetic_sd) * vc.genetic_correlation * Diagonal(genetic_sd)
R = Diagonal(residual_sd) * vc.residual_correlation * Diagonal(residual_sd)
obs = findall(isfinite.(y) .& (w .> 0))
S = Diagonal(sqrt.(w[obs]))
precision = S * inv(Symmetric(R[obs, obs])) * S
```

Use `G` for the animal effect. Stack nonempty precision blocks along the
diagonal of a sparse matrix in the same order as the records for
[`residual_precision`](../examples/multitrait.jl). Subset the covariance
**before** inversion for partially recorded animals. When using the example's
own variance estimates, take the square roots of the diagonal covariance
entries for the two standard deviation vectors. Each pair uses its own
overlap, so its reported correlation can differ from a correlation computed
using the full-sample diagonal entries.

## From models

Run [the simulated example](../examples/variance_components.jl) with
`julia --project=. examples/variance_components.jl`. Given two single-trait
models for production and fitness, use

```julia
vc = variance_components(production, fitness; validation=candidate_ids,
                         genetic=:animal, Me=:auto, rtol=1e-9)
vc.Me                       # segment count for each trait
vc.N                        # reference sizes in model order
vc.n                        # paired validation animals
vc.heritability
vc.accuracy                 # cohort averages
vc.directional_correlation  # [2,1] predicts fitness from production
vc.genetic_correlation
vc.residual_correlation
vc.diagnostics              # PCG iterations and verified residuals per fit
```

1. Include only the chosen reference and validation records in each model.
   **All records outside `validation` enter the reference fit.** Supply the
   same animal IDs across traits. Record order may differ. Each candidate
   needs exactly one observation per trait, paired at the occasion for which
   you want a residual correlation. Reference animals can have repeated records.
2. Use starting variance ratios in the separate models. Each genetic term
   must be a single animal intercept with unit loading. The pedigree and
   genomic operator retain the candidates. The estimator removes their
   phenotypes before calling `solve` and stops if a fit fails to converge.
   Fixed columns must be estimable from the reference records. Scalar or
   diagonal residual precision is supported. Weights affect the fit, while
   validation moments weight each candidate equally.
3. The estimator subtracts predicted fixed effects and other fitted terms
   from the validation phenotypes, except for the genetic term and an
   optional `group`. Poorly predicted nuisance effects can inflate residual
   variation. Avoid correlated random regressions or effects that cannot
   be separated this way.
4. Use `Me=:auto` with `GTABLUP` or `MarkerEffect` to estimate the effective
   number of independent chromosome segments. The default `N` counts
   distinct genotyped animals with reference phenotypes per trait. For
   other operators supply both parameters explicitly. Numeric `Me` and
   `N` accept positive scalars or one value per trait.
5. For a new time slice, shift the reference and validation cohorts together.
   For an optional second pass, rebuild the single-trait models with updated
   variances. Reuse the same relationship operator when its inputs are unchanged.

## Estimating Me from genotypes

```julia
Z = Markers(dosages)       # raw 0/1/2 calls, one animal per row
Me = estimate_me(Z)        # integer count at the paper's 98% threshold
vc = variance_components(production, fitness; validation=candidate_ids, Me)
```

Use `Markers` to center, impute and scale raw calls, or pass the result
of `plink`. A plain matrix is treated as an already scaled design.
For descending eigenvalues $\lambda_i$ of the unblended genomic relationship
matrix $ZZ^\top$, the estimator returns the smallest $k$ satisfying

$$
\sum_{i=1}^{k} \lambda_i \ge 0.98 \sum_i \lambda_i.
$$

Use `estimate_me(Z; threshold=0.95)` to change the fraction. Calling
`estimate_me(H)` on a `GTABLUP` operator uses its marker design alone,
excluding the pedigree and blend. With `Me=:auto`, the estimator uses all
genotyped rows in each trait's design, including validation genotypes. It
runs once per shared design within a call. If the model uses truncated
PC scores, estimate Me from the original markers and pass it explicitly.
A truncated design can only measure the variation retained in those scores.

**Large panels.** The exact calculation uses the smaller of $ZZ^\top$ and
$Z^\top Z$, whose nonzero eigenvalues agree. For $n$ animals and $m$ markers,
let $d=\min(n,m)$. The dense matrix needs $8d^2$ bytes in addition to the model,
a decode buffer controlled by `blocksize`, and eigensolver workspace. The
eigensolve takes cubic time in $d$. For large populations the paper suggests
a representative sample. For example, `estimate_me(view(Z, sample_rows, :))`
preserves the original centering and weights. Check sensitivity to the
sample size since the count cannot exceed the number of sampled animals.
Reuse a numeric estimate across fits for the same population and marker panel.

## From existing predictions

For precomputed reference-only EBVs and adjusted validation phenotypes, use
`vc = variance_components(Y, U; N=[80000, 75000], Me=estimate_me(Z))`.
Supply finite matrices with candidates in rows and traits in columns, aligned
across both arrays. Vectors work for a single trait. Use separate trait fits
to avoid introducing the genetic correlations being estimated.

For adjusted phenotypes $Y$ and EBVs $U$, let $C_{ij}=\mathrm{cor}(Y_i,U_j)$
and $c_i=C_{ii}$. Equations (5), (2) and (10) give

$$
h_i^2 = \frac{c_i^2+\sqrt{c_i^4+4c_i^2 M_{e,i}/N_i}}{2},
\qquad a_i = c_i/h_i,
\qquad D_{ij} = C_{ij}/(h_i a_j).
$$

The result includes $C$ as `predictivity` and $D$ as `directional_correlation`.
The two directions can differ substantially. The default `direction=:mean`
averages them for a symmetric genetic correlation matrix $K$. With production
first and a rapidly changing fitness trait second, use `direction=:lower`
to select $D_{21}$ as suggested in the paper. Use `:upper` for $D_{12}$.
The chosen triangle is mirrored across all trait pairs.

### Weighting validation proofs

For one trait or a pair, pass `variance_components(Y, U; N, Me, erc=W)`
with one finite positive ERC per DRP, aligned with `Y`. Select usable rows
first. This option is separate from group ANOVA. The 15-trait driver does
this for each overlap. It uses the same normalized weights $p_k$ for every
mean, covariance and correlation in that pair, proportional to
$\sqrt{w_{ki}w_{kj}}$ for animal $k$, or simply $w_{ki}$ for one trait.
Then `effective_n` is $1/\sum_k p_k^2$.

Assume the proof-error covariance for traits $a,b$ of animal $k$ equals
$R_{ab}/\sqrt{w_{ka}w_{kb}}$. Subtracting the weighted mean gives each
independent animal a contribution proportional to $p_k(1-p_k)$. For the
weighted DRP covariance $P$ (divisor $1-\sum_k p_k^2$), the resulting
`residual_multiplier` $B$ and unit-ERC covariance estimate are

$$
B_{ab} = \frac{\sum_k p_k(1-p_k)/\sqrt{w_{ka}w_{kb}}}{\sum_k p_k(1-p_k)},
\qquad R_{ab} = (P_{ab}-G_{ab})/B_{ab}.
$$

Standardize this $R$ within the pair to estimate its residual correlation.
The paper's accuracy approximation still uses the count of genotyped
reference animals, with no substitution of summed ERCs or `effective_n`.
Consequently `h2_i` approximates the genetic fraction of weighted DRP
variation. It does not estimate heritability on the original record scale.
Large differences in proof precision between cohorts can affect the accuracy
approximation. Compare `rg_ratio` with `genetic_correlation` and inspect the
two directions before relying on a pair.

## Covariances and residual correlations

The paper assumes diagonal residual covariance in equation (7). For paired
validation observations with equal unit weights, we extend the model by allowing residuals to covary
across traits within an animal. This requires residuals to be independent of
genetic effects and of the reference predictions. Let $P$ be the sample
covariance of adjusted phenotypes, and $s_i=h_i\sqrt{P_{ii}}$. Then

$$
G_{ij}=K_{ij}s_i s_j, \qquad R=P-G, \qquad
r_{e,ij}=R_{ij}/\sqrt{R_{ii}R_{jj}}.
$$

Use `vc.phenotypic_covariance`, `vc.genetic_covariance` and
`vc.residual_covariance` for $P,G,R$. Their diagonals contain variances.
For a subsequent multi-trait model, use $G$ as the animal coefficient
covariance and invert the appropriate observed submatrix of $R$ for each
residual precision block. The variance of prediction errors in $Y-U$
includes genetic uncertainty and would overstate residual variance.

### One shared environmental effect

For a shared random intercept such as herd-year, include an
`Effect(:herd, Independent(herd_ids), record_herds; covariance=...)`
in each reference model and specify `group=:herd`. With arrays, leave
this effect in $Y$ and pass `groups=validation_herds`. The validation
group labels must agree across traits. Use this only when group assignment
is independent of genetic merit and relatedness. Genetic clustering within
herds can be mistaken for environmental variation. This option estimates
one independent intercept, separate from unknown parent groups.

The estimator centers both $Y$ and $U$ within each of $k$ groups. It uses
within-group covariance $P$ with $n-k$ degrees of freedom for the formulas
above, so heritabilities are conditional on group. With $n_g$ animals in
group $g$ and group mean deviations $d_g=\bar Y_g-\bar Y$, the unbalanced
one-way ANOVA estimate is

$$
B=\frac{\sum_g n_g d_g d_g^\top-(k-1)P}{n-\sum_g n_g^2/n}.
$$

The result `vc.group_covariance` is $B$ and the total covariance is $P+B$.
Without a grouping term, `vc.group_covariance` is `nothing`.

## Checks before use

Use large cohorts with extensive genotyping. Small samples, selective
genotyping, a poor choice of $M_e$ and weak predictions can yield unstable
estimates. The estimator rejects constant columns and nonpositive
within-trait predictivities. Raw estimates can exceed their mathematical
bounds. The function warns and returns `admissible=false` if any estimated
component matrix fails a positive-definiteness check. Correlations involving
nonpositive residual variances are `NaN`. Inspect the two directions and
revisit the cohort and model assumptions before using such estimates.
