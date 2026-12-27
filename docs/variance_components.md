# Estimating variance components by predictivity

Use one earlier reference population and one later validation cohort per call.
The estimator follows [Misztal and Gowane (2025), *Genetics* 230, iyaf066](https://doi.org/10.1093/genetics/iyaf066)
for heritabilities, average accuracies and directional genetic correlations.
The residual decomposition and optional independent group estimate are extensions.
These estimates describe the validation cohort and can change over time.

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

## Covariances and residual correlations

The paper assumes diagonal residual covariance in equation (7). For paired
validation observations, we extend the model by allowing residuals to covary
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
