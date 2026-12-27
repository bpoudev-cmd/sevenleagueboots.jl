# Model guide

[Quick start](../README.md) · [Architecture](../ARCHITECTURE.md) · [Mathematical reference](method.md)

## Unknown parent groups

Single-step models use altered Quaas–Pollak (QP) with independent random group effects. Each group has the same covariance matrix as the genetic effect. This applies QP to both pedigree precision terms and leaves the genomic term unchanged. The [evidence and equations](method.md#unknown-parent-groups) explain why this is a starting point for validation. Models without groups retain their previous behavior.

Assign a negative ID to a parent whose group is known. Omit group rows from the animal table. The usual `0` and `missing` codes mean unknown parents with no group. Use `groups=false` on `Pedigree` to keep v0.2 behavior for negative animal IDs.

```julia
using SevenLeagueBoots

ped = Pedigree([501,20,80], [20,-1,-20], [80,-1,-20])
Z = Markers([0 1 2; 2 0 1])
H = GTABLUP(Z; pedigree=ped, genotyped=[80,501])
term = Effect(:animal,H,[20,80,501,501]; covariance=0.8)
fit = solve(Model([5.0,4.0,4.2,4.8],ones(4,1),term))
@assert fit.converged
group_model(fit,:animal)       # resolved form, treatment, ratio and reference
group_ids(fit,:animal)         # [-1,-20]
group_effects(fit,:animal)     # both groups have prior variance 0.8
breeding_values(fit,:animal)   # total EBVs in [501,20,80] order
animal_deviations(fit,:animal) # EBVs minus the fitted group contribution
```

| Option on `Effect` | Behavior |
|---|---|
| `qp=:altered` | Default single-step form. Applies QP to both pedigree terms. |
| `qp=:full` | Also transforms the genomic inverse. |
| `group_effect=:random` | Default. Fits every group with zero prior mean, without fixing any reference group. |
| `group_variance_ratio=1.0` | Default ratio of group to genetic variance. At 1.2 a genetic variance of 0.8 gives group variance 0.96. |
| `group_effect=:fixed` | Removes the prior. Estimability depends on data and constraints. |
| `qp=:full, group_effect=:fixed` | Reproduces the v0.3 default. Retain any prior `group_reference` choice as well. |

Pedigree-only effects use the same random group default. The two QP variants coincide without a genomic term. The variance multiplier scales all genetic variances and covariances while preserving correlations. It is independent of the genomic blend `w`. Reuse the same `GTABLUP` object when comparing treatments. See the [complete comparison](../examples/groups.jl).

**Reference groups and migration.** Remove numeric `group_reference` settings to use random groups. With fixed groups, a numeric reference such as `group_reference=-20` pins that group to zero, and `nothing` keeps all groups free. In pedigree BLUP and full QP only, `:auto` recognizes complete group assignment with a matching fixed column per coefficient and fixes the group nearest zero. A partial match calls for an explicit choice. With fixed altered QP, `:auto` leaves every group free because the ordinary intercept argument no longer applies. Check rank and connectedness yourself in fixed models, especially when all recorded animals are genotyped. Refit after changing group settings and avoid reusing incompatible starting solutions.

**Interpretation.** Group IDs represent shared means. Each parent occurrence is still treated as unknown when calculating inbreeding and Mendelian sampling variances. In a maternal ID column a known negative group contributes its group coefficient directly. With altered QP the fitted group contribution vanishes on genotyped rows. Thus `marker_effects(fit,:animal)` uses total genotyped breeding values for altered QP and deviations for full QP. With only genotyped animal incidences and no direct group records, the altered model has no information for the group means and random group estimates shrink to zero.

## Animal IDs and row order

Use the same numeric animal IDs in each input. Negative IDs in a pedigree are reserved for parent groups by default. Pedigree, genotype and record files can each have a different row order. In this example animal 107 appears before both its parents.

```julia
animal = [107, 8024, 99, 751, 30, 903]
sire   = [751,    0, 751,  30,  0,  30]
dam    = [903,    0, 903,8024,  0,8024]
ped = Pedigree(animal,sire,dam)
# Equivalent form
ped = Pedigree(sire,dam; ids=animal)
```

See the [complete example with a fit](../examples/identifiers.jl). Pass one ID per marker row to `GTABLUP(Z; pedigree=ped, genotyped=typed)`. Supply record IDs to `Effect(:animal,H,records)`, including both columns of a direct and maternal ID matrix. Repeated records are allowed. The same row mapping applies to PC scores.

- Each animal needs one pedigree row, including founders. Unlisted positive parents, duplicate animal IDs, self-parenting and cycles raise errors. Use a finite real number for each ID. Prefer integer storage for large identifiers, especially above 2^53 where Float64 can round distinct integers to the same value.
- Use `0` or `missing` for unknown parents and absent contributions. Set `unknown=missing` when zero is a valid ID, or use another sentinel such as `unknown=-1`. An explicit unknown code takes precedence over group coding, so `unknown=-1` disables group -1. The chosen code is shared with effects using that pedigree. Genotype and prediction IDs must refer to actual animals.
- `Pedigree(sire,dam)` still uses row numbers 1 through n as IDs, and now also accepts references to later rows. Supply inbreeding coefficients in input order. The package computes its own traversal order internally.
- `level_ids(fit,:animal)` gives the IDs corresponding to the rows of `breeding_values(fit,:animal)`. Both follow the original pedigree order, as does `ped.inbreeding`. Select and reorder rows with `breeding_values(fit,:animal; ids=[903,107,30])`. Treat the returned labels as read-only. Keep integer IDs in a separate column from floating-point predictions.
- Without a pedigree use `GTABLUP(Z; ids=typed)` or `MarkerEffect(:genomic,Z,records; genotyped=typed)` for genotype-row order. For an explicit output order use `GTABLUP(Z; ids=output_ids, genotyped=typed)`. Supplying only `genotyped` preserves ascending output order for permutations of 1 through n and otherwise uses genotype-row order. `Independent(animal)` supports the same labels for independent effects.

## Choose a model

| Goal | API |
|---|---|
| Partially genotyped pedigree | `GTABLUP(Z; pedigree=ped, genotyped=typed, w=0.15)` |
| Same blend with marker unknowns in PCG | `GTABLUP(Z; pedigree=ped, genotyped=typed, w=0.15, method=:augmented)` |
| Pedigree BLUP | `Effect(:animal,ped,ids; covariance=0.8)` |
| Pure marker model, no pedigree or blending | `MarkerEffect(:genomic,Z,ids)` |
| Genomic BLUP with identity blending | `Effect(:genomic,GTABLUP(Z; w=0.1),ids)` |
| Permanent environment or other independent levels | `Effect(:pe,Independent(n),ids)` |
| Trait covariance or random regression | `Effect(:growth,H,ids; basis=B, covariance=C)` |
| Correlated direct and maternal effects | `Effect(:pair,H,hcat(ids,dam[ids]); covariance=C)` |
| Independent effects with different marker weights | Construct a separate weighted `Markers` and `GTABLUP` per effect |
| Truncated genotype design | `pc = marker_pca(Z,k)` then use `pc.scores` instead of `Z` |

Pass multiple effects to `Model(y,X,effect1,effect2,...; residual_precision=Rinv)`. Separate effects have independent priors. For correlated coefficients use a single effect with a common relationship operator. Weights apply to markers and are shared across the correlated coefficients of that effect.

See the runnable [single-step and PCA](../examples/single_step.jl), [multi-trait random regression](../examples/multitrait.jl) and [genomic-only](../examples/genomic.jl) examples. The [mathematical guide](method.md) covers parameterization and extension. The [scaling guide](scaling.md) covers large files, memory and benchmark results.

## Input contract

- Supply the external IDs in the order of the corresponding rows. Every genotype row must have a unique ID. With all pedigree animals genotyped and no explicit genotype ID vector, the genotype rows must follow pedigree input order.
- `Markers` accepts an animal-by-marker dosage array with values in [0,2]. It mean-imputes `missing` and `NaN`. `plink(path,n,m)` memory maps SNP-major BED, counting copies of the second BIM allele. Align FAM order and allele orientation yourself. The package does not read the sample or marker labels.
- Supply reference allele frequencies with `frequencies=p` or use the observed nonmissing calls. A marker with no calls needs an external frequency or removal. Use a fixed reference for comparable evaluations across changing populations. Check genotyping quality, base-population compatibility and variance scaling.
- `GTABLUP` accepts an **already scaled** design. Wrap raw calls in `Markers` first. Choose the blend and covariance components from your evaluation. Defaults are illustrative. Use [predictivity](variance_components.md) to estimate variance components from held-out records. Individual reliabilities require a separate analysis.
- Stack one observed scalar per row. Omit missing phenotypes and use the inverse of the observed residual covariance for each observed subset. `X` must have full column rank. Supply residual **precision** as a positive scalar, positive vector or symmetric positive definite matrix. Sparse CSC is supported. The caller is responsible for positive definiteness of large residual matrices and design identifiability.
- Keep input arrays and mapped files unchanged throughout a fit, including after building a reusable operator. Fit another model against the same `H` to reuse preprocessing. If allele frequencies, weights, row order, pedigree, marker design or blend change, rebuild the operator.

## Solver diagnostics

`solve` runs preconditioned conjugate gradients in Float64. Check `fit.converged`, `fit.iterations`, `fit.relative_residual` and `fit.history`. The last norm is recomputed from the equations. Use `initial=previous.x` only if parameter order matches. `callback=(i,r,x)->...` receives iteration, absolute residual norm and a read-only view of the current state by convention. Use `preconditioner=:diagonal` to reduce memory or `:block` for within-level correlation. A successful residual check measures numerical convergence. Assess prediction quality and bias separately on held-out data before operational use.
