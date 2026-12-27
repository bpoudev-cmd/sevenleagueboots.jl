# Architecture

[README](README.md) · [Model guide](docs/models.md) · [Mathematical reference](docs/method.md) · [Performance](docs/scaling.md)

SevenLeagueBoots separates **relationships among levels** from **incidence on observations**. A pedigree and marker design can be expensive to prepare. Once prepared, the same genomic relationship operator can serve several traits, observation sets and covariance specifications.

## From input to prediction

```mermaid
flowchart TD
    P["Pedigree IDs, parents, inbreeding"] --> A["Pedigree"]
    D["Dosages or PLINK BED"] --> Z["Markers"]
    A --> H["GTABLUP"]
    Z --> H
    H --> E["Effect"]
    ID["Record IDs, basis, covariance"] --> E
    E --> M["Model"]
    DATA["Phenotypes, fixed design, residual precision"] --> M
    M --> L["Equation products and right-hand side"]
    M --> PRE["Preconditioner"]
    L --> S["PCG solve"]
    PRE --> S
    S --> F["Solution and predictions"]
```

The diagram follows a direct single-step fit. A pedigree-only effect can use `Pedigree` directly. An independent term such as herd-year uses `Independent`. Each term supplies its own level precision to the same equation machinery.

## Source map

[SevenLeagueBoots.jl](src/SevenLeagueBoots.jl) defines the public exports and includes the implementation in dependency order.

| File | Responsibilities | Main entry points |
|---|---|---|
| [identifiers.jl](src/identifiers.jl) | Resolve external IDs, missing levels and input order | `map_rows`, `level_ids` |
| [markers.jl](src/markers.jl) | Read packed SNPs, impute, center, scale and multiply tiles | `Markers`, `plink`, `marker_pca`, `estimate_me`, `zmul!` |
| [pedigree.jl](src/pedigree.jl) | Traverse ancestors, compute inbreeding and apply pedigree precision | `Pedigree`, `marginal`, `precision_mul!` |
| [gta.jl](src/gta.jl) | Construct the marker factor and apply genomic corrections | `GTABLUP`, `factor_markers`, `genomic_update!` |
| [groups.jl](src/groups.jl) | Propagate group contributions and apply Quaas–Pollak (QP) priors | `QP`, `precision_mul!` |
| [model.jl](src/model.jl) | Map effects onto records and implement equation products | `Effect`, `MarkerEffect`, `Model`, `equations`, `rhs` |
| [solver.jl](src/solver.jl) | Precondition, iterate, verify convergence and expose fitted effects | `solve`, `breeding_values`, `marker_effects`, `group_effects` |
| [variance_components.jl](src/variance_components.jl) | Fit reference cohorts and estimate [validation covariances](docs/variance_components.md) | `variance_components` |

File formats specific to an evaluation belong in the [example driver](examples/temperament_mix99.jl). The numerical core accepts Julia arrays and operators.

## Two ways to apply the genomic prior

Let $n_g$ be the number of genotyped animals, $m$ the number of columns in the scaled design $Z$, and $S$ the selector from pedigree order into genotype order. The genomic covariance is

$$
G=(1-w)ZZ^\top+wA_{gg},\qquad 0<w<1.
$$

Both approaches use $M=(A_{gg})^{-1}$. Marginalizing the untyped ancestors requires a Schur complement. Simply selecting rows and columns of $A^{-1}$ would generally give a different matrix. The [pedigree derivation](docs/method.md#pedigree) explains the sparse elimination.

| | Direct, the default | Augmented, opt-in |
|---|---|---|
| Constructor | `method=:direct` | `method=:augmented` |
| Genetic unknowns per coefficient | Animal values | Animal values and $m$ marker effects |
| Setup | Factor a dense $m \times m$ matrix | Retain the coupled animal and marker equations |
| Iterations | Solve with the stored factor | Update the marker unknowns in PCG |
| Main trade-off | Quadratic factor storage | Larger iterative system with different convergence behavior |

Both methods allow additional group coefficients. Eliminating the marker unknowns in the augmented system gives the direct equations. `MarkerEffect` is a separate, unblended marker model.

### Direct setup

1. Map genotype rows to pedigree rows. Retain the genotyped animals and necessary untyped ancestors to apply $M$.
2. Decode a panel $Z_J$ and form $MZ_J$. Sparse solves can process several right-hand sides together.
3. Multiply the prefix of $Z$ through the last column of $J$ against $MZ_J$. The result supplies the required upper triangle of the current block. Each Julia task owns its compact decode buffer and local product.
4. Add the diagonal prior and factor the following matrix in place using Cholesky.

$$
K=\frac{I_m}{1-w}+\frac{Z^\top MZ}{w}.
$$

The direct operator stores the factor, marker design, pedigree, marginal precision, genotype map and blend. Panel workspaces can be released after setup. The dense factor needs $8m^2$ bytes even though only one triangle is used.

### Applying the precision

For an animal vector $u$, compute $v=MSu$ and solve $Kb=Z^\top v/w$. The updated animal product is

$$
H^{-1}u=A^{-1}u + S^\top\left[\left(\frac{1}{w}-1\right)v-\frac{MZb}{w}\right].
$$

The same backsolve recovers marker effects after fitting. With altered QP, the genomic inverse acts on total genotyped breeding values. Full QP uses deviations from the fitted group contribution. See [group equations](docs/method.md#unknown-parent-groups) for the two pedigree terms and the group prior.

## Inside one PCG iteration

The unknown vector begins with fixed effects. Random effects follow in declaration order. Within an effect, Julia stores each coefficient as a column of level values. An augmented term appends markers to the animal rows. Free group rows follow the base term.

For the combined design $W$, residual covariance $R$ and prior precision $P$, `mul!(out, equations(model), x)` applies

$$
Lx=W^\top R^{-1}(Wx)+Px.
$$

The implementation projects coefficients to records, weights the fitted values, and accumulates the transpose contributions. It adds each random penalty through `precision_mul!` and the inverse coefficient covariance. The fixed effects have zero prior penalty. `rhs(model)` uses the same weighted transpose operation on the observations.

The default block preconditioner captures within-level coefficient correlations. The diagonal option reduces storage. PCG verifies the true residual against the requested tolerance before declaring convergence. `fit.history` includes the initial residual. The iteration callback receives the iteration number, absolute residual norm and current coefficient vector, which callers should treat as read-only.

## Ownership and extension points

- **Reuse.** Keep the pedigree, labels, marker arrays and mapped files unchanged. Rebuild `GTABLUP` if the marker scaling, genotype order, inbreeding, pedigree, marker design or blend changes.
- **Concurrency.** `equations(model)` owns mutable record and precision workspaces. Reuse it for sequential products and create one per concurrent solve. Inputs and outputs to `mul!` must be disjoint.
- **Threads.** Compact marker products distribute tiles over Julia tasks. The temperament CLI changes the process-wide BLAS thread count for final factorization and restores it in a `finally` block. The core library leaves the caller's BLAS configuration alone.
- **New precision types.** Implement `nlevels_for`, `precision_diagonal` and `precision_mul!` for a subtype of `AbstractPrecision`. Add `precision_workspace` when scratch storage is needed. See the [extension example](docs/method.md#extension-points).
- **Tests.** Compare a new operator against dense equations on small pedigrees. Include shuffled genotype IDs, missing calls, partially genotyped families and a final short panel. [Contributing](CONTRIBUTING.md) lists the commands.
