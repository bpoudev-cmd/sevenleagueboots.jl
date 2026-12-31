# SevenLeagueBoots.jl

**Single-step genomic evaluation in Julia** · Version 0.5.1 · Julia 1.10+ · CPU · Standard libraries only

[Quick start](#quick-start) · [Examples](#examples) · [Architecture](ARCHITECTURE.md) · [Equations](docs/method.md) · [Scaling](docs/scaling.md)

SevenLeagueBoots estimates breeding values for genotyped and ungenotyped animals in the same pedigree. Supply phenotypes, a fixed-effect design, pedigree and marker data, and starting covariance components. The solver returns fitted effects, breeding values, marker effects and convergence diagnostics.

The default **component-wise ssGTABLUP** implementation keeps animal breeding values in the mixed-model equations. It uses the Woodbury identity to factor a marker-by-marker matrix once, then applies the single-step precision during preconditioned conjugate gradient (PCG) iterations. The dense factor therefore scales with the number of markers. See [how the direct and augmented methods differ](ARCHITECTURE.md#two-ways-to-apply-the-genomic-prior).

## Quick start

From the repository root, run a six-animal fit with four genotyped animals. No data downloads are needed.

```sh
julia --project=. examples/single_step.jl
```

Here is the complete direct fit. Each row of `dosages` belongs to the corresponding animal in `typed`. Animal 3 has two phenotype records.

```julia
using SevenLeagueBoots

ped = Pedigree([0, 0, 1, 1, 3, 3], [0, 0, 2, 2, 4, 4])
typed = [5, 2, 6, 3]
dosages = [0 1 1 2; 2 0 0 1; 0 0 0 0; 1 2 0 0]
Z = Markers(dosages; weights=[2.0, 0.5, 1.0, 1.5])
H = GTABLUP(Z; pedigree=ped, genotyped=typed, w=0.15)

ids = [1, 2, 3, 3, 4, 5, 6]
y = [5.1, 4.2, 5.6, 5.3, 4.5, 5.7, 4.1]
animal = Effect(:animal, H, ids; covariance=0.8)
model = Model(y, ones(length(y), 1), animal; residual_precision=1/1.2)
fit = solve(model; rtol=1e-10)
@assert fit.converged

@show fit.iterations fit.relative_residual
@show fixed_effects(fit)
@show breeding_values(fit, :animal; ids=[5])
```

The intercept is approximately **4.88209** and the EBV for animal 5 is **0.35668**. Use `level_ids(fit, :animal)` to match all EBVs to the original pedigree order. The blend `w` is the residual polygenic proportion. The genetic variance belongs on `Effect`, and `residual_precision` takes the inverse residual variance.

To use the package in another Julia project, activate that project and run `using Pkg` followed by `Pkg.develop(path="/absolute/path/to/SevenLeagueBoots.jl")`.

## Examples

| Task | Start here |
|---|---|
| Fit a single trait and compare a truncated PCA design | [single_step.jl](examples/single_step.jl) |
| Fit weighted temperament from a [MiX99 control file](examples/temperament/temperament.clim) or flat files | [Temperament walkthrough](docs/temperament.md#run-the-hol-model) |
| Match unordered pedigree, genotype and record IDs | [identifiers.jl](examples/identifiers.jl) |
| Compare altered and full Quaas–Pollak transformations | [groups.jl](examples/groups.jl) |
| Fit correlated traits, regression slopes and maternal effects | [multitrait.jl](examples/multitrait.jl) |
| [Estimate Me from genotypes and correlations by predictivity](docs/variance_components.md) | [variance_components.jl](examples/variance_components.jl) |
| [Estimate correlations for 15 traits from ERC-weighted DRPs and a temperament .clim](docs/variance_components.md#run-15-traits-from-a-temperament-control-file) | [variance_components_mix99.jl](examples/variance_components_mix99.jl) |
| Fit genomic models without a pedigree | [genomic.jl](examples/genomic.jl) |

Run the complete file-based example on the [synthetic data](examples/temperament). It writes seven EBVs to `temperament_demo_ebv.tsv` and logs panel timings and PCG iterations.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. examples/temperament_mix99.jl --demo
```

## Planning an evaluation

- **Inputs.** Use `Markers` for raw dosages or `plink` for SNP-major BED. Check allele orientation, row IDs, frequencies and missing codes. The [model guide](docs/models.md) covers inbreeding, parent groups, covariance structures and prediction order.
- **Memory.** Direct setup allocates an $m \times m$ Float64 array for $m$ markers. At 46,342 markers that array alone uses about 16 GiB. See [resource planning](docs/scaling.md#resource-planning) for panel and pedigree storage.
- **Profiling.** Run `OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. benchmark/profile.jl` for one shareable `slb-profile-*.txt` report. [Profile a larger fit or local temperament data](docs/scaling.md#profiling-a-fit).
- **Experimental byte kernel.** [Benchmark Float64 genotype products](docs/scaling.md#benchmarking-the-experimental-byte-kernel) or [run a complete-call HOL fit and export EBVs](docs/temperament.md#compare-the-experimental-byte-kernel-with-mix99).
- **Throughput.** Run [direct_panel.jl](benchmark/direct_panel.jl) to measure marker products or [scale.jl](benchmark/scale.jl) to time a complete synthetic setup and solve. The [scaling guide](docs/scaling.md) specifies input sizes and timing boundaries.
- **Validation.** Check convergence and compare predictions on held-out data. Use [variance_components](docs/variance_components.md) to estimate covariances from a validation cohort. The solver takes supplied components and does not estimate individual reliability.

## Development

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. test/runtests.jl
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. test/examples.jl
```

[Architecture](ARCHITECTURE.md) maps the source files to each stage of a fit. [Release notes](CHANGELOG.md) summarize changes. [Contributing](CONTRIBUTING.md) explains the test strategy and benchmark reporting. The [mathematical reference](docs/method.md#method-references) lists the underlying publications.
