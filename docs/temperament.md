# Weighted temperament evaluation

[README](../README.md) · [Julia driver](../examples/temperament_mix99.jl) · [Synthetic files](../examples/temperament) · [Dense reference test](../test/examples.jl)

The driver implements a single-trait model with five categorical fixed effects, an independent random herd-year term (`nhy1`), a single-step genetic effect (`G`) and record weights. The package builds its own genomic operator from dosages, reference allele frequencies and the pedigree. It requires no MiX99 installation or precomputed inverse.

## Run the synthetic example

From the repository root, run

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. examples/temperament_mix99.jl --demo
```

The demo uses seven pedigree animals, four genotyped animals, three SNPs and a panel width of two. It includes a missing call, a missing phenotype, shuffled input IDs and unknown parent groups. The default output is `temperament_demo_ebv.tsv`. The first animal ID is 160 and its EBV should be approximately −0.00291123. Progress goes to standard error.

## Model and parameters

For observed record $i$, the model is

$$
y_i = x_i^\top\beta + h_{\mathrm{nhy1}(i)} + u_{\mathrm{animal}(i)} + e_i,
\qquad \mathrm{Var}(e_i) = \sigma_e^2 / \mathrm{w1}_i.
$$

| Term | Treatment | Value used by the driver |
|---|---|---:|
| `nh5y1`, `cmy1`, `cca1`, `stagew1`, `classyr1` | Categorical fixed effects, full-rank basis selected by sparse QR | — |
| `nhy1` | Independent random levels including code zero | 0.23426761 |
| `G(nav_id)` | Single-step genetic variance | 0.23387126 |
| Residual | Variance before weighting | 1.8319894 |
| `polygenic_w` | Proportion of $A_{gg}$ in $G$ | 0.30 |

The three variances follow the effect order in the original parameter file. The residual precision is `w1 / 1.8319894`. The genomic design centers calls at $2p$ and uses equal relative marker variances. The driver uses altered QP and independent random parent groups with a group-to-genetic variance ratio of 1.0.

## Use local data

Point `TEMPERAMENT_DIR` to a private directory containing these five headerless files. Without the variable the driver looks under `data/temperament` in the repository. The CLI uses 46,342 markers and `panel=128` for a full run.

| File | Columns, in order |
|---|---|
| `records.txt` | `nav_id nh5y1 cmy1 cca1 stagew1 classyr1 nhy1 temp1 w1`. The first seven columns are integers. A phenotype of −999999.0 is skipped. Retained weights must be positive and finite. |
| `pedigree.txt` | Animal ID, sire, dam, optional block. Animal IDs are positive. Negative parent IDs denote groups. This driver maps zero parents to the shared group −99999999. |
| `inbreeding.txt` | Animal ID, unused field, inbreeding coefficient. Each pedigree ID needs a coefficient. |
| `genotypes.txt` | Animal ID followed by dosages 0, 1 or 2. Code 3 means missing. The reader accepts whitespace-separated fields or a 10-character ID, one separator and two-character SNP fields. |
| `frequencies.txt` | One-based SNP number and reference frequency of the counted allele. SNP 1 corresponds to file column 2 in the genotype file. |

```sh
export TEMPERAMENT_DIR=/path/to/inputs
OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. examples/temperament_mix99.jl estimates.tsv
```

The optional positional arguments are `[polygenic_w var_nhy1 var_G var_residual] [output_tsv]`. Supply all four numerical overrides together. The driver overwrites the specified output after convergence. The full-run default is `temperament_ebv.tsv`. Use a fresh destination for each comparison.

For different filenames or a different SNP count, pass keywords directly. This small example uses the included inputs.

```julia
include("examples/temperament_mix99.jl")
result = fit_temperament(;
    data_dir=DEMO_DIR, snp_columns=2:4, panel=2, gtab_method=:direct,
    rtol=1e-10,
)
@assert result.fit.converged
@show level_ids(result.fit, :G)
@show breeding_values(result.fit, :G)
```

Use `datafile`, `pedfile`, `inbrfile`, `snpfile` and `centerfile` to override individual paths. The library treats zero parents as unassigned by default. The shared zero-parent group is specific to this example. Check that the reserved group ID is available before using another pedigree.

## Read the progress log

For a direct fit, the driver logs file reads, pedigree preparation, panel counts, decoding, pedigree application, marker products, factorization and PCG iterations. The panel ETA excludes final Cholesky and PCG. The first PCG time includes solver setup. The CLI temporarily uses the Julia thread count for BLAS during Cholesky and restores the previous count afterward.

## Scope of the comparison

A user reported that the v0.5.1 direct implementation produced the same result as MiX99 in less than half the end-to-end time on one temperament evaluation with 854,410 genotyped animals and 46,342 markers. The production files, detailed timings and comparison tolerances are unavailable here. Treat this as a single field report. The repository checks the synthetic case against independently assembled dense mixed-model equations.

For a reproducible comparison, match the pedigree groups, inbreeding, allele orientation, normalization, weights, model parameters and stopping criterion. Compare EBVs by ID. Report absolute differences as well as total elapsed time, specifying whether each run built or reused its inverse or factor.
