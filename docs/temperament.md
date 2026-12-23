# Weighted temperament evaluation

[README](../README.md) · [Julia driver](../examples/temperament_mix99.jl) · [Synthetic files](../examples/temperament) · [Dense reference test](../test/examples.jl)

The driver implements a single-trait model with five categorical fixed effects, an independent random herd-year term (`nhy1`), a single-step genetic effect (`G`) and record weights. The package builds its own genomic operator from dosages, reference allele frequencies and the pedigree. It requires no MiX99 installation or precomputed inverse.

## Run the synthetic example

From the repository root, run

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. examples/temperament_mix99.jl --demo
```

The demo uses seven pedigree animals, four genotyped animals, three SNPs and a panel width of two. It includes a missing call, a missing phenotype, shuffled input IDs and unknown parent groups. The default output is `temperament_demo_ebv.tsv`. The first animal ID is 160 and its EBV should be approximately −0.00291123. Progress goes to standard error.

## Run the HOL model

[temperament.clim](../examples/temperament/temperament.clim) contains the native MiX99
control statements, including the weighted model

```text
Random nhy1

MODEL
temp1 = nh5y1 cmy1 cca1 stagew1 classyr1 nhy1 G(nav_id) ! weight = w1
```

Keep a private copy in the HOL run directory alongside `Data/`, `Program/`
and `SS/`. Set `CENTERFILE` to the location of the reference frequencies.
You can also use your existing control file with absolute paths. For native
MiX99, use the HOL directory as the working directory for relative paths.
The Julia driver resolves relative paths against the control file's directory.

From the package root, choose the first command for EBVs or the second for
a [single profiling report](scaling.md#profiling-a-fit).

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. examples/temperament_mix99.jl --mix99 /path/to/HOL/temperament.clim estimates.tsv
OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. benchmark/profile.jl --mix99 /path/to/HOL/temperament.clim
```

The Julia reader accepts this specific model. It checks the declarations
against the bundled template, including the weight clause. Blank lines,
extra spaces, keyword case and trailing backslashes are tolerated.

- `PEDIGREE G am+p 1.0` uses the animal pedigree and the example's random
  parent groups. Inbreeding IDs come from column 1 and coefficients from
  column 3. Julia derives the genotyped pedigree precision from this pedigree.
- `SNPMATRIX` selects columns 2 through 46,343 inclusive. The Julia reader
  checks the first nonblank row before counting records or allocating the
  genotype matrix. It accepts both the declared I10, 1X, I2 layout and
  whitespace-separated exports. A ten-character ID with one space and one
  digit per call occupies 92,694 bytes before the newline. The declared
  fixed-width layout needs at least 92,695 bytes for the same calls.
  Julia centers at twice the counted-allele frequency and imputes missing
  calls at that mean.
- The supported single-trait `SS.PARIN` layout has three rows of
  `effect 1 1 variance`. Effects 1, 2 and 3 supply the variances for
  `nhy1`, `G` and the residual respectively. The reader rejects missing,
  duplicate or invalid components. The fitted residual precision is
  `w1 / var_residual`.

If you already know the number of nonblank genotype rows, set
`TEMPERAMENT_SNP_ROWS` for either `--mix99` command to skip the count pass.
For example, prefix the command with `TEMPERAMENT_SNP_ROWS=854410` for a file
with exactly 854,410 animals. The reader checks the actual count during
decoding and stops on a mismatch. Omit the variable to count automatically.

**Genomic operator.** Native MiX99 uses the supplied `iCFILE` and
`iA22FILE PEDIGREE`. Julia rebuilds its operator with the same
`w=0.30` polygenic proportion as the HOL iC build, equal marker weights, scaling by
`1/sum(2p(1-p))` and altered QP. It does not import the binary iC file.
Verify those choices against the iC build before comparing EBVs by ID.

## Compare the experimental byte kernel with MiX99

For a single-trait HOL run with **complete 0/1/2 calls**, set
`TEMPERAMENT_KERNEL=byte`. This changes the two genotype matrix-vector
products in PCG. It keeps dosages in the original byte matrix, centers them
in registers and accumulates in Float64. The direct factorization still uses
Float64 panels. The default `TEMPERAMENT_KERNEL=tiled` supports missing calls.
The byte kernel rejects missing calls, including the one in the bundled demo.

For a run with exactly 854,410 genotype rows, the following commands use eight
Julia threads and skip the counting pass. Omit `TEMPERAMENT_SNP_ROWS` for
a different or unknown row count. **Choose one command per evaluation.**
The first writes EBVs. The second also collects a separate timing report.

```sh
export TEMPERAMENT_SNP_ROWS=854410 OPENBLAS_NUM_THREADS=1
export TEMPERAMENT_KERNEL=byte TEMPERAMENT_GT_METHOD=direct
julia --threads=8 --project=. examples/temperament_mix99.jl --mix99 /path/to/HOL/temperament.clim hol_byte.tsv
julia --threads=8 --project=. benchmark/profile.jl --mix99 /path/to/HOL/temperament.clim --ebv hol_byte_profiled.tsv
```

The example defaults to `temperament_byte_ebv.tsv` for the byte kernel.
The profiler writes EBVs only when requested with `--ebv OUTPUT_TSV` at
the end of the command. Use a fresh output name because the writer replaces
the destination after convergence. The profile records the selected kernel.
Keep the EBV file private when sharing the `slb-profile-*.txt` report.

The two tab-separated columns are `nav_id` and `EBV_temp1`. Each pedigree
animal has one row, including ungenotyped animals. The value is its total
genetic effect, excluding separate parent-group coefficients and the herd-year
effect. Join to the MiX99 animal estimates by ID and check unmatched IDs
before comparing values. For a Julia baseline, rerun with
`TEMPERAMENT_KERNEL=tiled` and a different output filename. The two kernels
sum in different orders, so compare residuals and numerical differences.
The Julia fit still rebuilds its own genomic operator.

## Model and default parameters

For observed record $i$, the model is

$$
y_i = x_i^\top\beta + h_{\mathrm{nhy1}(i)} + u_{\mathrm{animal}(i)} + e_i,
\qquad \mathrm{Var}(e_i) = \sigma_e^2 / \mathrm{w1}_i.
$$

| Term | Treatment | Demo and flat-file default |
|---|---|---:|
| `nh5y1`, `cmy1`, `cca1`, `stagew1`, `classyr1` | Categorical fixed effects, full-rank basis selected by sparse QR | — |
| `nhy1` | Independent random levels including code zero | 0.23426761 |
| `G(nav_id)` | Single-step genetic variance | 0.23387126 |
| Residual | Variance before weighting | 1.8319894 |
| `polygenic_w` | Proportion of $A_{gg}$ in $G$ | 0.30 |

The demo and flat-file runs read the bundled [SS.PARIN](../examples/temperament/SS/SS.PARIN). Their default residual precision is `w1 / 1.8319894`. The genomic design centers calls at $2p$ and uses equal relative marker variances. The driver uses altered QP and independent random parent groups with a group-to-genetic variance ratio of 1.0.

## Use flat files without a control file

Point `TEMPERAMENT_DIR` to a private directory containing these five headerless files. Without the variable the driver looks under `data/temperament` in the repository. The CLI uses 46,342 markers and `panel=128` for a full run.

| File | Columns, in order |
|---|---|
| `records.txt` | `nav_id nh5y1 cmy1 cca1 stagew1 classyr1 nhy1 temp1 w1`. The first seven columns are integers. A phenotype of −999999.0 is skipped. Retained weights must be positive and finite. |
| `pedigree.txt` | Animal ID, sire, dam, optional block. Animal IDs are positive. Negative parent IDs denote groups. This driver maps zero parents to the shared group −99999999. |
| `inbreeding.txt` | Animal ID, unused field, inbreeding coefficient. Each pedigree ID needs a coefficient. |
| `genotypes.txt` | Animal ID followed by dosages 0, 1 or 2. Code 3 means missing. The reader accepts whitespace-separated fields or a 10-character ID, one separator and two-character SNP fields. |
| `frequencies.txt` | One frequency per line in SNP order, or one-based SNP number and reference frequency of the counted allele. SNP 1 corresponds to file column 2 in the genotype file. |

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
