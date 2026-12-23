# Scaling a run

## Profiling a fit

From the repository root, run one of these commands in a fresh process.
The first uses only synthetic inputs. The second sets the number of genotyped
animals, marker count and panel width explicitly.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. benchmark/profile.jl
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. benchmark/profile.jl --synthetic 65536 1024 128
```

The default is 32,768 animals, 512 markers and width 64. Each group of four
offspring shares a sire. The synthetic fit uses two records per offspring,
an intercept and independent uniform calls (0, 1 or 2) stored as one byte
each, with frequencies set to 0.5. This exercises the temperament decoder.
The BED benchmark below uses a different representation.

For the weighted [temperament fit](temperament.md), first try the tiny demo.
Only the second command reads your five local files and runs the full fit.
An optional width after `--temperament` overrides the default 128. Check
[memory requirements](#resource-planning) first. Both use the example’s
default parameters and respect `TEMPERAMENT_GT_METHOD=augmented`, as does
the synthetic profiler. Direct is the default.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. benchmark/profile.jl --demo
TEMPERAMENT_DIR=/path/to/inputs OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. benchmark/profile.jl --temperament
```

**Attach just the printed `slb-profile-*.txt` file** from the working directory.
By default the driver writes one report after warm-up and skips EBV export. It saves
each stage as it runs. A finished report ends with `Profile complete`.
If the process stops, the partial file shows the last stage reached.
Progress on the terminal can include local paths. The report excludes those messages, raw
records, IDs, EBVs and command arguments. Review the hardware, revision,
aggregate dimensions and fit diagnostics before sharing.

### Choosing whether to sample stacks

`--mix99` and `--temperament` default to stage timing without Julia's native
stack sampler. You still get wall times, allocations, GC, peak RSS, panel
timings for direct fits and convergence diagnostics. To request source-line
hotspots as well, set `SLB_SAMPLE_SECONDS=0.5`. Synthetic and demo runs use
a 0.001-second interval by default. Set `SLB_SAMPLE_SECONDS=0` to disable
sampling explicitly for any run.

If a sampled run exits with a segmentation fault, retry in a fresh process
with sampling disabled. This also skips collecting and decoding stack traces.

```sh
SLB_SAMPLE_SECONDS=0 OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. benchmark/profile.jl --mix99 /path/to/HOL/temperament.clim
```

If it still stops at `Starting records`, isolate the reader without starting
a fit. This prints the count of retained records. Keep any error messages
that include private paths or input values local.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. -e 'include("examples/temperament_mix99.jl"); println(length(read_temperament(ARGS[1]).temp1))' /path/to/HOL/Data/temp_dat_SS
```

### Reading a profile

- Compare stage wall times, allocated MiB and garbage collection (GC) time.
  The panel breakdown is part of setup. The product rate counts the actual
  marker pairs, including the last short panel. Post-panel time includes the
  last callback and Cholesky. Peak RSS covers the whole Julia process.
- With sampling enabled, up to 12 locations per stage are ranked by the innermost project
  frame on each sampled thread stack. For example, a BLAS call contributes
  to the line that invoked it. Percentages use only stacks with a project
  frame. Threads can wait on other threads. Check wall times before deciding
  where to optimize.
- A small synthetic warm-up precedes measurement. Timings include sampling
  and any remaining compilation. They exclude stack analysis between stages
  and construction of arguments outside the measured calls. Use the same
  inputs, thread counts and method for comparisons. Check convergence,
  iterations and verified residual alongside time.
- Tiny stages can have zero samples. For better coverage, increase the
  workload or shorten the sampling interval. If the report flags a full
  buffer, increase the interval. Use a fresh process for sampling because
  it resets Julia's global sample buffer at the start of each stage.

## Benchmarking the experimental byte kernel

Run from the repository root with complete synthetic calls. These benchmarks
do not need production files. The first command times both directions of the
genotype matrix-vector product. Its optional arguments specify animals,
markers and an odd number of repetitions of at least three. The second runs
a small synthetic direct solve with both kernels sharing one factor.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. benchmark/byte_matvec.jl 854410 46342 5
OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. benchmark/byte_matvec.jl --solve
```

Both implementations share the same one-byte calls. The first command needs
about 36.9 GiB for these calls alone. Omit the arguments for a smaller
854,410 by 1,024 check. The benchmark alternates the order of timed calls
after warm-up and prints medians. GB/s counts genotype bytes per second.
The solve benchmark checks the fused solution against the original equations.
It excludes factor construction. See the [HOL instructions](temperament.md#compare-the-experimental-byte-kernel-with-mix99)
to time a real evaluation and export EBVs.

## Synthetic single-step benchmark (v0.1.0)

Two million genotyped offspring share 500,000 ungenotyped sires in families of four. Dams are unknown. Each offspring has two independent scalar records, giving four million rows. The fit includes one intercept, a single additive effect with unit variance, unit residual variance and $w=0.2$. The tolerance is $10^{-7}$. Genotypes are independent synthetic binomial calls stored as two-bit PLINK BED. This is a throughput and memory test. It does not model inheritance, selection, genetic trends or linkage disequilibrium.

Julia 1.10.10 on a shared Linux x86-64 CPU environment, AMD EPYC 9V74, one OpenBLAS thread. Timings are wall seconds after a small warm-up. Setup includes ancestor elimination and the marker factor. Solve includes preconditioning and the verified residual. File generation, constructing the pedigree, frequency estimation, building the model and explicit garbage collection are outside these times. Peak resident memory is process-wide and includes compilation and mapped pages. Other tasks were running on the host.

| Markers | Julia threads | Panel | Setup (s) | Solve (s) | PCG iterations | Relative residual | Peak RSS (GiB) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 6 | 16 | 6.29 | 4.01 | 10 | 1.55e-8 | 1.49 |
| 1,024 | 8 | 32 | 60.68 | 16.71 | 12 | 1.17e-9 | 2.40 |
| 1,024 repeat | 8 | 32 | 60.84 | 19.45 | 12 | 1.17e-9 | 2.46 |

Reproduce from the package root. The three arguments are the number of genotyped animals, marker count and setup panel width. The script uses a temporary BED file and asserts convergence.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=6 --project=. benchmark/scale.jl 2000000 128 16
OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. benchmark/scale.jl 2000000 1024 32
```

The shallow families make the sparse factor especially cheap. Deep connected pedigrees, commercial-density markers, many random coefficients, more fixed effects and heterogeneous data can change both per-iteration time and iteration count substantially. These historical timings describe the synthetic data above. See the [temperament case](temperament.md) for a separate report from a full evaluation.

## Shuffled external IDs

A v0.2.0 test used the same 128-marker scenario with 2.5 million randomly shuffled pedigree rows and nonconsecutive 12-digit identifiers. Genotypes and phenotype records were kept in their original orders. The six-thread run took 0.74 s to construct the pedigree including label generation, 0.36 s to construct the effect for four million records, 8.34 s for genomic setup and 5.73 s to solve. Peak RSS was 1.59 GiB. The solver reached a relative residual of 1.55e-8 in 10 iterations. The earlier table records v0.1.0 results. Wall times are sensitive to host load.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=6 --project=. benchmark/scale.jl 2000000 128 16 shuffled
```

Index storage grows with the number of unique levels, independently of the largest numeric ID. Mapping happens at construction. Each labeled effect stores compact integer positions for its observation vector or matrix. Effects using the same pedigree share the level dictionary. Preordered pedigrees using implicit row IDs need neither a dictionary nor a stored permutation.

## Resource planning

Let $n$ be genotyped animals, $a$ retained untyped ancestors, $m$ marker columns after any reduction, $b$ panel width, $q$ correlated coefficients per effect, $d$ unknowns and $r$ records. The following estimates describe separate arrays in bytes. Add overhead for arrays, sparse indices, BLAS workspaces, page cache, input data, Julia compilation and temporary copies.

| Component | Approximate size |
|---|---:|
| Mapped BED on disk | $3+\lceil n/4\rceil m$ |
| Float64 Cholesky storage | $8m^2$ |
| Two setup panels | $16nb$ |
| Marginal scratch during setup | $8ab$ plus any last short panel |
| Genomic solve buffers per effect | $8(2n+a+m)q$ plus decode tiles |
| PCG state including RHS and diagonal | $56d$ |
| Fitted and residual-weighted observations | $16r$ |
| Block preconditioner for $N$ levels, $q>1$ | $8Nq^2$ |
| Extra precision product for $q>1$ | $8Nq$ |

For 2 million by 50,000, the BED is about **23.3 GiB** on disk and the factor alone is **18.6 GiB** in memory. Width 32 adds about 0.95 GiB for two panels. These are size estimates. The sparse Cholesky factor of the untyped ancestors can grow considerably through fill-in. Memory mapping uses the operating system page cache. Repeated reads from slow storage can dominate a solve.

The marker Gram product costs $O(nm^2)$ and Cholesky costs $O(m^3)$, in addition to the pedigree products. The marker portion of an iteration costs $O(nmq+m^2q)$. Reducing panel width bounds temporary memory but increases repeated decoding. Avoid extrapolating linearly from 1,024 markers. Reuse a prepared `GTABLUP` object for analyses that share a genomic prior.

Version 0.4.1 parallelizes pedigree products across marker columns during factor setup. It also decodes markers directly into wider tiles for the setup cross-product, using at most 8 MiB per Julia worker for those tiles. The setup still factors the same Float64 marker matrix. For compact genotypes and several Julia threads, use one BLAS thread while comparing panel sizes. If memory permits, try `panel=128` as well as the default 32. For 854,410 genotyped animals, the two main work panels together use about 0.41 GiB at width 32 or 1.63 GiB at width 128. Allow separately for the dense factor, genotype storage and the workspace and sparse factor for untyped ancestors.

On a synthetic case with 80,000 genotyped animals, 20,000 shared untyped sires and 4,096 SNPs stored as one byte per call, setup took 23.9 s in v0.4.0 and 15.5 s in v0.4.1 at panel width 32. At width 128, it took 14.6 s in v0.4.0 and 11.6 s in v0.4.1. Both runs used eight Julia threads and one OpenBLAS thread. Timings include pedigree marginalization and marker factorization. The compact genotypes were already in memory.

## Estimating direct setup time on your host

Version 0.5.1 keeps the Float64 marker factor and animal equations. For
compact inputs, each task accumulates a local product over blocks of up to
512 animals by 256 markers. At panel width 128 the tile and partial product
use at most 1.25 MiB per worker. For a sufficiently filled ancestor factor,
the forward and backward solves share each sparse entry across several marker
columns. This reuses the input panel once both sparse products have consumed
it. The original solve is used when the retained untyped ancestors outnumber
the genotyped animals or there are too few columns per task.

Run these commands from the unpacked package directory. The first is a
synthetic throughput check. The second runs the full temperament example
using [five local input files](temperament.md) and writes EBVs.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. benchmark/direct_panel.jl
TEMPERAMENT_DIR=/path/to/inputs OPENBLAS_NUM_THREADS=1 julia --threads=8 --project=. examples/temperament_mix99.jl
```

The benchmark accepts optional positional arguments for the number of
genotyped animals, marker count, panel width and sampled prefix length.
The eight-thread defaults are 854410, 46342, 128 and 2048. It measures the
marker product with one byte per synthetic call after warm-up, then scales
its median time by the exact number of column pairs for the full build.
Use the same thread count and CPU allocation as the production job.
For wider allocations, the default prefix grows to feed all workers.

For 854,410 animals and 46,342 markers at width 128, the 362 full panels
and final six-column panel require approximately 1.84 quadrillion
floating-point operations for the product alone. A sustained 511 GFLOP/s
would spend an hour on this step. File reading, creating the pedigree
marginal, panel preparation, the final Cholesky and the PCG solve all add
time. The genotype bytes, factor and two main panels account for about
54.5 GiB before pedigree storage, ancestor workspace, records and runtime
overhead.

The example reports elapsed time, individual phase timings and the current
product rate. Its estimate excludes the first panel and projects preparation
by remaining columns and multiplication by remaining column pairs. Early
panels may have too few tiles to keep all workers busy. The estimate ends at
the last panel. The command-line example temporarily sets the process-wide
BLAS thread count to the Julia worker count for Cholesky and restores the
previous setting before PCG. Calling `fit_temperament` from another program
leaves this setting alone unless you pass `factor_threads`.

## Large SNP panels with augmented equations

`GTABLUP(Z; pedigree=ped, genotyped=typed, w=0.3, method=:augmented)`
adds SNP effects to the outer mixed-model equations. Here `Z` is the scaled
design used by the direct method. The genotyped contribution is the penalty
$(u_g-Zb)' A_{gg}^{-1} (u_g-Zb) / w + b'b / (1-w)$, where $b$ is the
vector of SNP effects. Eliminating $b$ gives exactly the direct genomic
precision. For full QP, the genotyped term uses animal deviations from group
means. For altered QP, it uses total breeding values.

This method avoids the $O(nm^2)$ setup cross-product and the $8m^2$-byte dense
factor. Pedigree marginalization still runs in setup. The solver builds a
diagonal preconditioner by streaming over genotypes once, and each PCG
iteration streams through the marker design in both directions. The
augmented method can therefore require more solve iterations. Compare total
elapsed time and check convergence on your data. The `panel` width and
`panel_callback` apply to direct factorization.

A warmed synthetic comparison used 60,000 genotyped animals, 15,000 shared
untyped sires, 4,096 SNPs with local call correlations, and random
unknown-parent groups. With eight Julia threads and one BLAS thread, the
direct method took 21.3 s to build and 17.6 s to solve in 74 iterations.
The augmented method took 0.06 s to build and 19.8 s to solve in 113
iterations. The two EBV vectors differed by $1.4 \times 10^{-8}$ in relative
Euclidean norm. Timing excludes genotype loading and marker scaling.

- For packed or Float32 inputs start with several Julia threads and one BLAS thread. The code decodes bounded tiles in parallel and batches coefficients. For dense Float64 PC scores, try a threaded BLAS. Benchmark on the target machine and avoid oversubscription.
- Use sparse CSC for high-dimensional fixed designs and residual precision. Use integer IDs and a small dense basis for random effects. Avoid large Kronecker products unless they remain sparse.
- For deep pedigrees, supplying a validated vector of inbreeding coefficients can save substantial setup time. The built-in exact traversal can become quadratic in deep pedigrees.
- Compare block and diagonal preconditioning on a representative sample. The block version can help when coefficients are strongly correlated. See the solver history before trusting estimates.

## File-backed input and PCA

Assume `ped`, `typed`, `m`, `p` and `weights` have already been aligned and checked. Use a new file for scores. Opening an existing file in write mode truncates it.

```julia
using SevenLeagueBoots, Mmap

n = length(typed)
Z = plink("cohort.bed",n,m; frequencies=p,weights)
k = 256  # example only
scorefile, io = mktemp()
scores = try
    Mmap.mmap(io,Matrix{Float32},(n,k))
finally
    close(io)
end
pc = marker_pca(Z,k; scores,blockrows=512,oversample=24,power=2)
Mmap.sync!(scores)
@show pc.explained
Hpc = GTABLUP(pc.scores; pedigree=ped,genotyped=typed,w=0.15,panel=16)
```

`marker_pca` starts with a seeded Gaussian sketch. It applies the weighted marker cross-product in row blocks, orthonormalizes the right subspace, and diagonalizes the projected cross-product. It returns $ZV_k$, the loadings $V_k$, projected eigenvalues and the retained fraction of the original marker sum of squares. It preserves singular-value scaling and does not restore discarded variance. The reduced prior changes the model. Select rank by held-out prediction, EBV stability and bias as well as retained trace. Very small eigenvalues can lose accuracy in the cross-product approach.

For sketch width $\ell=k+\mathrm{oversample}$ capped by matrix dimensions, workspace grows as $O(m\ell+\mathrm{blockrows}\,(m+\ell)+\ell^2)$, plus the $n\times k$ output. There are `power + 3` main data passes. With two million animals and 256 PCs, Float32 scores occupy about 1.91 GiB. Lower `blockrows` to limit memory. For very large panels and large ranks, randomized PCA itself can be costly. The returned design can be reused across models with the same scaling and animal order.

## Unknown parent groups

The v0.3.0 grouped benchmark used 16 negative group IDs with shuffled rows, 2 million genotyped offspring, 500,000 ungenotyped sires, 4 million records and 128 markers. All missing parent slots were assigned to groups with a separate seeded random generator. Group -1 was the automatic reference. On six Julia threads and one BLAS thread, the run took 0.87 s for pedigree construction, 0.31 s for incidence construction, 9.39 s for genomic setup and 15.37 s to solve. PCG reached a relative residual of 9.20e-8 in 25 iterations. Peak process RSS was 1.70 GiB. This synthetic run tests computational scale and has no field validation component.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=6 --project=. benchmark/scale.jl 2000000 128 16 shuffled 16
```

Full single-step QP adds two linear inheritance traversals per product and one Float64 workspace per animal and coefficient, independent of the number of groups. Add the group equations to the unknown count, one per free group per coefficient. Group coding does not change the dimension of the marker factor. The pedigree-only QP kernel handles the group contributions in its existing parent traversal.

### Version 0.4 default

The same shuffled 16-group benchmark with altered QP and random groups at a variance ratio of 1.0 reached a relative residual of 5.06e-8 in 18 iterations. The observed setup time was 9.43 s and solve time 12.14 s, with 1.65 GiB peak process RSS on six Julia threads and one BLAS thread. The example command above runs this default. The v0.3 numbers refer to fixed groups with full QP. These models differ, so timings do not isolate an algorithmic speedup.

Only the genotyped offspring have records in this synthetic benchmark. The altered model therefore has no direct signal for group contrasts. The run checks computational scale. The dense regression tests and the grouped example include records on ungenotyped animals as well.
