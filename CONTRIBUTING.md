# Contributing to SevenLeagueBoots.jl

Start with the [architecture](ARCHITECTURE.md) and [equations](docs/method.md). Julia 1.10 or a later compatible 1.x release is required. The core package uses standard libraries only.

## Run the checks

Run the following commands at the repository root. They use synthetic inputs and need no access to an evaluation server.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. test/runtests.jl
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. test/examples.jl
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. examples/temperament_mix99.jl --demo
```

The [CI workflow](.github/workflows/test.yml) runs the package tests via `Pkg.test()` on Julia 1.10 and the current stable Julia 1.x release. It runs the example checks separately, then checks the demo's output row count.

## Numerical changes

- Include a small, deterministic reference calculation for new operators. Check products or fitted effects against explicit equations where feasible.
- For changes to ID handling, permute the pedigree, genotype and record orders independently. Check the returned labels as well as the numbers.
- For threaded changes, run the tests with one and several Julia threads. Exercise a final short panel and verify the input arrays remain reusable.
- For solver changes, report the verified relative residual and iteration count. A change to the set of unknowns should be documented in the architecture and model guide.

## Performance reports

Include the Julia version, CPU model, physical cores allocated, Julia threads, BLAS implementation and thread count, memory limit, data dimensions, panel width, method, tolerance and peak resident memory. Separate compilation and input time from setup and solve time. Report both runs under the same conditions.

For a small synthetic workload, try

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. benchmark/scale.jl 8192 128 32
OPENBLAS_NUM_THREADS=1 julia --threads=4 --project=. benchmark/direct_panel.jl 8192 512 64 256
```

Use synthetic reproductions in issues, tests and pull requests. Keep private evaluation inputs, run logs, output tables, credentials and local paths out of commits. Inspect `git diff --cached` before submitting.
