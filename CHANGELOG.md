# Changelog

## Unreleased

- The 15-trait example now reads effective record contributions from columns 17–31, weights reference fits and validation pairs, and reports residual covariance at unit ERC.
- Estimate the effective number of chromosome segments from genotypes with `estimate_me(Z)` or `Me=:auto` in model-based variance estimation.
- Estimate heritabilities and genetic and residual correlations by [predictivity](docs/variance_components.md) using reference-only fits or supplied predictions. Optionally estimate one independent group covariance.

## 0.5.1

### Direct ssGTABLUP

- Accumulate marker products in task-local tiles. Batch right-hand sides for suitable sparse ancestor factors.
- Support a five-argument `panel_callback` with timing details while retaining the four-argument interface.
- Add a [synthetic panel benchmark](benchmark/direct_panel.jl) for measuring throughput on the intended host.
- Use direct animal equations and a panel width of 128 in the [temperament example](docs/temperament.md). The command-line driver times the panels, final factorization and PCG iterations.

### Repository packaging

- Preserve the v0.5.1 package source, UUID and dependencies.
- Replace site-specific input paths in the example with `TEMPERAMENT_DIR` and per-file keywords. The `--demo` option runs a small synthetic dataset.
- Add example tests, a dense reference fit, a [source map](ARCHITECTURE.md) and [contributor instructions](CONTRIBUTING.md).

## 0.5.0

- Add `method=:augmented` as an alternative to the direct marker factor. The [scaling guide](docs/scaling.md#large-snp-panels-with-augmented-equations) describes the two approaches.

## 0.4 series

- Default to altered Quaas–Pollak equations and independent random parent groups with a group-to-genetic variance ratio of one.
- Parallelize pedigree products during direct setup and expose marker-panel progress.

## Earlier versions

- Introduce the component-wise single-step implementation, external animal IDs, unsorted pedigrees and unknown parent groups.
