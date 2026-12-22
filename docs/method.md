# Equations and interpretation

## Genomic prior

Let $A$ be the numerator relationship matrix and let $g$ select the genotyped animals in the supplied order. For dosage $D_{ij}$, allele frequency $p_j$ and nonnegative relative marker variance $v_j$, define

$$
Z_{ij}=(D_{ij}-2p_j)\sqrt{v_j / \sum_k 2p_k(1-p_k)v_k}.
$$

Zero weight removes a marker's contribution. Filtering such columns first also saves computation. Multiplying all weights by the same positive constant leaves $Z$ unchanged. To impose another normalization or a custom marker encoding, pass the desired scaled matrix directly.

For $0<w<1$ the residual polygenic component is $w A_{gg}$. Define

$$
M=(A_{gg})^{-1},\qquad G=(1-w)ZZ^\top+w A_{gg},\qquad
K=I/(1-w)+Z^\top MZ/w.
$$

With $S$ selecting the genotyped rows from the whole pedigree, the single-step precision is

$$
H^{-1}=A^{-1}+S^\top\left[(1/w-1)M-M Z K^{-1} Z^\top M/w^2\right]S.
$$

This is the component-wise ssGTABLUP formulation. With the default `method=:direct`, `GTABLUP` constructs the upper triangle of $K$ by column panels and factors it in place. Every product uses $M$, two marker products and a Cholesky solve. No full $H$, $G$, $M$ or animal-by-animal dense inverse is constructed. The unmodified marker-space coefficient prediction for an EBV column $u$ is

$$
\hat b=K^{-1}Z^\top MSu/w.
$$

`marker_effects(fit,name)` returns these coefficients. Multiply them elementwise by `Z.scales` to obtain dosage slopes. For reduced rank, multiply first by the PC loadings. With $A=I$ the same algorithm gives a pedigree-free identity blend. For an unblended model use `MarkerEffect`, which parameterizes $u=Zb$ with independent marker rows. Its prior covariance in animal space may be singular.

## Pedigree

During construction a dictionary maps external numeric IDs to compact row positions. A nonrecursive depth-first traversal detects ancestry cycles and builds a parent-before-child order in linear time. Inbreeding traces compare traversal ranks. Marginalization marks ancestors in reverse traversal order. The precision matrices, fitted coefficient arrays and inbreeding vectors all use the original row order. The stored sire and dam fields are internal row positions. For a known sire in row `i`, its external ID is `level_ids(ped)[ped.sire[i]]`. Check for a positive position first. A negative stored position is a compact group index, e.g. `group_ids(ped)[-ped.sire[i]]`. Zero means no group or known parent.

Henderson's inverse is $A^{-1}=(I-P)^\top D^{-1}(I-P)$, where $P$ has half contributions from known parents. For animal $i$, $D_{ii}=(2-F_s-F_d)/4$ with $F=-1$ used internally for either unknown parent. The default traces ancestry for animals with two known parents to obtain $F_i=A_{ii}-1$. The traversal combines paths before processing an ancestor. For very deep pedigrees supply externally validated coefficients in pedigree order using `inbreeding=F`.

Offspring without a genotyped descendant can be dropped from the marginal pedigree if they are themselves untyped. On the pruned pedigree let $J$ be the pedigree precision and $a$ the remaining untyped ancestors. Then

$$
M=J_{gg}-J_{ga}J_{aa}^{-1}J_{ag}.
$$

The sparse Cholesky permutation is incorporated into $J_{ag}$. Sparse triangular solves apply the Schur complement. The full pedigree still contributes to the first $A^{-1}$ term. In particular $M$ is generally different from the genotyped block of the full precision.

## Unknown parent groups

### Evidence for the defaults

The treatment of group effects and the placement of QP are two distinct decisions. The following comparisons inform the package defaults. They do not establish an optimum for every population.

| Source | Findings used here |
|---|---|
| [Nordbø, Gjuvsland, Eikje and Strandén (2021), Interbull Bulletin 56, pp. 60–64](https://journal.interbull.org/index.php/ib/article/download/90/90/161) | The Norwegian Red study with Luke participation compared fixed and random groups. Random groups used the additive genetic variance. For milk, the Mendelian sampling bias measure was about 25% smaller in the highlighted animals with three or four missing grandparents. The reliability changes were small. |
| [Koivula et al. (2021), Journal of Dairy Science](https://doi.org/10.3168/jds.2020-19821) | In Nordic Holstein test-day data the approximation transforming only the full pedigree inverse had poor convergence. Their full QP comparison did not include the two-pedigree-term option below. |
| [Koivula et al. (2022), Agriculture, sections 2.2 and 4](https://doi.org/10.3390/agriculture12030388) | The Nordic Holstein comparison used 176 random groups with genetic covariance in both QP models. Full QP and partial QP (GT_A22) gave similar results. The metafounder model had lower bias. This study did not optimize the group variance ratio. |
| [Luke, MiX99 course, March 2026, slides 7–8](https://www.luke.fi/en/documents/03-upg-convergence-singlestep) | Altered QP is the component-wise default. The course advises against the approximation transforming the full pedigree inverse alone. |
| [Belay et al. (2022), Journal of Animal Science, Supplementary Appendix D](https://doi.org/10.1093/jas/skac227) | The adjusted group regression provides an independent representation of altered QP and a numerical check on its implementation. |

The default ratio is 1.0. None of the direct Nordic comparisons above demonstrates that a multiplier above 1 improves prediction. For a local sensitivity study, hold the pedigree, genotype frequencies, marker scaling, blend and validation split fixed. Compare variance ratios within each QP form before comparing forms. Check bias and dispersion by birth cohort and pedigree completeness. A small numerical residual measures convergence only. The package keeps marker scaling and the blend under user control. The change concerns UPGs and does not replicate the studies' full test-day models or evaluation pipelines.

### Equations

Let $B_g$ contain one half per directly assigned unknown parent, so a group in both slots contributes one. The rows of $Q=(I-P)^{-1}B_g$ contain pedigree group fractions. Let $a$ be total breeding values, $c$ the group coefficients, $T=[I\;\;-Q]$, $U=[S\;\;0]$, $M=A_{gg}^{-1}$, and $P_0=A^{-1}-S^\top M S$. The two group precisions before adding the group prior are

$$
L_{\rm altered}=T^\top P_0 T + U^\top G^{-1}U,
\qquad
L_{\rm full}=T^\top H^{-1} T.
$$

Thus altered QP transforms both $A^{-1}$ and $-S^\top A_{gg}^{-1}S$. The genomic inverse acts on $Sa$ alone. The approximation that transforms only $A^{-1}$ is not implemented. Without genomic information use $T^\top A^{-1}T$.

For $k$ groups the default assumes independent group vectors $c_j\sim N(0,rC)$ with $r=1$ and genetic covariance $C$. Each coefficient stores animal rows followed by free group rows in decreasing group ID order. In this order the prior contribution to the mixed-model equations is

$$
C^{-1}\otimes\left(L+\operatorname{diag}(0_n,r^{-1}I_k)\right).
$$

The preconditioner includes the same inverse variance ratio. Fixed groups omit this term, and any reference group column is removed from $Q$. For fixed full QP, changing the reference changes the origin of the EBVs when the intercept absorbs a common shift.

### Prediction and computation

For full QP and pedigree BLUP, deviations are $a-Qc$. For altered QP they are $a-Q_*c$, where

$$
Q_*=(I-AS^\top M S)Q,\qquad S Q_*=0,\qquad H^{-1}Q_* = P_0 Q.
$$

These identities yield the equivalent regression used in the dense reference tests. The low-level `marker_effects(H,u)` needs a matrix whose genotyped rows contain $Sa$ under altered QP and $S(a-Qc)$ under full QP. The fitted-solution accessor selects the correct input automatically.

For altered QP a forward traversal produces $a-Qc$. The solver applies $P_0$ to that vector and propagates the result backwards for the group equations. It then adds the genomic product to the animal rows. This needs one extra marginal pedigree precision product compared with full QP. Neither form materializes the group fractions, and the factor of $K$ is unchanged. The optional deviation accessor computes the adjusted contribution with a marginal solve and two pedigree sweeps. The PCG loop does not need this postprocessing.

Pedigree-only BLUP uses the one-pass Henderson product for $[I-P\;\;-B_g]^\top D^{-1}[I-P\;\;-B_g]$. The group diagonal of $B_g^\top D^{-1}B_g$ is exact before adding the prior for pedigree BLUP and serves as a preconditioner approximation for single-step BLUP.

`Pedigree` and direct `GTABLUP` expose the animal-only precision for standalone products. `Effect` applies QP when group codes are present, and `Model` resolves any automatic fixed-group constraints. Use `equations(model)` for the full system. `level_ids` and `breeding_values` stay in animal input order. `group_effects` includes the zero reference row when constrained.

## Mixed models

The animal deviations of a genetic effect form a level-by-coefficient matrix $U$ with prior covariance $\operatorname{Cov}(\operatorname{vec}(U))=C\otimes H$ in Julia column order. For animal incidence the contribution at record $i$ is $\sum_j B_{ij} a_{\ell_{ij},j}$, where $a$ contains total EBVs and the sum skips absent entries. Without groups $a=U$. A vector of IDs uses the same level for every coefficient. Each term can have its own relationship matrix, level index and covariance. Columns can encode traits, regressions or correlated direct and maternal effects.

Let $W$ combine fixed and random designs, $R$ be the residual covariance, and $P_0$ contain zero fixed penalties and random blocks $C^{-1}\otimes H^{-1}$, using the transformed blocks above for grouped terms. The solver applies

$$
L=W^\top R^{-1}W + P_0,\qquad d=W^\top R^{-1}y.
$$

The preconditioner uses the diagonal of $R^{-1}$ and an upper bound on the genomic precision diagonal, dropping the negative marker correction and using the pruned $J_{gg}$ diagonal for $M$. The block option includes within-level coefficient cross-products. Marker-space effects use a diagonal preconditioner. These approximations only affect iteration. Iteration stops when the verified norm $\|d-Lx\|_2$ is at most $\max(\mathrm{atol},\mathrm{rtol}\|d\|_2)$ or the iteration budget runs out. History starts with the initial norm and includes recursive norms between true residual checks.

## Extension points

`L = equations(model)` and `d = rhs(model)` expose `size`, `eltype`, `L*x` and `mul!(out,L,x)` for other iterative methods. The first coordinates are fixed coefficients. Each subsequent effect is column-major, in declaration order. Reuse an operator sequentially. Concurrent calls need separate `equations` workspaces.

For a new level precision, implement the following interface. An example with known heterogeneous level precisions follows.

```julia
using SevenLeagueBoots
struct LevelWeights <: AbstractPrecision
    weights::Vector{Float64}   # positive, finite
end
SevenLeagueBoots.nlevels_for(p::LevelWeights) = length(p.weights)
SevenLeagueBoots.precision_diagonal(p::LevelWeights) = copy(p.weights)
function SevenLeagueBoots.precision_mul!(out,p::LevelWeights,x,work)
    out .= p.weights .* x
end
```

`precision_workspace(p,q)` defaults to `nothing`. Override it to provide scratch storage for $q$ simultaneous right-hand sides. The four-argument product receives nonaliasing level-by-coefficient arrays and must overwrite every output element. The operator should be symmetric positive definite. The preconditioner requires a positive diagonal or approximation.

## Method references

- [Luke, MiX99 course on genomic prediction, March 2026](https://www.luke.fi/en/documents/03-upg-convergence-singlestep). QP equations and full versus altered single-step formulations.
- [Misztal et al. (2013), Unknown-parent groups in single-step genomic evaluation](https://pubmed.ncbi.nlm.nih.gov/23855627/). Single-step group transformation.
- [Mäntysaari, Evans and Strandén (2017), Journal of Animal Science 95, 4728–4737](https://doi.org/10.2527/jas2017.1912). Original GT approach.
- [Vandenplas et al. (2023), Genetics Selection Evolution 55, 37](https://doi.org/10.1186/s12711-023-00808-z). Component-wise form, marker recovery and preconditioning.
- [Natural Resources Institute Finland (Luke), MiX99 single-step models](https://www.luke.fi/en/documents/02-mix99-singlestep-models). Terminology and formulation.

This is an independent Julia implementation. The tests use direct dense equations as a reference. The [temperament example](temperament.md) documents a separate user-reported comparison with MiX99.
