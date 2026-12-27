using SevenLeagueBoots, Random, LinearAlgebra

# Two reference cohorts and a later validation cohort. Reuse the genomic
# operator, including the validation genotypes, across the two trait fits.
rng = Xoshiro(25)
n = 6000
m = 120
ids = 1:n
validation = 4001:n
Z = Matrix(Markers(rand(rng,0:2,n,m)))
H = GTABLUP(Z;w=0.05)
G = [0.4 -0.12; -0.12 0.3]
R = [0.6 0.2; 0.2 0.7]
Y = Z*randn(rng,m,2)*cholesky(G).U + randn(rng,n,2)*cholesky(R).U
models = map(1:2) do j
    animal = Effect(:animal,H,ids;covariance=0.35)
    Model(Y[:,j],ones(n,1),animal;residual_precision=1/0.65)
end

# Count eigenvalues explaining 98% of genomic variation once for both traits.
vc = variance_components(models...;validation,Me=:auto)
@show vc.Me vc.heritability vc.directional_correlation
@show vc.genetic_correlation vc.residual_correlation
@show vc.genetic_covariance vc.residual_covariance vc.diagnostics
