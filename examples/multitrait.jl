using SevenLeagueBoots, SparseArrays, LinearAlgebra, Random

# Two traits at three time points per animal, stacked trait-fastest.
rng = Xoshiro(47)
sire = [0,0,1,1,3,3,3,5]
dam = [0,0,2,2,4,4,4,6]
ped = Pedigree(sire,dam)
g = [3,5,6,7,8]
z = Markers(rand(rng,0:2,5,12))
h = GTABLUP(z; pedigree=ped, genotyped=g, w=0.2)
ids = repeat(1:8,inner=6)
trait = repeat([1,2],24)
time = repeat([-1.0,-1.0,0.0,0.0,1.0,1.0],8)
n = length(ids)
traits = sparse(1:n,trait,ones(n))
B = [Matrix(traits) time .* Matrix(traits)]
X = sparse(B)
# Genetic intercepts for both traits followed by the two genetic slopes.
C = kron([1.0 0.1;0.1 0.4],[1.0 0.35;0.35 0.7])
growth = Effect(:growth,h,ids;basis=B,covariance=C)
maternal = Effect(:maternal,h,dam[ids];basis=Matrix(traits),covariance=[0.2 0.07;0.07 0.3])
pe = Effect(:permanent,Independent(8),ids;covariance=0.1)
R = [1.0 0.2;0.2 1.5]
Rinv = kron(sparse(1.0I,n÷2,n÷2),sparse(inv(Symmetric(R))))
model = Model(randn(rng,n),X,growth,maternal,pe;residual_precision=Rinv)
fit = solve(model;rtol=1e-10)
@assert fit.converged
U = breeding_values(fit,:growth)
@show fit.relative_residual U[:,1] .+ 0.75 .* U[:,3] # trait 1 at standardized time 0.75
@show breeding_values(fit,:maternal)

# For correlated direct and maternal effects instead, put the two IDs in
# separate columns of ONE effect with a non-diagonal covariance.
pair = Effect(:direct_maternal,h,hcat(ids,dam[ids]);covariance=[1.0 -0.15;-0.15 0.3])
@assert solve(Model(randn(rng,n),X,pair)).converged
