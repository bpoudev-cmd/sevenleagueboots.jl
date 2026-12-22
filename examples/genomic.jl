using SevenLeagueBoots, Random
rng = Xoshiro(123)
z = Markers(rand(rng,0:2,100,30))
ids = repeat(1:95,2) # five prediction-only animals
y = randn(rng,length(ids))
X = ones(length(ids),1)
for term in (MarkerEffect(:genomic,z,ids), Effect(:genomic,GTABLUP(z;w=0.1),ids))
    fit = solve(Model(y,X,term))
    @assert fit.converged
    @show breeding_values(fit,:genomic)[96:100,1]
end
