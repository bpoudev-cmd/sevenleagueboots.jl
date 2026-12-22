using SevenLeagueBoots

ped = Pedigree([0,0,1,1,3,3], [0,0,2,2,4,4])
typed = [5,2,6,3]
dosages = [0 1 1 2; 2 0 0 1; 0 0 0 0; 1 2 0 0]
Z = Markers(dosages; weights=[2.0,0.5,1.0,1.5])
H = GTABLUP(Z; pedigree=ped, genotyped=typed, w=0.15)

ids = [1,2,3,3,4,5,6]
y = [5.1,4.2,5.6,5.3,4.5,5.7,4.1]
X = ones(length(y),1)
animal = Effect(:animal,H,ids; covariance=0.8)
m = Model(y,X,animal; residual_precision=1/1.2)
fit = solve(m; rtol=1e-10)
@assert fit.converged
@show fit.iterations fit.relative_residual fixed_effects(fit)
@show breeding_values(fit,:animal)   # pedigree order
@show Z.scales .* marker_effects(fit,:animal) # dosage-scale SNP slopes

pc = marker_pca(Z,2)
Hpc = GTABLUP(pc.scores; pedigree=ped, genotyped=typed, w=0.15)
pcfit = solve(Model(y,X,Effect(:animal,Hpc,ids;covariance=0.8);residual_precision=1/1.2))
@assert pcfit.converged
@show pc.explained breeding_values(pcfit,:animal)
@show Z.scales .* (pc.loadings * marker_effects(pcfit,:animal))
