using SevenLeagueBoots

# Animal 107 appears before both its parents. The three files can all use
# different row orders. The inputs below match the data in single_step.jl.
animal = [107, 8024, 99, 751, 30, 903]
sire   = [751,    0, 751,  30,  0,  30]
dam    = [903,    0, 903,8024,  0,8024]
ped = Pedigree(animal,sire,dam)

typed = [751,99,8024,107]
dosages = [1 2 0 0; 0 0 0 0; 2 0 0 1; 0 1 1 2]
Z = Markers(dosages;weights=[2.0,0.5,1.0,1.5])
H = GTABLUP(Z;pedigree=ped,genotyped=typed,w=0.15)

records = [30,8024,751,751,903,107,99]
y = [5.1,4.2,5.6,5.3,4.5,5.7,4.1]
term = Effect(:animal,H,records;covariance=0.8)
fit = solve(Model(y,ones(length(y),1),term;residual_precision=1/1.2);rtol=1e-10)
@assert fit.converged
@assert level_ids(fit,:animal) == animal
@assert isapprox(breeding_values(fit,:animal;ids=[107])[1],0.3566820792;atol=1e-8)

# Keep the ID column separate so large integer labels stay exact.
results = (; id=level_ids(fit,:animal), ebv=vec(breeding_values(fit,:animal)))
@show results
@show breeding_values(fit,:animal;ids=[903,107,30])
