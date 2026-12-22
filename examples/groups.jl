using SevenLeagueBoots

# Group -1 supplies both unknown parents of 30. Group -20 supplies
# both parents of 8024. Their offspring 751 and 903 inherit half of each.
animal = [107, 8024,  99,  751, 30,  903]
sire   = [751,  -20, 751,   30, -1,   30]
dam    = [903,  -20, 903, 8024, -1, 8024]
ped = Pedigree(animal,sire,dam)
typed = [751,99,8024,107]
Z = Markers([1 2 0 0; 0 0 0 0; 2 0 0 1; 0 1 1 2])
H = GTABLUP(Z;pedigree=ped,genotyped=typed,w=0.15)

records = [30,8024,751,751,903,107,99]
y = [5.1,4.2,5.6,5.3,4.5,5.7,4.1]
X = ones(length(y),1)
# The defaults use altered QP. Both groups have variance 0.8, the
# genetic variance, and remain estimable under the prior with an intercept.
term = Effect(:animal,H,records;covariance=0.8)
fit = solve(Model(y,X,term;residual_precision=1/1.2);rtol=1e-10)
@assert fit.converged
@show group_model(fit,:animal)
@show group_ids(fit,:animal) group_effects(fit,:animal)
totals = breeding_values(fit,:animal)
deviations = animal_deviations(fit,:animal)
@show level_ids(fit,:animal) totals deviations
@show marker_effects(fit,:animal)
@assert group_ids(fit,:animal) == [-1,-20]
@assert isnothing(group_reference(fit,:animal))
@assert totals[indexin(typed,animal),:] == deviations[indexin(typed,animal),:]

# Compare one decision at a time on the same data. The 1.2 multiplier is
# illustrative. Predictive validation is required to select a ratio.
for options in ((;qp=:full), (;group_variance_ratio=1.2),
                (;qp=:full,group_effect=:fixed,group_reference=-1))
    alt = Effect(:animal,H,records;covariance=0.8,options...)
    other = solve(Model(y,X,alt;residual_precision=1/1.2);rtol=1e-10)
    @assert other.converged
    @show group_model(other,:animal) group_effects(other,:animal)
end
