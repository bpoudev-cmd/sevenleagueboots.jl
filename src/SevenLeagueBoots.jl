module SevenLeagueBoots

using LinearAlgebra, Mmap, Random, SparseArrays

export group_model, group_ids, group_effects, group_reference, animal_deviations, level_ids, Pedigree, Independent, GTABLUP, Markers, plink, marker_pca, estimate_me,
       Effect, MarkerEffect, Model, solve, variance_components, breeding_values, fixed_effects, marker_effects,
       precision_mul!, equations, rhs, nlevels_for, precision_workspace,
       precision_diagonal, AbstractPrecision

include("markers.jl")
include("byte_matvec.jl")
include("pedigree.jl")
include("gta.jl")
include("groups.jl")
include("model.jl")
include("solver.jl")
include("variance_components.jl")

end
