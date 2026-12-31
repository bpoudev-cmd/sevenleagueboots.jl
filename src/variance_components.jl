# Predictivity in a validation cohort (Misztal & Gowane, Genetics 2025).
function trait_parameter(x,t,name)
    v = x isa Real ? fill(Float64(x),t) : collect(Float64,x)
    v isa Vector || throw(ArgumentError("expected a scalar or vector for $name"))
    length(v)==t || throw(DimensionMismatch("expected $t values for $name"))
    all(a -> isfinite(a) && a>0,v) || throw(ArgumentError("$name must be finite and positive"))
    v
end

function check_direction(direction)
    direction in (:mean,:upper,:lower) || throw(ArgumentError("choose :mean, :upper or :lower"))
end

function center_traits!(A)
    for col in eachcol(A)
        # Use a nearby origin so even a constant non-integer column centers exactly.
        col .-= first(col)
        col .-= sum(col)/length(col)
    end
end

# Unbalanced one-way random intercept. Remove the same group contrasts
# from both sides of each predictivity before estimating within-group G.
function within_groups!(Y,U,groups)
    n,t = size(Y)
    groups isa AbstractVector && length(groups)==n || throw(DimensionMismatch("validation groups"))
    Base.require_one_based_indexing(groups)
    any(ismissing,groups) && throw(ArgumentError("missing validation group"))
    index = Dict{eltype(groups),Int}()
    rows = [get!(index,id,length(index)+1) for id in groups]
    k = length(index)
    2 <= k <= n-2 || throw(ArgumentError("need multiple groups and at least two within-group degrees of freedom"))
    counts = zeros(Int,k)
    means = zeros(k,t)
    predictions = zeros(k,t)
    for i in 1:n
        g = rows[i]
        counts[g] += 1
        for j in 1:t
            means[g,j] += Y[i,j]
            predictions[g,j] += U[i,j]
        end
    end
    means ./= counts
    predictions ./= counts
    for j in 1:t, i in 1:n
        Y[i,j] -= means[rows[i],j]
        U[i,j] -= predictions[rows[i],j]
    end
    within = Y'Y/(n-k)
    between = means' * (counts .* means)
    scale = n-sum(abs2,counts)/n
    within, Matrix(Symmetric((between-(k-1)*within)/scale)), n-k
end

function component_correlation(C)
    sd = map(v -> v>0 ? sqrt(v) : NaN,diag(C))
    R = C ./ (sd*sd')
    for i in eachindex(sd)
        isfinite(sd[i]) && (R[i,i]=1.0)
    end
    R
end

# A single set of validation weights for all moments in a trait pair.
# For normalized weights a, subtracting the weighted mean gives each
# independent animal leverage a[k]*(1-a[k]) in the expected cross-product.
function erc_moments!(Y,U,erc)
    n,t = size(Y)
    t <= 2 || throw(ArgumentError("supply one trait or one trait pair with ERCs"))
    erc isa AbstractVecOrMat{<:Real} && size(erc,1)==n && size(erc,2)==t ||
        throw(DimensionMismatch("expected one ERC per validation phenotype"))
    W = Matrix{Float64}(reshape(erc,n,t))
    all(w -> isfinite(w) && w>0,W) || throw(ArgumentError("ERCs must be finite and positive"))
    # Geometric mean of the two ERCs, or the ERC itself for a single trait.
    W .= sqrt.(W)
    a = W[:,1] .* W[:,end]
    a ./= sum(a)
    leverage = a .* (1 .- a)
    df = sum(leverage)
    isfinite(df) && df>0 || throw(ArgumentError("degenerate ERC weights"))
    root = sqrt.(a)
    for A in (Y,U), col in eachcol(A)
        col .-= first(col)
        mu = dot(col,a)
        @. col = (col-mu)*root
    end
    # P = G + multiplier .* R, where R is the covariance at unit ERC.
    W .= sqrt.(leverage ./ df) ./ W
    (;df, residual_multiplier=W'W, effective_n=inv(sum(abs2,a)))
end

"""
    variance_components(adjusted, ebv; N, Me, direction=:mean, groups=nothing, erc=nothing)

Estimate variance components for one time slice by predictivity. Supply
validation animals in rows and traits in columns, or vectors for one trait.
Adjust phenotypes for fixed and nuisance effects. Predict each trait separately
using only reference phenotypes. N (reference size) and Me (independent
chromosome segments) can be scalars or vectors in trait order.

The (i,j) entry of directional_correlation uses phenotype i and EBV j
(Misztal & Gowane 2025, eq. 10). Set direction to :mean, :upper or :lower
to combine the two estimates. With equal unit weights, residual covariance
is phenotypic minus genetic covariance. Leave an optional random intercept in
the phenotypes and pass its validation level labels as groups for one-way
ANOVA. For one trait or a pair of deregressed proofs, pass a matching array
of positive effective record contributions as erc instead. This weights
validation moments and returns residual covariance at unit ERC, with
residual_multiplier and effective_n diagnostics. See docs/variance_components.md.
"""
function variance_components(adjusted::AbstractVecOrMat{<:Real},ebv::AbstractVecOrMat{<:Real};
                             N,Me,direction=:mean,groups=nothing,erc=nothing)
    n,t = size(adjusted,1),size(adjusted,2)
    size(ebv,1)==n && size(ebv,2)==t || throw(DimensionMismatch("phenotypes and EBVs"))
    n>=3 && t>0 || throw(ArgumentError("need at least three validation animals and one trait"))
    check_direction(direction)
    Me === :auto && throw(ArgumentError("array inputs require an explicit Me, e.g. Me=estimate_me(Z)"))
    N = trait_parameter(N,t,"N")
    Me = trait_parameter(Me,t,"Me")
    Y = Matrix{Float64}(reshape(adjusted,n,t))
    U = Matrix{Float64}(reshape(ebv,n,t))
    predictivity_components!(Y,U,N,Me,direction,groups,erc)
end

# The model workflow already owns the stacked matrices. Only copy caller data.
function predictivity_components!(Y,U,N,Me,direction,groups,erc=nothing)
    n = size(Y,1)
    all(isfinite,Y) && all(isfinite,U) || throw(ArgumentError("nonfinite validation data"))
    if isnothing(erc)
        center_traits!(Y)
        center_traits!(U)
        P,B,df = isnothing(groups) ? (Y'Y/(n-1),nothing,n-1) : within_groups!(Y,U,groups)
    else
        isnothing(groups) || throw(ArgumentError("cannot combine ERCs with group ANOVA"))
        weights = erc_moments!(Y,U,erc)
        df = weights.df
        P,B = Y'Y/df,nothing
    end
    sy = sqrt.(diag(P))
    su = [norm(col)/sqrt(df) for col in eachcol(U)]
    all(>(0),sy) && all(>(0),su) || throw(ArgumentError("constant phenotype or EBV"))
    predictivity = (Y'U/df) ./ (sy*su')
    c = diag(predictivity)
    all(>(0),c) || throw(ArgumentError("within-trait predictivities must be positive"))
    # Equations (5), (2), and (10), in that order. Keep both directions.
    heritability = @. (c^2 + c*sqrt(c^2 + 4*Me/N))/2
    h = sqrt.(heritability)
    accuracy = c ./ h
    directional_correlation = predictivity ./ (h*accuracy')
    directional_correlation[diagind(directional_correlation)] .= 1
    D = directional_correlation
    genetic_correlation = direction==:mean ? (D+D')/2 :
                          Matrix(Symmetric(D,direction==:upper ? :U : :L))
    sg = h .* sy
    genetic_covariance = genetic_correlation .* (sg*sg')
    residual_covariance = P-genetic_covariance
    isnothing(erc) || (residual_covariance ./= weights.residual_multiplier)
    residual_correlation = component_correlation(residual_covariance)
    admissible = isposdef(Symmetric(genetic_covariance)) && isposdef(Symmetric(residual_covariance)) &&
                 (isnothing(B) || isposdef(Symmetric(B)))
    admissible || @warn "Estimated covariance is not positive definite. Inspect the raw estimates before fitting."
    result = (;n,N,Me,predictivity,heritability,accuracy,directional_correlation,
      genetic_correlation,genetic_covariance,residual_correlation,residual_covariance,
      phenotypic_covariance=P,group_covariance=B,admissible)
    isnothing(erc) ? result : (;result...,weights.residual_multiplier,weights.effective_n)
end

# Slice internal incidence rows without remapping IDs or rebuilding the
# relationship operator. Keep all animals, including validation candidates.
subset_rows(x::AbstractVector,rows) = x[rows]
subset_rows(x::AbstractMatrix,rows) = x[rows,:]
subset_rows(::Nothing,rows) = nothing
function subset_effect(e,rows)
    Effect(e.name,e.precision,subset_rows(e.ids,rows),subset_rows(e.basis,rows),
           e.cinv,e.markers,e.index)
end

function intercept_effect(m,name)
    pos = findfirst(e -> e.name==name,m.effects)
    isnothing(pos) && throw(KeyError(name))
    e = m.effects[pos]
    ncoeff(e)==1 && (isnothing(e.basis) || all(isone,e.basis)) ||
        throw(ArgumentError("$name must be a single random intercept"))
    all(i -> 1<=i<=length(level_ids(e)),e.ids) ||
        throw(ArgumentError("missing or non-level incidence in $name"))
    e
end

function validation_split(e,validation)
    levels = map_rows(e.index,validation,"validation";allow_absent=false)
    allunique(levels) || throw(ArgumentError("duplicate validation IDs"))
    slot = zeros(Int,length(level_ids(e)))
    slot[levels] .= eachindex(levels)
    held = zeros(Int,length(levels))
    reference = Int[]
    for (i,id) in enumerate(e.ids)
        j = slot[id]
        if j==0
            push!(reference,i)
        else
            iszero(held[j]) || throw(ArgumentError("multiple validation records for ID $(validation[j])"))
            held[j] = i
        end
    end
    all(>(0),held) || throw(ArgumentError("each validation ID must have a phenotype for every trait"))
    isempty(reference) && throw(ArgumentError("empty reference population"))
    reference,held
end

function reference_size(e,reference)
    p = e.precision isa QP ? e.precision.base : e.precision
    observed = falses(length(level_ids(e)))
    for i in reference
        observed[e.ids[i]] = true
    end
    p isa GTABLUP && return count(i -> observed[i],p.genotyped)
    !isnothing(e.markers) && return count(observed)
    throw(ArgumentError("provide N when the genetic effect has no genotype mapping"))
end

# Shared designs need just one eigensolve, even with separate trait models.
function model_me(models,genetic)
    cache = IdDict{Any,Int}()
    map(models) do m
        e = intercept_effect(m,genetic)
        p = e.precision isa QP ? e.precision.base : e.precision
        z = p isa GTABLUP ? p.z : e.markers
        isnothing(z) && throw(ArgumentError("Me=:auto requires GTABLUP or MarkerEffect. Supply Me explicitly for $genetic."))
        get!(() -> estimate_me(z),cache,z)
    end
end

function validation_trait(m,validation,genetic,group,auto_N;kwargs...)
    e = intercept_effect(m,genetic)
    ref,held = validation_split(e,validation)
    N = auto_N ? reference_size(e,ref) : nothing
    N==0 && throw(ArgumentError("no genotyped reference animals with records"))
    labels = nothing
    if !isnothing(group)
        g = intercept_effect(m,group)
        g.precision isa Independent && isnothing(g.markers) ||
            throw(ArgumentError("group must be an independent random intercept"))
        labels = level_ids(g)[g.ids[held]]
    end
    # Subsetting an arbitrary precision matrix would condition on held-out records.
    r = m.residual
    if !(r isa Real)
        isdiag(r) || throw(ArgumentError("reference fitting requires diagonal residual precision"))
        r = diag(r)[ref]
    end
    effects = map(e -> subset_effect(e,ref),m.effects)
    train = Model(m.y[ref],m.X[ref,:],effects...;residual_precision=r)
    fit = solve(train;kwargs...)
    fit.converged || error("Reference solve failed to converge after $(fit.iterations) iterations")
    fitted = m.X[held,:]*fixed_effects(fit)
    for (k,term) in pairs(m.effects)
        term.name in (genetic,group) && continue
        v = subset_effect(term,held)
        project!(fitted,v,coefficients(fit.x,train,k),design_workspace(v))
    end
    adjusted = m.y[held]-fitted
    ebv = vec(breeding_values(fit,genetic;ids=validation))
    diagnostics = (;iterations=fit.iterations,relative_residual=fit.relative_residual)
    (;adjusted,ebv,N,labels,diagnostics)
end

"""
    variance_components(model::Model, models::Model...; validation, Me,
                        genetic=:animal, N=nothing, group=nothing, direction=:mean, kwargs...)

Fit one model per trait using all records except the specified validation
animal IDs. Each validation animal must have one record per trait. The
genetic term must be a single random intercept. By default count distinct
genotyped reference animals with records per trait. Supply N to override.
Use Me=:auto for the 98% eigenvalue count of each distinct marker design
over all its genotype rows. See estimate_me for memory requirements.
Use group to estimate a shared independent intercept by name. Other terms
are subtracted using their reference predictions. Pass solver options such
as rtol through kwargs. Returns validation statistics and solve diagnostics.
"""
function variance_components(model::Model,models::Model...;validation,Me,genetic::Symbol=:animal,
                             N=nothing,group::Union{Nothing,Symbol}=nothing,direction=:mean,kwargs...)
    validation isa AbstractVector && length(validation)>=3 ||
        throw(ArgumentError("supply at least three validation animal IDs"))
    Base.require_one_based_indexing(validation)
    genetic==group && throw(ArgumentError("genetic and group effects must differ"))
    check_direction(direction)
    t = 1+length(models)
    Me === :auto && (Me = model_me((model,models...),genetic))
    Me = trait_parameter(Me,t,"Me")
    isnothing(N) || (N = trait_parameter(N,t,"N"))
    traits = map((model,models...)) do m
        validation_trait(m,validation,genetic,group,isnothing(N);kwargs...)
    end
    groups = first(traits).labels
    all(x -> x.labels==groups,traits) || throw(ArgumentError("validation group IDs differ across traits"))
    isnothing(N) && (N = Float64[x.N for x in traits])
    result = predictivity_components!(stack(x.adjusted for x in traits),stack(x.ebv for x in traits),
                                      N,Me,direction,groups)
    (;result...,diagnostics=map(x -> x.diagnostics,traits))
end
