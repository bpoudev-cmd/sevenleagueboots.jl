# The animal-only precisions remain available for A_gg, K and marker recovery.
# Full QP transforms H^-1. Altered QP transforms just A^-1 and A_gg^-1.
struct QP{P} <: AbstractPrecision
    base::P
    reference::Int  # 0 = all groups free, -1 = resolve against X in Model
    form::Symbol
    prior::Float64  # inverse variance ratio, zero for fixed groups
end

pedigree_of(p::Pedigree) = p
pedigree_of(p::GTABLUP) = p.base

"""Negative group IDs in the row order used by group_effects, including any reference."""
group_ids(::AbstractPrecision) = Real[]
group_ids(p::Pedigree) = p.groups
group_ids(p::GTABLUP) = group_ids(p.base)
group_ids(p::QP) = group_ids(p.base)
group_reference(::AbstractPrecision) = nothing
group_reference(p::QP) = p.reference > 0 ? group_ids(p)[p.reference] : nothing
index_for(p::QP) = index_for(p.base)
nlevels_for(p::QP) = nlevels_for(p.base) + length(group_ids(p)) - (p.reference > 0)

function grouped_precision(p,reference,form,kind,ratio)
    form in (:altered,:full) || throw(ArgumentError("choose qp=:altered or :full"))
    kind in (:random,:fixed) || throw(ArgumentError("choose group_effect=:random or :fixed"))
    r = Float64(ratio)
    r > 0 && isfinite(r) && isfinite(inv(r)) ||
        throw(ArgumentError("group_variance_ratio must be finite and positive with finite inverse"))
    kind == :fixed && r != 1 && throw(ArgumentError("group_variance_ratio applies only to random groups"))
    ids = group_ids(p)
    if isempty(ids)
        reference in (:auto,nothing) || throw(ArgumentError("no parent groups for this effect"))
        return p
    end
    # The forms coincide for pedigree BLUP. Only full QP has the usual
    # confounding of group proportions with an intercept under complete ancestry.
    mode = p isa Pedigree ? :pedigree : form
    if kind === :random
        reference in (:auto,nothing) ||
            throw(ArgumentError("random groups have no reference. For v0.3 use group_effect=:fixed, qp=:full"))
        return QP(p,0,mode,inv(r))
    end
    if reference === :auto
        return QP(p,mode === :altered ? 0 : -1,mode,0.0)
    end
    isnothing(reference) && return QP(p,0,mode,0.0)
    valid_id(reference) || throw(ArgumentError("invalid group_reference"))
    k = findfirst(==(reference),ids)
    isnothing(k) && throw(ArgumentError("unknown reference group $reference"))
    QP(p,k,mode,0.0)
end

# Map each negative parent slot to its coefficient row or zero for the reference.
@inline function group_row(p::QP,k)
    ref = p.reference
    k == ref && return 0
    nlevels_for(p.base) + k - (0 < ref < k)
end

effect_rows(p,idx,ids) = observation_rows(idx,ids)
function effect_rows(p::QP,idx,ids)
    # A missing dam in a maternal incidence column may itself be a known group.
    lookup = Dict(id => group_row(p,k) for (k,id) in enumerate(group_ids(p)))
    rows = Array{Int}(undef,size(ids))
    for i in eachindex(rows,ids)
        id = ids[i]
        if valid_id(id) && id < 0 && !absent_id(id,idx.unknown)
            h = get(lookup,id,-1)
            h >= 0 || throw(ArgumentError("unrecognized parent group $id at index $i"))
            rows[i] = h
        else
            rows[i] = row_for(idx,id,"observation",i,true)
        end
    end
    rows
end

# Work in pedigree order to multiply Q times the free group coefficients.
# Groups are inherited as means. They are never introduced as related animals.
function inherited!(u,p::QP,x)
    ped = pedigree_of(p.base)
    @inbounds for j in axes(x,2), i in ped.order
        v = 0.0
        for parent in (ped.sire[i],ped.dam[i])
            if parent > 0
                v += u[parent,j]
            elseif parent < 0
                h = group_row(p,-parent)
                h > 0 && (v += x[h,j])
            end
        end
        u[i,j] = 0.5*v
    end
    u
end

function deviations!(u,p,x)
    inherited!(u,p,x)
    @inbounds for j in axes(u,2), i in axes(u,1)
        u[i,j] = x[i,j]-u[i,j]
    end
    u
end

# For pedigree BLUP, (I-P)Q consists only of the direct parent shares.
# Use the one-pass Henderson product with group columns in the parent slots.
precision_workspace(::QP{<:Pedigree},::Int) = nothing
function precision_mul!(y,p::QP{<:Pedigree},x,work)
    henderson!(y,p.base,x,h -> h < 0 ? group_row(p,-h) : h)
    add_group_prior!(y,p,x)
end

# The outer mixed-model kernel multiplies all rows by C^-1 afterwards.
function add_group_prior!(y,p,x)
    if p.prior > 0
        @inbounds for j in axes(x,2), i in nlevels_for(p.base)+1:size(x,1)
            y[i,j] += p.prior*x[i,j]
        end
    end
    y
end

function precision_workspace(p::QP,q::Int)
    (zeros(nlevels_for(p.base),q),precision_workspace(p.base,q))
end

function precision_mul!(y,p::QP,x,work)
    buf,scratch = work
    a = p.base
    n = nanimals_for(a)
    genetic_levels = nlevels_for(a)
    genetic = view(y,1:genetic_levels,:)
    animals = view(y,1:n,:)
    deviations = view(buf,1:n,:)
    deviations!(deviations,p,x)
    if p.form === :altered
        # Apply P0 = A^-1 - S'MS to d = a_total - Qc, M = inv(A_gg).
        # Only this part enters the group equations.
        precision_mul!(animals,a.base,deviations,nothing)
        g = a.genotyped
        @inbounds for j in axes(deviations,2), i in eachindex(g)
            scratch.u[i,j] = deviations[g[i],j]
        end
        precision_mul!(scratch.qu,a.marginal,scratch.u,scratch.scratch)
        @inbounds for j in axes(deviations,2), i in eachindex(g)
            animals[g[i],j] -= scratch.qu[i,j]
        end
    else
        if a isa AugmentedGTABLUP
            copyto!(marker_coefficients(a,buf),marker_coefficients(a,x))
        end
        precision_mul!(genetic,a,buf,scratch)
    end
    # Reverse the inheritance recursion to compute -Q' times the animal result.
    # Reuse the deviation buffer and leave the animal rows of y intact.
    copyto!(deviations,animals)
    fill!(view(y,genetic_levels+1:size(y,1),:),0.0)
    ped = pedigree_of(p.base)
    @inbounds for j in axes(deviations,2), i in Iterators.reverse(ped.order)
        v = 0.5*deviations[i,j]
        for parent in (ped.sire[i],ped.dam[i])
            if parent > 0
                deviations[parent,j] += v
            elseif parent < 0
                h = group_row(p,-parent)
                h > 0 && (y[h,j] -= v)
            end
        end
    end
    if p.form === :altered
        # S'G^-1 S acts on total values, after the group transpose product.
        if a isa AugmentedGTABLUP
            augmented_update!(genetic,a,x,scratch;subtract_marginal=false)
        else
            genomic_update!(genetic,a,x,scratch,1.0)
        end
    end
    add_group_prior!(y,p,x)
end

function precision_diagonal(p::QP)
    # For A, Q'A^-1 Q = Dg' D^-1 Dg with direct group shares Dg.
    # For H, use the same approximation before genomic correction.
    d = precision_diagonal(p.base)
    n = length(d)
    resize!(d,nlevels_for(p))
    fill!(view(d,n+1:length(d)),p.prior)
    ped = pedigree_of(p.base)
    @inbounds for i in eachindex(ped.sire)
        s,b = ped.sire[i],ped.dam[i]
        for parent in (s,b)
            parent < 0 || continue
            h = group_row(p,-parent)
            h > 0 && (d[h] += ped.invd[i]*(s == b ? 0.5 : 0.25))
        end
    end
    d
end

# Apply A = (I-P)^-1 D (I-P)^-T in place. Group codes are unknown parents.
function pedigree_covariance!(x,ped)
    @inbounds for j in axes(x,2)
        for i in Iterators.reverse(ped.order)
            v = 0.5*x[i,j]
            s,d = ped.sire[i],ped.dam[i]
            s > 0 && (x[s,j] += v)
            d > 0 && (x[d,j] += v)
        end
        for i in ped.order
            v = x[i,j]/ped.invd[i]
            s,d = ped.sire[i],ped.dam[i]
            s > 0 && (v += 0.5*x[s,j])
            d > 0 && (v += 0.5*x[d,j])
            x[i,j] = v
        end
    end
    x
end

# The equivalent group regression for altered QP uses (I - A S' M S) Q.
# This postprocessing pass is only needed when deviations are requested.
function fitted_deviations(p,x)
    n,q = length(level_ids(p.base)),size(x,2)
    result = Matrix{Float64}(undef,n,q)
    p.form === :altered || return deviations!(result,p,x)
    a = p.base
    g = a.genotyped
    inherited!(result,p,x)
    correction = zeros(n,q)
    rhs = result[g,:]
    projected = similar(rhs)
    precision_mul!(projected,a.marginal,rhs)
    @inbounds for j in axes(x,2), i in eachindex(g)
        correction[g[i],j] = projected[i,j]
    end
    pedigree_covariance!(correction,a.base)
    @inbounds for j in axes(x,2), i in 1:n
        result[i,j] = x[i,j] - (result[i,j] - correction[i,j])
    end
    @inbounds for j in axes(x,2), i in g
        result[i,j] = x[i,j]
    end
    result
end
