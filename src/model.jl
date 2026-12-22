struct Effect{P<:AbstractPrecision,I,B,Z,L}
    name::Symbol
    precision::P
    ids::I
    basis::B
    cinv::Matrix{Float64}
    markers::Z
    index::L
end
level_ids(e::Effect) = e.index.labels
group_ids(e::Effect) = group_ids(e.precision)

"""
    Effect(name, precision, ids; basis=nothing, covariance=1.0,
           qp=:altered, group_effect=:random, group_variance_ratio=1.0,
           group_reference=:auto)

One row per scalar observation. ids may be a vector or an nobs by q matrix
(different level for each coefficient). Use external level IDs, with missing
or the configured unknown code for no incidence. The optional
basis has q columns, e.g. trait indicators or time polynomials. covariance
is the q by q covariance among coefficients for a level with relationship 1.
Random groups have independent covariance blocks group_variance_ratio * covariance.
Altered QP transforms both pedigree terms and leaves the genomic term unchanged.
Select qp=:full, group_effect=:fixed to reproduce the v0.3 group model.
A numeric group_reference pins a fixed group to zero.
"""
function Effect(name::Symbol,p::AbstractPrecision,ids::Union{AbstractVector,AbstractMatrix};
                basis=nothing,covariance=1.0,group_reference=:auto,qp::Symbol=:altered,
                group_effect::Symbol=:random,group_variance_ratio::Real=1.0)
    Base.require_one_based_indexing(ids)
    n = size(ids,1)
    q = isnothing(basis) ? size(ids,2) : size(basis,2)
    if !isnothing(basis)
        Base.require_one_based_indexing(basis)
        basis isa AbstractMatrix{<:Real} && size(basis,1)==n && finite_entries(basis) ||
            throw(ArgumentError("invalid effect basis"))
    end
    q > 0 && (ids isa AbstractVector || size(ids,2)==q) || throw(DimensionMismatch("effect IDs"))
    idx = index_for(p)
    p = grouped_precision(p,group_reference,qp,group_effect,group_variance_ratio)
    rows = effect_rows(p,idx,ids)
    C = covariance isa Real ? Matrix{Float64}(covariance*I,q,q) : Matrix{Float64}(covariance)
    size(C)==(q,q) && all(isfinite,C) && issymmetric(C) || throw(ArgumentError("invalid covariance"))
    Effect(name,p,rows,basis,inv(cholesky(Symmetric(C))),nothing,idx)
end
"""
    MarkerEffect(name, z, ids; genotyped=nothing, unknown=0, basis=nothing, covariance=1.0)

Unblended genomic model, u=Zb with independent rows of b. Supply genotyped in
marker row order to label animals. Solve in marker space even when ZZ' is singular.
"""
function MarkerEffect(name::Symbol,z::AbstractMatrix{<:Real},ids;genotyped=nothing,unknown=0,kwargs...)
    Base.require_one_based_indexing(z)
    n,m = size(z)
    animals = isnothing(genotyped) ? Independent(n;unknown) : Independent(genotyped;unknown)
    nlevels_for(animals) == n || throw(DimensionMismatch("genotyped IDs"))
    e = Effect(name,animals,ids;kwargs...)
    Effect(name,Independent(m),e.ids,e.basis,e.cinv,z,e.index)
end

function design_workspace(e)
    isnothing(e.markers) && return nothing
    (zeros(size(e.markers,1),ncoeff(e)),tiles(e.markers))
end
ncoeff(e) = size(e.cinv,1)
npar(e) = nlevels_for(e.precision)*ncoeff(e)
@inline level(ids::AbstractVector,i,j) = @inbounds ids[i]
@inline level(ids::AbstractMatrix,i,j) = @inbounds ids[i,j]
@inline loading(::Nothing,i,j) = 1.0
@inline loading(b,i,j) = @inbounds b[i,j]

# With full group coverage the group means add to an intercept for each
# coefficient. Only impose automatic constraints when those columns are
# demonstrably present in X. More complex aliasing requires an explicit choice.
function resolve_groups(e,X)
    p = e.precision
    p isa QP && p.reference == -1 || return e
    ped = pedigree_of(p.base)
    complete = size(X,2) > 0 && !any(iszero,ped.sire) && !any(iszero,ped.dam)
    reference = 0
    rows = e.ids
    if complete
        covered = 0
        for j in 1:ncoeff(e)
            incidence(i) = level(e.ids,i,j)==0 ? 0.0 : loading(e.basis,i,j)
            # Probe a nonzero row first to skip unrelated sparse fixed columns.
            pivot = findfirst(i -> !iszero(incidence(i)),axes(X,1))
            isnothing(pivot) && throw(ArgumentError("no records for group coefficient $j of $(e.name)"))
            for k in axes(X,2)
                X[pivot,k] == incidence(pivot) || continue
                if all(i -> X[i,k] == incidence(i),axes(X,1))
                    covered += 1
                    break
                end
            end
        end
        if covered == ncoeff(e)
            reference = 1
            n = nlevels_for(p.base)
            if any(>(n),rows)
                rows = map(h -> h <= n ? h : (h == n+1 ? 0 : h-1),rows)
            end
        elseif covered > 0
            throw(ArgumentError("partially confounded group means for $(e.name). Specify group_reference or split the effect"))
        end
    end
    Effect(e.name,QP(p.base,reference,p.form,p.prior),rows,e.basis,e.cinv,e.markers,e.index)
end

struct Model{X,E,R}
    y::Vector{Float64}
    X::X
    effects::E
    residual::R
    ranges::Vector{UnitRange{Int}}
    dim::Int
end

finite_entries(x) = all(isfinite,x)
finite_entries(x::SparseMatrixCSC) = all(isfinite,nonzeros(x))
finite_entries(x::Diagonal) = all(isfinite,x.diag)

"""
    Model(y, X, effects...; residual_precision=1.0)

Stack observations in long form. X can be sparse. Supply a positive scalar,
vector of precisions, or symmetric positive definite precision matrix.
Use a full-column-rank fixed design and omit missing phenotype rows.
"""
function Model(y::AbstractVector,X::AbstractMatrix{<:Real},effects::Effect...;residual_precision=1.0)
    Base.require_one_based_indexing(y,X)
    n = length(y)
    n > 0 && size(X,1)==n || throw(DimensionMismatch("observations"))
    all(isfinite,y) && finite_entries(X) || throw(ArgumentError("nonfinite data"))
    length(unique(e.name for e in effects))==length(effects) || throw(ArgumentError("duplicate effect names"))
    all(e -> size(e.ids,1)==n,effects) || throw(DimensionMismatch("effect rows"))
    effects = map(e -> resolve_groups(e,X),effects)
    offset = size(X,2)
    ranges = UnitRange{Int}[]
    for e in effects
        push!(ranges,offset+1:offset+npar(e))
        offset += npar(e)
    end
    offset > 0 || throw(ArgumentError("empty model"))
    r = residual_precision
    if r isa Real
        isfinite(r) && r>0 || throw(ArgumentError("invalid residual precision"))
        r = Float64(r)
    else
        Base.require_one_based_indexing(r)
        r isa AbstractVector && (r=Diagonal(Vector{Float64}(r)))
        r isa AbstractMatrix{<:Real} && size(r)==(n,n) || throw(DimensionMismatch("residual precision"))
        finite_entries(r) && issymmetric(r) && all(>(0),diag(r)) ||
            throw(ArgumentError("expected symmetric positive definite residual precision"))
    end
    Model(Vector{Float64}(y),X,effects,r,ranges,offset)
end

function coefficients(x,m,k)
    reshape(view(x,m.ranges[k]),nlevels_for(m.effects[k].precision),:)
end

function project!(y,e,coeff,work)
    u = isnothing(work) ? coeff : zmul!(work[1],e.markers,coeff,work[2],false)
    @inbounds for j in axes(u,2), i in eachindex(y)
        id = level(e.ids,i,j)
        if id != 0
            y[i] += loading(e.basis,i,j)*u[id,j]
        end
    end
end
function accumulate!(coeff,e,y,work,tmp)
    u = isnothing(work) ? coeff : fill!(work[1],0)
    @inbounds for j in axes(u,2), i in eachindex(y)
        id = level(e.ids,i,j)
        if id != 0
            u[id,j] += loading(e.basis,i,j)*y[i]
        end
    end
    if !isnothing(work)
        zmul!(tmp,e.markers,u,work[2],true)
        coeff .+= tmp
    end
end

weight!(out,r::Float64,v) = (@. out = r*v)
weight!(out,r,v) = mul!(out,r,v)

function rhs(m::Model)
    weighted = weight!(similar(m.y),m.residual,m.y)
    b = zeros(m.dim)
    mul!(view(b,1:size(m.X,2)),transpose(m.X),weighted)
    for (k,e) in pairs(m.effects)
        u = coefficients(b,m,k)
        accumulate!(u,e,weighted,design_workspace(e),isnothing(e.markers) ? nothing : similar(u))
    end
    b
end

struct Equations{M,W}
    model::M
    fitted::Vector{Float64}
    weighted::Vector{Float64}
    work::W
end

"""Reusable linear operator for the mixed-model equations. One workspace per concurrent solve."""
function equations(m::Model)
    work = map(m.effects) do e
        q = ncoeff(e)
        tmp = q==1 && isnothing(e.markers) ? nothing : zeros(nlevels_for(e.precision),q)
        (tmp,precision_workspace(e.precision,q),design_workspace(e))
    end
    Equations(m,similar(m.y),similar(m.y),work)
end
Base.size(a::Equations) = (a.model.dim,a.model.dim)
Base.size(a::Equations,i::Int) = i in (1,2) ? a.model.dim : 1
Base.eltype(::Equations) = Float64
LinearAlgebra.issymmetric(::Equations) = true
Base.:*(a::Equations,x::AbstractVector) = mul!(zeros(size(a,1)),a,x)

function penalize!(y,e,x,work)
    tmp,scratch,_ = work
    if isnothing(tmp)
        precision_mul!(y,e.precision,x,scratch)
        rmul!(y,e.cinv[1,1])
    else
        precision_mul!(tmp,e.precision,x,scratch)
        mul!(y,tmp,e.cinv)
    end
end

function LinearAlgebra.mul!(out::AbstractVector,a::Equations,x::AbstractVector)
    m = a.model
    Base.require_one_based_indexing(out,x)
    length(out)==length(x)==m.dim || throw(DimensionMismatch("equation vector"))
    Base.mightalias(out,x) && throw(ArgumentError("input and output alias"))
    fixed = 1:size(m.X,2)
    mul!(a.fitted,m.X,view(x,fixed))
    for (k,e) in pairs(m.effects)
        project!(a.fitted,e,coefficients(x,m,k),a.work[k][3])
    end
    weight!(a.weighted,m.residual,a.fitted)
    mul!(view(out,fixed),transpose(m.X),a.weighted)
    for (k,e) in pairs(m.effects)
        y = coefficients(out,m,k)
        penalize!(y,e,coefficients(x,m,k),a.work[k])
        accumulate!(y,e,a.weighted,a.work[k][3],a.work[k][1])
    end
    out
end
