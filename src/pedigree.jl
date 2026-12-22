"""A symmetric level precision. Extend nlevels_for, precision_diagonal and precision_mul!."""
abstract type AbstractPrecision end
precision_workspace(::AbstractPrecision, q::Int) = nothing

include("identifiers.jl")

"""Independent levels, specified by count or a vector of external identifiers."""
struct Independent{I} <: AbstractPrecision
    n::Int
    index::I
end
function Independent(n::Integer; unknown=0)
    n > 0 || throw(ArgumentError("positive number of levels required"))
    Independent(Int(n),level_index(nothing,Int(n),unknown))
end
function Independent(ids::AbstractVector; unknown=0)
    isempty(ids) && throw(ArgumentError("empty level IDs"))
    Independent(length(ids),level_index(ids,length(ids),unknown))
end
index_for(a::Independent) = a.index
nlevels_for(a::Independent) = a.n
precision_diagonal(a::Independent) = ones(a.n)
precision_mul!(y,::Independent,x,work) = copyto!(y,x)

struct Pedigree{I,O} <: AbstractPrecision
    sire::Vector{Int}
    dam::Vector{Int}
    invd::Vector{Float64}
    inbreeding::Vector{Float64}
    index::I
    order::O
    groups::Vector{Real}
end
index_for(a::Pedigree) = a.index
nlevels_for(a::Pedigree) = length(a.sire)

# Trace only the ancestors touched by this row of (I-P)^-1. The linked
# list keeps duplicate paths merged before processing a common ancestor.
function trace_f!(i,s,d,invd,links,coeff,rank)
    parent = i
    coeff[i] = 1.0
    aii = 0.0
    while parent != 0
        v = coeff[parent]
        aii += v*v/invd[parent]
        for p in (s[parent],d[parent])
            p <= 0 && continue
            if iszero(coeff[p])
                prev = parent
                while links[prev] != 0 && rank[links[prev]] > rank[p]
                    prev = links[prev]
                end
                links[p] = links[prev]
                links[prev] = p
            end
            coeff[p] += 0.5v
        end
        coeff[parent] = 0.0
        next = links[parent]
        links[parent] = 0
        parent = next
    end
    return max(0.0,aii-1)
end

# Iterative DFS needs no child adjacency lists and handles long chains.
# Preserve the allocation-free traversal order for already sorted pedigrees.
function ancestry_order(s,d,labels)
    n = length(s)
    all(i -> s[i] < i && d[i] < i,1:n) && return Base.OneTo(n)
    state = zeros(UInt8,n) # unseen, visiting, finished
    stack = Int[]
    order = Vector{Int}(undef,n)
    k = 0
    for root in 1:n
        state[root] == 0 || continue
        push!(stack,root)
        while !isempty(stack)
            i = last(stack)
            state[i] = 1
            parent = 0
            for p in (s[i],d[i])
                (p <= 0 || state[p] == 2) && continue
                if state[p] == 1
                    throw(ArgumentError("pedigree cycle from ID $(labels[i]) to parent $(labels[p])"))
                end
                parent = p
                break
            end
            if parent == 0
                state[i] = 2
                k += 1
                order[k] = pop!(stack)
            else
                push!(stack,parent)
            end
        end
    end
    order
end

# Encode a group in a parent slot as a negative compact index. Both
# zero and negative slots are unknown for Mendelian sampling and ancestry.
function parent_rows(idx,parents,context,lookup,labels)
    Base.require_one_based_indexing(parents)
    result = Vector{Int}(undef,length(parents))
    for (i,id) in enumerate(parents)
        if absent_id(id,idx.unknown)
            result[i] = 0
        elseif valid_id(id) && id < 0
            k = get!(lookup,id,length(labels)+1)
            k > length(labels) && push!(labels,id)
            result[i] = -k
        else
            result[i] = row_for(idx,id,context,i,false)
        end
    end
    result
end

function pedigree_parents(idx,sire,dam,groups)
    labels = Real[]
    if !groups
        return map_rows(idx,sire,"sire"),map_rows(idx,dam,"dam"),labels
    end
    any(<(0),idx.labels) && throw(ArgumentError(
        "negative pedigree IDs are reserved for parent groups. Use groups=false for negative animal IDs"))
    lookup = Dict{Real,Int}()
    s = parent_rows(idx,sire,"sire",lookup,labels)
    d = parent_rows(idx,dam,"dam",lookup,labels)
    # Stable label order across permutations of pedigree rows.
    if !issorted(labels;rev=true)
        perm = sortperm(labels;rev=true)
        to = invperm(perm)
        for a in (s,d), i in eachindex(a)
            a[i] < 0 && (a[i] = -to[-a[i]])
        end
        labels = labels[perm]
    end
    return s,d,labels
end

"""
    Pedigree(ids, sire, dam; unknown=0, groups=true, inbreeding=nothing)
    Pedigree(sire, dam; ids=nothing, unknown=0, groups=true, inbreeding=nothing)

Rows may appear in any order. IDs default to 1:n. Negative parent IDs
identify unknown parent groups. The unknown code and missing are ungrouped.
Use unknown=missing to allow animal ID zero. Set groups=false for legacy
negative animal IDs. Inbreeding coefficients use pedigree input order.
"""
Pedigree(ids,sire,dam;kwargs...) = Pedigree(sire,dam;ids,kwargs...)

function Pedigree(sire,dam; ids=nothing, unknown=0, groups=true, inbreeding=nothing)
    sire isa AbstractVector && dam isa AbstractVector || throw(ArgumentError("parent IDs must be vectors"))
    n = length(sire)
    n > 0 && length(dam)==n || throw(DimensionMismatch("pedigree"))
    idx = level_index(ids,n,unknown)
    s,d,labels = pedigree_parents(idx,sire,dam,groups)
    order = ancestry_order(s,d,idx.labels)
    f = isnothing(inbreeding) ? zeros(n) : Vector{Float64}(inbreeding)
    length(f) == n && all(x -> 0 <= x <= 1, f) || throw(ArgumentError("invalid F vector"))
    invd = zeros(n)
    trace = isnothing(inbreeding) && any(i -> s[i]>0 && d[i]>0,order)
    links = trace ? zeros(Int,n) : Int[]
    coeff = trace ? zeros(n) : Float64[]
    rank = trace && !(order isa Base.OneTo) ? invperm(order) : Base.OneTo(n)
    for i in order
        fs = s[i] <= 0 ? -1.0 : f[s[i]]
        fd = d[i] <= 0 ? -1.0 : f[d[i]]
        variance = (2-fs-fd)/4
        variance > 0 || throw(ArgumentError("singular pedigree at ID $(idx.labels[i])"))
        invd[i] = inv(variance)
        if trace && s[i] > 0 && d[i] > 0
            f[i] = trace_f!(i,s,d,invd,links,coeff,rank)
        end
    end
    Pedigree(s,d,invd,f,idx,order,labels)
end

function precision_diagonal(a::Pedigree)
    y = copy(a.invd)
    @inbounds for i in eachindex(y)
        s,d = a.sire[i], a.dam[i]
        h = a.invd[i]/4
        s > 0 && (y[s] += h)
        d > 0 && (y[d] += h)
        d == s > 0 && (y[d] += 2h)
    end
    y
end

# Henderson's product in a single pass, without forming a sparse matrix.
precision_mul!(y,a::Pedigree,x,work) = henderson!(y,a,x,identity)
function henderson!(y,a::Pedigree,x,parent_index)
    fill!(y,0)
    @inbounds for j in axes(x,2), i in eachindex(a.sire)
        s,d = parent_index(a.sire[i]),parent_index(a.dam[i])
        v = x[i,j]
        s > 0 && (v -= 0.5*x[s,j])
        d > 0 && (v -= 0.5*x[d,j])
        v *= a.invd[i]
        y[i,j] += v
        s > 0 && (y[s,j] -= 0.5*v)
        d > 0 && (y[d,j] -= 0.5*v)
    end
    y
end

# Q = inv(A[genotyped,genotyped]). Eliminate only untyped ancestors.
struct Marginal <: AbstractPrecision
    gg::SparseMatrixCSC{Float64,Int}
    cross::SparseMatrixCSC{Float64,Int}
    lower::SparseMatrixCSC{Float64,Int}
end
nlevels_for(a::Marginal) = size(a.gg,1)
precision_diagonal(a::Marginal) = Vector(diag(a.gg)) # upper bound
precision_workspace(a::Marginal,q::Int) = zeros(size(a.cross,1),q)

function marginal(p::Pedigree,g)
    n = nlevels_for(p)
    length(g)==n && issorted(g) && return p
    keep = falses(n)
    keep[g] .= true
    for i in Iterators.reverse(p.order)
        keep[i] || continue
        p.sire[i] > 0 && (keep[p.sire[i]]=true)
        p.dam[i] > 0 && (keep[p.dam[i]]=true)
    end
    keep[g] .= false
    ids = vcat(g,findall(keep))
    k,ng = length(ids),length(g)
    pos = zeros(Int,n)
    pos[ids] = 1:k
    rows,cols,vals = Int[],Int[],Float64[]
    for a in (rows,cols,vals)
        sizehint!(a,3k)
    end
    for (i,id) in enumerate(ids)
        h = sqrt(p.invd[id])
        push!(rows,i); push!(cols,i); push!(vals,h)
        for parent in (p.sire[id],p.dam[id])
            parent <= 0 && continue
            push!(rows,i); push!(cols,pos[parent]); push!(vals,-0.5h)
        end
    end
    B = SparseArrays.sparse!(rows,cols,vals,k,k)
    P = B' * B
    if ng == k
        return Marginal(P,spzeros(0,k),spzeros(0,0))
    end
    u = ng+1:k
    F = cholesky(Symmetric(P[u,u]))
    # CHOLMOD factors P[u[p],u[p]] = L*L'. Store the permutation in P_ug.
    Marginal(P[1:ng,1:ng],P[u[F.p],1:ng],sparse(F.L))
end

# CSC triangular solves with no per-iteration dense RHS allocation.
function schur_solve!(b,L)
    rv,nz = rowvals(L),nonzeros(L)
    @inbounds for col in axes(b,2)
        for j in axes(L,2)
            r = nzrange(L,j)
            v = b[j,col] /= nz[first(r)]
            for k in first(r)+1:last(r)
                b[rv[k],col] -= v*nz[k]
            end
        end
        for j in size(L,2):-1:1
            r = nzrange(L,j)
            v = b[j,col]
            for k in first(r)+1:last(r)
                v -= nz[k]*b[rv[k],col]
            end
            b[j,col] = v/nz[first(r)]
        end
    end
    b
end
function precision_mul!(y,a::Marginal,x,work)
    mul!(y,a.gg,x)
    if !isempty(work)
        mul!(work,a.cross,x)
        schur_solve!(work,a.lower)
        mul!(y,transpose(a.cross),work,-1.0,1.0)
    end
    y
end

function precision_mul!(y::AbstractMatrix,p::AbstractPrecision,x::AbstractMatrix)
    Base.require_one_based_indexing(y,x)
    size(y)==size(x) && size(x,1)==nlevels_for(p) || throw(DimensionMismatch("precision product"))
    Base.mightalias(y,x) && throw(ArgumentError("input and output alias"))
    precision_mul!(y,p,x,precision_workspace(p,size(x,2)))
end
