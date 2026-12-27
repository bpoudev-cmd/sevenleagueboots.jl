struct GTABLUP{P,Q,Z,G,F} <: AbstractPrecision
    base::P
    marginal::Q
    z::Z
    genotyped::G
    w::Float64
    chol::F
end
const AugmentedGTABLUP = GTABLUP{P,Q,Z,G,Nothing} where {P,Q,Z,G}
nanimals_for(a::GTABLUP) = nlevels_for(a.base)
nlevels_for(a::GTABLUP) = nanimals_for(a)
nlevels_for(a::AugmentedGTABLUP) = nanimals_for(a)+size(a.z,2)
marker_coefficients(a::AugmentedGTABLUP,x) = view(x,nanimals_for(a)+1:nlevels_for(a),:)
index_for(a::GTABLUP) = index_for(a.base)
estimate_me(a::GTABLUP;kwargs...) = estimate_me(a.z;kwargs...)

# Keep the decoded tile, the corresponding rows of the weighted panel and
# the partial product close to each worker. Write each result tile once.
factor_tiles(::StridedMatrix{Float64},width) = nothing
function factor_tiles(z,width)
    n,m = size(z)
    cols = min(m,clamp(cld(m,Threads.nthreads()),64,256))
    workers = min(Threads.nthreads(),cld(m,cols))
    decoded = Array{Float64}(undef,min(n,512),cols,workers)
    products = Array{Float64}(undef,cols,width,workers)
    (;decoded,products)
end

function factor_product!(upper,z,weighted,::Nothing,w)
    prefix = view(z,:,1:size(upper,1))
    mul!(upper,transpose(prefix),weighted)
    upper ./= w
end

function factor_product!(upper,z,weighted,buffers,w)
    n = size(z,1)
    m,width = size(upper)
    nr,nc,nt = size(buffers.decoded)
    workers = min(nt,cld(m,nc))
    Threads.@threads for t in 1:workers
        for start in 1+(t-1)*nc:workers*nc:m
            cols = start:min(start+nc-1,m)
            partial = view(buffers.products,1:length(cols),1:width,t)
            for i in 1:nr:n
                rows = i:min(i+nr-1,n)
                tile = view(buffers.decoded,1:length(rows),1:length(cols),t)
                decode!(tile,z,rows,cols)
                mul!(partial,transpose(tile),view(weighted,rows,:),1.0,i==1 ? 0.0 : 1.0)
            end
            view(upper,cols,:) .= partial ./ w
        end
    end
    upper
end

# The panel input is disposable after both sparse products. Reuse it for
# contiguous right-hand sides so each entry of L serves several markers.
function factor_columns!(out,q,x,work)
    if !(q isa Marginal) || size(x,2)<4 || size(work,1)>size(x,1) ||
       nnz(q.lower) <= 8*size(work,1)
        return precision_mul!(out,q,x,work)
    end
    mul!(out,q.gg,x)
    mul!(work,q.cross,x)
    packed = view(reshape(x,size(x,2),size(x,1)),:,1:size(work,1))
    permutedims!(packed,work,(2,1))
    panel_solve!(packed,q.lower)
    permutedims!(work,packed,(2,1))
    mul!(out,transpose(q.cross),work,-1.0,1.0)
end

function panel_solve!(rhs,L)
    rows,values = rowvals(L),nonzeros(L)
    @inbounds for j in axes(L,2)
        entries = nzrange(L,j)
        diag = values[first(entries)]
        @simd for i in axes(rhs,1)
            rhs[i,j] /= diag
        end
        for k in first(entries)+1:last(entries)
            row,v = rows[k],values[k]
            @simd for i in axes(rhs,1)
                rhs[i,row] -= v*rhs[i,j]
            end
        end
    end
    @inbounds for j in reverse(axes(L,2))
        entries = nzrange(L,j)
        for k in first(entries)+1:last(entries)
            row,v = rows[k],values[k]
            @simd for i in axes(rhs,1)
                rhs[i,j] -= v*rhs[i,row]
            end
        end
        diag = values[first(entries)]
        @simd for i in axes(rhs,1)
            rhs[i,j] /= diag
        end
    end
    rhs
end

function factor_pedigree!(out,q,x,work)
    # Each task owns its output columns and corresponding Schur workspace.
    width = size(x,2)
    if size(x,1) < 4096 || width == 1 || q isa Independent
        return precision_mul!(out,q,x,work)
    end
    Threads.nthreads() == 1 && return factor_columns!(out,q,x,work)
    chunk = cld(width,Threads.nthreads())
    Threads.@threads for start in 1:chunk:width
        cols = start:min(start+chunk-1,width)
        scratch = isnothing(work) ? nothing : view(work,:,cols)
        factor_columns!(view(out,:,cols),q,view(x,:,cols),scratch)
    end
    out
end

function report_panel(cb,done,count,pairs,total,width,decode_s,pedigree_s,product_s)
    isnothing(cb) && return
    if applicable(cb,done,count,pairs,total)
        cb(done,count,pairs,total)
    else
        cb(done,count,pairs,total,(;width,decode_s,pedigree_s,product_s))
    end
end

function factor_markers(z,q,w,panel,panel_callback)
    n,m = size(z)
    b = min(panel,m)
    K = Matrix{Float64}(undef,m,m)
    storage = Matrix{Float64}(undef,n,b)
    output = similar(storage)
    scratch = precision_workspace(q,b)
    buffers = factor_tiles(z,b)
    panel_count = cld(m,b)
    full_panels, tail = divrem(m,b)
    # Each panel multiplies its columns by the marker prefix through its end.
    work_total = b^2 * (full_panels * (full_panels+1) ÷ 2) + tail*m
    work_done = 0
    report_panel(panel_callback,0,panel_count,work_done,work_total,0,0.0,0.0,0.0)
    for (done,start) in enumerate(1:b:m)
        cols = start:min(start+b-1,m)
        width = length(cols)
        block = view(storage,:,1:width)
        t0 = time_ns()
        decode!(block,z,1:n,cols)
        all(isfinite,block) || throw(ArgumentError("nonfinite marker design"))
        t1 = time_ns()
        weighted = view(output,:,1:width)
        work = isnothing(scratch) || width == b ? scratch : view(scratch,:,1:width)
        factor_pedigree!(weighted,q,block,work)
        t2 = time_ns()
        prefix = 1:last(cols)
        upper = view(K,prefix,cols)
        factor_product!(upper,z,weighted,buffers,w)
        t3 = time_ns()
        work_done += width*last(cols)
        report_panel(panel_callback,done,panel_count,work_done,work_total,width,
                     (t1-t0)/1e9,(t2-t1)/1e9,(t3-t2)/1e9)
    end
    K[diagind(K)] .+= inv(1-w)
    cholesky!(Symmetric(K,:U))
end

"""
    GTABLUP(z; pedigree=nothing, genotyped=nothing, ids=nothing, unknown=0, w=0.1,
            panel=32, panel_callback=nothing, method=:direct)

Component-wise ssGTABLUP with G = (1-w)ZZ' + w*A_gg. Pass Markers, PC scores,
or another already scaled design. Rows correspond to pedigree IDs in genotyped.
Without a pedigree, all rows are genotyped and the blend is with identity.
Use ids to declare their output order. By default a permutation of 1:n
uses numeric output order and other identifiers use genotype row order.

The optional `panel_callback(done, total, work_done, work_total)` runs before
the first marker panel (with `done=0`) and after each panel of the setup
cross-product. The work counters count marker-column pairs multiplied so far
and in total. The final Cholesky factorization starts after the last callback.
For per-panel timings define a callback requiring a fifth argument, a named
tuple with fields `width`, `decode_s`, `pedigree_s` and `product_s`. Durations
are in seconds and all fields are zero for the initial event.

With `method=:augmented`, keep SNP effects as additional unknowns in the
mixed-model equations. This avoids the dense SNP cross-product and Cholesky
factorization. The statistical model is the same, but the outer solver may
need more iterations. The panel callback is only used with `method=:direct`.
"""
function GTABLUP(z::AbstractMatrix{<:Real}; pedigree::Union{Nothing,Pedigree}=nothing,
                 genotyped=nothing,ids=nothing,unknown=0,w::Real=0.1,panel::Int=32,
                 panel_callback=nothing,method::Symbol=:direct)
    Base.require_one_based_indexing(z)
    ng,m = size(z)
    min(ng,m,panel)>0 || throw(ArgumentError("positive dimensions and panel required"))
    method in (:direct,:augmented) || throw(ArgumentError("choose method=:direct or :augmented"))
    method === :augmented && !isnothing(panel_callback) &&
        throw(ArgumentError("panel_callback requires method=:direct"))
    w = Float64(w)
    0 < w < 1 || throw(ArgumentError("ssGTABLUP requires 0 < w < 1"))
    if !isnothing(genotyped)
        genotyped isa AbstractVector && length(genotyped)==ng ||
            throw(DimensionMismatch("supply one ID per marker row"))
    end
    if isnothing(pedigree)
        if isnothing(ids) && !isnothing(genotyped) &&
           !all(x -> valid_id(x) && isinteger(x) && 1 <= x <= ng,genotyped)
            ids = genotyped
            genotyped = nothing
        end
        p = isnothing(ids) ? Independent(ng;unknown) : Independent(ids;unknown)
        nlevels_for(p)==ng || throw(DimensionMismatch("genomic level IDs"))
    else
        isnothing(ids) || throw(ArgumentError("set level IDs on the pedigree"))
        isequal(unknown,0) || throw(ArgumentError("set the unknown code on the pedigree"))
        p = pedigree
    end
    n = nlevels_for(p)
    g = isnothing(genotyped) ? collect(1:n) :
        map_rows(index_for(p),genotyped,"genotype";allow_absent=false)
    length(g)==ng || throw(DimensionMismatch("supply one ID per marker row"))
    seen = falses(n)
    for id in g
        1 <= id <= n && !seen[id] || throw(ArgumentError("invalid or duplicate genotype ID"))
        seen[id] = true
    end
    q = isnothing(pedigree) ? p : marginal(p,g)
    chol = method === :direct ? factor_markers(z,q,w,panel,panel_callback) : nothing
    GTABLUP(p,q,z,g,w,chol)
end

function animal_precision_diagonal(a::GTABLUP)
    d = precision_diagonal(a.base)
    d[a.genotyped] .+= (inv(a.w)-1) .* precision_diagonal(a.marginal)
    d
end
precision_diagonal(a::GTABLUP) = animal_precision_diagonal(a)

function precision_diagonal(a::AugmentedGTABLUP)
    d = animal_precision_diagonal(a)
    # Approximate the marker preconditioner with diag(A_gg^-1).
    weights = precision_diagonal(a.marginal) ./ a.w
    prior = inv(1-a.w)
    markers = Vector{Float64}(undef,size(a.z,2))
    Threads.@threads for j in eachindex(markers)
        value = prior
        @inbounds @simd for i in eachindex(weights)
            value += weights[i]*abs2(Float64(a.z[i,j]))
        end
        markers[j] = value
    end
    vcat(d,markers)
end

function precision_workspace(a::GTABLUP,k::Int)
    n,m = size(a.z)
    (; u=zeros(n,k), qu=zeros(n,k), coeff=zeros(m,k), scratch=precision_workspace(a.marginal,k),
       buffers=tiles(a.z))
end

function backsolve!(a,x,t)
    g = a.genotyped
    @inbounds for j in axes(x,2), i in eachindex(g)
        t.u[i,j] = x[g[i],j]
    end
    precision_mul!(t.qu,a.marginal,t.u,t.scratch)
    zmul!(t.coeff,a.z,t.qu,t.buffers,true)
    ldiv!(a.chol,t.coeff)
    rmul!(t.coeff,inv(a.w))
end

# scale=1 applies G^-1 alone. scale=1-w combines G^-1 and -inv(A_gg).
function genomic_update!(y,a::GTABLUP,x,t,scale)
    backsolve!(a,x,t)
    zmul!(t.u,a.z,t.coeff,t.buffers,false)
    # Fuse the scalar terms before the second marginal precision product.
    @inbounds for j in axes(x,2), i in eachindex(a.genotyped)
        t.u[i,j] = (scale*x[a.genotyped[i],j]-t.u[i,j])/a.w
    end
    precision_mul!(t.qu,a.marginal,t.u,t.scratch)
    @inbounds for j in axes(x,2), i in eachindex(a.genotyped)
        y[a.genotyped[i],j] += t.qu[i,j]
    end
    y
end

function augmented_update!(y,a::AugmentedGTABLUP,x,t;subtract_marginal)
    animals = view(x,1:nanimals_for(a),:)
    markers = marker_coefficients(a,x)
    result = marker_coefficients(a,y)
    g = a.genotyped
    zmul!(t.u,a.z,markers,t.buffers,false)
    @inbounds for j in axes(animals,2), i in eachindex(g)
        t.u[i,j] = animals[g[i],j]-t.u[i,j]
    end
    precision_mul!(t.qu,a.marginal,t.u,t.scratch)
    zmul!(result,a.z,t.qu,t.buffers,true)
    @. result = markers/(1-a.w)-result/a.w
    @inbounds for j in axes(animals,2), i in eachindex(g)
        y[g[i],j] += t.qu[i,j]/a.w
    end
    if subtract_marginal
        @inbounds for j in axes(animals,2), i in eachindex(g)
            t.u[i,j] = animals[g[i],j]
        end
        precision_mul!(t.qu,a.marginal,t.u,t.scratch)
        @inbounds for j in axes(animals,2), i in eachindex(g)
            y[g[i],j] -= t.qu[i,j]
        end
    end
    y
end

function precision_mul!(y,a::GTABLUP,x,t)
    precision_mul!(y,a.base,x,nothing)
    genomic_update!(y,a,x,t,1-a.w)
end

function precision_mul!(y,a::AugmentedGTABLUP,x,t)
    animals = 1:nanimals_for(a)
    precision_mul!(view(y,animals,:),a.base,view(x,animals,:),nothing)
    augmented_update!(y,a,x,t;subtract_marginal=true)
end

marker_effects(::AugmentedGTABLUP,::AbstractMatrix) =
    throw(ArgumentError("use marker_effects(fit, name) for an augmented GTABLUP fit"))

"""Posterior effects on the columns of the scaled design, one column per genetic coefficient."""
function marker_effects(a::GTABLUP,u::AbstractMatrix)
    Base.require_one_based_indexing(u)
    size(u,1)==nlevels_for(a) || throw(DimensionMismatch("breeding values"))
    t = precision_workspace(a,size(u,2))
    backsolve!(a,u,t)
end
