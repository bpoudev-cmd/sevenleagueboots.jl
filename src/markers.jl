# The two-bit PLINK code counts copies of the second BIM allele.
struct Bed <: AbstractMatrix{Float64}
    bytes::Matrix{UInt8}
    n::Int
end
Base.size(b::Bed) = (b.n, size(b.bytes, 2))
@inline function Base.getindex(b::Bed, i::Int, j::Int)
    @boundscheck checkbounds(b, i, j)
    byte = @inbounds b.bytes[1 + ((i-1) >> 2), j]
    code = (byte >> (2*((i-1) & 3))) & 0x03
    return @inbounds (0.0, NaN, 1.0, 2.0)[Int(code)+1]
end

"""Map a SNP-major PLINK 1 BED file and return centered, scaled Markers."""
function plink(path::AbstractString, n::Int, m::Int; kwargs...)
    n > 0 && m > 0 || throw(ArgumentError("positive dimensions required"))
    stride = cld(n, 4)
    filesize(path) == 3 + stride*m || throw(DimensionMismatch("BED length"))
    data = open(path, "r") do io
        read(io, 3) == UInt8[0x6c, 0x1b, 0x01] || throw(ArgumentError("expected SNP-major BED"))
        Mmap.mmap(io, Matrix{UInt8}, (stride,m), 3)
    end
    Markers(Bed(data, n); kwargs...)
end

struct Markers{D<:AbstractMatrix} <: AbstractMatrix{Float64}
    data::D
    centers::Vector{Float64}
    scales::Vector{Float64}
end
Base.size(z::Markers) = size(z.data)
@inline dosage(x) = ismissing(x) ? NaN : Float64(x)
@inline function Base.getindex(z::Markers, i::Int, j::Int)
    @boundscheck checkbounds(z,i,j)
    @inbounds begin
        x = dosage(z.data[i,j])
        return isnan(x) ? 0.0 : (x-z.centers[j])*z.scales[j]
    end
end

"""
    Markers(dosages; frequencies=nothing, weights=ones(m))

Animals by markers, 0..2 copies of the counted allele. Missing or NaN calls
are imputed with 2p. Scale each centered column by sqrt(weight / sum(2pq*weight)).
Weights are relative variances. Keep the underlying array unchanged after construction.
"""
function Markers(data::AbstractMatrix; frequencies=nothing, weights=ones(size(data,2)))
    Base.require_one_based_indexing(data, weights)
    n,m = size(data)
    min(n,m) > 0 || throw(ArgumentError("empty dosages"))
    w = Vector{Float64}(weights)
    length(w) == m || throw(DimensionMismatch("marker weights"))
    all(x -> isfinite(x) && x >= 0, w) || throw(ArgumentError("invalid marker weight"))
    p = isnothing(frequencies) ? zeros(m) : Vector{Float64}(frequencies)
    length(p) == m || throw(DimensionMismatch("allele frequencies"))
    # Validate raw calls even when reference frequencies are supplied.
    bad = zeros(UInt8,m)
    Threads.@threads for j in 1:m
        s = 0.0
        count = 0
        @inbounds for i in 1:n
            x = dosage(data[i,j])
            if !isnan(x)
                0 <= x <= 2 || (bad[j] = 1)
                s += x
                count += 1
            end
        end
        if isnothing(frequencies)
            count == 0 && (bad[j] = 1)
            p[j] = s/(2count)
        end
    end
    any(!iszero, bad) && throw(ArgumentError("invalid dosage or entirely missing marker without frequency"))
    all(x -> 0 <= x <= 1, p) || throw(ArgumentError("invalid frequency"))
    d = sum(2*p[j]*(1-p[j])*w[j] for j in 1:m)
    isfinite(d) && d > 0 || throw(ArgumentError("zero or invalid marker variance"))
    return Markers(data, 2 .* p, sqrt.(w ./ d))
end

function decode!(dest, z, rows, cols)
    @inbounds for (k,j) in enumerate(cols)
        @simd for i in eachindex(rows)
            dest[i,k] = z[rows[i],j]
        end
    end
    dest
end

function decode!(dest, z::Markers, rows, cols)
    @inbounds for (k,j) in enumerate(cols)
        center, scale = z.centers[j], z.scales[j]
        @simd for i in eachindex(rows)
            x = dosage(z.data[rows[i],j])
            dest[i,k] = isnan(x) ? 0.0 : (x-center)*scale
        end
    end
    dest
end

# Output tiles are owned by tasks, never indexed by threadid(), so migration is safe.
# Float64 dense scores can go straight to BLAS, also when file-backed.
tiles(z::StridedMatrix{Float64}) = nothing
function tiles(z)
    n,m = size(z)
    workers = min(Threads.nthreads(), max(cld(n,4096), cld(m,64)))
    return Array{Float64}(undef, min(n,4096), min(m,64), workers)
end
function zmul!(y,z,x,::Nothing,trans)
    if trans
        mul!(y,transpose(view(z,:,1:size(y,1))),x)
    else
        mul!(y,z,x)
    end
end
function zmul!(y,z,x,buffers,trans)
    n = size(z,1)
    m = trans ? size(y,1) : size(z,2)
    nr,nc,nt = size(buffers)
    outer,inner = trans ? (cld(m,nc),cld(n,nr)) : (cld(n,nr),cld(m,nc))
    tasks = min(nt,outer)
    Threads.@threads for t in 1:tasks
        for a in t:tasks:outer
            for b in 1:inner
                ir,jc = trans ? (b,a) : (a,b)
                rows = (ir-1)*nr+1:min(ir*nr,n)
                cols = (jc-1)*nc+1:min(jc*nc,m)
                buf = view(buffers,1:length(rows),1:length(cols),t)
                decode!(buf,z,rows,cols)
                beta = b == 1 ? 0.0 : 1.0
                if trans
                    mul!(view(y,cols,:),transpose(buf),view(x,rows,:),1.0,beta)
                else
                    mul!(view(y,rows,:),buf,view(x,cols,:),1.0,beta)
                end
            end
        end
    end
    return y
end

# Apply Z'Z without storing Z, Z'Z, or an n by sketch-width work array.
function gram_action!(out,z,v,buf,tmp)
    n,m = size(z)
    fill!(out,0)
    total = 0.0
    for start in 1:size(buf,1):n
        rows = start:min(n,start+size(buf,1)-1)
        block = view(buf,1:length(rows),:)
        decode!(block,z,rows,1:m)
        total += sum(abs2,block)
        product = view(tmp,1:length(rows),:)
        mul!(product,block,v)
        mul!(out,transpose(block),product,1.0,1.0)
    end
    total
end

"""
    marker_pca(z, rank; oversample=12, power=1, rng=..., blockrows=..., scores=nothing)

Randomized right subspace iteration on the already centered and scaled design.
Returns scores Z*V, loadings V, projected eigenvalues and retained trace fraction.
Supply a writable n by rank Float32/Float64 matrix (including mmap) for scores.
"""
function marker_pca(z::AbstractMatrix, rank::Int; oversample::Int=12, power::Int=1,
                    rng=Random.Xoshiro(42), blockrows::Int=clamp(2^23 ÷ max(1,size(z,2)),1,4096),
                    scores=nothing)
    Base.require_one_based_indexing(z)
    n,m = size(z)
    1 <= rank <= min(n,m) || throw(ArgumentError("invalid rank"))
    min(power,oversample) >= 0 && blockrows > 0 || throw(ArgumentError("invalid PCA settings"))
    l = min(rank+oversample,n,m)
    if isnothing(scores)
        scores = Matrix{Float64}(undef,n,rank)
    end
    Base.require_one_based_indexing(scores)
    size(scores) == (n,rank) && eltype(scores) in (Float32,Float64) ||
        throw(ArgumentError("scores must be an n by rank floating-point matrix"))
    (Base.mightalias(scores,z) || (z isa Markers && Base.mightalias(scores,z.data))) &&
        throw(ArgumentError("scores alias input"))
    buf = Matrix{Float64}(undef,min(n,blockrows),m)
    tmp = similar(buf,size(buf,1),l)
    V = randn(rng,m,l)
    W = similar(V)
    for _ in 1:power+1
        gram_action!(W,z,V,buf,tmp)
        # Thin Q only. In particular never materialize an m by m orthogonal matrix.
        F = qr!(W)
        fill!(V,0)
        V[diagind(V)] .= 1
        lmul!(F.Q,V)
    end
    total = gram_action!(W,z,V,buf,tmp)
    isfinite(total) && total > 0 || throw(ArgumentError("empty or nonfinite marker signal"))
    eig = eigen(Symmetric(V' * W))
    idx = l:-1:l-rank+1
    loadings = V * eig.vectors[:,idx]
    vals = max.(eig.values[idx],0)
    for start in 1:size(buf,1):n
        rows = start:min(n,start+size(buf,1)-1)
        block = view(buf,1:length(rows),:)
        decode!(block,z,rows,1:m)
        out = view(tmp,1:length(rows),1:rank)
        mul!(out,block,loadings)
        copyto!(view(scores,rows,:),out)
    end
    return (;scores,loadings,eigenvalues=vals,explained=clamp(sum(vals)/total,0.0,1.0))
end

"""
    estimate_me(z; threshold=0.98, blocksize=...)
    estimate_me(H::GTABLUP; kwargs...)

Estimate the number of independent chromosome segments as the smallest
number of leading eigenvalues explaining at least `threshold` of the trace
of Z*Z'. Supply a centered, scaled marker design like `Markers(dosages)`
or `plink(...)`. For GTABLUP only its original marker design is used.

The exact calculation stores a dense square matrix of order min(size(z)...).
The longer dimension is decoded in blocks of at most `blocksize`. For large
panels, pass a representative sample of animals or reuse a previous estimate.
"""
function estimate_me(z::AbstractMatrix{<:Real}; threshold::Real=0.98,
                     blocksize::Int=clamp(2^23 ÷ max(1,min(size(z)...)),1,4096))
    Base.require_one_based_indexing(z)
    n,m = size(z)
    0 < threshold <= 1 || throw(ArgumentError("threshold must be in (0, 1]"))
    min(n,m,blocksize)>0 || throw(ArgumentError("positive marker dimensions and blocksize required"))

    # ZZ' and Z'Z share their nonzero spectrum. Stream the longer axis so
    # compact and memory-mapped designs never need a full Float64 copy.
    d = min(n,m)
    gram = zeros(d,d)
    width = min(blocksize,max(n,m))
    panel = n>=m ? Matrix{Float64}(undef,width,m) : Matrix{Float64}(undef,n,width)
    for start in 1:blocksize:max(n,m)
        range = start:min(start+blocksize-1,max(n,m))
        rows,cols = n>=m ? (range,1:m) : (1:n,range)
        block = view(panel,1:length(rows),1:length(cols))
        decode!(block,z,rows,cols)
        BLAS.syrk!('U',n>=m ? 'T' : 'N',1.0,block,1.0,gram)
    end
    all(isfinite,gram) || throw(ArgumentError("nonfinite genomic relationship matrix"))
    values = eigvals!(Symmetric(gram,:U))
    # Roundoff may put null eigenvalues just below zero.
    values .= max.(values,0.0)
    total = sum(values)
    isfinite(total) && total>0 || throw(ArgumentError("zero or invalid marker variation"))
    target = threshold*total
    explained = 0.0
    for (k,v) in enumerate(Iterators.reverse(values))
        explained += v
        explained >= target - 8eps(total) && return k
    end
    d
end
