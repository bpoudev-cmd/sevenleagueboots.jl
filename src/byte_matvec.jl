# Experimental matrix-vector products for complete, one-byte calls.
using Base.Cartesian: @nexprs

# Use Markers to validate 0/1/2 calls and compute the exact same centers and
# scales as the regular design. The caller must keep the original bytes intact.
struct ByteDesign <: AbstractMatrix{Float64}
    z::Markers{Matrix{UInt8}}
end
ByteDesign(calls::Matrix{UInt8}; kwargs...) = ByteDesign(Markers(calls; kwargs...))
Base.size(A::ByteDesign) = size(A.z)
decode!(dest, A::ByteDesign, rows, cols) = decode!(dest, A.z, rows, cols)
@inline Base.getindex(A::ByteDesign, i::Int, j::Int) = A.z[i,j]

# Each task owns a row range of the output. Fuse four column updates so
# each load/store of y serves four SNPs, including centering in registers.
function forward_block!(y, z, x, rows)
    d, c, s = z.data, z.centers, z.scales
    m = size(d,2)
    @inbounds for i in rows
        y[i] = 0.0
    end
    @inbounds for base in 1:4:m-3
        @nexprs 4 k -> begin
            j_k = base + k - 1
            center_k = c[j_k]
            w_k = s[j_k] * x[j_k]
        end
        @simd for i in rows
            v = y[i]
            @nexprs 4 k -> v = muladd(Float64(d[i,j_k]) - center_k, w_k, v)
            y[i] = v
        end
    end
    @inbounds for j in m-rem(m,4)+1:m
        w = s[j] * x[j]
        @simd for i in rows
            y[i] = muladd(Float64(d[i,j]) - c[j], w, y[i])
        end
    end
end

# Reuse x[i] across four independent dot products. Block the reduction
# to bound the working set, and apply each marker scale after summation.
function transpose_block!(y, z, x, cols)
    d, c, s = z.data, z.centers, z.scales
    n = size(d,1)
    @inbounds for j in cols
        y[j] = 0.0
    end
    @inbounds for start in 1:16384:n
        rows = start:min(n,start+16383)
        for base in first(cols):4:last(cols)-3
            @nexprs 4 k -> begin
                j_k = base + k - 1
                center_k = c[j_k]
                acc_k = 0.0
            end
            @simd for i in rows
                v = x[i]
                @nexprs 4 k -> acc_k += (Float64(d[i,j_k]) - center_k) * v
            end
            @nexprs 4 k -> y[j_k] += acc_k
        end
        for j in last(cols)-rem(length(cols),4)+1:last(cols)
            acc = 0.0
            @simd for i in rows
                acc += (Float64(d[i,j]) - c[j]) * x[i]
            end
            y[j] += acc
        end
    end
    @inbounds for j in cols
        y[j] *= s[j]
    end
end

# Only this wrapper opts in. Standard Markers and setup retain their usual paths.
tiles(::ByteDesign) = nothing
function zmul!(y::StridedVecOrMat{Float64}, A::ByteDesign,
               x::StridedVecOrMat{Float64}, ::Nothing, trans::Bool)
    n,m = size(A)
    size(x,2) == size(y,2) == 1 || throw(DimensionMismatch("one right-hand side required"))
    (length(y),length(x)) == (trans ? (m,n) : (n,m)) || throw(DimensionMismatch("matvec sizes"))
    z = A.z
    (Base.mightalias(x,y) || Base.mightalias(y,z.centers) || Base.mightalias(y,z.scales) ||
     Base.mightalias(y,z.data)) && throw(ArgumentError("output must not alias inputs"))
    if trans
        Threads.@threads for j in 1:32:m
            transpose_block!(y, z, x, j:min(m,j+31))
        end
    else
        Threads.@threads for i in 1:4096:n
            forward_block!(y, z, x, i:min(n,i+4095))
        end
    end
    return y
end
