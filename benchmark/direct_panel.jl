# Measure only the marker cross-product using one byte per synthetic call.
# No pedigree, real genotypes, dense factor, file I/O or PCG required.
using SevenLeagueBoots, Random, LinearAlgebra, Printf
const SLB = SevenLeagueBoots

struct PanelCalls <: AbstractMatrix{Float64}
    data::Matrix{UInt8}
end
Base.size(c::PanelCalls) = size(c.data)
@inline function Base.getindex(c::PanelCalls,i::Int,j::Int)
    v = @inbounds c.data[i,j]
    v == 0x03 ? NaN : Float64(v)
end

function measure(n=854410,m=46342,b=128,prefix=min(m, max(2048,256*Threads.nthreads())))
    0 < b <= prefix <= m && n > 0 || error("Require n > 0 and 0 < width <= prefix <= markers")
    rng = Xoshiro(332)
    println("Julia threads $(Threads.nthreads()), BLAS threads $(BLAS.get_num_threads())")
    println("Timing a $prefix x $b product across $n synthetic genotypes per marker")
    z = Markers(PanelCalls(rand(rng,UInt8(0):UInt8(3),n,prefix)); frequencies=fill(0.5,prefix))
    weighted = randn(rng,n,b)
    upper = Matrix{Float64}(undef,prefix,b)
    buffers = SLB.factor_tiles(z,b)
    SLB.factor_product!(upper,z,weighted,buffers,0.3)
    times = Float64[]
    for _ in 1:3
        t = @elapsed SLB.factor_product!(upper,z,weighted,buffers,0.3)
        push!(times,t)
        @printf("%.2f s, %.1f GFLOP/s\n", t, 2.0*n*prefix*b/t/1e9)
        flush(stdout)
    end
    f,r = divrem(m,b)
    pairs = b^2 * (f*(f+1) ÷ 2) + r*m
    hours = sort(times)[2]*pairs/(prefix*b)/3600
    @printf("At the median rate, the %d-marker product alone would take %.2f h.\n",m,hours)
    @printf("One hour for that product requires %.1f GFLOP/s.\n",2.0*n*pairs/3600/1e9)
    println("Excludes pedigree work, factorization, input, and solve. Larger prefixes may run at a different rate.")
end
measure(parse.(Int,ARGS)...)
