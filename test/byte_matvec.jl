# Standalone tests for the opt-in benchmark. Run with one and several threads.
module ByteMatvecTests
using Test, SevenLeagueBoots, Random, LinearAlgebra
using SevenLeagueBoots: ByteDesign
const SLB = SevenLeagueBoots

@testset "Complete byte calls, Float64 products" begin
    rng = Xoshiro(42)
    for (n,m) in ((1,1),(3,2),(31,3),(15,4),(4096,32),(4097,35),(16385,69))
        d = rand(rng, 0x00:0x02, n, m)
        saved = copy(d)
        p = 0.05 .+ 0.9 .* rand(rng,m)
        weights = rand(rng,m)
        m > 1 && (weights[1] = 0)
        A = ByteDesign(d; frequencies=p, weights)
        @test A.z.data === d
        @test isnothing(SLB.tiles(A))
        # Explicit floating point matrix only for this small reference.
        scale = sqrt.(weights ./ sum(2 .* p .* (1 .- p) .* weights))
        Z = (d .- transpose(2 .* p)) .* transpose(scale)
        x, u = randn(rng,m), randn(rng,n)
        y, v = fill(NaN,n), fill(NaN,m)
        for rep in 1:2
            @test SLB.zmul!(y,A,x,nothing,false) === y
            @test SLB.zmul!(v,A,u,nothing,true) === v
            @test y ≈ Z*x rtol=1e-12
            @test v ≈ transpose(Z)*u rtol=1e-12
            @test dot(u,y) ≈ dot(v,x) rtol=1e-12 atol=1e-12
        end
        @test d == saved
    end
    @test_throws ArgumentError ByteDesign(UInt8[0 1; 2 3])
    A = ByteDesign(UInt8[0 1; 2 0])
    x = ones(2)
    @test_throws ArgumentError SLB.zmul!(x,A,x,nothing,false)
    @test_throws DimensionMismatch SLB.zmul!(zeros(1),A,x,nothing,true)
    @test_throws DimensionMismatch SLB.zmul!(zeros(2,2),A,ones(2,2),nothing,false)
end

@testset "PCG checked against the original equations" begin
    rng = Xoshiro(332)
    n,m = 4099,131
    calls = rand(rng, 0x00:0x02, n, m)
    p = 0.3 .+ rand(rng,m) .* 0.4
    reference = Markers(calls; frequencies=p)
    fused = ByteDesign(calls; frequencies=p)
    parents = cld(n,4)
    ped = Pedigree([fill(-1,parents); cld.(1:n,4)],fill(-2,n+parents))
    ids = collect(parents+1:parents+n)
    X = ones(2n,1)
    y = randn(rng,2n)
    for method in (:direct, :augmented)
        function model(z)
            H = GTABLUP(z; method, pedigree=ped, genotyped=ids, w=0.3, panel=32)
            Model(y,X,Effect(:animal,H,repeat(ids,2)))
        end
        original = model(reference)
        candidate = model(fused)
        a,b = (solve(M; rtol=1e-8) for M in (original,candidate))
        @test a.converged && b.converged
        rhs0 = rhs(original)
        residual = norm(equations(original)*b.x - rhs0)/norm(rhs0)
        @test residual <= 1e-8
        @test breeding_values(a,:animal) ≈ breeding_values(b,:animal) rtol=1e-7
        @info "Original vs fused" method iterations=(a.iterations,b.iterations) residual
    end
end
end
