# Opt-in experiment for complete, one-byte dosages and one right-hand side.
# Run from the repository root with OPENBLAS_NUM_THREADS=1 julia --threads=8 \
#     --project=. benchmark/byte_matvec.jl [animals markers repetitions]
# Use --solve instead of dimensions for a small synthetic direct-PCG comparison.
using Printf
if abspath(PROGRAM_FILE) == @__FILE__
    # Use the actual temperament input wrapper for the tiled BLAS baseline.
    include(joinpath(@__DIR__, "..", "examples", "temperament_mix99.jl"))
    using Random
    const SLB = SevenLeagueBoots

    # Alternate which implementation goes first to reduce ordering bias.
    function medians(tiled, fused, repetitions)
        a, b = zeros(repetitions), zeros(repetitions)
        for k in 1:repetitions
            if isodd(k)
                a[k] = @elapsed tiled()
                b[k] = @elapsed fused()
            else
                b[k] = @elapsed fused()
                a[k] = @elapsed tiled()
            end
        end
        mid = cld(repetitions,2)
        return sort!(a)[mid], sort!(b)[mid]
    end

    function measure_product(A, B, x, trans, repetitions)
        n,m = size(A)
        ref, trial = zeros(trans ? m : n, 1), zeros(trans ? m : n, 1)
        workspace = SLB.tiles(A)
        tiled() = SLB.zmul!(ref, A, x, workspace, trans)
        fused() = SLB.zmul!(trial, B, x, nothing, trans)
        tiled()
        fused()
        err = norm(ref - trial) / norm(ref)
        @assert err <= 1e-11
        old, new = medians(tiled, fused, repetitions)
        @printf("%-4s  %9.3f ms tiled  %9.3f ms fused  %5.2fx  %5.2f GB/s  relative error %.3e\n",
                trans ? "Z'x" : "Zx", 1000 * old, 1000 * new, old/new, n*m/new/1e9, err)
        return old, new
    end

    function compare(n=854410, m=1024, repetitions=7)
        n > 0 && m > 0 && repetitions >= 3 && isodd(repetitions) ||
            error("Expected positive dimensions and an odd repetition count >= 3")
        rng = Xoshiro(332)
        calls = rand(rng, 0x00:0x02, n, m)
        frequencies = 0.1 .+ 0.8 .* rand(rng, m)
        A = Markers(TemperamentDosages(calls); frequencies)
        B = SLB.ByteDesign(calls; frequencies)
        println("Julia $VERSION, $(Sys.cpu_info()[1].model), $(Threads.nthreads()) Julia threads, ",
                "$(BLAS.get_num_threads()) BLAS threads, $(BLAS.get_config())")
        println("$n animals × $m markers, median of $repetitions after warm-up, one Float64 RHS")
        a,b = measure_product(A, B, randn(rng,m,1), false, repetitions)
        c,d = measure_product(A, B, randn(rng,n,1), true, repetitions)
        @printf("Sum of medians: %.2fx, process peak RSS %.1f MiB\n", (a+c)/(b+d), Sys.maxrss()/2^20)
    end

    function compare_solve()
        rng = Xoshiro(332)
        n,m = 131073,1024
        calls = rand(rng, 0x00:0x02, n, m)
        frequencies = 0.3 .+ rand(rng,m) .* 0.4
        A = Markers(TemperamentDosages(calls); frequencies)
        B = SLB.ByteDesign(calls; frequencies)
        parents = cld(n,4)
        ped = Pedigree([fill(-1,parents); cld.(1:n,4)], fill(-2,n+parents))
        ids = collect(parents+1:parents+n)
        X,y = ones(2n,1), randn(rng,2n)
        # Both solves use exactly the same pedigree, marker scaling and factor.
        H = GTABLUP(A; pedigree=ped, genotyped=ids, w=0.3, panel=128)
        H2 = GTABLUP(H.base, H.marginal, B, H.genotyped, H.w, H.chol)
        model(h) = Model(y, X, Effect(:animal,h,repeat(ids,2)))
        original, candidate = model(H), model(H2)
        tiled() = solve(original; rtol=1e-8)
        fused() = solve(candidate; rtol=1e-8)
        a,b = tiled(), fused()
        @assert a.converged && b.converged
        r = rhs(original)
        residual = norm(equations(original)*b.x - r) / norm(r)
        @assert residual <= 1e-8
        difference = norm(a.x-b.x) / norm(a.x)
        println("Direct PCG, $n animals × $m markers, $(Threads.nthreads()) Julia threads, ",
                "$(BLAS.get_num_threads()) BLAS threads, shared factor, median of 3 after warm-up")
        println("Iterations: $(a.iterations) tiled, $(b.iterations) fused")
        @printf("Original-equation residual %.3e, relative solution difference %.3e\n", residual, difference)
        old, new = medians(tiled, fused, 3)
        @printf("Solve only: %.3f s tiled, %.3f s fused, %.2fx\n", old, new, old/new)
    end

    ARGS == ["--solve"] ? compare_solve() : compare(parse.(Int,ARGS)...)
end
