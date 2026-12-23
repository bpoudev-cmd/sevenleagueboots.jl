# Run in a fresh Julia process. The sampling buffer is process-wide.
module SLBProfile

using Profile, Random
include(joinpath(@__DIR__, "..", "examples", "temperament_mix99.jl"))

# Attribute each sampled stack once, to its innermost project frame. This
# charges library work (e.g. BLAS) to the Julia call site that requested it.
function hotspots(io, data, frames)
    sites = Dict{String,Int}()
    stacks = 0
    matched = false
    for ip in data
        if iszero(ip)
            stacks += 1
            matched = false
        elseif !matched && haskey(frames, ip)
            site = frames[ip]
            sites[site] = get(sites, site, 0) + 1
            matched = true
        end
    end
    hits = sum(values(sites))
    println(io, "  project stacks $hits / $stacks", hits < 30 ? " (few samples)" : "")
    for (site, n) in first(sort!(collect(sites); by=p -> (-last(p), first(p))), 12)
        @printf(io, "  %6d %5.1f%%  %s\n", n, 100n/hits, site)
    end
end

function sample_report(io)
    data, lookup = Profile.retrieve(include_meta=false)
    Profile.is_buffer_full() && println(io, "  WARNING: buffer full; samples cover only the start")
    frames = Dict{UInt,String}()
    source = joinpath(pkgdir(SevenLeagueBoots), "src")
    example = joinpath(pkgdir(SevenLeagueBoots), "examples", "temperament_mix99.jl")
    for (ip, trace) in lookup
        for frame in trace
            path = String(frame.file)
            if dirname(path) == source || path == example
                frames[ip] = "$(basename(path)):$(frame.line) $(frame.func)"
                break
            end
        end
    end
    hotspots(io, data, frames)
end

Base.@kwdef mutable struct Run
    warm::Bool = false
    io::IO = IOBuffer()
    sample::Bool = false
    panels::Int = 0
    pairs::Int = 0
    decode::Float64 = 0
    pedigree::Float64 = 0
    product::Float64 = 0
    first_panel::UInt64 = 0
    last_panel::UInt64 = 0
end

function observer(run)
    return function (done, total, pairs, _, stats)
        done == 0 && (run.first_panel = time_ns())
        run.panels = done
        run.pairs = pairs
        run.decode += stats.decode_s
        run.pedigree += stats.pedigree_s
        run.product += stats.product_s
        done == total && (run.last_panel = time_ns())
    end
end

function (run::Run)(name, f::F, args...; kwargs...) where F
    run.warm && return f(args...; kwargs...)
    io = run.io
    # A native fault cannot be caught in Julia. Leave a stage boundary on disk
    # before starting the timer, and save timings before decoding any stacks.
    println(io, "\nStarting ", name)
    flush(io)
    run.sample && Profile.clear()
    started = time_ns()
    result = if run.sample
        Profile.@profile @timed f(args...; kwargs...)
    else
        @timed f(args...; kwargs...)
    end
    finished = time_ns()
    @printf(io, "%s  wall=%.6f s  allocated=%.3f MiB  GC=%.6f s\n",
            name, result.time, result.bytes/2^20, result.gctime)
    if name === :solve && result.value.iterations > 0
        @printf(io, "  %.6f s/iteration (including solver setup)\n", result.time/result.value.iterations)
    elseif name === :setup
        n,m = size(first(args))
        println(io, "  genotyped=$n markers=$m pedigree_levels=$(nlevels_for(result.value.base))")
        if run.panels > 0
            rate = 2.0*n*run.pairs / max(run.product, eps()) / 1e9
            @printf(io, "  before panels=%.6f s\n", (run.first_panel-started)/1e9)
            @printf(io, "  %d panels: decode=%.6f s pedigree=%.6f s product=%.6f s (%.2f GFLOP/s)\n",
                    run.panels, run.decode, run.pedigree, run.product, rate)
            @printf(io, "  post-panel (includes Cholesky)=%.6f s\n", (finished-run.last_panel)/1e9)
        end
    end
    flush(io)
    if run.sample
        sample_report(io)
        flush(io)
    end
    return result.value
end

function synthetic(run, n, m, panel, method)
    rng = Xoshiro(332)
    parents = cld(n,4)
    ids = collect(parents+1:parents+n)
    calls = run(:generate, rand, rng, UInt8(0):UInt8(2), n, m)
    ped = run(:pedigree, Pedigree, [zeros(Int,parents); cld.(1:n,4)], zeros(Int,n+parents))
    z = run(:markers, Markers, TemperamentDosages(calls); frequencies=fill(0.5,m))
    cb = method === :direct ? observer(run) : nothing
    H = run(:setup, GTABLUP, z; pedigree=ped, genotyped=ids, w=0.2, panel, method, panel_callback=cb)
    effect = run(:incidence, Effect, :animal, H, repeat(ids,2))
    model = run(:model, Model, randn(rng,2n), ones(2n,1), effect)
    run(:solve, solve, model; rtol=1e-7, maxiter=300)
end

function revision()
    try
        dir = pkgdir(SevenLeagueBoots)
        sha = readchomp(pipeline(`git -C $dir rev-parse HEAD`, stderr=devnull))
        clean = success(pipeline(`git -C $dir diff --quiet HEAD`, stderr=devnull))
        return clean ? sha : "$sha (modified)"
    catch
        return "unavailable"
    end
end

function sampling_interval(mode)
    default = mode in ("--mix99", "--temperament") ? "0" : "0.001"
    delay = parse(Float64, get(ENV, "SLB_SAMPLE_SECONDS", default))
    isfinite(delay) && (iszero(delay) || delay >= 1e-6) ||
        error("SLB_SAMPLE_SECONDS must be 0 (timings only) or at least 0.000001")
    return delay
end

function profile_run(args)
    mode = get(args,1,"--synthetic")

    ebv_output = nothing
    if length(args) >= 2 && args[end-1] == "--ebv"
        mode in ("--mix99", "--temperament", "--demo") || error("--ebv requires a temperament fit")
        ebv_output = last(args)
        isempty(ebv_output) && error("Supply an EBV output path")
        args = args[1:end-2]
    end
    inputs = NamedTuple()
    sim = mode == "--synthetic"
    demo = mode == "--demo"
    if sim && length(args) in (0,1,4)
        n,m,b = length(args) == 4 ? parse.(Int,args[2:4]) : (32768,512,64)
    elseif demo && length(args) == 1
        b = 2
    elseif mode == "--temperament" && length(args) <= 2
        b = parse(Int, get(args,2,"128"))
    elseif mode == "--mix99" && length(args) in (2,3)
        inputs = mix99_inputs(args[2])
        b = parse(Int, get(args,3,"128"))
    else
        error("Use --synthetic [N M PANEL], --demo, --temperament [PANEL] or --mix99 FILE.clim [PANEL]")
    end
    b > 0 && (!sim || min(n,m) > 0) || error("Use positive dimensions and panel width")
    method = Symbol(get(ENV, "TEMPERAMENT_GT_METHOD", "direct"))
    method in (:direct,:augmented) || error("Choose direct or augmented")
    kernel = sim ? :tiled : temperament_kernel()
    delay = sampling_interval(mode)
    if iszero(delay)
        println(stderr, "Stage timings and allocations only. Native stack sampling is off.")
    else
        println(stderr, "Native stack sampling every $delay s.")
        Profile.init(n=10_000_000, delay=delay)
    end
    fixture = (; data_dir=DEMO_DIR, snp_columns=2:4, panel=2)
    threads = Threads.nthreads()
    function workload(run)
        warm = run.warm
        if sim
            return warm ? synthetic(run,4096,33,16,method) : synthetic(run,n,m,b,method)
        end
        options = warm || demo ? fixture : (; inputs..., panel=b)
        # The warm-up fixture contains a missing call, so use the tiled reader for it.
        fit_temperament(; options..., gtab_method=method, factor_threads=threads,
                        kernel=warm ? :tiled : kernel,
                        progress_io=warm ? devnull : stderr,
                        stage=run, panel_observer=observer(run)).fit
    end

    println(stderr, "Warming up on synthetic data...")
    workload(Run(warm=true))
    GC.gc()
    output = "slb-profile-$(Dates.format(now(), "yyyymmdd-HHMMSS-sss")).txt"
    fit = open(output, "w") do io
        println(stderr, "Writing profile to $output")
        run = Run(; io, sample=delay > 0)
        println(io, "SevenLeagueBoots $(pkgversion(SevenLeagueBoots)) | $(revision())")
        println(io, "Julia $VERSION $(Sys.KERNEL) $(Sys.ARCH) | $(Sys.cpu_info()[1].model)")
        @printf(io, "Julia-visible memory %.1f GiB\n", Sys.total_memory()/2^30)
        println(io, "Julia threads=$threads BLAS threads=$(BLAS.get_num_threads()) $(BLAS.get_config())")
        println(io, "mode=$(mode[3:end]) method=$method kernel=$kernel panel=$(method === :direct ? b : "unused")")
        source = mode == "--mix99" ? "PARFILE" : "defaults"
        println(io, sim ? "seed=332 w=0.2 rtol=1e-7 maxiter=300" :
                "temperament $source w=$(RUN_PARAMETERS.polygenic_w) rtol=1e-8 maxiter=5000")
        !sim && method === :direct && println(io, "Cholesky threads=$threads")
        println(io, "After small warm-up. Stage times include any remaining compilation.")
        if run.sample
            println(io, "Interval=$delay s. Top project call sites (% of matched stacks including callees).")
            println(io, "Thread stacks can include waits. Percentages are not wall time.")
        else
            println(io, "Native stack sampling off. Timings and allocations only.")
        end
        result = workload(run)
        println(io, "\nrecords=$(length(result.model.y)) unknowns=$(result.model.dim)")
        println(io, "converged=$(result.converged) iterations=$(result.iterations) relative_residual=$(result.relative_residual)")
        @printf(io, "Peak process RSS (includes warm-up and profiler) %.1f MiB\n", Sys.maxrss()/2^20)
        println(io, "Profile complete")
        return result
    end
    println("Profile saved to $output")
    isnothing(ebv_output) || write_ebvs(ebv_output, fit)
    return output
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    SLBProfile.profile_run(ARGS)
end
