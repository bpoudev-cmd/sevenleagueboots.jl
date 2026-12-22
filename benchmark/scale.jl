using SevenLeagueBoots, Random, LinearAlgebra

# Generate independent binomial(2, 0.5) calls, four per byte. This is a
# computational stress test. The calls are not simulated by gene dropping.
function write_bed(path,n,m,rng)
    bytes = Vector{UInt8}(undef,cld(n,4))
    open(path,"w") do io
        write(io,UInt8[0x6c,0x1b,0x01])
        for j in 1:m
            rand!(rng,bytes)
            @inbounds for k in eachindex(bytes)
                x = bytes[k]
                lo,hi = x & 0x55,(x>>1) & 0x55
                bytes[k] = ((lo | hi)<<1) | (lo & hi)
            end
            write(io,bytes)
        end
    end
end

function benchmark(dir,n,m,panel,shuffled,ngroups)
    rng = Xoshiro(332)
    f = cld(n,4)
    path = joinpath(dir,"sim.bed")
    write_bed(path,n,m,rng)
    g = collect(f+1:f+n)
    sire = [zeros(Int,f); cld.(1:n,4)]
    dam = zeros(Int,n+f)
    if ngroups > 0
        group_rng = Xoshiro(710)
        sire[1:f] .= -rand(group_rng,1:ngroups,f)
        dam .= -rand(group_rng,1:ngroups,n+f)
    end
    if shuffled
        # Keep the original marker and phenotype order and shuffle pedigree rows only.
        order = randperm(Xoshiro(16),n+f)
        label(i) = i <= 0 ? i : 100_000_000_000 + 137i
        g = label.(g)
        ped = @timed Pedigree(label.(order),label.(sire[order]),dam[order])
    else
        ped = @timed Pedigree(sire,dam)
    end
    p = ped.value
    z = plink(path,n,m)
    GC.gc()
    setup = @timed GTABLUP(z;pedigree=p,genotyped=g,w=0.2,panel)
    ids = repeat(g,2)
    y = randn(rng,2n)
    incidence = @timed Effect(:animal,setup.value,ids)
    model = Model(y,ones(2n,1),incidence.value)
    GC.gc()
    fit = @timed solve(model;rtol=1e-7,maxiter=300)
    s = fit.value
    println((;genotyped=n,parents=f,records=2n,markers=m,panel,bed_bytes=filesize(path),
             shuffled,groups=length(group_ids(p)),pedigree_s=ped.time,incidence_s=incidence.time,setup_s=setup.time,solve_s=fit.time,iterations=s.iterations,
             relative_residual=s.relative_residual,converged=s.converged,
             peak_RSS_MiB=Sys.maxrss()/2^20))
    flush(stdout)
    @assert s.converged
    if ngroups > 0
        @assert isnothing(group_reference(s,:animal))
        @assert group_model(s,:animal).qp === :altered
        @assert all(isfinite,group_effects(s,:animal))
    end
end

n,m,b = (parse(Int,get(ARGS,i,v)) for (i,v) in enumerate(("2000000","128","16")))
println((;julia=VERSION,threads=Threads.nthreads(),blas_threads=BLAS.get_num_threads()))
shuffled = get(ARGS,4,"") == "shuffled"
ngroups = parse(Int,get(ARGS,5,"0"))
mktempdir() do dir
    benchmark(dir,4096,32,8,shuffled,ngroups) # warm-up
    benchmark(dir,n,m,b,shuffled,ngroups)
end
