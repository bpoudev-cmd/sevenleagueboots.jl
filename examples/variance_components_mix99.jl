# julia --project=. examples/variance_components_mix99.jl --demo results.tsv
# julia --project=. examples/variance_components_mix99.jl --mix99 temperament.clim traits.txt results.tsv [--validation ids.txt] [--me N | --me-sample N]
module VarianceComponentsMix99

using Random
include("temperament_mix99.jl")

const NTRAITS = 15

function read_traits(path)
    ids = Int64[]
    traits = [Float64[] for _ in 1:NTRAITS]
    for (number, line) in enumerate(eachline(path))
        fields = split(line)
        isempty(fields) && continue
        length(fields) == 31 || error("$path:$number: expected 31 fields, got $(length(fields))")
        id = tryparse(Int64, fields[1])
        !isnothing(id) && id > 0 || error("$path:$number: expected a positive animal ID")
        push!(ids, id)
        # Fields 17:31 are deliberately left unparsed, including any weights.
        for j in 1:NTRAITS
            field = fields[j+1]
            y = field == "NA" ? NaN : tryparse(Float64, field)
            (isnothing(y) || isinf(y)) && error("$path:$number: invalid trait $j")
            push!(traits[j], y == MIX99_MISSING ? NaN : y)
        end
    end
    isempty(ids) && error("No phenotype rows in $path")
    allunique(ids) || error("Expected one phenotype row per animal in $path")
    return ids, traits
end

function relationship_files(clim)
    files, statements = temperament_spec(clim)
    for name in ("PEDFILE", "INBRFILE", "SNPFILE", "CENTERFILE")
        haskey(files, name) || error("$clim: missing $name")
    end
    specs = filter(s -> startswith(s, "snpmatrix "), statements)
    length(specs) == 1 || error("$clim: expected one SNPMATRIX declaration")
    first_col = match(r"\bfirst\s*=\s*(\d+)\b", only(specs))
    last_col = match(r"\blast\s*=\s*(\d+)\b", only(specs))
    (isnothing(first_col) || isnothing(last_col)) && error("$clim: expected SNPMATRIX FIRST and LAST")
    columns = parse(Int, first_col[1]):parse(Int, last_col[1])
    first(columns) >= 2 && !isempty(columns) || error("$clim: invalid SNP columns")
    return files, columns
end

function validation_ids(ids, traits, genotyped, path, progress_io)
    complete = trues(length(ids))
    for y in traits
        complete .&= isfinite.(y)
    end
    if isnothing(path)
        # Sorting first makes the split invariant to the file's row order.
        eligible = sort!(intersect(ids[complete], genotyped))
        length(eligible) >= 4 || error("Need at least four completely observed genotyped animals")
        shuffle!(Xoshiro(42), eligible)
        validation = eligible[1:max(3, length(eligible) ÷ 5)]
        report_progress(progress_io, "Random holdout (seed 42). Use --validation for a time slice.")
    else
        validation = [parse(Int64, strip(line)) for line in eachline(path) if !isempty(strip(line))]
        allunique(validation) && length(validation) >= 3 || error("Expected at least three unique validation IDs in $path")
        issubset(validation, ids[complete]) || error("Every validation ID must have all 15 phenotypes")
    end
    reference = setdiff!(Set(genotyped), validation)
    for (j, y) in pairs(traits)
        any(i -> isfinite(y[i]) && ids[i] in reference, eachindex(ids)) ||
            error("No genotyped reference animals with records for trait $j")
    end
    report_progress(progress_io, "Holding out $(length(validation)) animals for all 15 traits")
    return validation
end

function fit_traits(clim, phenotypes; validation_file=nothing, Me=nothing, me_sample=nothing,
                    starting_h2=0.30, progress_io=stderr)
    0 < starting_h2 < 1 || error("Expected starting_h2 between zero and one")
    isnothing(Me) || (isfinite(Me) && Me > 0 && isnothing(me_sample)) ||
        error("Supply either a positive Me or a sample size")
    method = Symbol(get(ENV, "TEMPERAMENT_GT_METHOD", "direct"))
    method in (:direct, :augmented) || error("Choose TEMPERAMENT_GT_METHOD=direct or augmented")
    files, columns = relationship_files(clim)
    ids, traits = read_traits(phenotypes)
    ped = read_pedigree(files["PEDFILE"], files["INBRFILE"]; progress_io)
    issubset(ids, level_ids(ped)) || error("Phenotype IDs must occur in the pedigree")
    frequencies = read_frequencies(files["CENTERFILE"], columns)
    rows = get(ENV, "TEMPERAMENT_SNP_ROWS", "")
    genotyped, dosages = read_snps(files["SNPFILE"], columns;
        snp_rows=isempty(rows) ? nothing : parse(Int, rows), progress_io)
    validation = validation_ids(ids, traits, genotyped, validation_file, progress_io)
    Z = temperament_design(dosages, frequencies, temperament_kernel())

    # Compute Me once before allocating the direct GTABLUP factor.
    if isnothing(Me)
        panel = Z
        if !isnothing(me_sample)
            2 <= me_sample <= size(Z,1) || error("Invalid number of animals for Me")
            sample = randperm(Xoshiro(73), size(Z,1))[1:me_sample]
            panel = view(Z, sort!(sample), :)
        end
        report_progress(progress_io, "Estimating Me from $(size(panel,1)) genotypes at 98%")
        previous = BLAS.get_num_threads()
        try
            BLAS.set_num_threads(Threads.nthreads())
            Me = estimate_me(panel)
        finally
            BLAS.set_num_threads(previous)
        end
    end
    report_progress(progress_io, "Using Me=$Me")
    H = temperament_operator(Z, ped, genotyped; gtab_method=method,
                             factor_threads=Threads.nthreads(), progress_io)
    models = map(traits) do y
        observed = findall(isfinite, y)
        animal = Effect(:G, H, ids[observed]; covariance=starting_h2)
        Model(y[observed], ones(length(observed),1), animal; residual_precision=1/(1-starting_h2))
    end
    trait = 0
    function progress(iteration, residual, _)
        if iteration == 1
            trait += 1
            report_progress(progress_io, "Fitting reference trait $trait/$NTRAITS")
        end
    end
    return variance_components(models...; validation, genetic=:G, Me, maxiter=5000, callback=progress)
end

function write_results(path, vc)
    open(path, "w") do io
        header = ("trait_i", "trait_j", "N_i", "n_validation", "Me", "h2_i", "accuracy_i",
                  "predictivity", "directional_rg", "genetic_correlation", "residual_correlation",
                  "genetic_covariance", "residual_covariance", "phenotypic_covariance", "admissible")
        println(io, join(header, '\t'))
        for i in 1:NTRAITS, j in 1:NTRAITS
            row = (i, j, Int(vc.N[i]), vc.n, vc.Me[i], vc.heritability[i], vc.accuracy[i],
                   vc.predictivity[i,j], vc.directional_correlation[i,j],
                   vc.genetic_correlation[i,j], vc.residual_correlation[i,j],
                   vc.genetic_covariance[i,j], vc.residual_covariance[i,j],
                   vc.phenotypic_covariance[i,j], vc.admissible)
            println(io, join(row, '\t'))
        end
    end
end

# Generate a small, reproducible set of files in the same layouts as HOL.
function demo_inputs(dir)
    rng = Xoshiro(81)
    n, m = 3000, 64
    ids = 10001:10000+n
    calls = rand(rng, 0:1, n, m) + rand(rng, 0:1, n, m)
    Z = Matrix(Markers(calls; frequencies=fill(0.5, m)))
    Y = sqrt(0.3)*Z*randn(rng, m, NTRAITS) + sqrt(0.7)*randn(rng, n, NTRAITS)
    clim = joinpath(dir, "demo.clim")
    write(clim, "PEDFILE ped.txt\nINBRFILE inbr.txt\nSNPMATRIX FIRST=2 LAST=$(m+1) CENTER=p\nSNPFILE snp.txt\nCENTERFILE freq.txt\n")
    write(joinpath(dir, "ped.txt"), join(("$id 0 0 1" for id in ids), '\n'))
    write(joinpath(dir, "inbr.txt"), join(("$id 1 0" for id in ids), '\n'))
    write(joinpath(dir, "freq.txt"), repeat("0.5\n", m))
    open(joinpath(dir, "snp.txt"), "w") do io
        for i in randperm(rng, n)
            println(io, ids[i], ' ', join(calls[i,:], ' '))
        end
    end
    phenotypes = joinpath(dir, "traits.txt")
    open(phenotypes, "w") do io
        for i in 1:n
            println(io, ids[i], ' ', join(Y[i,:], ' '), repeat(" ignored", NTRAITS))
        end
    end
    return clim, phenotypes
end

function run_example(args)
    if length(args) == 2 && first(args) == "--demo"
        return mktempdir() do dir
            clim, phenotypes = demo_inputs(dir)
            withenv("TEMPERAMENT_SNP_ROWS"=>nothing) do
                run_example(["--mix99", clim, phenotypes, args[2]])
            end
        end
    end
    length(args) >= 4 && iseven(length(args)) && first(args) == "--mix99" ||
        error("Use --demo OUTPUT.tsv or --mix99 FILE.clim TRAITS.txt OUTPUT.tsv [--validation IDS.txt] [--me N | --me-sample N]")
    options = Dict{String,String}()
    for i in 5:2:length(args)
        key = args[i]
        key in ("--validation", "--me", "--me-sample") || error("Unknown option $key")
        haskey(options, key) && error("Duplicate option $key")
        options[key] = args[i+1]
    end
    Me = haskey(options, "--me") ? parse(Float64, options["--me"]) : nothing
    me_sample = haskey(options, "--me-sample") ? parse(Int, options["--me-sample"]) : nothing
    vc = fit_traits(args[2], args[3]; validation_file=get(options, "--validation", nothing), Me, me_sample)
    write_results(args[4], vc)
    report_progress(stderr, "Wrote 225 trait pairs to $(args[4]) (admissible=$(vc.admissible))")
    return vc
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_example(ARGS)
end

end # module
