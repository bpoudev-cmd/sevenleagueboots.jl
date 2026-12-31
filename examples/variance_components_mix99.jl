# julia --project=. examples/variance_components_mix99.jl --demo results.tsv
# julia --project=. examples/variance_components_mix99.jl --mix99 temperament.clim traits.txt results.tsv [--validation ids.txt] [--me N | --me-sample N] [--unweighted]
module VarianceComponentsMix99

using Random
include("temperament_mix99.jl")

const NTRAITS = 15

function read_traits(path; unweighted=false)
    ids = Int64[]
    traits = [Float64[] for _ in 1:NTRAITS]
    ercs = [Float64[] for _ in 1:NTRAITS]
    for (number, line) in enumerate(eachline(path))
        fields = split(line)
        isempty(fields) && continue
        length(fields) == 31 || error("$path:$number: expected 31 fields, got $(length(fields))")
        id = tryparse(Int64, fields[1])
        !isnothing(id) && id > 0 || error("$path:$number: expected a positive animal ID")
        push!(ids, id)
        # Each DRP is followed 15 columns later by its effective record contribution.
        for j in 1:NTRAITS
            field = fields[j+1]
            y = field == "NA" ? NaN : tryparse(Float64, field)
            (isnothing(y) || isinf(y)) && error("$path:$number: invalid trait $j")
            weight = fields[j+1+NTRAITS]
            w = weight == "NA" ? NaN : tryparse(Float64, weight)
            if isnothing(w) || isinf(w) || (w < 0 && w != MIX99_MISSING)
                error("$path:$number: invalid ERC for trait $j (column $(j+1+NTRAITS))")
            end
            usable = isfinite(y) && y != MIX99_MISSING && w > 0
            push!(traits[j], usable ? y : NaN)
            push!(ercs[j], usable ? (unweighted ? 1.0 : w) : 0.0)
        end
    end
    isempty(ids) && error("No phenotype rows in $path")
    allunique(ids) || error("Expected one phenotype row per animal in $path")
    return ids, traits, ercs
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
    observed = falses(length(ids))
    for y in traits
        observed .|= isfinite.(y)
    end
    if isnothing(path)
        # Sorting first makes the split invariant to the file's row order.
        eligible = sort!(intersect(ids[observed], genotyped))
        length(eligible) >= 4 || error("Need at least four genotyped animals with at least one phenotype")
        shuffle!(Xoshiro(42), eligible)
        validation = eligible[1:max(3, length(eligible) ÷ 5)]
        report_progress(progress_io, "Random holdout (seed 42). Use --validation for a time slice.")
    else
        validation = [parse(Int64, strip(line)) for line in eachline(path) if !isempty(strip(line))]
        allunique(validation) && length(validation) >= 3 || error("Expected at least three unique validation IDs in $path")
        issubset(validation, ids) || error("Unknown validation ID in $path")
        intersect!(validation, ids[observed])
        length(validation) >= 3 || error("Need at least three validation animals with a phenotype")
    end
    report_progress(progress_io, "Holding out $(length(validation)) animals for all 15 traits")
    return validation
end

function fit_traits(clim, phenotypes; validation_file=nothing, Me=nothing, me_sample=nothing,
                    starting_h2=0.30, unweighted=false, progress_io=stderr)
    0 < starting_h2 < 1 || error("Expected starting_h2 between zero and one")
    isnothing(Me) || (isfinite(Me) && Me > 0 && isnothing(me_sample)) ||
        error("Supply either a positive Me or a sample size")
    method = Symbol(get(ENV, "TEMPERAMENT_GT_METHOD", "direct"))
    method in (:direct, :augmented) || error("Choose TEMPERAMENT_GT_METHOD=direct or augmented")
    files, columns = relationship_files(clim)
    ids, traits, ercs = read_traits(phenotypes; unweighted)
    report_progress(progress_io, unweighted ? "Using unit weights for usable DRPs" : "Weighting DRPs by ERC")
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
    # Split once by animal. Exclude every held-out ID from every reference
    # fit, even when that animal contributes to only a subset of pairs.
    by_id = Dict(id => row for (row, id) in enumerate(ids))
    held = [by_id[id] for id in validation]
    reference = trues(length(ids))
    reference[held] .= false
    typed = in.(ids, Ref(Set(genotyped)))
    Y = stack(y[held] for y in traits)
    W = stack(w[held] for w in ercs)
    U = fill(NaN, size(Y))
    N = zeros(Int, NTRAITS)
    diagnostics = map(eachindex(traits)) do j
        y = traits[j]
        rows = findall(reference .& isfinite.(y))
        N[j] = count(i -> typed[i], rows)
        if N[j] == 0 || count(isfinite, view(Y,:,j)) < 3
            report_progress(progress_io, "Skipping trait $j with insufficient reference or validation data")
            return nothing
        end
        report_progress(progress_io, "Fitting reference trait $j/$NTRAITS")
        animal = Effect(:G, H, ids[rows]; covariance=starting_h2)
        model = Model(y[rows], ones(length(rows),1), animal;
                      residual_precision=ercs[j][rows] ./ (1-starting_h2))
        fit = solve(model; maxiter=5000)
        fit.converged || error("Reference solve failed for trait $j after $(fit.iterations) iterations")
        Y[:,j] .-= only(fixed_effects(fit))
        U[:,j] .= vec(breeding_values(fit, :G; ids=validation))
        (; iterations=fit.iterations, relative_residual=fit.relative_residual)
    end
    vc = pairwise_estimates(Y, U, N, Me; erc=W, progress_io)
    return (; vc..., diagnostics)
end

# Recompute the means, within-trait predictivities and variance scales on
# exactly the same animals as each cross-trait moment. Fit each pair once.
function pairwise_estimates(Y, U, N, Me; erc=ones(size(Y)), progress_io=stderr)
    n, t = size(Y)
    size(erc) == size(Y) || throw(DimensionMismatch("one ERC per DRP"))
    n_validation = zeros(Int, t, t)
    effective_n = fill(NaN, t, t)
    rg_ratio = fill(NaN, t, t)
    h2 = fill(NaN, t, t)
    accuracy = fill(NaN, t, t)
    names = (:predictivity, :directional_correlation, :genetic_correlation,
             :residual_correlation, :genetic_covariance, :residual_covariance,
             :phenotypic_covariance, :residual_multiplier)
    matrices = NamedTuple{names}(map(_ -> fill(NaN, t, t), names))
    admissible = true
    for i in 1:t, j in i:t
        rows = findall(r -> isfinite(Y[r,i]) && isfinite(Y[r,j]) &&
                            erc[r,i] > 0 && erc[r,j] > 0, axes(Y,1))
        n_validation[i,j] = n_validation[j,i] = length(rows)
        if length(rows) < 3 || N[i] == 0 || N[j] == 0
            admissible = false
            continue
        end
        cols = i == j ? [i] : [i,j]
        pair = try
            variance_components(view(Y,rows,cols), view(U,rows,cols);
                                N=N[cols], Me, erc=view(erc,rows,cols))
        catch err
            # Constant records or nonpositive predictivity can occur on a
            # small overlap even when both traits are estimable separately.
            err isa ArgumentError || rethrow()
            report_progress(progress_io, "Skipping traits ($i,$j) with $(length(rows)) records: $(err.msg)")
            admissible = false
            continue
        end
        admissible &= pair.admissible
        effective_n[i,j] = effective_n[j,i] = pair.effective_n
        # Sensitivity check: the product cancels h and accuracy. Opposite
        # signs have no real signed square root under this approximation.
        C = pair.predictivity
        ratio = (C[1,end]/C[1,1]) * (C[end,1]/C[end,end])
        if ratio >= 0
            rg_ratio[i,j] = rg_ratio[j,i] = copysign(sqrt(ratio), C[1,end])
        end
        h2[i,j], h2[j,i] = first(pair.heritability), last(pair.heritability)
        accuracy[i,j], accuracy[j,i] = first(pair.accuracy), last(pair.accuracy)
        for name in names
            dest = matrices[name]
            src = pair[name]
            dest[i,j], dest[j,i] = src[1,end], src[end,1]
        end
    end
    # Pairwise deletion can yield indefinite matrices even for valid pairs.
    components = (matrices.genetic_covariance, matrices.residual_covariance,
                  matrices.genetic_correlation, matrices.residual_correlation)
    admissible = admissible && all(matrix -> isposdef(Symmetric(matrix)), components)
    return (; n, n_validation, effective_n, rg_ratio, N, Me=fill(Float64(Me),t), heritability=diag(h2),
            accuracy=diag(accuracy), pair_heritability=h2, pair_accuracy=accuracy,
            matrices..., admissible)
end

function write_results(path, vc)
    open(path, "w") do io
        header = ("trait_i", "trait_j", "N_i", "n_validation", "Me", "h2_i", "accuracy_i",
                  "predictivity", "directional_rg", "genetic_correlation", "residual_correlation",
                  "genetic_covariance", "residual_covariance", "phenotypic_covariance", "admissible",
                  "effective_n", "residual_multiplier", "rg_ratio")
        println(io, join(header, '\t'))
        for i in 1:NTRAITS, j in 1:NTRAITS
            row = (i, j, vc.N[i], vc.n_validation[i,j], vc.Me[i],
                   vc.pair_heritability[i,j], vc.pair_accuracy[i,j],
                   vc.predictivity[i,j], vc.directional_correlation[i,j],
                   vc.genetic_correlation[i,j], vc.residual_correlation[i,j],
                   vc.genetic_covariance[i,j], vc.residual_covariance[i,j],
                   vc.phenotypic_covariance[i,j], vc.admissible,
                   vc.effective_n[i,j], vc.residual_multiplier[i,j], vc.rg_ratio[i,j])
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
    # DRP error variance is 0.7 at one ERC. Traits 1 and 2 have
    # correlated proof errors, with correlation 0.4 at every ERC level.
    weights = rand(rng, [0.5, 1.0, 2.0, 4.0], n, NTRAITS)
    errors = randn(rng, n, NTRAITS)
    errors[:,2] = 0.4*errors[:,1] + sqrt(1-0.4^2)*errors[:,2]
    Y = sqrt(0.3)*Z*randn(rng, m, NTRAITS) + sqrt(0.7)*errors ./ sqrt.(weights)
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
            # A different missing trait on each row leaves no complete animals.
            Y[i,mod1(i,NTRAITS)] = NaN
            weights[i,mod1(i,NTRAITS)] = 0
            println(io, ids[i], ' ', join(Y[i,:], ' '), ' ', join(weights[i,:], ' '))
        end
    end
    return clim, phenotypes
end

function run_example(args)
    unweighted = "--unweighted" in args
    args = filter(!=("--unweighted"), args)
    if length(args) == 2 && first(args) == "--demo"
        return mktempdir() do dir
            clim, phenotypes = demo_inputs(dir)
            withenv("TEMPERAMENT_SNP_ROWS"=>nothing) do
                options = ["--mix99", clim, phenotypes, args[2]]
                unweighted && push!(options, "--unweighted")
                run_example(options)
            end
        end
    end
    length(args) >= 4 && iseven(length(args)) && first(args) == "--mix99" ||
        error("Use --demo OUTPUT.tsv or --mix99 FILE.clim TRAITS.txt OUTPUT.tsv [--validation IDS.txt] [--me N | --me-sample N] [--unweighted]")
    options = Dict{String,String}()
    for i in 5:2:length(args)
        key = args[i]
        key in ("--validation", "--me", "--me-sample") || error("Unknown option $key")
        haskey(options, key) && error("Duplicate option $key")
        options[key] = args[i+1]
    end
    Me = haskey(options, "--me") ? parse(Float64, options["--me"]) : nothing
    me_sample = haskey(options, "--me-sample") ? parse(Int, options["--me-sample"]) : nothing
    vc = fit_traits(args[2], args[3]; validation_file=get(options, "--validation", nothing), Me, me_sample, unweighted)
    write_results(args[4], vc)
    report_progress(stderr, "Wrote 225 trait pairs to $(args[4]) (admissible=$(vc.admissible))")
    return vc
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_example(ARGS)
end

end # module
