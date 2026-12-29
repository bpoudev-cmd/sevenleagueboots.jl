# SevenLeagueBoots v0.5.1, Julia 1.10+
#
# From the repository root, see docs/temperament.md for the input layout.
# OPENBLAS_NUM_THREADS=1 julia --project=. --threads=8 examples/temperament_mix99.jl --demo
#
# Use --mix99 FILE.clim [OUTPUT_TSV] to read the weighted HOL model and SS.PARIN.
# Set TEMPERAMENT_KERNEL=byte for the experimental solver with complete 0/1/2 calls.
# For the demo or flat files, pass POLYGENIC_W VAR_NHY1 VAR_G VAR_RESIDUAL
# before the optional OUTPUT_TSV.
# The default is animal-equation GTABLUP. The CLI temporarily uses Julia's
# thread count for BLAS during the final Cholesky. Set TEMPERAMENT_GT_METHOD
# to augmented only if you explicitly want SNP effects in the outer solver.
# Omit --demo to use TEMPERAMENT_DIR, or data/temperament by default.
# Alternatively, include this file and call fit_temperament with explicit paths.
using SevenLeagueBoots
using Dates
using LinearAlgebra
using Printf
using SparseArrays

const DEMO_DIR = joinpath(@__DIR__, "temperament")
const FIXED_FACTORS = (:nh5y1, :cmy1, :cca1, :stagew1, :classyr1)
const MIX99_MISSING = -999999.0
const MIX99_ZERO_PARENT_GROUP = -99999999
const SNP_COLUMNS = 2:46343  # Column 1 is the ID; these are SNPs 1 through 46342.

function report_progress(io, message; since=nothing)
    elapsed = isnothing(since) ? "" : @sprintf(" (%.3f s)", (time_ns() - since) / 1e9)
    println(io, '[', Dates.format(now(), "yyyy-mm-dd HH:MM:SS"), "] ", message, elapsed)
    flush(io)
end

# Accept this single-trait model only. Keep the weight clause after "!".
function temperament_spec(path)
    files = Dict{String,String}()
    model = String[]
    for line in eachline(path)
        statement = strip(rstrip(strip(line), '\\'))
        fields = split(statement; limit=2)
        isempty(fields) && continue
        key = uppercase(first(fields))
        if key in ("DATAFILE","PEDFILE","INBRFILE","SNPFILE","CENTERFILE","ICFILE","PARFILE")
            length(fields) == 2 || error("Missing $key path in $path")
            haskey(files, key) && error("Duplicate $key in $path")
            files[key] = normpath(joinpath(dirname(abspath(path)), strip(fields[2])))
        else
            push!(model, lowercase(join(split(statement), " ")))
        end
    end
    return files, model
end

function read_variances(path)
    # Single-trait PARFILE rows: effect, trait, trait, variance.
    v = fill(NaN, 3)
    for (number, line) in enumerate(eachline(path))
        fields = split(first(split(line, '!'; limit=2)))
        isempty(fields) && continue
        length(fields) == 4 && fields[2:3] == ["1","1"] ||
            error("$path:$number: expected effect 1 1 variance")
        effect = parse(Int, fields[1])
        effect in 1:3 || error("$path:$number: expected effect 1, 2 or 3")
        isnan(v[effect]) || error("$path:$number: duplicate effect $effect")
        variance = parse(Float64, replace(fields[4], r"[dD]" => "e"))
        isfinite(variance) && variance > 0 || error("$path:$number: invalid variance")
        v[effect] = variance
    end
    all(isfinite, v) || error("Missing variance for nhy1, G or residual in $path")
    return (; var_nhy1=v[1], var_G=v[2], var_residual=v[3])
end

# Match the w30 iC build and the HOL single-trait parameter file.
const RUN_PARAMETERS = (; polygenic_w=0.30,
                        read_variances(joinpath(DEMO_DIR, "SS", "SS.PARIN"))...)

function mix99_inputs(path; progress_io=stderr)
    files, model = temperament_spec(path)
    expected, terms = temperament_spec(joinpath(DEMO_DIR, "temperament.clim"))
    keys(files) == keys(expected) && model == terms ||
        error("Expected the weighted model and file directives in examples/temperament/temperament.clim")
    variances = read_variances(files["PARFILE"])
    report_progress(progress_io, "Using PARFILE variances. Julia rebuilds the genomic operator " *
                    "with w=$(RUN_PARAMETERS.polygenic_w) and does not read the MiX99 iCFILE.")
    # The same control file is used with both I2 and whitespace-delimited exports.
    rows = get(ENV, "TEMPERAMENT_SNP_ROWS", "")
    snp_rows = isempty(rows) ? nothing : parse(Int, rows)
    return (; datafile=files["DATAFILE"], pedfile=files["PEDFILE"], inbrfile=files["INBRFILE"],
            snpfile=files["SNPFILE"], centerfile=files["CENTERFILE"], snp_rows, variances...)
end

function format_duration(seconds)
    hours, remainder = divrem(round(Int, seconds), 3600)
    minutes, seconds = divrem(remainder, 60)
    return @sprintf("%02d:%02d:%02d", hours, minutes, seconds)
end

function marker_panel_logger(io, n, m, factor_threads, chol_start, observer=nothing)
    started = time_ns()
    cols = pairs = first_cols = first_pairs = 0
    setup_s = product_s = 0.0
    return function (done, total, work_done, work_total, stats)
        isnothing(observer) || observer(done, total, work_done, work_total, stats)
        if done == 0
            report_progress(io, "Prepared pedigree and workspace for $total GTABLUP panels"; since=started)
            started = time_ns()
            return
        end
        elapsed = format_duration((time_ns() - started) / 1e9)
        count = work_done - pairs
        rate = 2.0 * n * count / max(stats.product_s, eps()) / 1e9
        message = "GTABLUP marker panels $done/$total complete, elapsed $elapsed" *
            @sprintf(", decode %.2f s, pedigree %.2f s, product %.2f s (%.1f GFLOP/s)",
                     stats.decode_s, stats.pedigree_s, stats.product_s, rate)
        cols += stats.width
        pairs = work_done
        # Ignore compilation on panel 1. Preparation scales with panel width,
        # whereas the product also depends on the increasing prefix length.
        if done == 1
            first_cols = cols
            first_pairs = pairs
        else
            setup_s += stats.decode_s + stats.pedigree_s
            product_s += stats.product_s
        end
        if done == total
            report_progress(io, message)
            if !isnothing(factor_threads)
                BLAS.set_num_threads(factor_threads)
            end
            report_progress(io, "Starting GTABLUP Cholesky with $(BLAS.get_num_threads()) BLAS threads")
            chol_start[] = time_ns()
        elseif done == 1
            report_progress(io, message * ", estimating time remaining")
        else
            remaining = setup_s * (m - cols) / (cols - first_cols) +
                        product_s * (work_total - pairs) / (pairs - first_pairs)
            report_progress(io, message * ", estimated panel time remaining " *
                            format_duration(remaining))
        end
    end
end

function read_temperament(path)
    nav_id, nhy1 = Int64[], Int64[]
    classes = ntuple(_ -> Int64[], length(FIXED_FACTORS))
    temp1, w1 = Float64[], Float64[]
    for (line_number, line) in enumerate(eachline(path))
        fields = split(line)
        isempty(fields) && continue
        length(fields) == 9 || error("$path:$line_number: expected 7 integers and 2 reals")
        y = parse(Float64, fields[8])
        y == MIX99_MISSING && continue
        weight = parse(Float64, fields[9])
        isfinite(weight) && weight > 0 || error("$path:$line_number: invalid weight")
        id = parse(Int64, fields[1])
        id > 0 || error("$path:$line_number: expected a positive animal ID")
        push!(nav_id, id)
        for (i, column) in enumerate(classes)
            push!(column, parse(Int64, fields[i + 1]))
        end
        push!(nhy1, parse(Int64, fields[7]))
        push!(temp1, y)
        push!(w1, weight)
    end
    isempty(temp1) && error("No observed temp1 records in $path")
    return (; nav_id, classes, nhy1, temp1, w1)
end

function fixed_design(classes)
    n = length(first(classes))
    columns = Int[]
    labels = Tuple{Symbol,Int64}[]
    for (factor, codes) in zip(FIXED_FACTORS, classes)
        levels = sort!(unique(codes))
        lookup = Dict(level => length(labels) + j for (j, level) in enumerate(levels))
        append!(columns, (lookup[code] for code in codes))
        append!(labels, ((factor, level) for level in levels))
    end
    rows = repeat(1:n, length(classes))
    X = sparse(rows, columns, ones(length(rows)), n, length(labels))
    # Keep a basis of the full class design, including when effects are nested
    # or some levels are confounded. The span already includes a general mean.
    factorization = qr(X)
    keep = sort!(factorization.pcol[1:rank(factorization)])
    return X[:, keep], labels[keep]
end

function read_pedigree(ped_path, inbr_path; progress_io::IO=stderr)
    report_progress(progress_io, "Reading pedigree from $ped_path")
    started = time_ns()
    ids, sire, dam = Int64[], Int64[], Int64[]
    for line in eachline(ped_path)
        fields = split(line)
        isempty(fields) && continue
        length(fields) in (3, 4) || error("Expected ID, sire, dam and optional block in $ped_path")
        push!(ids, parse(Int64, fields[1]))
        for (parents, field) in zip((sire, dam), fields[2:3])
            parent = parse(Int64, field)
            push!(parents, iszero(parent) ? MIX99_ZERO_PARENT_GROUP : parent)
        end
    end
    all(>(0), ids) || error("Expected positive animal IDs in $ped_path")
    report_progress(progress_io, "Read $(length(ids)) pedigree animals"; since=started)

    report_progress(progress_io, "Reading inbreeding coefficients from $inbr_path")
    started = time_ns()
    by_id = Dict{Int64,Float64}()
    for line in eachline(inbr_path)
        fields = split(line)
        isempty(fields) && continue
        id = parse(Int64, fields[1])
        haskey(by_id, id) && error("Duplicate inbreeding coefficient for animal $id")
        by_id[id] = parse(Float64, fields[3])
    end
    report_progress(progress_io, "Read $(length(by_id)) inbreeding coefficients"; since=started)

    report_progress(progress_io, "Matching inbreeding coefficients and building pedigree")
    started = time_ns()
    inbreeding = map(ids) do id
        get(by_id, id) do
            error("Animal $id is absent from $inbr_path; supply its F (zero if intended)")
        end
    end
    ped = Pedigree(ids, sire, dam; inbreeding)
    report_progress(progress_io, "Built pedigree with $(length(group_ids(ped))) unknown-parent groups";
                    since=started)
    return ped
end

# Keep one byte per call. Markers treats NaN as missing and imputes 2p.
struct TemperamentDosages <: AbstractMatrix{Float64}
    calls::Matrix{UInt8}
end
Base.size(data::TemperamentDosages) = size(data.calls)
@inline function Base.getindex(data::TemperamentDosages, i::Int, j::Int)
    @boundscheck checkbounds(data, i, j)
    code = @inbounds data.calls[i, j]
    return code == 0x03 ? NaN : Float64(code)
end

function has_delimited_snps(line, last_column)
    for (column, field) in enumerate(eachsplit(line))
        # A longer token after the ID may contain adjacent fixed-width fields.
        column > 1 && ncodeunits(field) > 2 && return false
        column == last_column && return true
    end
    return false
end

@inline function store_snp!(calls, row, j, code, missing_code, path, line_number, column)
    code <= 2 || code == missing_code ||
        error("$path:$line_number: unexpected SNP code $code in column $column")
    calls[row, j] = code == missing_code ? 0x03 : code
end

function read_delimited_snps!(calls, row, line, snp_columns, missing_code, path, line_number)
    last_column = last(snp_columns)
    # Common HOL export: I10 followed by one space and one digit per SNP.
    # A variable-width ID, extra spaces or tabs use the general parser below.
    bytes = codeunits(line)
    if length(bytes) == 10 + 2 * (last_column - 1) && snp_columns == 2:last_column
        id = tryparse(Int64, SubString(line, 1, 10))
        if !isnothing(id)
            for j in 1:length(snp_columns)
                k = 10 + 2j
                digit = bytes[k]
                bytes[k-1] == UInt8(' ') && UInt8('0') <= digit <= UInt8('9') || break
                store_snp!(calls, row, j, digit - UInt8('0'), missing_code, path, line_number, j+1)
                j == length(snp_columns) && return id
            end
        end
    end
    id = Int64(0)
    j = 1
    for (column, field) in enumerate(eachsplit(line))
        if column == 1
            id = parse(Int64, field)
        elseif column == snp_columns[j]
            code = tryparse(UInt8, field)
            isnothing(code) && error("$path:$line_number: invalid SNP field in column $column")
            store_snp!(calls, row, j, code, missing_code, path, line_number, column)
            j += 1
        end
        column == last_column && return id
    end
    error("$path:$line_number: expected at least $last_column fields including the animal ID")
end

function read_fixed_width_snps!(calls, row, line, snp_columns, missing_code, path, line_number)
    bytes = codeunits(line)
    required_bytes = 11 + 2 * (last(snp_columns) - 1)
    length(bytes) >= required_bytes ||
        error("$path:$line_number: expected at least $required_bytes bytes for fixed-width SNPs")
    id = parse(Int64, strip(SubString(line, 1, 10)))
    for (j, column) in enumerate(snp_columns)
        # FORMAT=(i10,1x,92684i2). Read only FIRST:LAST.
        last_byte = 11 + 2 * (column - 1)
        tens, units = bytes[last_byte - 1], bytes[last_byte]
        (tens == UInt8(' ') || tens == UInt8('0')) &&
            UInt8('0') <= units <= UInt8('9') ||
            error("$path:$line_number: invalid SNP field in column $column")
        code = units - UInt8('0')
        store_snp!(calls, row, j, code, missing_code, path, line_number, column)
    end
    return id
end

# Validate a whole row before counting the file or allocating the call matrix.
function snp_reader(path, snp_columns, missing_code, fixed_width, progress_io)
    open(path) do io
        for (number, line) in enumerate(eachline(io))
            isempty(strip(line)) && continue
            last_column = last(snp_columns)
            required = 11 + 2 * (last_column - 1)
            delimited = !fixed_width && (ncodeunits(line) < required ||
                                         has_delimited_snps(line, last_column))
            reader = delimited ? read_delimited_snps! : read_fixed_width_snps!
            layout = delimited ? "whitespace-delimited fields" : "fixed-width fields"
            report_progress(progress_io, "Reading SNP records as $layout ($(ncodeunits(line)) bytes in first row)")
            scratch = Matrix{UInt8}(undef, 1, length(snp_columns))
            reader(scratch, 1, line, snp_columns, missing_code, path, number)
            return reader
        end
        error("No genotype records in $path")
    end
end

function read_snps(path, snp_columns; missing_code=3, fixed_width=false, snp_rows=nothing,
                   progress_io::IO=stderr)
    3 <= missing_code <= 9 || error("Expected a single-digit missing SNP code from 3 to 9")
    read_row! = snp_reader(path, snp_columns, missing_code, fixed_width, progress_io)
    if isnothing(snp_rows)
        report_progress(progress_io, "Counting genotype records in $path")
        started = time_ns()
        n = count(line -> !isempty(strip(line)), eachline(path))
        report_progress(progress_io, "Found $n genotype records"; since=started)
    else
        n = snp_rows
        n > 0 || error("TEMPERAMENT_SNP_ROWS must be positive")
        report_progress(progress_io, "Expecting $n genotype records, checking count while decoding")
    end

    report_progress(progress_io, "Reading $(length(snp_columns)) SNPs per animal from $path")
    started = time_ns()
    ids = Vector{Int64}(undef, n)
    calls = Matrix{UInt8}(undef, n, length(snp_columns))
    row = 0
    for (line_number, line) in enumerate(eachline(path))
        isempty(strip(line)) && continue
        row += 1
        row <= n || error("Expected $n genotype records in $path, found more")
        ids[row] = read_row!(calls, row, line, snp_columns, missing_code, path, line_number)
        if (row == 1 || row % 1_000 == 0) && row < n
            percent = @sprintf("%.1f%%", 100 * row / n)
            report_progress(progress_io, "Decoded $row of $n genotype records ($percent)";
                            since=started)
        end
    end
    row == n || error("Expected $n genotype records in $path, found $row")
    report_progress(progress_io, "Read $row genotype records"; since=started)
    return ids, TemperamentDosages(calls)
end

function read_frequencies(path, snp_columns)
    first_snp, last_snp = first(snp_columns) - 1, last(snp_columns) - 1
    p = fill(NaN, length(snp_columns))
    columns = row = 0
    for line in eachline(path)
        fields = split(line)
        isempty(fields) && continue
        row += 1
        row == 1 && (columns = length(fields))
        length(fields) == columns && columns in (1, 2) ||
            error("Expected frequencies or marker-number/frequency pairs throughout $path")
        marker = columns == 1 ? row : parse(Int, fields[1])
        first_snp <= marker <= last_snp || continue
        j = marker - first_snp + 1
        isnan(p[j]) || error("Duplicate allele frequency for SNP $marker")
        frequency = parse(Float64, fields[end])
        0 <= frequency <= 1 || error("Invalid allele frequency for SNP $marker")
        p[j] = frequency
    end
    all(isfinite, p) || error("Missing allele frequencies in $path for selected SNPs")
    return p
end

# The profiling driver can measure the same operations without parsing progress logs.
run_stage(name, f, args...; kwargs...) = f(args...; kwargs...)

function assemble_model(data, X, H, var_nhy1, var_G, var_residual, qp)
    # Use the observed nhy1 codes as I levels, including zero if present.
    nhy1 = Effect(:nhy1, Independent(sort!(unique(data.nhy1)); unknown=missing),
                   data.nhy1; covariance=var_nhy1)
    G = Effect(:G, H, data.nav_id; covariance=var_G, qp,
               group_effect=:random, group_variance_ratio=1.0)
    Model(data.temp1, X, nhy1, G; residual_precision=data.w1 ./ var_residual)
end

function temperament_kernel()
    kernel = Symbol(get(ENV, "TEMPERAMENT_KERNEL", "tiled"))
    kernel in (:tiled, :byte) || error("Choose TEMPERAMENT_KERNEL=tiled or byte")
    return kernel
end

function temperament_design(dosages, frequencies, kernel)
    kernel === :tiled && return Markers(dosages; frequencies)
    # Pass the original UInt8 matrix directly. Markers validates 0/1/2 in
    # its existing parallel pass before the expensive factorization starts.
    try
        return SevenLeagueBoots.ByteDesign(dosages.calls; frequencies)
    catch err
        if err isa ArgumentError && 0x03 in dosages.calls
            throw(ArgumentError("The byte kernel requires complete 0/1/2 calls. Use TEMPERAMENT_KERNEL=tiled for missing SNPs."))
        end
        rethrow()
    end
end

# Shared by the weighted evaluation and the 15-trait variance example.
function temperament_operator(Z, ped, genotyped; polygenic_w=RUN_PARAMETERS.polygenic_w,
                              panel=128, gtab_method=:direct, factor_threads=nothing,
                              stage=run_stage, panel_observer=nothing, progress_io=stderr)
    description = gtab_method === :direct ? "up to $panel SNPs per panel" : "augmented equations"
    report_progress(progress_io, "Building GTABLUP for $(size(Z, 1)) animals and $(size(Z, 2)) SNPs " *
                    "using $description")
    started = time_ns()
    prev_blas = BLAS.get_num_threads()
    chol_start = Ref(UInt64(0))
    panel_callback = gtab_method === :direct ?
        marker_panel_logger(progress_io, size(Z)..., factor_threads, chol_start, panel_observer) : nothing
    H = try
        stage(:setup, GTABLUP, Z; pedigree=ped, genotyped, w=polygenic_w, panel, panel_callback,
                method=gtab_method)
    finally
        if !isnothing(factor_threads) && BLAS.get_num_threads() != prev_blas
            BLAS.set_num_threads(prev_blas)
        end
    end
    if gtab_method === :direct
        report_progress(progress_io, "Finished GTABLUP Cholesky"; since=chol_start[])
    end
    report_progress(progress_io, "Built the GTABLUP relationship operator"; since=started)
    return H
end

function fit_temperament(;
    polygenic_w=RUN_PARAMETERS.polygenic_w, var_nhy1=RUN_PARAMETERS.var_nhy1,
    var_G=RUN_PARAMETERS.var_G, var_residual=RUN_PARAMETERS.var_residual, qp=:altered,
    data_dir=get(ENV, "TEMPERAMENT_DIR", joinpath(@__DIR__, "..", "data", "temperament")),
    datafile=joinpath(data_dir, "records.txt"),
    pedfile=joinpath(data_dir, "pedigree.txt"),
    inbrfile=joinpath(data_dir, "inbreeding.txt"),
    snpfile=joinpath(data_dir, "genotypes.txt"),
    centerfile=joinpath(data_dir, "frequencies.txt"),
    snp_columns=SNP_COLUMNS, missing_snp_code=3, fixed_width=false, snp_rows=nothing,
    panel=128, gtab_method=:direct, factor_threads=nothing, kernel=:tiled,
    rtol=1e-8, maxiter=5000, stage=run_stage, panel_observer=nothing,
    progress_io::IO=stderr,
)
    all(v -> isfinite(v) && v > 0, (var_nhy1, var_G, var_residual)) ||
        error("Supply positive variances for nhy1, G and the residual")
    0 < polygenic_w < 1 || error("The residual polygenic proportion must be between 0 and 1")
    gtab_method in (:direct,:augmented) || error("Choose gtab_method=:augmented or :direct")

    kernel in (:tiled, :byte) || error("Choose kernel=:tiled or :byte")
    report_progress(progress_io, "Genotype matrix-vector kernel = $kernel")
    report_progress(progress_io, "Julia threads = $(Threads.nthreads()), " *
                    "BLAS threads = $(BLAS.get_num_threads())")
    if gtab_method === :direct && Threads.nthreads() == 1
        report_progress(progress_io, "Single Julia thread detected. Use --threads with the allocated core count for parallel panels.")
    elseif Threads.nthreads() > 1 && BLAS.get_num_threads() > 1
        report_progress(progress_io, "Multiple Julia and BLAS threads can compete during panels. Consider OPENBLAS_NUM_THREADS=1.")
    end
    report_progress(progress_io, "Reading phenotype records from $datafile")
    started = time_ns()
    data = stage(:records, read_temperament, datafile)
    report_progress(progress_io, "Kept $(length(data.temp1)) observed temp1 records"; since=started)

    report_progress(progress_io, "Building the fixed-effect design")
    started = time_ns()
    X, fixed_labels = stage(:design, fixed_design, data.classes)
    report_progress(progress_io, "Built fixed-effect design with $(size(X, 2)) independent columns";
                    since=started)
    ped = stage(:pedigree, read_pedigree, pedfile, inbrfile; progress_io)
    # Center on 2p and use the package's default equal SNP variances,
    # scaled by 1/sum(2p(1-p)). Check this scaling against the iC build.
    report_progress(progress_io, "Reading reference allele frequencies from $centerfile")
    started = time_ns()
    frequencies = stage(:frequencies, read_frequencies, centerfile, snp_columns)
    report_progress(progress_io, "Read $(length(frequencies)) allele frequencies"; since=started)
    genotyped, dosages = stage(:genotypes, read_snps, snpfile, snp_columns;
                               missing_code=missing_snp_code, fixed_width, snp_rows, progress_io)

    report_progress(progress_io, "Centering and scaling the SNP design")
    started = time_ns()
    Z = stage(:markers, temperament_design, dosages, frequencies, kernel)
    report_progress(progress_io, "Prepared the SNP design"; since=started)
    H = temperament_operator(Z, ped, genotyped; polygenic_w, panel, gtab_method,
                             factor_threads, stage, panel_observer, progress_io)

    report_progress(progress_io, "Assembling the weighted mixed model")
    started = time_ns()
    model = stage(:model, assemble_model, data, X, H, var_nhy1, var_G, var_residual, qp)
    report_progress(progress_io, "Assembled the weighted mixed model"; since=started)

    report_progress(progress_io, "Starting PCG solver (rtol=$rtol, maxiter=$maxiter)")
    solver_started = time_ns()
    previous_iteration = solver_started
    function report_iteration(iteration, residual_norm, _)
        message = @sprintf("PCG iteration %d completed, residual norm %.6e", iteration, residual_norm)
        # v0.4 calls the hook after each iteration, so the first timing includes setup.
        iteration == 1 && (message *= ", including solver setup")
        report_progress(progress_io, message; since=previous_iteration)
        previous_iteration = time_ns()
    end
    fit = stage(:solve, solve, model; rtol, maxiter, callback=report_iteration)
    fit.converged || error("PCG stopped after $(fit.iterations) iterations " *
                           "with relative residual $(fit.relative_residual)")
    report_progress(progress_io, "PCG converged in $(fit.iterations) iterations, " *
                    "relative residual $(fit.relative_residual)"; since=solver_started)
    return (; fit, fixed_labels)
end

function main(args)
    demo = !isempty(args) && first(args) == "--demo"
    if !isempty(args) && first(args) == "--mix99"
        length(args) in (2, 3) || error("Usage: temperament_mix99.jl --mix99 FILE.clim [OUTPUT_TSV]")
        inputs = mix99_inputs(args[2])
        args = args[3:end]
    else
        demo && (args = args[2:end])
        inputs = demo ? (; data_dir=DEMO_DIR, snp_columns=2:4, panel=2) : NamedTuple()
        length(args) in (0, 1, 4, 5) ||
            error("Usage: temperament_mix99.jl [--demo] [POLYGENIC_W VAR_NHY1 VAR_G VAR_RESIDUAL] [OUTPUT_TSV]")
    end
    gtab_method = Symbol(get(ENV,"TEMPERAMENT_GT_METHOD","direct"))
    factor_threads = Threads.nthreads()
    kernel = temperament_kernel()
    if length(args) >= 4
        polygenic_w, var_nhy1, var_G, var_residual = parse.(Float64, args[1:4])
        result = fit_temperament(; inputs..., polygenic_w, var_nhy1, var_G, var_residual, gtab_method, factor_threads, kernel)
    else
        result = fit_temperament(; inputs..., gtab_method, factor_threads, kernel)
    end
    default_output = demo ? "temperament_demo_ebv.tsv" : "temperament_ebv.tsv"
    kernel === :byte && (default_output = "temperament_byte_ebv.tsv")
    output = length(args) in (1, 5) ? last(args) : default_output
    write_ebvs(output, result.fit)
end

function write_ebvs(output, fit)
    fit.converged || error("Refusing to export EBVs from an unconverged fit")
    report_progress(stderr, "Writing EBVs to $output")
    started = time_ns()
    open(output, "w") do io
        println(io, "nav_id\tEBV_temp1")
        for (id, ebv) in zip(level_ids(fit, :G), vec(breeding_values(fit, :G)))
            println(io, id, '\t', ebv)
        end
    end
    report_progress(stderr, "Wrote $(length(level_ids(fit, :G))) EBVs to $output"; since=started)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
