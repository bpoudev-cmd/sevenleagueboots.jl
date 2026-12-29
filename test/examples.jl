# Run with julia --project=. test/examples.jl from the repository root.
using Test

@testset "Self-contained Julia examples" begin
    for script in ("single_step", "genomic", "groups", "identifiers", "multitrait")
        @testset "$script" begin
            example = Module()
            Base.include(example, joinpath(@__DIR__, "..", "examples", script * ".jl"))
            # The genomic example checks both fits inside a local loop.
            if script == "genomic"
                @test size(example.z) == (100, 30)
            else
                @test example.fit.converged
                @test all(isfinite, example.fit.x)
            end
        end
    end
end

@testset "Predictivity example" begin
    example = Module()
    Base.include(example, joinpath(@__DIR__, "..", "examples", "variance_components.jl"))
    @test example.vc.admissible
    @test example.vc.Me==fill(example.estimate_me(example.Z),2)
    @test 1 <= first(example.vc.Me) < example.m
    @test example.vc.genetic_correlation[1,2] ≈ -0.12/sqrt(0.4*0.3) atol=0.1
    @test example.vc.residual_correlation[1,2] ≈ 0.2/sqrt(0.6*0.7) atol=0.1
end

module TemperamentExample
using Test
include(joinpath(@__DIR__, "..", "examples", "temperament_mix99.jl"))

@testset "Weighted temperament fit against dense altered QP" begin
    pedfile = joinpath(DEMO_DIR, "pedigree.txt")
    inbrfile = joinpath(DEMO_DIR, "inbreeding.txt")
    datafile = joinpath(DEMO_DIR, "records.txt")
    prior_threads = BLAS.get_num_threads()
    log = IOBuffer()
    ped_ids = [160, 110, 150, 100, 130, 120, 140]
    sire = [150, -10, 130, 0, 100, 100, 110]
    dam = [140, 0, 120, -20, 110, 110, -20]
    w = 0.3
    var_nhy1, var_G, var_residual = 0.23426761, 0.23387126, 1.8319894
    fit, fixed_labels = fit_temperament(;
        data_dir=DEMO_DIR, snp_columns=2:4, panel=1, factor_threads=Threads.nthreads(),
        progress_io=log, rtol=1e-11)
    @test BLAS.get_num_threads() == prior_threads
    @test fit.converged
    messages = String(take!(log))
    @test occursin("panels 3/3 complete", messages)
    @test occursin("estimated panel time remaining", messages)
    @test occursin("PCG iteration", messages)
    ped = read_pedigree(pedfile,inbrfile)
    @test ped.inbreeding == [0.125,0,0.25,0,0,0,0]
    @test group_ids(fit,:G) == [-10,-20,-99999999]
    @test group_model(fit,:G).qp === :altered
    @test group_model(fit,:G).group_variance_ratio == 1
    @test level_ids(fit,:G) == ped_ids
    @test level_ids(fit,:nhy1) == [0,1,2]
    @test length(fixed_labels) == 3
    @test length(fit.model.y) == 7
    @test fit.model.residual.diag ≈ [1.4,1.2,0.8,2,0.6,1.1,0.5] ./ var_residual
    # Compare to a dense mixed model constructed from parent transmission and
    # the defining altered-QP precision blocks.
    idrow = Dict(id => j for (j,id) in enumerate(ped_ids))
    groups = [-10,-20,-99999999]
    groupcol = Dict(id => j for (j,id) in enumerate(groups))
    P = Matrix{Float64}(I,7,7)
    B = zeros(7,3)
    D = zeros(7)
    for i in eachindex(ped_ids)
        parental_F = Float64[]
        for parent in (sire[i], dam[i])
            if parent > 0
                P[i,idrow[parent]] = -0.5
                push!(parental_F, ped.inbreeding[idrow[parent]])
            else
                B[i, groupcol[parent == 0 ? -99999999 : parent]] += 0.5
                push!(parental_F,-1.0)
            end
        end
        D[i] = (2 - sum(parental_F)) / 4
    end
    A = inv(P) * Diagonal(D) * inv(P)'
    Q = P \ B
    g = [idrow[id] for id in [160,120,150,140]]
    p = [0.25,0.7,0.5]
    Z = ([2 1 1; 0 1.4 0; 1 2 2; 2 1 0] .- 2p') / sqrt(sum(2 .* p .* (1 .- p)))
    G = (1-w)*Z*Z' + w*A[g,g]
    Hinv = inv(A)
    Hinv[g,g] += inv(G) - inv(A[g,g])
    HAinv = inv(A)
    HAinv[g,g] -= inv(A[g,g])
    penalty = [Hinv -HAinv*Q; -Q'*HAinv Q'*HAinv*Q+I] / var_G

    data = read_temperament(datafile)
    X, _ = fixed_design(data.classes)
    N = Float64.(data.nhy1 .== [0 1 2])
    W = Float64.(data.nav_id .== reshape(ped_ids,1,:))
    M = [Matrix(X) N W zeros(7,3)]
    Rinv = Diagonal(data.w1 ./ var_residual)
    C = M' * Rinv * M
    C[4:6,4:6] += Matrix(I,3,3) / var_nhy1
    C[7:16,7:16] += penalty
    expected = C \ (M' * Rinv * data.temp1)
    @test fixed_effects(fit) ≈ expected[1:3]
    @test vec(breeding_values(fit,:nhy1)) ≈ expected[4:6]
    @test vec(breeding_values(fit,:G)) ≈ expected[7:13]
    @test vec(group_effects(fit,:G)) ≈ expected[14:16]
end

@testset "MiX99 temperament control file" begin
    bundled = mix99_inputs(joinpath(DEMO_DIR, "temperament.clim"); progress_io=devnull)
    @test bundled.var_nhy1 == 0.23426761
    @test bundled.var_G == 0.23387126
    @test bundled.var_residual == 1.8319894
    @test RUN_PARAMETERS.polygenic_w == 0.3
    mktempdir() do dir
        template = read(joinpath(DEMO_DIR, "temperament.clim"), String)
        model = joinpath(dir, "run.clim")
        # A local control file can mix absolute and relative paths.
        center = joinpath(dir, "p.dat")
        source = replace(template, "allele_hol_freq_cal_1col1.dat" => center)
        write(model, replace(source, "\n" => " \\\n"))
        mkpath(joinpath(dir, "SS"))
        par = joinpath(dir, "SS", "SS.PARIN")
        write(par, "2 1 1 0.3\n1 1 1 1.9D-1\n3 1 1 1.75 ! residual\n")
        inputs = withenv("TEMPERAMENT_SNP_ROWS"=>"4") do
            mix99_inputs(model; progress_io=devnull)
        end
        @test inputs.centerfile == center
        @test inputs.snp_rows == 4
        @test inputs.datafile == joinpath(dir, "Data", "temp_dat_SS")
        @test inputs.pedfile == joinpath(dir, "Data", "hol1.dat")
        @test inputs.inbrfile == joinpath(dir, "Program", "inbreed.dat")
        @test inputs.snpfile == joinpath(dir, "Data", "HOL_genotypes.txt")
        @test (inputs.var_nhy1, inputs.var_G, inputs.var_residual) == (0.19, 0.3, 1.75)
        mkpath(dirname(inputs.datafile))
        mkpath(dirname(inputs.inbrfile))
        cp(joinpath(DEMO_DIR,"records.txt"), inputs.datafile)
        cp(joinpath(DEMO_DIR,"pedigree.txt"), inputs.pedfile)
        cp(joinpath(DEMO_DIR,"inbreeding.txt"), inputs.inbrfile)
        write(center, "0.25\n0.7\n0.5\n")
        @test read_frequencies(center, 3:4) == [0.7, 0.5]
        open(inputs.snpfile, "w") do io
            for line in eachline(joinpath(DEMO_DIR,"genotypes.txt"))
                id, a, b, c = split(line)
                println(io, lpad(id,10), ' ', "0$(a)0$(b)0$(c)99")
            end
        end
        fit = fit_temperament(; inputs..., snp_columns=2:4, panel=2, progress_io=devnull).fit
        @test fit.converged
        @test fit.model.effects[1].cinv[1,1] ≈ 1/0.19
        @test fit.model.effects[2].cinv[1,1] ≈ 1/0.3
        @test fit.model.residual.diag ≈ [1.4,1.2,0.8,2,0.6,1.1,0.5] ./ 1.75
        cp(joinpath(DEMO_DIR,"genotypes.txt"), inputs.snpfile; force=true)
        spaced = fit_temperament(; inputs..., snp_columns=2:4, panel=2, progress_io=devnull).fit
        @test breeding_values(spaced, :G) ≈ breeding_values(fit, :G)

        @test_throws r"requires complete" fit_temperament(; inputs..., snp_columns=2:4,
                                                         kernel=:byte, progress_io=devnull)
        # Compare exported total EBVs for a complete-call file in shuffled pedigree order.
        write(inputs.snpfile, replace(read(inputs.snpfile, String), "120 0 3 0" => "120 0 1 0"))
        ref = fit_temperament(; inputs..., snp_columns=2:4, panel=2, progress_io=devnull).fit
        fused = fit_temperament(; inputs..., snp_columns=2:4, panel=2,
                                kernel=:byte, progress_io=devnull).fit
        @test fused.model.effects[2].precision.base.z isa SevenLeagueBoots.ByteDesign
        output = joinpath(dir, "comparison.tsv")
        write_ebvs(output, fused)
        lines = readlines(output)
        @test first(lines) == "nav_id\tEBV_temp1"
        rows = split.(lines[2:end], '\t')
        @test parse.(Int, first.(rows)) == level_ids(ref, :G)
        @test parse.(Float64, last.(rows)) ≈ vec(breeding_values(ref, :G)) rtol=1e-7

        # The control file declares I10,1X,I2 fields, but HOL also exports
        # I10 followed by a single space and digit per marker (92,694 bytes).
        calls = repeat([0, 1, 2], cld(length(SNP_COLUMNS),3))[1:length(SNP_COLUMNS)]
        line = lpad(123,10) * " " * join(calls, " ")
        @test ncodeunits(line) == 92694
        write(inputs.snpfile, line * "\n")
        log = IOBuffer()
        @test snp_reader(inputs.snpfile, SNP_COLUMNS, 3, false, log) === read_delimited_snps!
        ids, z = read_snps(inputs.snpfile, SNP_COLUMNS; snp_rows=1, progress_io=log)
        @test ids == [123]
        @test z.calls[1,:] == calls
        @test !occursin("Counting genotype records", String(take!(log)))
        @test_throws r"found 1" read_snps(inputs.snpfile, SNP_COLUMNS; snp_rows=2, progress_io=log)
        write(inputs.snpfile, line * "\n" * line * "\n")
        @test_throws r"found more" read_snps(inputs.snpfile, SNP_COLUMNS; snp_rows=1, progress_io=log)
        write(inputs.snpfile, "123 1 0\n")
        @test_throws r"expected at least" read_snps(inputs.snpfile, SNP_COLUMNS; progress_io=log)
        @test !occursin("Counting genotype records", String(take!(log)))

        write(model, replace(source, "weight = w1" => "weight = temp1"))
        @test_throws r"weighted model" mix99_inputs(model)
        write(par, "1 1 1 1.0\n2 1 1 2.0\n")
        @test_throws r"Missing variance" read_variances(par)
        write(par, "1 1 1 1.0\n1 1 1 2.0\n")
        @test_throws r"duplicate effect" read_variances(par)
        write(center, "0.25\n2 0.7\n")
        @test_throws r"throughout" read_frequencies(center, 2:3)
    end
end

@testset "SNP file layouts" begin
    mktempdir() do directory
        n = length(SNP_COLUMNS)
        genotypes = repeat([0, 1, 2, 9], cld(n, 4))[1:n]
        # Exactly 92,695 bytes and 46,343 fields including the animal ID.
        line = lpad(1234567890, 10) * " " * join(genotypes, " ") * "\n"
        @test ncodeunits(line) == 92695
        @test length(split(line)) == 46343
        path = joinpath(directory, "delimited")
        write(path, line * "42\t" * join(reverse(genotypes), "\t") * "\r\n")
        log = IOBuffer()
        ids, dosages = read_snps(path, SNP_COLUMNS; missing_code=9, progress_io=log)
        @test ids == [1234567890, 42]
        @test size(dosages) == (2, n)
        @test dosages.calls[1,:] == replace(genotypes, 9 => 3)
        @test dosages.calls[2,:] == replace(reverse(genotypes), 9 => 3)
        @test isnan(dosages[1, 4])
        @test occursin("whitespace-delimited fields", String(take!(log)))
        fixed = joinpath(directory, "fixed")
        write(fixed, lpad(123, 10) * " " * join(lpad.(genotypes, 2, '0')) * "\n")
        ids, dosages = read_snps(fixed, SNP_COLUMNS; missing_code=9, progress_io=log)
        @test ids == [123]
        @test dosages.calls[1,:] == replace(genotypes, 9 => 3)
        @test occursin("fixed-width fields", String(take!(log)))
        write(path, "123   0\t1  9   2  4\n7 0  2\t1   0 2\n")
        ids, dosages = read_snps(path, 3:5; missing_code=9, progress_io=log)
        @test ids == [123, 7]
        @test dosages.calls == [1 3 2; 2 1 0]
        write(path, "123 1 2\n7 0\n")
        @test_throws r":2: expected at least 3 fields" read_snps(path, 2:3; progress_io=log)
        write(path, "123 1 2\n7 0 x\n")
        @test_throws r":2: invalid SNP field in column 3" read_snps(path, 2:3; progress_io=log)
        write(path, "123 1 2\n7 0 6\n")
        @test_throws r":2: unexpected SNP code 6 in column 3" read_snps(path, 2:3; progress_io=log)
    end
end

end # module

include("variance_components_mix99.jl")
include("profile.jl")
