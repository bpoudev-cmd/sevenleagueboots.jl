using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "examples", "variance_components_mix99.jl"))

@testset "15-trait headerless phenotype format" begin
    driver = VarianceComponentsMix99
    files, columns = driver.relationship_files(joinpath(driver.DEMO_DIR, "temperament.clim"))
    @test columns == 2:46343
    @test files["PEDFILE"] == joinpath(driver.DEMO_DIR, "Data", "hol1.dat")
    mktempdir() do dir
        path = joinpath(dir, "traits.txt")
        row = "9007199254740993  " * join(1:15, "  ") * " " * join(0.5:1:14.5, " ")
        write(path, "\n$row\n")
        ids, traits, ercs = driver.read_traits(path)
        @test ids == [9007199254740993]
        @test only.(traits) == collect(1:15)
        @test only.(ercs) == collect(0.5:1:14.5)
        @test only.(last(driver.read_traits(path; unweighted=true))) == ones(15)
        write(path, replace(row, "  1  2  3  4 " => "  NA -999999.0 NaN 0 "))
        _, traits, weights = driver.read_traits(path)
        @test all(isnan, only.(traits[1:3]))
        @test only(traits[4]) == 0
        @test only.(weights[1:4]) == [0,0,0,3.5]
        write(path, replace(row, "0.5 1.5 2.5 3.5 " => "0 NA NaN -999999 "))
        _, masked, weights = driver.read_traits(path)
        @test all(isnan, only.(masked[1:4]))
        @test only.(weights[1:4]) == zeros(4)
        @test only(masked[5]) == 5
        for bad in ("-1.0", "Inf", "junk")
            write(path, replace(row, "14.5" => bad))
            @test_throws r":1: invalid ERC for trait 15" driver.read_traits(path)
        end
        write(path, "$row\n$row")
        @test_throws r"one phenotype row" driver.read_traits(path)
        write(path, "$row\n1 2")
        @test_throws r":2: expected 31 fields" driver.read_traits(path)
        write(path, replace(row, "  15 " => "  invalid "))
        @test_throws r"invalid trait 15" driver.read_traits(path)
    end
end

@testset "15-trait reference and validation fits" begin
    driver = VarianceComponentsMix99
    withenv("TEMPERAMENT_SNP_ROWS"=>"3000", "TEMPERAMENT_KERNEL"=>"tiled",
            "TEMPERAMENT_GT_METHOD"=>"direct") do
        mktempdir() do dir
            clim, path = driver.demo_inputs(dir)
            lines = readlines(path)
            fields = split(lines[1])
            fields[18] = "0" # No reference information for trait 2 despite an observed DRP.
            lines[1] = join(fields, ' ')
            fields = split(lines[2401])
            fields[19:31] .= "NA" # First validation animal has a usable ERC only for trait 2.
            lines[2401] = join(fields, ' ')
            write(path, join(reverse(lines), '\n'))
            validation = joinpath(dir, "validation.txt")
            write(validation, join(12401:13000, '\n'))
            output = joinpath(dir, "output.tsv")
            threads = BLAS.get_num_threads()
            vc = driver.run_example(["--mix99", clim, path, output, "--validation", validation,
                                     "--me-sample", "500"])
            @test BLAS.get_num_threads() == threads
            @test vc.n == 600
            @test vc.N == [2240; 2239; fill(2240, 13)]
            @test diag(vc.n_validation) == [560; 560; fill(559, 13)]
            @test vc.n_validation[1,2] == 520
            @test vc.n_validation[2,3] == 519
            @test issymmetric(vc.n_validation)
            @test all(==(vc.Me[1]), vc.Me) && 1 <= vc.Me[1] <= 64
            @test vc.genetic_covariance + vc.residual_multiplier .* vc.residual_covariance ≈ vc.phenotypic_covariance
            @test all(d -> d.relative_residual <= 1e-8, vc.diagnostics)
            rows = split.(readlines(output), '\t')
            @test length(rows) == 226
            @test all(row -> length(row) == 18, rows)
            @test rows[3][1:2] == ["1", "2"]
            @test rows[2][4] == "560"
            @test rows[3][4] == rows[17][4] == "520"
            @test parse(Float64, rows[3][10]) == vc.genetic_correlation[1,2]
            @test parse(Float64, rows[3][11]) == vc.residual_correlation[1,2]
            @test parse(Float64, last(rows)[12]) == vc.genetic_covariance[15,15]
            @test rows[1][16:18] == ["effective_n", "residual_multiplier", "rg_ratio"]
            @test parse(Float64, rows[3][16]) == vc.effective_n[1,2] < 520
            @test parse(Float64, rows[3][17]) == vc.residual_multiplier[1,2]
            ids, traits, ercs = driver.read_traits(path)
            random_ids = driver.validation_ids(ids, traits, ids, nothing, devnull)
            @test length(random_ids) == 600 # No animal has all 15 traits.
            @test random_ids == driver.validation_ids(reverse(ids), reverse.(traits), ids, nothing, devnull)
            write(validation, "10001\n10002\n10003\n")
            @test driver.validation_ids(ids, traits, ids, validation, devnull) == [10001,10002,10003]
            write(validation, "10001\n10002\n99999\n")
            @test_throws r"Unknown validation ID" driver.validation_ids(ids, traits, ids, validation, devnull)

            # Independent two-trait fits. Exclude every non-overlapping candidate
            # entirely so its observed trait cannot leak into the reference.
            typed, dosage = driver.read_snps(joinpath(dir, "snp.txt"), 2:65; progress_io=devnull)
            Z = driver.Markers(dosage; frequencies=fill(0.5, 64))
            ped = driver.read_pedigree(joinpath(dir, "ped.txt"), joinpath(dir, "inbr.txt"); progress_io=devnull)
            H = driver.GTABLUP(Z; pedigree=ped, genotyped=typed, w=0.30)
            overlap = (ids .>= 12401) .& isfinite.(traits[1]) .& isfinite.(traits[2])
            Y = stack(y[overlap] for y in traits[1:2])
            W = stack(w[overlap] for w in ercs[1:2])
            U = similar(Y)
            for j in 1:2
                keep = (ids .< 12401) .& isfinite.(traits[j])
                animal = driver.Effect(:G, H, ids[keep]; covariance=0.30)
                model = driver.Model(traits[j][keep], ones(count(keep),1), animal;
                                     residual_precision=ercs[j][keep] ./ 0.70)
                fit = driver.solve(model; rtol=1e-11)
                @test fit.converged
                Y[:,j] .-= only(driver.fixed_effects(fit))
                U[:,j] = vec(driver.breeding_values(fit, :G; ids=ids[overlap]))
            end
            expected = driver.variance_components(Y,U;N=[2240,2239],Me=vc.Me[1],erc=W)
            @test vc.residual_correlation[1,2] ≈ 0.4 atol=0.15
            # Compare to the tighter solve at the example's solver tolerance.
            @test vc.genetic_correlation[1,2] ≈ expected.genetic_correlation[1,2] atol=1e-8
            @test vc.residual_correlation[1,2] ≈ expected.residual_correlation[1,2] atol=1e-8
            @test vc.predictivity[2,1] ≈ expected.predictivity[2,1] atol=1e-8
            @test vc.pair_heritability[1,2] ≈ expected.heritability[1] atol=1e-8
            @test vc.pair_accuracy[2,1] ≈ expected.accuracy[2] atol=1e-8
        end
    end
end

@testset "Pairwise deletion and sparse overlaps" begin
    driver = VarianceComponentsMix99
    # Positive within-trait predictivities, orthogonal across traits.
    x = repeat([1.,-1,1,-1], 3)
    y = repeat([1.,1,-1,-1], 3)
    noise = x .* y
    Y = [x y]
    U = [x.+noise y.+noise]
    expected = driver.variance_components(Y,U;N=100,Me=10)
    complete = driver.pairwise_estimates(Y,U,[100,100],10)
    @test complete.n_validation == fill(12,2,2)
    @test complete.genetic_covariance ≈ expected.genetic_covariance
    @test complete.residual_covariance ≈ expected.residual_covariance
    @test complete.heritability ≈ expected.heritability
    @test complete.admissible == expected.admissible
    @test complete.effective_n ≈ fill(12,2,2)
    @test complete.residual_multiplier ≈ ones(2,2)
    negative = driver.pairwise_estimates(Y, [x-0.2y+noise y-0.2x+noise], [100,100],10)
    @test negative.rg_ratio[1,2] ≈ -0.2
    opposite = driver.pairwise_estimates(Y, [x-0.2y+noise y+0.2x+noise], [100,100],10)
    @test isnan(opposite.rg_ratio[1,2])

    Y = [x y x zeros(12) fill(NaN,12)]
    U = [U U[:,1] U[:,2] U[:,1]]
    Y[9:12,1] .= NaN
    Y[1:8,3] .= NaN
    Y[7:12,2] .= NaN
    small = driver.pairwise_estimates(Y,U,fill(100,5),10; progress_io=devnull)
    @test small.n_validation[1,3] == 0
    @test isnan(small.genetic_correlation[1,3])
    @test isnan(small.residual_correlation[3,1])
    @test small.n_validation[1,2] == 6
    @test isfinite(small.genetic_correlation[1,2])
    @test small.n_validation[5,5] == 0
    @test isnan(small.heritability[4]) && isnan(small.heritability[5])
    @test !small.admissible
    Y[7:8,3] = x[7:8]
    two = driver.pairwise_estimates(Y,U,fill(100,5),10; progress_io=devnull)
    @test two.n_validation[1,3] == 2
    @test isnan(two.residual_covariance[1,3])
end
