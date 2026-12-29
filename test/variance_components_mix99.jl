using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "examples", "variance_components_mix99.jl"))

@testset "15-trait headerless phenotype format" begin
    driver = VarianceComponentsMix99
    files, columns = driver.relationship_files(joinpath(driver.DEMO_DIR, "temperament.clim"))
    @test columns == 2:46343
    @test files["PEDFILE"] == joinpath(driver.DEMO_DIR, "Data", "hol1.dat")
    mktempdir() do dir
        path = joinpath(dir, "traits.txt")
        row = "9007199254740993  " * join(1:15, "  ") * repeat(" ignored", 15)
        write(path, "\n$row\n")
        ids, traits = driver.read_traits(path)
        @test ids == [9007199254740993]
        @test only.(traits) == collect(1:15)
        write(path, replace(row, "  1  2  3  4 " => "  NA -999999.0 NaN 0 "))
        _, traits = driver.read_traits(path)
        @test all(isnan, only.(traits[1:3]))
        @test only(traits[4]) == 0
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
            fields[2] = "-999999"
            lines[1] = join(fields, ' ')
            write(path, join(reverse(lines), '\n'))
            validation = joinpath(dir, "validation.txt")
            write(validation, join(12401:13000, '\n'))
            output = joinpath(dir, "output.tsv")
            threads = BLAS.get_num_threads()
            vc = driver.run_example(["--mix99", clim, path, output, "--validation", validation,
                                     "--me-sample", "500"])
            @test BLAS.get_num_threads() == threads
            @test vc.n == 600
            @test vc.N == [2399; fill(2400, 14)]
            @test all(==(vc.Me[1]), vc.Me) && 1 <= vc.Me[1] <= 64
            @test vc.genetic_covariance + vc.residual_covariance ≈ vc.phenotypic_covariance
            @test all(d -> d.relative_residual <= 1e-8, vc.diagnostics)
            rows = split.(readlines(output), '\t')
            @test length(rows) == 226
            @test all(row -> length(row) == 15, rows)
            @test rows[3][1:2] == ["1", "2"]
            @test parse(Float64, rows[3][10]) == vc.genetic_correlation[1,2]
            @test parse(Float64, rows[3][11]) == vc.residual_correlation[1,2]
            @test parse(Float64, last(rows)[12]) == vc.genetic_covariance[15,15]
            ids, traits = driver.read_traits(path)
            random_ids = driver.validation_ids(ids, traits, ids, nothing, devnull)
            @test 10001 ∉ random_ids
            @test random_ids == driver.validation_ids(reverse(ids), reverse.(traits), ids, nothing, devnull)
            write(validation, "10001\n10002\n10003\n")
            @test_throws r"all 15 phenotypes" driver.validation_ids(ids, traits, ids, validation, devnull)
        end
    end
end
