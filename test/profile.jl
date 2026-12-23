using Test
include(joinpath(@__DIR__, "..", "benchmark", "profile.jl"))

@testset "Profile stack attribution" begin
    io = IOBuffer()
    # Two frames on the same stack count only once, even through a native call.
    SLBProfile.hotspots(io, UInt[99,1,2,0,2,0,3,0,99,0],
                        Dict(UInt(1)=>"a", UInt(2)=>"b", UInt(3)=>"a"))
    summary = String(take!(io))
    @test occursin("project stacks 3 / 4", summary)
    @test occursin("66.7%  a", summary)
    @test occursin("33.3%  b", summary)
end

@testset "Shareable fit profile" begin
    mktempdir() do dir
        cd(dir) do
            withenv("TEMPERAMENT_GT_METHOD"=>"direct", "SLB_SAMPLE_SECONDS"=>"0.001") do
                path = SLBProfile.profile_run(["--demo"])
                @test readdir() == [path]
                report = read(path, String)
                @test occursin("genotyped=4 markers=3", report)
                @test occursin("project stacks", report)
                @test occursin("2 panels:", report)
                @test occursin("solve  wall=", report)
                @test occursin("converged=true", report)
                @test occursin("relative_residual=", report)
                @test !occursin(SLBProfile.DEMO_DIR, report)
                @test !occursin("nav_id", report)
                ebv_path = "private.tsv"
                second = SLBProfile.profile_run(["--demo", "--ebv", ebv_path])
                @test length(readlines(ebv_path)) == 8
                @test readline(ebv_path) == "nav_id\tEBV_temp1"
                @test !occursin(ebv_path, read(second, String))
            end
        end
    end
end

@testset "Production profiling without native sampling" begin
    withenv("SLB_SAMPLE_SECONDS"=>nothing) do
        @test iszero(SLBProfile.sampling_interval("--mix99"))
        @test iszero(SLBProfile.sampling_interval("--temperament"))
        @test SLBProfile.sampling_interval("--synthetic") == 0.001
    end
    withenv("SLB_SAMPLE_SECONDS"=>"0.5") do
        @test SLBProfile.sampling_interval("--mix99") == 0.5
    end
    withenv("SLB_SAMPLE_SECONDS"=>"-1") do
        @test_throws ErrorException SLBProfile.sampling_interval("--mix99")
    end

    mktempdir() do dir
        cd(dir) do
            withenv("SLB_SAMPLE_SECONDS"=>"0", "TEMPERAMENT_GT_METHOD"=>"direct") do
                path = SLBProfile.profile_run(["--demo"])
                @test readdir() == [path]
                report = read(path, String)
                @test occursin("Native stack sampling off", report)
                @test !occursin("project stacks", report)
                @test occursin("records  wall=", report)
                @test occursin("2 panels:", report)
                @test occursin("converged=true", report)
                @test endswith(report, "Profile complete\n")
            end
        end
    end

    # Read from a separate handle while the stage is running, before close().
    mktemp() do path, io
        run = SLBProfile.Run(; io)
        run(:records, () -> @test occursin("Starting records", read(path, String)))
        @test occursin("records  wall=", read(path, String))
        @test_throws ErrorException run(:design, error, "private input")
        partial = read(path, String)
        @test endswith(partial, "Starting design\n")
        @test !occursin("private input", partial)
    end
end
