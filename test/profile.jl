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
                @test occursin("2 panels:", report)
                @test occursin("solve  wall=", report)
                @test occursin("converged=true", report)
                @test occursin("relative_residual=", report)
                @test !occursin(SLBProfile.DEMO_DIR, report)
                @test !occursin("nav_id", report)
            end
        end
    end
end
