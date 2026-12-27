using Test, SevenLeagueBoots, LinearAlgebra, Random

@testset "Effective chromosome segments from marker variation" begin
    # Orthogonal, centered columns with eigenvalues 98 and 2.
    z = [7.0 0; -7 0; 0 1; 0 -1]
    @test estimate_me(z;blocksize=3)==1
    @test estimate_me(z;threshold=0.981)==2
    @test estimate_me(hcat(z,z);threshold=1)==2
    @test estimate_me(1e-10*z)==1
    @test estimate_me(GTABLUP(z;w=0.9))==1

    # A pure marker model uses the same design for training and held-out IDs.
    term = MarkerEffect(:animal,vcat(z,z),1:8)
    model = Model([1.,-1,0,0,1,-1,1,-1],ones(8,1),term)
    auto = variance_components(model;validation=5:8,Me=:auto)
    @test only(auto.Me)==1
    @test auto.heritability ≈ variance_components(model;validation=5:8,Me=1).heritability

    # Compare both streaming orientations with the explicit animal matrix.
    rng = Xoshiro(44)
    for (n,m) in ((31,8),(8,31),(11,11))
        raw = rand(rng,0:2,n,m) .* 1.0
        raw[1,2] = NaN
        raw[:,end] = raw[:,1]
        saved = copy(raw)
        Z = Markers(raw;weights=collect(1:m))
        A = Matrix(Z)
        values = reverse(eigvals(Symmetric(A*A')))
        for fraction in (0.5,0.98)
            expected = findfirst(>=(fraction*sum(values)),cumsum(values))
            @test estimate_me(Z;threshold=fraction,blocksize=3)==expected
            @test estimate_me(A;threshold=fraction,blocksize=1)==expected
        end
        @test isequal(raw,saved)
    end
    @test_throws ArgumentError estimate_me(zeros(0,4))
    @test_throws ArgumentError estimate_me(Markers(ones(5,2)))
    @test_throws ArgumentError estimate_me([1.0 NaN; 0 1])
    @test_throws ArgumentError estimate_me(z;blocksize=0)
    for threshold in (0,1.1,NaN)
        @test_throws ArgumentError estimate_me(z;threshold)
    end
end
