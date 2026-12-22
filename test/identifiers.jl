@testset "Unsorted pedigree and external identifiers" begin
    # The reference matrices A, Hinv and G were constructed in canonical order.
    labels = [9_800_000_000_000_011, -21, 101, 42, -7, 85, 109, 91, 48, 77, 89, 15]
    label(x) = iszero(x) ? 0 : labels[x]
    rng = Xoshiro(950)
    for order in (reverse(1:12),randperm(rng,12),randperm(rng,12))
        ids = labels[order]
        s = label.(sire[order])
        d = label.(dam[order])
        p = Pedigree(ids,s,d;groups=false)
        @test level_ids(p)==ids
        @test p.inbreeding ≈ diag(A)[order].-1 atol=1e-12
        @test dense(p) ≈ inv(A)[order,order]
        @test precision_diagonal(p) ≈ diag(inv(A))[order]
        supplied = Pedigree(s,d;ids,groups=false,inbreeding=ped.inbreeding[order])
        @test dense(supplied) ≈ dense(p)
        op = GTABLUP(z;pedigree=p,genotyped=labels[g],w,panel=2)
        @test dense(op.marginal) ≈ inv(A[g,g])
        @test dense(op) ≈ Hinv[order,order]
        @test level_ids(op)==ids
        # The two-vector form also supports references to later rows.
        perm = invperm(collect(order))
        row(x) = iszero(x) ? 0 : perm[x]
        plain = Pedigree(row.(sire[order]),row.(dam[order]))
        @test dense(plain) ≈ dense(p)
        @test level_ids(plain)==1:12
    end

    perm = randperm(rng,12)
    p = Pedigree(labels[perm],label.(sire[perm]),label.(dam[perm]);groups=false)
    op = GTABLUP(z;pedigree=p,genotyped=labels[g],w)
    animal = repeat(1:12,inner=2)
    pairs = hcat(animal,dam[animal])
    C = [1.0 -0.15;-0.15 0.6]
    y = randn(rng,24)
    X = ones(24,1)
    fit = solve(Model(y,X,Effect(:joint,op,label.(pairs);covariance=C));rtol=1e-11)
    ref = solve(Model(y,X,Effect(:joint,h,pairs;covariance=C));rtol=1e-11)
    @test fit.converged && ref.converged
    @test level_ids(fit,:joint)==labels[perm]
    @test fixed_effects(fit) ≈ fixed_effects(ref)
    @test breeding_values(fit,:joint) ≈ breeding_values(ref,:joint)[perm,:]
    req = [10,1,1,8]
    @test breeding_values(fit,:joint;ids=labels[req]) ≈ breeding_values(ref,:joint)[req,:]
    @test marker_effects(fit,:joint) ≈ marker_effects(ref,:joint)
    @test_throws ArgumentError breeding_values(fit,:joint;ids=[0])
    @test_throws ArgumentError breeding_values(fit,:joint;ids=[45])
    @test_throws ArgumentError Effect(:a,op,[1]) # row numbers are not external IDs
    @test_throws ArgumentError GTABLUP(z;pedigree=p,genotyped=[labels[g[1:4]];666])
end

@testset "Identifier domains, missing parents and cycles" begin
    p = Pedigree([0,31,-12],[31,missing,missing],[-12,missing,missing];unknown=missing,groups=false)
    @test dense(p) ≈ inv([1.0 0.5 0.5;0.5 1 0;0.5 0 1])
    @test Effect(:x,p,[0,missing,-12]).ids == [1,0,3]
    @test Effect(:x,Independent([0,1];unknown=-1),[0,-1,1]).ids == [1,0,2]
    big = UInt64[typemax(UInt64),UInt64(2)^63+0x03,14]
    pp = Pedigree(big,UInt64[big[2],big[3],0],[0,0,0])
    @test level_ids(pp)==big
    @test Effect(:a,pp,big[[3,1]]).ids == [3,1]
    pf = Pedigree([4.75,-1.25],[missing,4.75],[0,0];groups=false)
    @test Effect(:a,pf,[-1.25,4.75]).ids == [2,1]
    @test_throws ArgumentError Pedigree([3,3],[0,0],[0,0])
    @test_throws ArgumentError Pedigree([3,0],[0,0],[0,0])
    @test_throws ArgumentError Pedigree([3,33],[33,1],[0,0])
    @test_throws ArgumentError Pedigree([3,33],[0,0],[33,3];inbreeding=zeros(2))
    @test_throws ArgumentError Pedigree([12,99,15],[99,0,12],[0,15,0])
    @test_throws ArgumentError Pedigree([3],[3],[0])
    @test_throws ArgumentError Pedigree([NaN],[0],[0])
    @test_throws ArgumentError Pedigree([Inf],[0],[0])
    @test_throws DimensionMismatch Pedigree([1],[0,0],[0,0])
    @test_throws ArgumentError Effect(:x,p,[999])
    chain = Pedigree([collect(2:100_000);0],zeros(Int,100_000))
    @test all(iszero,chain.inbreeding)
    @test first(chain.order)==100_000
end

@testset "Genomic-only and independent labels" begin
    ids = [-300,28,8888888111111,1,27]
    animals = [1,3,5,4,2,2,1]
    y = collect(1.0:7)
    X = ones(7,1)
    for (a,b) in ((Effect(:g,GTABLUP(z;genotyped=ids),ids[animals]),Effect(:g,GTABLUP(z),animals)),
                  (MarkerEffect(:g,z,ids[animals];genotyped=ids),MarkerEffect(:g,z,animals)),
                  (Effect(:g,Independent(ids),ids[animals]),Effect(:g,Independent(5),animals)))
        fit = solve(Model(y,X,a))
        ref = solve(Model(y,X,b))
        @test fit.converged
        @test level_ids(fit,:g)==ids
        @test breeding_values(fit,:g) ≈ breeding_values(ref,:g)
        @test breeding_values(fit,:g;ids=ids[[3,1,3]]) ≈ breeding_values(ref,:g)[[3,1,3],:]
        @test size(breeding_values(fit,:g;ids=Int[])) == (0,1)
    end
    op = GTABLUP(z;ids=reverse(ids),genotyped=ids)
    @test level_ids(op) == reverse(ids)
    @test dense(op) ≈ reverse(dense(GTABLUP(z)),dims=(1,2))
    @test_throws ArgumentError GTABLUP(z;ids,genotyped=[ids[1:4];42])
    @test_throws DimensionMismatch MarkerEffect(:x,z,ids;genotyped=ids[1:4])
end
