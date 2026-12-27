using Test, SevenLeagueBoots, Random, LinearAlgebra, SparseArrays, Mmap

include("byte_matvec.jl")

# Independent tabular relationship recursion, only for tiny reference cases.
function tabular(s,d)
    n = length(s)
    A = zeros(n,n)
    for i in 1:n
        for j in 1:i-1
            A[j,i] = A[i,j] = ((s[i]==0 ? 0 : A[s[i],j]) + (d[i]==0 ? 0 : A[d[i],j]))/2
        end
        A[i,i] = 1 + (min(s[i],d[i])==0 ? 0 : A[s[i],d[i]]/2)
    end
    A
end
eye(n) = Matrix(1.0I,n,n)
function dense(p)
    n = nlevels_for(p)
    precision_mul!(zeros(n,n),p,eye(n))
end
sire = [0,0,1,1,3,2,4,5,8,7,9,10]
dam  = [0,0,2,2,4,0,6,6,7,8,0,11]
ped = Pedigree(sire,dam)
A = tabular(sire,dam)
g = [9,5,2,7,6]
calls = [0 1 1 2; 2 0 0 1; 0 0 0 0; 1 2 0 0; 1 1 2 1]
w = 0.21
weights = [2.4,0.0,0.7,1.3]
z = Markers(calls;weights)
freq = vec(sum(calls;dims=1))/10
Z = (calls .- 2freq')*Diagonal(sqrt.(weights ./ sum(2 .* freq .* (1 .- freq) .* weights)))
G = (1-w)*Z*Z' + w*A[g,g]
Hinv = inv(A)
Hinv[g,g] += inv(G) - inv(A[g,g])
h = GTABLUP(z;pedigree=ped,genotyped=g,w,panel=3)

@testset "Pedigree recursion and ancestor elimination" begin
    @test ped.inbreeding ≈ diag(A).-1
    @test dense(ped) ≈ inv(A)
    @test precision_diagonal(ped) ≈ diag(inv(A))
    @test dense(h.marginal) ≈ inv(A[g,g])
    @test dense(h) ≈ Hinv
    @test Matrix(z) ≈ Z
    @test dense(GTABLUP(z;w)) ≈ inv((1-w)*Z*Z'+w*I)
    @test dense(GTABLUP(Z;genotyped=reverse(1:5),w)) ≈ reverse(inv((1-w)*Z*Z'+w*I),dims=(1,2))
    rng = Xoshiro(1)
    for n in (6,48,105)
        s = [rand(rng,0:i-1) for i in 1:n]
        d = [rand(rng,0:i-1) for i in 1:n]
        a = tabular(s,d)
        p = Pedigree(s,d)
        @test p.inbreeding ≈ diag(a).-1 atol=1e-12
        @test dense(p) ≈ inv(a)
        @test precision_diagonal(p) ≈ diag(inv(a))
        @test dense(Pedigree(s,d;inbreeding=diag(a).-1)) ≈ inv(a)
        for ids in (collect(1:n),randperm(rng,n),randperm(rng,n)[1:n÷3])
            T = randn(rng,length(ids),7)
            Q = GTABLUP(T;pedigree=p,genotyped=ids,w,panel=3)
            ref = inv(a)
            ref[ids,ids] += inv((1-w)*T*T'+w*a[ids,ids])-inv(a[ids,ids])
            @test dense(Q) ≈ ref atol=1e-10
        end
    end
end

@testset "PLINK bit order, missing calls, centering, threaded tiles" begin
    mktempdir() do dir
        path = joinpath(dir,"x.bed")
        write(path,UInt8[0x6c,0x1b,0x01,0xe4,0x02,0x0f,0x03])
        bed = plink(path,5,2)
        D = [0.0 2; NaN 2; 1 0; 2 0; 1 2]
        @test isequal(Matrix(bed.data),D)
        @test Matrix(bed) ≈ Matrix(Markers(D))
        @test bed[2,1] == 0
        @test dense(GTABLUP(bed;panel=1)) ≈ dense(GTABLUP(Matrix(bed)))
        @test_throws DimensionMismatch plink(path,10,2)
        write(joinpath(dir,"bad"),zeros(UInt8,7))
        @test_throws ArgumentError plink(joinpath(dir,"bad"),5,2)
    end
    @test Matrix(Markers([missing 0;1 2];frequencies=[0.5,0.5])) ≈ [0  -1;0 1]
    rng = Xoshiro(12)
    zbig = Markers(rand(rng,Int8(0):Int8(2),8250,137))
    a = GTABLUP(zbig;panel=21)
    ref = GTABLUP(Matrix(zbig);panel=37)
    v = randn(rng,8250,3)
    @test precision_mul!(similar(v),a,v) ≈ precision_mul!(similar(v),ref,v)

    # Check setup with a nonempty Schur workspace, a partial panel, and
    # enough rows to take the threaded path when multiple threads are enabled.
    parents = 2063
    ids = parents+1:parents+size(zbig,1)
    p = Pedigree([zeros(Int,parents); cld.(1:size(zbig,1),4)], zeros(Int,last(ids)))
    progress = NTuple{4,Int}[]
    gtab = GTABLUP(zbig;pedigree=p,genotyped=ids,w=0.3,panel=65,
                   panel_callback=(done,total,work,all_work) ->
                       push!(progress,(done,total,work,all_work)))
    @test progress == [(0,3,0,13634), (1,3,4225,13634),
                       (2,3,12675,13634), (3,3,13634,13634)]
    design = Matrix(zbig)
    weighted = precision_mul!(similar(design),gtab.marginal,design)
    K = design' * weighted / 0.3 + I / 0.7
    @test gtab.chol.U' * gtab.chol.U ≈ K
end

@testset "Direct setup timing and batched ancestor solves" begin
    stats = NamedTuple[]
    ref = GTABLUP(z;pedigree=ped,genotyped=g,w,panel=3,
                 panel_callback=(_,_,_,_,s) -> push!(stats,s))
    @test dense(ref) ≈ Hinv
    @test [s.width for s in stats] == [0,3,1]
    @test all(s -> min(s.decode_s,s.pedigree_s,s.product_s) >= 0, stats)
    rng = Xoshiro(832)
    design = Markers(rand(rng,UInt8(0):UInt8(2),1037,521))
    direct = GTABLUP(design;w=0.3,panel=128)
    Zref = Matrix(design)
    @test direct.chol.U' * direct.chol.U ≈ Zref' * Zref / 0.3 + I / 0.7
    n = 4100
    for a in (32,72)
        lower = sparse(LowerTriangular(0.01 .* randn(rng,a,a)+I))
        cross = sprandn(rng,a,n,0.04)
        gg = spdiagm(0 => fill(3.0,n))
        q = SevenLeagueBoots.Marginal(gg,cross,lower)
        x = randn(rng,n,131)
        expected = gg*x - cross' * ((Matrix(lower)*Matrix(lower)') \ (cross*x))
        y = similar(x)
        scratch = zeros(a,131)
        SevenLeagueBoots.factor_pedigree!(y,q,copy(x),scratch)
        @test y ≈ expected
        cols = 3:15
        SevenLeagueBoots.factor_columns!(view(y,:,cols),q,view(x,:,cols),view(scratch,:,cols))
        @test y ≈ expected
    end
end

@testset "Randomized PCA" begin
    rng = Xoshiro(2)
    for (n,m) in ((25,13),(9,20))
        d = randn(rng,n,m)
        pc = marker_pca(d,4;oversample=25,blockrows=3)
        f = svd(d)
        @test pc.scores ≈ d*pc.loadings
        @test pc.eigenvalues ≈ f.S[1:4].^2
        @test pc.loadings'*pc.loadings ≈ eye(4)
        @test pc.explained ≈ sum(abs2,f.S[1:4])/sum(abs2,f.S)
        @test pc.scores*pc.scores' ≈ f.U[:,1:4]*Diagonal(f.S[1:4].^2)*f.U[:,1:4]'
    end
    pc = marker_pca(z,4;blockrows=2)
    @test dense(GTABLUP(pc.scores;pedigree=ped,genotyped=g,w)) ≈ Hinv
    mktemp() do _,io
        scores = Mmap.mmap(io,Matrix{Float32},(5,2))
        a = marker_pca(z,2;scores,blockrows=1)
        @test a.scores === scores
        @test a.scores ≈ Z*a.loadings
        @test dense(GTABLUP(scores)) ≈ dense(GTABLUP(Float64.(scores)))
    end
end

function incidence(ids,basis,n)
    B = zeros(size(ids,1),n*size(basis,2))
    for j in axes(basis,2), i in axes(basis,1)
        h = ids isa AbstractVector ? ids[i] : ids[i,j]
        h == 0 || (B[i,h+n*(j-1)] = basis[i,j])
    end
    B
end

@testset "Correlated traits, random regression and maternal effects" begin
    rng = Xoshiro(4)
    n = 48
    y = randn(rng,n)
    animal = repeat(1:12,inner=4)
    trait = repeat([1,2],n÷2)
    X = sparse(1:n,trait,ones(n))
    time = randn(rng,n)
    basis = [Matrix(X) time .* (trait.==1)]
    C = [1.4 0.3 -0.5;0.3 1.0 0.05;-0.5 0.05 0.7]
    maternal = hcat(animal,dam[animal])
    M = [0.5 0.1;0.1 0.3]
    Rinv = kron(sparse(1.0I,n÷2,n÷2),sparse([2.0 -0.3;-0.3 1.0]))
    model = Model(y,X,Effect(:growth,h,animal;basis,covariance=C),
                  Effect(:pair,h,maternal;covariance=M),
                  Effect(:pe,Independent(12),animal;covariance=0.4);residual_precision=Rinv)
    D = hcat(Matrix(X),incidence(animal,basis,12),incidence(maternal,ones(n,2),12),
             incidence(animal,ones(n,1),12))
    L = D'*Rinv*D
    L[3:38,3:38] += kron(inv(C),Hinv)
    L[39:62,39:62] += kron(inv(M),Hinv)
    L[63:74,63:74] += 2.5I
    b = D'*Rinv*y
    reference = L \ b
    probe = randn(rng,length(b))
    @test equations(model)*probe ≈ L*probe
    @test rhs(model) ≈ b
    for preconditioner in (:block,:diagonal)
        result = solve(model;rtol=1e-11,preconditioner)
        @test result.converged
        @test result.x ≈ reference rtol=1e-8
        @test result.relative_residual ≈ norm(L*result.x-b)/norm(b) atol=1e-13
        @test fixed_effects(result) ≈ reference[1:2]
        u = breeding_values(result,:growth)
        @test u ≈ reshape(reference[3:38],12,3)
        @test marker_effects(h,u) ≈ (1-w)*Z'*(G \ u[g,:])
        @test solve(model;initial=result.x).iterations == 0
        @test_throws KeyError breeding_values(result,:other)
    end
    @test !solve(model;maxiter=1).converged
    @test solve(model;refresh=50,rtol=1e-9).x ≈ reference rtol=1e-6
end

@testset "Weighted single trait, empty fixed design and validation" begin
    ids = [2,3,3,1,4,1,5]
    y = collect(1.0:7)
    r = y ./ 3
    e = Effect(:animal,GTABLUP(z;w),ids)
    m = Model(y,zeros(7,0),e;residual_precision=r)
    D = eye(5)[ids,:]
    ref = (D'*Diagonal(r)*D + inv((1-w)*Z*Z'+w*I)) \ (D'*(r.*y))
    @test solve(m).x ≈ ref
    @test solve(Model(zeros(7),ones(7,1),e)).iterations == 0
    @test_throws ArgumentError Pedigree([2,1],[0,0])
    @test_throws ArgumentError GTABLUP(z;w=0)
    @test_throws ArgumentError GTABLUP(z;genotyped=[1,1,2,3,4])
    @test_throws ArgumentError Markers(fill(0,4,3))
    @test_throws ArgumentError Markers([0 3;1 2])
    @test_throws ArgumentError Markers(calls;weights=-weights)
    @test_throws ArgumentError Effect(:bad,h,[13])
    @test_throws ArgumentError Model(y,ones(7,1),e,e)
    @test_throws ArgumentError Model(y,ones(7,1),e;residual_precision=0)
    @test_throws ArgumentError solve(Model(y,zeros(7,1),e))
    @test_throws PosDefException Effect(:bad,h,ids;covariance=-1)
end

@testset "Unblended genomic random regression in marker space" begin
    rng = Xoshiro(65)
    ids = repeat(1:5,3)
    y = randn(rng,15)
    B = [ones(15) randn(rng,15)]
    X = ones(15,1)
    C = [1.0 0.3;0.3 0.5]
    e = MarkerEffect(:genetic,z,ids;basis=B,covariance=C)
    model = Model(y,X,e)
    D = [X Z[ids,:] B[:,2].*Z[ids,:]]
    M = D'*D
    M[2:end,2:end] += kron(inv(C),eye(4))
    ref = M \ (D'*y)
    fit = solve(model;rtol=1e-11)
    @test fit.converged
    @test fit.x ≈ ref
    @test marker_effects(fit,:genetic) ≈ reshape(ref[2:end],4,2)
    @test breeding_values(fit,:genetic) ≈ Z*reshape(ref[2:end],4,2)
end

@testset "Truncated sketch, PC back-projection and reusable products" begin
    rng = Xoshiro(78)
    signal = randn(rng,150,4)*randn(rng,4,50)
    Zsmall = signal + 0.001randn(rng,150,50)
    pc = marker_pca(Zsmall,4;oversample=3,power=2,blockrows=17)
    @test pc.explained > 0.99999
    @test pc.scores ≈ Zsmall*pc.loadings
    @test norm(Zsmall - pc.scores*pc.loadings')/norm(Zsmall) < 0.001
    @test_throws ArgumentError marker_pca(Zsmall,4;scores=view(Zsmall,:,1:4))
    reduction = marker_pca(z,2)
    a = GTABLUP(reduction.scores;pedigree=ped,genotyped=g,w)
    model = Model(collect(1.0:12),ones(12,1),Effect(:a,a,1:12))
    fit = solve(model;rtol=1e-10)
    @test fit.converged
    gamma = marker_effects(fit,:a)
    @test Z*(reduction.loadings*gamma) ≈ reduction.scores*gamma
    L = equations(model)
    y = similar(fit.x)
    mul!(y,L,fit.x)
    @test y ≈ rhs(model)
    @test_throws ArgumentError mul!(y,L,y)
end

include("identifiers.jl")
include("groups.jl")
include("random_groups.jl")
include("estimate_me.jl")
include("variance_components.jl")
