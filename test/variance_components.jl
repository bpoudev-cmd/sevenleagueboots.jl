using Test, SevenLeagueBoots, LinearAlgebra, Random, SparseArrays

@testset "Predictivity and covariance decomposition" begin
    # Construct centered columns with specified sample covariance, in order
    # phenotype 1, phenotype 2, predictor 1, predictor 2.
    P = [4.0 0.6; 0.6 9.0]
    C = [0.4 -0.10; -0.08 0.3]
    cross = Diagonal([2,3])*C
    V = [P cross; cross' Matrix(1.0I,2,2)]
    Q = Matrix(qr([ones(8) randn(Xoshiro(1),8,4)]).Q)[:,2:5]
    data = sqrt(7)*Q*cholesky(V).U
    Y = data[:,1:2] .+ [23.0 -2.0]
    U = data[:,3:4]
    original = copy(Y)
    args = (;N=[200,270],Me=120)
    vc = variance_components(Y,U;args...)
    @test Y==original
    @test vc.n==8
    @test vc.predictivity ≈ C
    @test vc.heritability ≈ [0.4,0.25]
    h = sqrt.([0.4,0.25])
    acc = [sqrt(0.4),0.6]
    @test vc.accuracy ≈ acc
    D = C ./ (h*acc')
    @test vc.directional_correlation ≈ D
    @test vc.genetic_correlation ≈ (D+D')/2
    @test variance_components(Y,U;args...,direction=:upper).genetic_correlation ≈ Symmetric(D,:U)
    @test variance_components(Y,U;args...,direction=:lower).genetic_correlation ≈ Symmetric(D,:L)
    G = ((D+D')/2) .* (sqrt.([1.6,2.25])*sqrt.([1.6,2.25])')
    @test vc.genetic_covariance ≈ G
    @test vc.phenotypic_covariance ≈ P
    @test vc.residual_covariance ≈ P-G
    @test vc.residual_correlation[1,2] ≈ (0.6-G[1,2])/sqrt(2.4*6.75)
    @test vc.admissible

    # Table 1, Holstein milk. Published predictivity and h² are rounded.
    u = 0.55Q[:,1]+sqrt(1-0.55^2)*Q[:,2]
    milk = variance_components(Q[:,1],u;N=580000,Me=15000)
    @test round(only(milk.heritability);digits=2)==0.33
    @test milk.genetic_correlation==milk.residual_correlation==ones(1,1)

    @test_throws ArgumentError variance_components(Y,-U;args...)
    @test_throws ArgumentError variance_components(ones(8),u;N=1,Me=1)
    @test_throws ArgumentError variance_components(fill(0.1,10),fill(0.1,10);N=1,Me=1)
    @test_throws ArgumentError variance_components(Y,U;N=0,Me=1)
    @test_throws ArgumentError variance_components(Y,U;N=1,Me=Inf)
    @test_throws ArgumentError variance_components(Y,U;N=100,Me=:auto)
    @test_throws DimensionMismatch variance_components(Y,U;N=[100],Me=1)
    @test_throws DimensionMismatch variance_components(Y,u;args...)
    @test_throws ArgumentError variance_components(Y,U;args...,direction=:both)
    invalid = @test_logs (:warn,r"not positive definite") variance_components(u,u;N=100,Me=10)
    @test !invalid.admissible && only(invalid.heritability)>1
    @test isnan(only(invalid.residual_correlation))
end

@testset "Unbalanced validation groups" begin
    y = [2.,4, 8,9,10, 4,6,6,8]
    u = [1.,2, 1,2,1, 0,1,-1,0]
    labels = [10,10,20,20,20,40,40,40,40]
    vc = variance_components(y,u;groups=labels,N=1000,Me=10)
    # Within SS = 2+2+8. Group means = 3, 9 and 6.
    between = 2*3^2+3*9^2+4*6^2-sum(y)^2/9
    @test only(vc.phenotypic_covariance) ≈ 2
    @test only(vc.group_covariance) ≈ (between-2*2)/(9-29/9)
    @test only(vc.predictivity) ≈ 1/sqrt(12*(0.5+2/3+2))
    @test_throws ArgumentError variance_components(y,u;groups=1:9,N=10,Me=10)
    @test_throws ArgumentError variance_components(y,u;groups=[missing;labels[2:end]],N=10,Me=10)
end

@testset "Reference-only fits and validation ID alignment" begin
    rng = Xoshiro(203)
    n = 120
    ids = randperm(rng,n) .+ 500
    validation = ids[81:end]
    typed = randperm(rng,n-1)
    z = randn(rng,n,8)/sqrt(8)
    ped = Pedigree(ids,zeros(Int,n),zeros(Int,n))
    H = GTABLUP(z[typed,:];pedigree=ped,genotyped=ids[typed])
    groups = repeat(1:5,n÷5)
    X = sparse([ones(n) randn(rng,n)])
    weights = rand(rng,n) .+ 0.5
    Y = z*randn(rng,8,2) + X*randn(rng,2,2) + randn(rng,n,2)
    Y .+= 2 .* [groups reverse(groups)]
    # One reference animal has two observations and one candidate is untyped.
    rows = [1:n;1]
    function trait(j,r)
        animal = Effect(:G,H,ids[r];covariance=0.8)
        herd = Effect(:herd,Independent(5),groups[r];covariance=4.0)
        Model(Y[r,j],X[r,:],herd,animal;residual_precision=weights[r])
    end
    a,b = trait(1,rows),trait(2,shuffle(rng,rows))
    args = (;validation,genetic=:G,Me=2,rtol=1e-10)
    vc = variance_components(a,b;args...)
    @test vc.N==[80,80]
    @test all(d -> d.relative_residual<=1e-10,vc.diagnostics)
    clean = copy(Y[81:end,:])
    U = similar(clean)
    for j in 1:2
        fit = solve(trait(j,[1:80;1]);rtol=1e-10)
        clean[:,j] .-= X[81:end,:]*fixed_effects(fit)
        clean[:,j] .-= vec(breeding_values(fit,:herd;ids=groups[81:end]))
        U[:,j] = breeding_values(fit,:G;ids=validation)[:,1]
    end
    expected = variance_components(clean,U;N=80,Me=2)
    @test vc.predictivity ≈ expected.predictivity
    @test vc.residual_covariance ≈ expected.residual_covariance
    @test vc.genetic_covariance ≈ expected.genetic_covariance
    auto = variance_components(a,b;args...,Me=:auto)
    explicit = variance_components(clean,U;N=80,Me=estimate_me(z[typed,:]))
    @test auto.Me==explicit.Me
    @test auto.heritability ≈ explicit.heritability
    @test auto.genetic_correlation ≈ explicit.genetic_correlation
    @test auto.residual_correlation ≈ explicit.residual_correlation
    @test_throws ArgumentError variance_components(a;validation,Me=:auto,genetic=:herd)
    override = variance_components(a;args...,N=60)
    @test override.N==[60]
    @test only(override.heritability)>vc.heritability[1]
    grouped = variance_components(a;args...,group=:herd)
    @test only(grouped.group_covariance)>0
    @test_throws ErrorException variance_components(a;args...,maxiter=0)
    @test_throws ArgumentError variance_components(a;args...,validation=ids[1:4])
    @test_throws ArgumentError variance_components(a;args...,validation=fill(ids[2],3))
    @test_throws ArgumentError variance_components(trait(1,1:119);args...)
    @test_throws KeyError variance_components(a;args...,genetic=:bad)
    correlated = Model(a.y,a.X,a.effects...;residual_precision=I+ones(length(rows),length(rows)))
    @test_throws ArgumentError variance_components(correlated;args...)
end

@testset "Validation moments with effective record contributions" begin
    rng = Xoshiro(502)
    n = 400
    W = rand(rng, [0.25, 1., 2., 4.], n, 2)
    U = randn(rng, n, 2)
    Y = U + randn(rng,n,2) ./ sqrt.(W) .+ [35. -4.]
    original = copy(W)
    args = (;N=[1100,900], Me=90)
    vc = variance_components(Y,U; args..., erc=W)
    @test W == original

    # Explicit weighted centering and the error contribution of each animal.
    q = sqrt.(W[:,1] .* W[:,2])
    A = Diagonal(q) - q*q'/sum(q)
    A ./= tr(A)
    P = Y'*A*Y
    B = zeros(2,2)
    for k in 1:n
        D = Diagonal(1 ./ sqrt.(W[k,:]))
        B .+= A[k,k] .* (D*ones(2,2)*D)
    end
    C = (Y'*A*U) ./ sqrt.(diag(P)*diag(U'*A*U)')
    @test vc.effective_n ≈ sum(q)^2 / sum(abs2,q)
    @test vc.predictivity ≈ C
    @test vc.phenotypic_covariance ≈ P
    @test vc.residual_multiplier ≈ B
    R = (P - vc.genetic_covariance) ./ B
    @test vc.residual_covariance ≈ R
    @test vc.residual_correlation[1,2] ≈ R[1,2]/sqrt(R[1,1]*R[2,2])

    unit = variance_components(Y,U; args..., erc=ones(n,2))
    plain = variance_components(Y,U; args...)
    @test unit.genetic_covariance ≈ plain.genetic_covariance
    @test unit.residual_covariance ≈ plain.residual_covariance
    @test unit.effective_n ≈ n
    @test unit.residual_multiplier ≈ ones(2,2)

    # Changing ERC units changes the unit-weight residual scale only.
    scale = [4.,9.]
    rescaled = variance_components(Y,U; args..., erc=W .* scale')
    @test rescaled.genetic_correlation ≈ vc.genetic_correlation
    @test rescaled.residual_correlation ≈ vc.residual_correlation
    @test rescaled.residual_covariance ≈ R .* sqrt.(scale*scale')
    single = variance_components(Y[:,1],U[:,1]; N=1100, Me=90, erc=W[:,1])
    @test single.effective_n ≈ sum(W[:,1])^2/sum(abs2,W[:,1])

    @test_throws DimensionMismatch variance_components(Y,U; args..., erc=W[:,1])
    @test_throws ArgumentError variance_components(Y,U; args..., erc=W, groups=1:n)
    @test_throws ArgumentError variance_components([Y Y],[U U]; N=100, Me=5, erc=[W W])
    for invalid in (0,-1,Inf,NaN)
        W[1,1] = invalid
        @test_throws ArgumentError variance_components(Y,U; args..., erc=W)
    end
end
