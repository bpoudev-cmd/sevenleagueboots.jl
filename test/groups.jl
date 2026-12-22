# Retain the v0.3 fixed/full tests with their original parameterization.
legacy_group(args...;kwargs...) = Effect(args...;qp=:full,group_effect=:fixed,kwargs...)

# Independent regression on explicit group fractions for reference only.
function fractions(s,d,groups)
    Q = zeros(length(s),length(groups))
    for i in eachindex(s), parent in (s[i],d[i])
        if parent > 0
            Q[i,:] .+= 0.5 .* Q[parent,:]
        elseif parent < 0
            Q[i,findfirst(==(parent),groups)] += 0.5
        end
    end
    Q
end

@testset "Full Quaas–Pollak transformation and explicit group regression" begin
    rng = Xoshiro(97)
    labels = [91,44,52,1,7,23,2,11,205,20,700,34]
    order = [12,7,4,11,3,8,2,1,10,5,9,6]
    ss = copy(sire)
    dd = copy(dam)
    ss[1:2] .= [-1,-999999]
    dd[[1,2,6,11]] .= [-1,-999999,-8,-8]
    groups = [-1,-8,-999999]
    ext(i) = i > 0 ? labels[i] : i
    p = Pedigree(labels[order],ext.(ss[order]),ext.(dd[order]))
    Q = fractions(ss,dd,groups)[order,:]
    @test group_ids(p)==groups
    @test p.inbreeding ≈ ped.inbreeding[order] atol=1e-14
    @test dense(p) ≈ inv(A)[order,order]
    @test Q*ones(3) ≈ ones(12)
    geno = GTABLUP(z;pedigree=p,genotyped=labels[g],w,panel=2)
    @test dense(geno.marginal) ≈ inv(A[g,g])
    @test dense(geno) ≈ Hinv[order,order]
    rows = repeat(1:12,2)
    data = labels[order][rows]
    W = eye(12)[rows,:]
    y = randn(rng,24)
    weights = 0.5 .+ rand(rng,24)
    X = ones(24,1)
    for (op,P) in ((p,inv(A)[order,order]),(geno,Hinv[order,order]))
        for reference in (:auto,-8,nothing)
            free = reference === :auto ? [2,3] : isnothing(reference) ? [1,2,3] : [1,3]
            F = isnothing(reference) ? zeros(24,0) : X
            effect = legacy_group(:animal,op,data;covariance=1.3,group_reference=reference)
            m = Model(y,F,effect;residual_precision=weights)
            # Directly check the augmented QP penalty before solving.
            T = [eye(12) -Q[:,free]]
            qp = m.effects[1].precision
            @test dense(qp) ≈ T'*P*T atol=1e-10
            if op isa Pedigree
                @test precision_diagonal(qp) ≈ diag(T'*P*T)
            end
            # Fit [fixed, group means, animal deviations] with a dense solver.
            D = [F W*Q[:,free] W]
            lhs = D'*Diagonal(weights)*D
            lhs[end-11:end,end-11:end] += P/1.3
            ref = lhs \ (D'*(weights.*y))
            fit = solve(m;rtol=1e-11)
            @test fit.converged
            @test group_ids(fit,:animal) == groups
            @test group_reference(fit,:animal) == (reference === :auto ? -1 : reference)
            @test level_ids(fit,:animal) == labels[order]
            @test fixed_effects(fit) ≈ ref[1:size(F,2)] atol=1e-8
            b = zeros(3)
            b[free] = ref[size(F,2)+1:end-12]
            u = ref[end-11:end]
            @test vec(group_effects(fit,:animal)) ≈ b atol=1e-8
            @test vec(animal_deviations(fit,:animal)) ≈ u atol=1e-8
            @test vec(breeding_values(fit,:animal)) ≈ u+Q*b atol=1e-8
            @test vec(breeding_values(fit,:animal;ids=data)) ≈ W*(u+Q*b) atol=1e-8
            if op isa GTABLUP
                @test vec(marker_effects(fit,:animal)) ≈ (1-w)*Z'*(G \ u[invperm(order)[g]]) atol=1e-8
            end
        end
    end
end

@testset "Multiple coefficients, anonymous parents, and group validation" begin
    # Unknown group -9 occurs twice for animal 2, once for animal 3.
    # An ungrouped founder fixes the origin. No reference is required.
    s = [0,-9,1,2,3,3]
    d = [0,-9,-4,3,4,5]
    p = Pedigree(s,d)
    groups = [-4,-9]
    Q = fractions(s,d,groups)
    @test group_ids(p) == groups
    @test Q[2,:] == [0,1]
    @test Q[3,:] == [0.5,0]
    A0 = tabular(max.(s,0),max.(d,0))
    @test dense(p) ≈ inv(A0)
    ids = repeat(1:6,inner=2)
    B = repeat(eye(2),6,1)
    C = [1.0 0.23;0.23 0.7]
    e = legacy_group(:traits,p,ids;basis=B,covariance=C)
    y = randn(Xoshiro(17),12)
    m = Model(y,sparse(B),e)
    fit = solve(m;rtol=1e-11)
    @test fit.converged
    @test isnothing(group_reference(fit,:traits))
    T = [eye(6) -Q]
    W = incidence(ids,B,8)
    D = [B W]
    L = D'*D
    L[3:end,3:end] += kron(inv(C),T'*inv(A0)*T)
    ref = L \ (D'*y)
    @test fit.x ≈ ref atol=1e-8
    @test group_effects(fit,:traits) ≈ reshape(ref[3:end],8,2)[7:8,:]
    @test animal_deviations(fit,:traits) ≈ T*reshape(ref[3:end],8,2) atol=1e-8
    @test solve(m;preconditioner=:diagonal,rtol=1e-11).x ≈ ref atol=1e-8

    # Both parent roles may be a group. Direct maternal incidence must
    # map the reference to zero and keep the remaining group rows aligned.
    full = Pedigree([-1,-2,1,1],[-1,-2,2,2])
    pairs = [1 -1;2 -2;3 2;4 2]
    m2 = Model(ones(4),ones(4,1),legacy_group(:pair,full,pairs;covariance=C))
    @test m2.effects[1].ids == [1 0;2 5;3 2;4 2]
    @test m2.dim == 11
    @test Model(ones(4),zeros(4,0),legacy_group(:a,full,1:4)).dim == 6
    @test group_ids(Pedigree([-1,-2],[missing,missing];unknown=-1)) == [-2]
    @test isempty(group_ids(Pedigree([0,1],[0,0])))
    @test_throws ArgumentError Pedigree([-2,1],[0,0],[0,0])
    @test_throws ArgumentError Pedigree([-2,1],[0,0];groups=false)
    @test_throws ArgumentError Pedigree([-Inf,1],[0,0])
    @test_throws ArgumentError legacy_group(:a,full,1:4;group_reference=-8)
    @test_throws ArgumentError legacy_group(:a,full,[-3])
    @test_throws ArgumentError GTABLUP(ones(2,1);pedigree=full,genotyped=[-1,2])
    @test_throws ArgumentError legacy_group(:a,Independent(2),1:2;group_reference=-1)
end

@testset "Grouped PC scores and correlated random regression" begin
    s = [-5,-30,1,1,3,4]
    d = [-5,-30,2,2,4,5]
    p = Pedigree(s,d)
    pc = marker_pca(z,2)
    typed = [3,2,5,4,6]
    P = GTABLUP(pc.scores;pedigree=p,genotyped=typed,w=0.25)
    ids = repeat(1:6,inner=3)
    B = [ones(18) repeat([-1.,0.,1.],6)]
    C = [1.0 0.3;0.3 0.5]
    y = randn(Xoshiro(1),18)
    e = legacy_group(:growth,P,ids;basis=B,covariance=C)
    m = Model(y,sparse(B),e)
    fit = solve(m;rtol=1e-11)
    @test group_reference(fit,:growth) == -5
    @test fit.converged
    Q = fractions(s,d,[-5,-30])
    @test breeding_values(fit,:growth) ≈ animal_deviations(fit,:growth) + Q*group_effects(fit,:growth)
    @test marker_effects(fit,:growth) ≈ marker_effects(P,animal_deviations(fit,:growth))
    T = [eye(6) -Q[:,2]]
    W = incidence(ids,B,7)
    D = [B W]
    lhs = D'*D
    lhs[3:end,3:end] += kron(inv(C),T'*dense(P)*T)
    @test fit.x ≈ lhs \ (D'*y) atol=1e-8
    @test_throws ArgumentError Model(y,ones(18,1),e)
    @test_throws ArgumentError Model(y,ones(18,1),legacy_group(:a,p,zeros(Int,18)))
    @test isempty(group_ids(Independent(2)))
    one = Pedigree([-7,-7,1],[-7,-7,2])
    f = solve(Model([0.,1.,2.],ones(3,1),legacy_group(:a,one,1:3)))
    @test f.converged && group_reference(f,:a)==-7
    @test group_effects(f,:a)==zeros(1,1)
    @test breeding_values(f,:a) ≈ animal_deviations(f,:a)
end
