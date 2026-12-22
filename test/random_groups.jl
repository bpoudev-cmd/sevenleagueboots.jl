@testset "Altered and full QP versus explicit regression with a group prior" begin
    # Inbred and shuffled pedigree with anonymous and grouped parents.
    s = [-2,-19,1,1,3,2,4,5,8,7,9,10]
    d = [-2,-19,2,2,4,-7,6,6,7,8,0,11]
    order = [12,9,3,1,11,8,7,10,6,4,2,5]
    labels = collect(101:112)
    code(i) = i<=0 ? i : labels[i]
    ped4 = Pedigree(labels[order],code.(s[order]),code.(d[order]))
    Q = fractions(s,d,[-2,-7,-19])[order,:]
    Aj = A[order,order]
    Aa = inv(Aj)
    Hg = Hinv[order,order]
    typed = invperm(order)[g]
    S = eye(12)[typed,:]
    M = inv(Aj[typed,typed])
    P0 = Aa - S'*M*S
    Qadj = Q - Aj[:,typed]*M*Q[typed,:]
    @test norm(Qadj[typed,:]) < 1e-12
    @test norm(Qadj-Q) > 0.1
    @test Hg*Qadj ≈ P0*Q
    geno = GTABLUP(z;pedigree=ped4,genotyped=labels[g],w,panel=2)
    y = randn(Xoshiro(404),24)
    X = ones(24,1)
    rows = repeat(1:12,2)
    data = labels[order][rows]
    W = eye(12)[rows,:]
    C = 1.7
    T = [eye(12) -Q]
    U = [S zeros(length(g),3)]
    for (op,form) in ((geno,:altered),(geno,:full),(ped4,:pedigree))
        P = form == :pedigree ? Aa : Hg
        B = form == :altered ? Qadj : Q
        T0 = form == :altered ? T'*P0*T+U'*inv(G)*U : T'*P*T
        for r in (1.0,1.25,0.2)
            effect = if r == 1 && form != :full
                Effect(:a,op,data;covariance=C)
            else
                Effect(:a,op,data;covariance=C,qp=form == :full ? :full : :altered,
                       group_variance_ratio=r)
            end
            model = Model(y,X,effect)
            @test model.dim == 16
            prior = Diagonal([zeros(12);fill(inv(r),3)])
            @test dense(effect.precision) ≈ T0+prior atol=1e-10
            # Explicit, untransformed regression with independent group blocks.
            D = [X W*B W]
            lhs = D'*D
            lhs[2:4,2:4] += eye(3)/(r*C)
            lhs[5:end,5:end] += P/C
            ref = lhs \ (D'*y)
            fit = solve(model;rtol=1e-11)
            @test fit.converged
            @test group_model(fit,:a) == (;qp=form,group_effect=:random,
                    group_variance_ratio=r,group_reference=nothing)
            @test fixed_effects(fit) ≈ ref[1:1] atol=1e-8
            @test vec(group_effects(fit,:a)) ≈ ref[2:4] atol=1e-8
            @test vec(animal_deviations(fit,:a)) ≈ ref[5:end] atol=1e-8
            @test vec(breeding_values(fit,:a)) ≈ ref[5:end]+B*ref[2:4] atol=1e-8
            if form != :pedigree
                @test vec(marker_effects(fit,:a)) ≈ (1-w)*Z'*(G \ ref[4 .+ typed]) atol=1e-8
            end
        end
    end
    altfixed = Effect(:a,geno,data;group_effect=:fixed)
    @test dense(altfixed.precision) ≈ T'*P0*T+U'*inv(G)*U
    @test Model(y,X,altfixed).dim == 16
    fixedref = Effect(:a,geno,data;group_effect=:fixed,group_reference=-7)
    sub = [1:13;15]
    @test dense(fixedref.precision) ≈ dense(altfixed.precision)[sub,sub]
    @test group_reference(fixedref.precision) == -7
end

@testset "Augmented ssGTABLUP matches the factored equations" begin
    ped_aug = Pedigree([-1,-2,1,1,3,4],[-1,-2,2,2,4,5])
    typed = [6,3,5,1,2]
    ids = repeat(1:6,inner=3)
    B = [ones(18) repeat([-1.,0.,1.],6)]
    C = [1.5 0.3;0.3 0.9]
    y = randn(Xoshiro(754),18)
    r = range(0.5,2;length=18)
    for (ped, g) in ((ped_aug,typed),(nothing,nothing))
        direct = GTABLUP(z;pedigree=ped,genotyped=g,w=0.3)
        augmented = GTABLUP(z;pedigree=ped,genotyped=g,w=0.3,method=:augmented)
        observations = isnothing(ped) ? mod1.(ids,5) : ids
        n = length(level_ids(direct))
        markers = n+1:n+size(z,2)
        for qp in (:altered,:full)
            opts = (;basis=B,covariance=C,qp,group_variance_ratio=1.2)
            e1 = Effect(:a,direct,observations;opts...)
            e2 = Effect(:a,augmented,observations;opts...)
            P = dense(e2.precision)
            keep = [1:n; last(markers)+1:size(P,1)]
            @test P[keep,keep]-P[keep,markers]*(P[markers,markers]\P[markers,keep]) ≈
                  dense(e1.precision)
            a = solve(Model(y,B,e1;residual_precision=r);rtol=1e-11)
            b = solve(Model(y,B,e2;residual_precision=r);rtol=1e-11)
            @test a.converged && b.converged
            @test level_ids(a,:a) == level_ids(b,:a)
            @test fixed_effects(a) ≈ fixed_effects(b)
            @test breeding_values(a,:a) ≈ breeding_values(b,:a) atol=1e-8
            @test marker_effects(a,:a) ≈ marker_effects(b,:a) atol=1e-8
            @test group_effects(a,:a) ≈ group_effects(b,:a) atol=1e-8
            @test animal_deviations(a,:a) ≈ animal_deviations(b,:a) atol=1e-8
        end
    end
end

@testset "Multiple coefficients, PCA, all genotyped and invalid priors" begin
    p = Pedigree([-1,-9,1,1,3,4],[-1,-9,2,2,4,5])
    ids = repeat(1:6,inner=3)
    B = [ones(18) repeat([-1.,0.,1.],6)]
    C = [1.5 0.3;0.3 0.9]
    y = randn(Xoshiro(710),18)
    pc = marker_pca(z,2)
    typed = [3,2,5,4,6]
    P = GTABLUP(pc.scores;pedigree=p,genotyped=typed,w=0.25)
    e = Effect(:growth,P,ids;basis=B,covariance=C,group_variance_ratio=1.2)
    model = Model(y,sparse(B),e)
    Q = fractions([-1,-9,1,1,3,4],[-1,-9,2,2,4,5],[-1,-9])
    Ap = inv(dense(p))
    Bgroup = Q - Ap[:,typed]*(Ap[typed,typed] \ Q[typed,:])
    T = [eye(6) -Bgroup]
    W = incidence(ids,B,8)
    D = [B W]
    lhs = D'*D
    lhs[3:end,3:end] += kron(inv(C),T'*dense(P)*T + Diagonal([zeros(6);fill(1/1.2,2)]))
    for method in (:block,:diagonal)
        fit = solve(model;rtol=1e-11,preconditioner=method)
        @test fit.converged
        @test fit.x ≈ lhs \ (D'*y) atol=1e-8
        @test breeding_values(fit,:growth) ≈ animal_deviations(fit,:growth)+Bgroup*group_effects(fit,:growth)
        @test marker_effects(fit,:growth) ≈ marker_effects(P,breeding_values(fit,:growth))
    end
    # With all animals genotyped, the two transformed pedigree terms cancel.
    for typed in (1:6,[6,2,1,3,5,4])
        a = GTABLUP(randn(Xoshiro(11),6,4);pedigree=p,genotyped=typed)
        eall = Effect(:a,a,ids)
        expected = zeros(8,8)
        expected[1:6,1:6] = dense(a)
        expected[7:8,7:8] = eye(2)
        @test dense(eall.precision) ≈ expected atol=1e-10
        fit = solve(Model(y,ones(18,1),eall);rtol=1e-10)
        @test fit.converged
        @test norm(group_effects(fit,:a)) < 1e-8
        @test animal_deviations(fit,:a) == breeding_values(fit,:a)
    end
    for bad in (0,-1,NaN,Inf)
        @test_throws ArgumentError Effect(:a,P,ids;group_variance_ratio=bad)
    end
    @test_throws ArgumentError Effect(:a,P,ids;group_effect=:other)
    @test_throws ArgumentError Effect(:a,P,ids;qp=:a_only)
    @test_throws ArgumentError Effect(:a,P,ids;group_reference=-1)
    @test_throws ArgumentError Effect(:a,P,ids;group_effect=:fixed,group_variance_ratio=2)
    @test isnothing(group_model(solve(Model(y,B,Effect(:a,Independent(6),ids))),:a))
end
