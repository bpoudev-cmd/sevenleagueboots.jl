@inline diagweight(r::Real,i) = r
@inline diagweight(r,i) = @inbounds r[i]
function fixed_diag!(d,X,r)
    @inbounds for j in axes(X,2), i in axes(X,1)
        d[j] += abs2(Float64(X[i,j]))*diagweight(r,i)
    end
end
function fixed_diag!(d,X::SparseMatrixCSC,r)
    rows,vals = rowvals(X),nonzeros(X)
    @inbounds for j in axes(X,2), k in nzrange(X,j)
        d[j] += abs2(Float64(vals[k]))*diagweight(r,rows[k])
    end
end

function jacobi!(dest,e,r,p)
    @inbounds for j in axes(dest,2)
        for i in eachindex(p)
            dest[i,j] = p[i]*e.cinv[j,j]
        end
        for i in axes(e.ids,1)
            id = level(e.ids,i,j)
            id == 0 && continue
            dest[id,j] += diagweight(r,i)*abs2(Float64(loading(e.basis,i,j)))
        end
    end
end

# One lower Cholesky triangle per level for correlated random coefficients.
function blocks(e,r,p)
    q,n = ncoeff(e),length(p)
    B = Array{Float64}(undef,q,q,n)
    @inbounds for h in 1:n, j in 1:q, k in j:q
        B[k,j,h] = p[h]*e.cinv[k,j]
    end
    @inbounds for j in 1:q, k in j:q, i in axes(e.ids,1)
        h = level(e.ids,i,j)
        if h != 0 && h==level(e.ids,i,k)
            B[k,j,h] += (diagweight(r,i)*loading(e.basis,i,j))*loading(e.basis,i,k)
        end
    end
    @inbounds for h in 1:n, j in 1:q
        for k in j:q
            v = B[k,j,h]
            for t in 1:j-1
                v -= B[k,t,h]*B[j,t,h]
            end
            B[k,j,h] = k==j ? sqrt(v) : v/B[j,j,h]
        end
    end
    B
end
function block_apply!(z,B,x)
    q = size(x,2)
    @inbounds for h in axes(x,1)
        for j in 1:q
            v = x[h,j]
            for k in 1:j-1
                v -= B[j,k,h]*z[h,k]
            end
            z[h,j] = v/B[j,j,h]
        end
        for j in q:-1:1
            v = z[h,j]
            for k in j+1:q
                v -= B[k,j,h]*z[h,k]
            end
            z[h,j] = v/B[j,j,h]
        end
    end
end

# Diagonal of the weighted marker-design crossproduct, streamed by column.
function marker_diag!(dest,e,r)
    z = e.markers
    w = zeros(size(z,1))
    for j in axes(dest,2)
        fill!(w,0)
        @inbounds for i in axes(e.ids,1)
            id = level(e.ids,i,j)
            id == 0 && continue
            w[id] += diagweight(r,i)*abs2(Float64(loading(e.basis,i,j)))
        end
        Threads.@threads for k in axes(z,2)
            v = e.cinv[j,j]
            @inbounds @simd for i in eachindex(w)
                v += abs2(Float64(z[i,k]))*w[i]
            end
            dest[k,j] = v
        end
    end
end

function preconditioner(m,method)
    method in (:diagonal,:block) || throw(ArgumentError("choose :block or :diagonal"))
    d = zeros(m.dim)
    r = m.residual isa Real ? m.residual : Vector(diag(m.residual))
    fixed_diag!(d,m.X,r)
    factors = Pair{Int,Array{Float64,3}}[]
    for (k,e) in pairs(m.effects)
        if !isnothing(e.markers)
            marker_diag!(coefficients(d,m,k),e,r)
            continue
        end
        p = precision_diagonal(e.precision)
        if method==:block && ncoeff(e)>1
            push!(factors,k=>blocks(e,r,p))
            fill!(view(d,m.ranges[k]),1)
        else
            jacobi!(coefficients(d,m,k),e,r,p)
        end
    end
    all(x -> isfinite(x) && x>0,d) || throw(ArgumentError("invalid diagonal or unused fixed column"))
    d .= inv.(d)
    return (d,factors)
end
function precondition!(z,P,r,m)
    d,factors = P
    @. z = d*r
    for (k,B) in factors
        block_apply!(coefficients(z,m,k),B,coefficients(r,m,k))
    end
    z
end

struct Solution{M}
    model::M
    x::Vector{Float64}
    converged::Bool
    iterations::Int
    residual_norm::Float64
    relative_residual::Float64
    history::Vector{Float64}
end
fixed_effects(s::Solution) = view(s.x,1:size(s.model.X,2))
function effect_position(s,name)
    k = findfirst(e -> e.name==name,s.model.effects)
    isnothing(k) && throw(KeyError(name))
    k
end

level_ids(s::Solution,name::Symbol) = level_ids(s.model.effects[effect_position(s,name)])

"""
    breeding_values(fit, name; ids=nothing)

Return rows in level_ids(fit,name) order or select a vector of IDs in the
requested order. Repeated IDs are allowed. Columns are effect coefficients.
"""
function breeding_values(s::Solution,name::Symbol;ids=nothing)
    k = effect_position(s,name)
    e = s.model.effects[k]
    u = coefficients(s.x,s.model,k)
    z = e.markers
    if e.precision isa Union{QP,AugmentedGTABLUP}
        u = view(u,1:length(e.index.labels),:)
    end
    if !isnothing(ids)
        ids isa AbstractVector || throw(ArgumentError("request a vector of IDs"))
        rows = map_rows(e.index,ids,"prediction";allow_absent=false)
        isnothing(z) && return u[rows,:]
        isempty(rows) && return zeros(0,size(u,2))
        z = view(z,rows,:)
    end
    isnothing(z) ? u : zmul!(zeros(size(z,1),size(u,2)),z,u,tiles(z),false)
end

group_ids(s::Solution,name::Symbol) = group_ids(s.model.effects[effect_position(s,name)])
group_reference(s::Solution,name::Symbol) = group_reference(s.model.effects[effect_position(s,name)].precision)

"""Resolved QP form, group treatment, variance ratio and reference, or nothing without UPGs."""
function group_model(s::Solution,name::Symbol)
    p = s.model.effects[effect_position(s,name)].precision
    p isa QP || return nothing
    (;qp=p.form,group_effect=p.prior > 0 ? :random : :fixed,
      group_variance_ratio=p.prior > 0 ? inv(p.prior) : nothing,
      group_reference=group_reference(p))
end

"""Group coefficients in group_ids order. A constrained reference has a zero row."""
function group_effects(s::Solution,name::Symbol)
    k = effect_position(s,name)
    p = s.model.effects[k].precision
    u = coefficients(s.x,s.model,k)
    result = zeros(length(group_ids(p)),size(u,2))
    if p isa QP
        for i in axes(result,1)
            h = group_row(p,i)
            h > 0 && copyto!(view(result,i,:),view(u,h,:))
        end
    end
    result
end

"""Animal deviations from the fitted group contribution. For altered QP this contribution is zero on genotyped rows."""
function animal_deviations(s::Solution,name::Symbol)
    k = effect_position(s,name)
    p = s.model.effects[k].precision
    p isa QP || return breeding_values(s,name)
    u = coefficients(s.x,s.model,k)
    fitted_deviations(p,u)
end

function marker_effects(s::Solution,name::Symbol)
    k = effect_position(s,name)
    e = s.model.effects[k]
    u = coefficients(s.x,s.model,k)
    !isnothing(e.markers) && return u
    p = e.precision
    base = p isa QP ? p.base : p
    base isa AugmentedGTABLUP && return marker_coefficients(base,u)
    if p isa QP
        u = p.form === :altered ? breeding_values(s,name) : animal_deviations(s,name)
        p = p.base
    end
    p isa GTABLUP || throw(ArgumentError("effect has no marker component"))
    marker_effects(p,u)
end

"""
    solve(model; rtol=1e-8, atol=0, maxiter=2000, initial=nothing,
          preconditioner=:block, refresh=0, callback=nothing)

Matrix-free PCG. Verify the true residual before reporting convergence.
Optional callback(iteration, residual_norm, x) must treat x as read-only.
refresh restarts from the true residual every specified number of iterations.
Check converged before using the returned estimates.
"""
function solve(m::Model; rtol::Real=1e-8,atol::Real=0,maxiter::Int=2000,
               initial=nothing,preconditioner::Symbol=:block,refresh::Int=0,callback=nothing)
    isfinite(rtol) && isfinite(atol) && min(rtol,atol,maxiter,refresh)>=0 ||
        throw(ArgumentError("invalid stopping parameters"))
    x = isnothing(initial) ? zeros(m.dim) : Vector{Float64}(initial)
    length(x)==m.dim && all(isfinite,x) || throw(ArgumentError("invalid initial solution"))
    A = equations(m)
    P = SevenLeagueBoots.preconditioner(m,preconditioner)
    b = rhs(m)
    bn = norm(b)
    isfinite(bn) || throw(ArgumentError("nonfinite RHS"))
    target = max(atol,rtol*bn)
    r = copy(b)
    z,p,Ap = similar(r),similar(r),similar(r)
    if !isnothing(initial)
        mul!(Ap,A,x)
        r .-= Ap
    end
    rn = norm(r)
    isfinite(rn) || error("nonfinite initial residual")
    history = [rn]
    iter = 0
    restart = true
    oldrho = 0.0
    while rn > target && iter < maxiter
        iter += 1
        precondition!(z,P,r,m)
        rho = dot(r,z)
        if restart
            copyto!(p,z)
        else
            beta = rho/oldrho
            @. p = z + beta*p
        end
        mul!(Ap,A,p)
        den = dot(p,Ap)
        isfinite(den) && den>0 && isfinite(rho) && rho>0 ||
            error("PCG breakdown at iteration $iter. Check identifiability and covariance matrices.")
        alpha = rho/den
        @. x += alpha*p
        @. r -= alpha*Ap
        rn = norm(r)
        restart = rn <= target || iter==maxiter || (refresh>0 && iter%refresh==0)
        if restart
            mul!(Ap,A,x)
            @. r = b - Ap
            rn = norm(r)
        end
        isfinite(rn) || error("nonfinite residual at iteration $iter")
        oldrho = rho
        push!(history,rn)
        isnothing(callback) || callback(iter,rn,x)
    end
    Solution(m,x,rn<=target,iter,rn,bn==0 ? rn : rn/bn,history)
end
