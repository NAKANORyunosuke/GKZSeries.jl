struct ColumnJumpIdeals
    nvariables::Int
    interval::Tuple{Int,Int}
    p::Int
    D::Int
    generic_rank::Int
    ideals::Dict{Int,Vector{Vector{Tuple{Vector{Int},QQ}}}}
    split_ideals::Vector{Tuple{Vector{Int},Vector{Vector{Tuple{Vector{Int},QQ}}}}}
    orders::Union{Nothing,Vector{Int}}
end

const MINOR_LIMIT = 200000

function _exact(x)
    x isa AbstractString && return parse_rational(x)
    (x isa Integer || x isa Rational) && return parse_rational(x)
    throw(GKZUnsupportedError("coefficients must be exact rational numbers or their strings"))
end

function _column_entry(x, R, u, m::Int)
    (x isa AbstractString || x isa Number) && return R(_exact(x))
    f = zero(R)
    for term in x
        length(term) == 2 || throw(GKZInputError("a term must be a pair (exponents, coefficient)"))
        exps, c = term
        length(exps) == m || throw(GKZInputError("an exponent vector has length $(length(exps)) instead of $m"))
        all(k -> k isa Integer && k >= 0, exps) || throw(GKZInputError("exponents must be nonnegative integers"))
        f += _exact(c) * prod(u[i]^Int(exps[i]) for i in 1:m; init=one(R))
    end
    return f
end

function _constant_reduction(M::Matrix)
    A = copy(M)
    r = 0
    while !isempty(A)
        pos = findfirst(x -> !iszero(x) && AbstractAlgebra.is_constant(x), A)
        pos === nothing && break
        i, j = Tuple(pos)
        cinv = inv(AbstractAlgebra.constant_coefficient(A[i, j]))
        for a in axes(A, 1)
            (a == i || iszero(A[a, j])) && continue
            f = A[a, j] * cinv
            for b in axes(A, 2)
                iszero(A[i, b]) || (A[a, b] -= f * A[i, b])
            end
        end
        A = A[[a for a in axes(A, 1) if a != i], [b for b in axes(A, 2) if b != j]]
        r += 1
    end
    return r, A
end

function _vanishes_at(basis, point::Vector{QQ})
    for f in basis
        v = zero(QQ)
        for (e, c) in f
            v += c * prod(point[i]^e[i] for i in eachindex(e); init=one(QQ))
        end
        iszero(v) || return false
    end
    return true
end

function column_jump_ideals(columns, good_faces, s::Integer, t::Integer, p::Integer, D::Integer; nvariables::Integer)
    m = Int(nvariables)
    m >= 1 || throw(GKZInputError("nvariables must be positive"))
    R, u = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, ["u$i" for i in 1:m])
    rows = columns isa AbstractMatrix ? [collect(row) for row in eachrow(columns)] : collect(columns)
    isempty(rows) && throw(GKZInputError("there are no forms"))
    widths = unique(length.(rows))
    length(widths) == 1 || throw(GKZInputError("rows of columns have different lengths"))
    e, n = length(rows), widths[1]
    X = [_column_entry(rows[i][j], R, u, m) for i in 1:e, j in 1:n]
    (-1 <= s <= t <= e) || throw(GKZInputError("interval ($s, $t] is outside -1 ≤ s ≤ t ≤ e = $e"))
    (0 <= p < D <= e) || throw(GKZInputError("the degrees must satisfy 0 ≤ p < D ≤ e"))
    faces = Vector{Vector{Int}}()
    for F in good_faces
        G = sort!(Int[v for v in F])
        allunique(G) || throw(GKZInputError("face $(G) repeats a vertex"))
        all(v -> 0 <= v < n, G) || throw(GKZInputError("face $(G) has a vertex outside 0:$(n-1)"))
        push!(faces, G)
    end
    sort!(unique!(faces))
    s, t, p, D = Int(s), Int(t), Int(p), Int(D)
    birth = _face_births(faces, Set(faces))
    rel = [G for G in faces if s < birth[G] <= t]
    relset = Set(rel)
    maximal = [F for F in rel if !any(G -> G != F && issubset(F, G), rel)]
    split = Tuple{Vector{Int},Vector{Vector{Tuple{Vector{Int},QQ}}}}[]
    for F in maximal
        isempty(F) && continue
        sub = X[:, F .+ 1]
        nr = count(i -> any(!iszero, view(sub, i, :)), axes(sub, 1))
        binomial(big(nr), length(F)) <= MINOR_LIMIT ||
            throw(GKZResourceLimitError("the split ideal of face $F needs more than $MINOR_LIMIT minors"))
        gens = _minors(sub, length(F), R)
        isempty(gens) && throw(GKZInputError("the columns of face $(F) are dependent for every value of the parameters"))
        push!(split, (F, _ideal_basis(gens, m)))
    end
    function basis(q)
        mons = Vector{Vector{Int}}()
        for F in rel
            k = length(F)
            deg = D - q
            if k == 0
                deg == 0 && push!(mons, zeros(Int, n))
                continue
            end
            deg < k && continue
            for comp in _compositions(deg, k)
                a = zeros(Int, n)
                a[F .+ 1] = comp
                push!(mons, a)
            end
        end
        isempty(mons) && return Tuple{Vector{Int},Vector{Int}}[]
        return [(a, I) for I in _combinations(e, q) for a in mons]
    end
    src = basis(p + 1)
    dst = basis(p)
    index = Dict(x => k for (k, x) in enumerate(dst))
    delta = fill(zero(R), length(dst), length(src))
    for (col, (a, I)) in enumerate(src)
        for (pos, i) in enumerate(I)
            sign = isodd(pos - 1) ? -1 : 1
            J = [I[k] for k in eachindex(I) if k != pos]
            for v in 0:n-1
                c = X[i+1, v+1]
                iszero(c) && continue
                b = copy(a)
                b[v+1] += 1
                _support(b) in relset || continue
                delta[index[(b, J)], col] += sign * c
            end
        end
    end
    r, rest = _constant_reduction(delta)
    if m == 1
        rho, ideals, orders = _univariate_minors(rest, r)
        return ColumnJumpIdeals(m, (s, t), p, D, rho, ideals, split, orders)
    end
    Fq = AbstractAlgebra.fraction_field(R)
    rho = r + ((isempty(rest)) ? 0 : AbstractAlgebra.rank(AbstractAlgebra.matrix(Fq, [Fq(x) for x in rest])))
    ideals = Dict{Int,Vector{Vector{Tuple{Vector{Int},QQ}}}}()
    unit = [[(zeros(Int, m), one(QQ))]]
    nr = count(i -> any(!iszero, rest[i, :]), axes(rest, 1))
    nc = count(c -> any(!iszero, rest[:, c]), axes(rest, 2))
    for j in 1:rho
        k = rho - j + 1 - r
        if k <= 0 || (j > 1 && ideals[j-1] == unit)
            ideals[j] = unit
            continue
        end
        binomial(big(nr), k) * binomial(big(nc), k) > MINOR_LIMIT &&
            throw(GKZResourceLimitError("the ideal of $k-minors of a $(nr) × $(nc) matrix needs more than $MINOR_LIMIT minors"))
        ideals[j] = _ideal_basis(_minors(rest, k, R), m)
    end
    return ColumnJumpIdeals(m, (s, t), p, D, rho, ideals, split, nothing)
end

function _univariate_minors(rest, r)
    R, u = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, "u")
    factors = fill(one(R), r)
    if !isempty(rest)
        A = AbstractAlgebra.zero_matrix(R, size(rest)...)
        for j in axes(rest, 2), i in axes(rest, 1)
            f = rest[i, j]
            iszero(f) && continue
            A[i, j] = sum(c * u^e[1] for (c, e) in zip(AbstractAlgebra.coefficients(f), AbstractAlgebra.exponent_vectors(f)))
        end
        S = AbstractAlgebra.snf(A)
        for i in 1:min(size(S)...)
            d = S[i, i]
            iszero(d) || push!(factors, d * inv(AbstractAlgebra.leading_coefficient(d)))
        end
    end
    rho = length(factors)
    ideals = Dict{Int,Vector{Vector{Tuple{Vector{Int},QQ}}}}()
    orders = zeros(Int, rho)
    g = one(R)
    for (k, d) in enumerate(factors)
        g *= d
        j = rho - k + 1
        B = [([i], QQ(AbstractAlgebra.coeff(g, i))) for i in AbstractAlgebra.degree(g):-1:0 if !iszero(AbstractAlgebra.coeff(g, i))]
        ideals[j] = [B]
        orders[j] = last(B)[1][1]
    end
    return rho, ideals, orders
end

function rank_drop(J::ColumnJumpIdeals, point)
    x = QQ[_exact(c) for c in point]
    length(x) == J.nvariables || throw(GKZInputError("the point has $(length(x)) coordinates instead of $(J.nvariables)"))
    for (F, B) in J.split_ideals
        _vanishes_at(B, x) && throw(GKZInputError("the columns of face $(F) are dependent at this point"))
    end
    return count(j -> _vanishes_at(J.ideals[j], x), 1:J.generic_rank)
end
