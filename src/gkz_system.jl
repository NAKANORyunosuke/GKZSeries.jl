struct ExponentLattice
    label::Vector{QQ}
    lambda::Vector{QQ}
    U::Vector{Int}
    V::Vector{Int}
    eta::Vector{BigInt}
    simplex_count::Int
    good_faces::Vector{Vector{Int}}
    module_::RelativeFaceModule
    simplices::Vector{Tuple{Vector{Int},Int}}
end

struct GKZSystem
    A::Matrix{BigInt}
    beta::Vector{QQ}
    w::Vector{QQ}
    rows::Vector{Int}
    consistent::Bool
    toric_generators::Vector{Vector{Int}}
    initial_monomials::Vector{Vector{Int}}
    facets::Vector{Vector{Int}}
    volume::BigInt
    indices::Vector{Tuple{Vector{Int},Int}}
    lattices::Vector{ExponentLattice}
    cache::Dict{Symbol,Any}
end

function _integer_matrix(A)
    rows = A isa AbstractMatrix ? [collect(A[i, :]) for i in axes(A, 1)] : collect(A)
    isempty(rows) && throw(GKZInputError("A has no rows"))
    widths = unique(length.(rows))
    length(widths) == 1 || throw(GKZInputError("rows of A have different lengths"))
    widths[1] > 0 || throw(GKZInputError("A has no columns"))
    M = zeros(BigInt, length(rows), widths[1])
    for i in eachindex(rows), j in 1:widths[1]
        x = parse_rational(rows[i][j])
        isone(denominator(x)) || throw(GKZInputError("A must be an integer matrix"))
        M[i, j] = numerator(x)
    end
    return M
end

function _independent_rows(A::Matrix{QQ})
    rows = Int[]
    for i in axes(A, 1)
        candidate = vcat(rows, i)
        rank_qq(A[candidate, :]) == length(candidate) && push!(rows, i)
    end
    return rows
end

function _consistent(A::Matrix{QQ}, beta::Vector{QQ})
    return rank_qq(hcat(A, reshape(beta, :, 1))) == rank_qq(A)
end

function _primitive_weights(w::Vector{QQ})
    shifted = w .- minimum(w)
    scale = foldl(lcm, denominator.(shifted))
    ints = numerator.(shifted .* scale)
    return div.(ints, max(1, foldl(gcd, ints)))
end

function _weight_rows(A::Matrix{BigInt}, w::Vector{QQ}, kernel::Vector{Vector{BigInt}})
    n = length(w)
    ints = _primitive_weights(w)
    degree_limit = Int64(typemax(UInt32))
    any(u -> sum(abs, u) > 2 * degree_limit, kernel) &&
        throw(GKZResourceLimitError("a toric binomial exceeds the matrix order degree limit $degree_limit"))
    limit = min(typemax(Int), typemax(Int64) ÷ degree_limit)
    if maximum(ints) > limit
        B = Matrix(transpose(QQ.(A)))
        cols = _independent_rows(B)
        y = _solve_qq(B[cols, :], w[cols])
        ints = _primitive_weights(w - B * y)
    end
    maximum(ints) <= limit || throw(GKZResourceLimitError("the primitive weights modulo the row space exceed the matrix order limit $limit"))
    rows = [Int.(ints), ones(Int, n)]
    for j in n:-1:2
        r = zeros(Int, n)
        r[j] = -1
        push!(rows, r)
    end
    return rows
end

function _toric_groebner_plain(A::Matrix{BigInt}, w::Vector{QQ}, kernel::Vector{Vector{BigInt}}=kernel_basis_zz(A))
    d, n = size(A)
    isempty(kernel) && return (Vector{Vector{Int}}(), Vector{Tuple{Vector{Int},Vector{Int}}}())
    rows = _weight_rows(A, w, kernel)
    names = vcat(["x$j" for j in 1:n], ["t"])
    R, vars = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, names)
    x = vars[1:n]
    t = vars[n+1]
    monomial(a) = prod(x[j]^Int(a[j]) for j in 1:n if a[j] > 0; init=one(R))
    binomials = [monomial(max.(u, 0)) - monomial(max.(.-u, 0)) for u in kernel]
    push!(binomials, t * prod(x) - 1)
    elimination = Groebner.ProductOrdering(Groebner.DegRevLex(t), Groebner.DegRevLex(x...))
    saturated = Groebner.groebner(binomials; ordering=elimination)
    toric = [g for g in saturated if AbstractAlgebra.degree(g, t) == 0]
    S, y = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, ["x$j" for j in 1:n])
    images = [AbstractAlgebra.evaluate(g, vcat(y, [one(S)])) for g in toric]
    G = Groebner.groebner(images; ordering=Groebner.MatrixOrdering(y, rows))
    initial = Vector{Vector{Int}}()
    generators = Vector{Tuple{Vector{Int},Vector{Int}}}()
    for g in G
        exps = [Int.(e) for e in AbstractAlgebra.exponent_vectors(g)]
        weights = [sum(w[j] * e[j] for j in 1:n) for e in exps]
        top = maximum(weights)
        tops = findall(==(top), weights)
        length(tops) == 1 || throw(GKZUnsupportedError("the weight is not generic: in_w(I_A) is not a monomial ideal"))
        push!(initial, exps[tops[1]])
        length(exps) == 2 && push!(generators, (exps[tops[1]], exps[3-tops[1]]))
    end
    return (initial, generators)
end

function _lll_rows(rows::Vector{Vector{BigInt}})
    B = [copy(b) for b in rows]
    m = length(B)
    m <= 1 && return B
    dot(u, v) = sum(QQ(u[k]) * v[k] for k in eachindex(u))
    function gram()
        Bs = Vector{Vector{QQ}}(undef, m)
        mu = zeros(QQ, m, m)
        for i in 1:m
            v = QQ.(B[i])
            for j in 1:i-1
                mu[i, j] = dot(B[i], Bs[j]) / dot(Bs[j], Bs[j])
                v .-= mu[i, j] .* Bs[j]
            end
            Bs[i] = v
        end
        return Bs, mu
    end
    Bs, mu = gram()
    k = 2
    delta = QQ(3, 4)
    while k <= m
        for j in k-1:-1:1
            q = round(BigInt, mu[k, j], RoundNearestTiesAway)
            if !iszero(q)
                B[k] .-= q .* B[j]
                Bs, mu = gram()
            end
        end
        nk = dot(Bs[k], Bs[k])
        nk1 = dot(Bs[k-1], Bs[k-1])
        if nk >= (delta - mu[k, k-1]^2) * nk1
            k += 1
        else
            B[k], B[k-1] = B[k-1], B[k]
            Bs, mu = gram()
            k = max(k - 1, 2)
        end
    end
    return B
end

function _same_lattice(X::Vector{Vector{BigInt}}, Y::Vector{Vector{BigInt}}, n::Int)
    length(X) == length(Y) || return false
    isempty(X) && return true
    hnf(rows) = (M = reduce(vcat, [permutedims(r) for r in rows]); _hermite_rows!(M, n); M)
    return hnf(X) == hnf(Y)
end

function _invertible_closure(kernel::Vector{Vector{BigInt}}, S::Vector{Int}, n::Int)
    inv = falses(n)
    for j in S
        inv[j] = true
    end
    changed = true
    while changed
        changed = false
        for u in kernel
            plus = [j for j in 1:n if u[j] > 0]
            minus = [j for j in 1:n if u[j] < 0]
            if all(j -> inv[j], plus) && !all(j -> inv[j], minus)
                inv[minus] .= true
                changed = true
            elseif all(j -> inv[j], minus) && !all(j -> inv[j], plus)
                inv[plus] .= true
                changed = true
            end
        end
    end
    return all(inv)
end

function _saturation_set(kernel::Vector{Vector{BigInt}}, n::Int)
    S = collect(1:n)
    for j in n:-1:1
        T = [k for k in S if k != j]
        _invertible_closure(kernel, T, n) && (S = T)
    end
    _invertible_closure(kernel, S, n) || error("GKZSeries internal error: the saturation variables do not make every variable invertible")
    return S
end

function _toric_groebner_steps(A::Matrix{BigInt}, w::Vector{QQ}, kernel::Vector{Vector{BigInt}}; lll::Bool=true, partial::Bool=true, combined::Bool=true)
    d, n = size(A)
    isempty(kernel) && return (Vector{Vector{Int}}(), Vector{Tuple{Vector{Int},Vector{Int}}}())
    if lll
        reduced = _lll_rows(kernel)
        all(u -> iszero(A * u), reduced) || error("GKZSeries internal error: a reduced kernel vector is not in the kernel")
        _same_lattice(reduced, kernel, n) || error("GKZSeries internal error: the reduced kernel basis spans a different lattice")
        kernel = reduced
    end
    S = partial ? _saturation_set(kernel, n) : collect(1:n)
    rows = _weight_rows(A, w, kernel)
    names = vcat(["x$j" for j in 1:n], ["t"])
    R, vars = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, names)
    x = vars[1:n]
    t = vars[n+1]
    monomial(a) = prod(x[j]^Int(a[j]) for j in 1:n if a[j] > 0; init=one(R))
    binomials = [monomial(max.(u, 0)) - monomial(max.(.-u, 0)) for u in kernel]
    push!(binomials, t * prod(x[S]) - 1)
    local G
    if combined
        order = Groebner.ProductOrdering(Groebner.DegRevLex(t), Groebner.MatrixOrdering(x, rows))
        full = Groebner.groebner(binomials; ordering=order)
        S2, y = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, ["x$j" for j in 1:n])
        G = [AbstractAlgebra.evaluate(g, vcat(y, [one(S2)])) for g in full if AbstractAlgebra.degree(g, t) == 0]
    else
        elimination = Groebner.ProductOrdering(Groebner.DegRevLex(t), Groebner.DegRevLex(x...))
        saturated = Groebner.groebner(binomials; ordering=elimination)
        toric = [g for g in saturated if AbstractAlgebra.degree(g, t) == 0]
        S2, y = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, ["x$j" for j in 1:n])
        images = [AbstractAlgebra.evaluate(g, vcat(y, [one(S2)])) for g in toric]
        G = Groebner.groebner(images; ordering=Groebner.MatrixOrdering(y, rows))
    end
    initial = Vector{Vector{Int}}()
    generators = Vector{Tuple{Vector{Int},Vector{Int}}}()
    for g in G
        exps = [Int.(e) for e in AbstractAlgebra.exponent_vectors(g)]
        weights = [sum(w[j] * e[j] for j in 1:n) for e in exps]
        top = maximum(weights)
        tops = findall(==(top), weights)
        length(tops) == 1 || throw(GKZUnsupportedError("the weight is not generic: in_w(I_A) is not a monomial ideal"))
        push!(initial, exps[tops[1]])
        length(exps) == 2 && push!(generators, (exps[tops[1]], exps[3-tops[1]]))
    end
    return (initial, generators)
end

_toric_groebner(A::Matrix{BigInt}, w::Vector{QQ}, kernel::Vector{Vector{BigInt}}=kernel_basis_zz(A)) = _toric_groebner_steps(A, w, kernel)

function _lower_hull_facets(A::Matrix{QQ}, w::Vector{QQ})
    d, n = size(A)
    facets = Vector{Vector{Int}}()
    for sigma in _subsets(collect(0:n-1), d)
        cols = sigma .+ 1
        As = A[:, cols]
        iszero(_det_qq(As)) && continue
        p = _solve_qq(Matrix(transpose(As)), w[cols])
        values = [sum(p[i] * A[i, j] for i in 1:d) for j in 1:n]
        any(j -> !(j - 1 in sigma) && values[j] > w[j], 1:n) && continue
        any(j -> !(j - 1 in sigma) && values[j] == w[j], 1:n) &&
            error("GKZSeries internal error: the weight passed the monomial test but is not generic on the lower hull")
        push!(facets, sigma)
    end
    return sort!(facets)
end

function _stanley_reisner_facets(initial::Vector{Vector{Int}}, n::Int, d::Int)
    supports = [[j - 1 for j in 1:n if a[j] > 0] for a in initial]
    return sort!([sigma for sigma in _subsets(collect(0:n-1), d) if !any(S -> issubset(S, sigma), supports)])
end

struct _ConeData
    normals::Vector{Vector{BigInt}}
    zero_sets::Vector{Vector{Int}}
end

function _primitive(v::Vector{QQ})
    scale = lcm(denominator.(v)...)
    z = numerator.(v .* scale)
    g = gcd(z...)
    return z .÷ g
end

function _cone_facets(A::Matrix{BigInt})
    d, n = size(A)
    AQ = Matrix{QQ}(A)
    if d == 1
        s = sign(A[1, 1])
        return _ConeData([BigInt[s]], [Int[]])
    end
    normals = Vector{Vector{BigInt}}()
    zero_sets = Vector{Vector{Int}}()
    for T in _subsets(collect(1:n), d - 1)
        rank_qq(AQ[:, T]) == d - 1 || continue
        c = _primitive(nullspace_qq(Matrix(transpose(AQ[:, T])))[:, 1])
        values = [sum(c[i] * A[i, j] for i in 1:d) for j in 1:n]
        if all(v -> v <= 0, values)
            c = .-c
            values = .-values
        end
        all(v -> v >= 0, values) || continue
        Z = [j for j in 1:n if iszero(values[j])]
        Z in zero_sets && continue
        push!(normals, c)
        push!(zero_sets, Z)
    end
    return _ConeData(normals, zero_sets)
end

struct _Triangulation
    facets::Vector{Vector{Int}}
    dets::Dict{Vector{Int},QQ}
    cone::_ConeData
    inverses::Dict{Vector{Int},Tuple{Vector{Int},Matrix{QQ}}}
    neighbors::Dict{Tuple{Vector{Int},Int},Vector{Int}}
end

function _pivot!(Binv::Matrix{QQ}, B::Matrix{QQ}, i::Int, j::Int)
    x = B[i, j]
    rowB = [c for c in axes(B, 2) if !iszero(B[i, c])]
    rowI = [c for c in axes(Binv, 2) if !iszero(Binv[i, c])]
    if !isone(x)
        for c in rowB
            B[i, c] /= x
        end
        for c in rowI
            Binv[i, c] /= x
        end
    end
    for k in axes(B, 1)
        k == i && continue
        f = B[k, j]
        iszero(f) && continue
        for c in rowB
            B[k, c] -= f * B[i, c]
        end
        for c in rowI
            Binv[k, c] -= f * Binv[i, c]
        end
    end
end

function _lower_hull_start(A::Matrix{QQ}, w::Vector{QQ}; strict::Bool=true)
    d, n = size(A)
    basis = Int[]
    for j in 1:n
        length(basis) == d && break
        rank_qq(A[:, vcat(basis, j)]) == length(basis) + 1 && push!(basis, j)
    end
    Binv = _inverse_qq(A[:, basis])
    h = vec(sum(Binv; dims=1))
    all(j -> sum(h[i] * A[i, j] for i in 1:d) == 1, 1:n) || error("GKZSeries internal error: no linear form takes the value one on every column")
    p = (minimum(w) - 1) .* h
    r = [w[j] - sum(p[i] * A[i, j] for i in 1:d) for j in 1:n]
    B = Binv * A
    absdet = abs(_det_qq(A[:, basis]))
    for i in 1:d
        best = nothing
        for j in 1:n
            B[i, j] > 0 || continue
            t = r[j] / B[i, j]
            (best === nothing || t < best[1]) && (best = (t, j))
        end
        t, j = best
        r .-= t .* B[i, :]
        absdet *= abs(B[i, j])
        _pivot!(Binv, B, i, j)
        basis[i] = j
    end
    for j in 1:n
        if (j in basis) != iszero(r[j])
            strict || return nothing
            error("GKZSeries internal error: the weight passed the monomial test but is not generic on the lower hull")
        end
    end
    return (basis, Binv, B, r, absdet)
end

mutable struct _NonfaceCandidate
    generators::Vector{Int}
    rhs::Union{Nothing,Vector{Tuple{Int,Int}}}
end

function _integer_pivot!(B::Matrix{Int}, r::Vector{Int}, i::Int, j::Int)
    d, n = size(B)
    B[i, j] == -1 || error("GKZSeries internal error: an integer pivot is not -1")
    rj = r[j]
    support = Int[]
    for c in 1:n
        x = B[i, c]
        iszero(x) && continue
        push!(support, c)
        r[c] = Base.Checked.checked_add(r[c], Base.Checked.checked_mul(rj, x))
        B[i, c] = -x
    end
    for k in 1:d
        k == i && continue
        f = B[k, j]
        iszero(f) && continue
        for c in support
            B[k, c] = Base.Checked.checked_sub(B[k, c], Base.Checked.checked_mul(f, B[i, c]))
        end
    end
    return nothing
end

function _integer_walk(Ar::Matrix{BigInt}, ArQ::Matrix{QQ}, w::Vector{QQ}, g::BigInt)
    d, n = size(Ar)
    start = _lower_hull_start(ArQ, w; strict=false)
    start === nothing && return nothing
    basis, R0, BQ, rQ, absdet = start
    absdet == g || return nothing
    all(x -> isone(denominator(x)), BQ) || return nothing
    S = copy(basis)
    scale = lcm(denominator.(rQ)...)
    try
        B = Matrix{Int}(numerator.(BQ))
        r = Vector{Int}(numerator.(rQ .* scale))
        return _integer_walk_from(B, r, basis, S, R0, d, n)
    catch err
        (err isa OverflowError || err isa InexactError) && return nothing
        rethrow()
    end
end

function _integer_walk_from(B::Matrix{Int}, r::Vector{Int}, basis::Vector{Int}, S::Vector{Int}, R0::Matrix{QQ}, d::Int, n::Int)
    facets = Vector{Vector{Int}}()
    profile = zeros(Int, d + 1)
    seen = Set{Vector{Int}}()
    candidates = Dict{Vector{Int},_NonfaceCandidate}()
    normals = Vector{Vector{BigInt}}()
    zero_sets = Vector{Vector{Int}}()
    inbasis = falses(n)
    F = Int[]
    rhs = Tuple{Int,Int}[]
    nkey = Int[]
    function first_visit(key)
        push!(facets, key)
        inbasis .= false
        for (i, c) in enumerate(basis)
            inbasis[c] = true
            for k in 1:d
                B[k, c] == (k == i ? 1 : 0) || error("GKZSeries internal error: the integer tableau is not the identity on its basis")
            end
        end
        k = 0
        for i in 1:d
            for j in 1:n
                x = B[i, j]
                iszero(x) && continue
                x < 0 && (k += 1)
                break
            end
        end
        profile[k+1] += 1
        for j in 1:n
            inbasis[j] && continue
            empty!(F)
            push!(F, j - 1)
            unit = true
            empty!(rhs)
            for i in 1:d
                x = B[i, j]
                if x < 0
                    push!(F, basis[i] - 1)
                    x == -1 || (unit = false)
                elseif x > 0
                    push!(rhs, (basis[i] - 1, x))
                end
            end
            sort!(F)
            entry = get(candidates, F, nothing)
            if entry === nothing
                candidates[copy(F)] = _NonfaceCandidate([j - 1], unit ? copy(rhs) : nothing)
            else
                (j - 1) in entry.generators || push!(entry.generators, j - 1)
                entry.rhs === nothing && unit && (entry.rhs = copy(rhs))
            end
        end
        return nothing
    end
    key = sort(basis .- 1)
    push!(seen, key)
    first_visit(key)
    stack = [(1, 0, 0)]
    while !isempty(stack)
        cursor, back_row, back_col = stack[end]
        if cursor > d
            pop!(stack)
            if back_row > 0
                _integer_pivot!(B, r, back_row, back_col)
                basis[back_row] = back_col
            end
            continue
        end
        stack[end] = (cursor + 1, back_row, back_col)
        i = cursor
        best = 0
        ties = 0
        for j in 1:n
            x = B[i, j]
            x < 0 || continue
            if best == 0
                best = j
                ties = 1
                continue
            end
            c = widemul(r[j], -B[i, best]) - widemul(r[best], -x)
            if c < 0
                best = j
                ties = 1
            elseif iszero(c)
                ties += 1
            end
        end
        if best == 0
            Z = [j for j in 1:n if iszero(B[i, j])]
            Z in zero_sets && continue
            row = [sum(QQ(B[i, S[k]]) * R0[k, l] for k in 1:d) for l in 1:d]
            push!(normals, BigInt.(_primitive(row)))
            push!(zero_sets, Z)
            continue
        end
        ties == 1 || return nothing
        B[i, best] == -1 || return nothing
        r[best] > 0 || return nothing
        empty!(nkey)
        for (k, c) in enumerate(basis)
            push!(nkey, (k == i ? best : c) - 1)
        end
        sort!(nkey)
        nkey in seen && continue
        key = copy(nkey)
        push!(seen, key)
        old = basis[i]
        _integer_pivot!(B, r, i, best)
        basis[i] = best
        first_visit(key)
        push!(stack, (1, i, old))
    end
    sum(profile) == length(facets) || error("GKZSeries internal error: the half-open count does not visit every maximal simplex once")
    initial = Vector{Vector{Int}}()
    generators = Vector{Tuple{Vector{Int},Vector{Int}}}()
    nonfaces = Vector{Vector{Int}}()
    for (F, entry) in candidates
        length(entry.generators) == length(F) || continue
        entry.rhs === nothing && return nothing
        e = zeros(Int, n)
        e[F .+ 1] .= 1
        u = zeros(Int, n)
        for (v, x) in entry.rhs
            u[v+1] = x
        end
        push!(nonfaces, F)
        push!(initial, e)
        push!(generators, (e, u))
    end
    order = sortperm(initial)
    cone_order = sortperm(zero_sets)
    return (sort!(facets), profile, _ConeData(normals[cone_order], zero_sets[cone_order]), initial[order], generators[order], sort!(nonfaces))
end

function _faces_by_size(profile::Vector{Int})
    d = length(profile) - 1
    f = [sum(BigInt(profile[k+1]) * binomial(BigInt(d - k), BigInt(j - k)) for k in 0:j) for j in 0:d]
    all(x -> x <= typemax(Int), f) || return nothing
    return Int.(f)
end

const _RESIDUE_LOCK = ReentrantLock()

function _residues!(P)
    lock(_RESIDUE_LOCK) do
        if isempty(P.residues)
            filled = Dict{Vector{Int},Any}()
            for sigma in P.facets
                filled[sigma] = _residue_classes(P.Ar, sigma, nothing, true)
            end
            merge!(P.residues, filled)
        end
    end
    return P.residues
end

function _pivot_triangulation(A::Matrix{QQ}, w::Vector{QQ}; strict::Bool=true)
    d, n = size(A)
    start = _lower_hull_start(A, w; strict=strict)
    start === nothing && return nothing
    basis, Binv, B, r, absdet = start
    facets = Vector{Vector{Int}}()
    dets = Dict{Vector{Int},QQ}()
    inverses = Dict{Vector{Int},Tuple{Vector{Int},Matrix{QQ}}}()
    neighbors = Dict{Tuple{Vector{Int},Int},Vector{Int}}()
    normals = Vector{Vector{BigInt}}()
    zero_sets = Vector{Vector{Int}}()
    seen = Set{Vector{Int}}()
    start = sort(basis .- 1)
    push!(seen, start)
    queue = [(copy(basis), Binv, B, r, absdet)]
    while !isempty(queue)
        basis, Binv, B, r, absdet = popfirst!(queue)
        key = sort(basis .- 1)
        push!(facets, key)
        dets[key] = absdet
        inverses[key] = (copy(basis), Binv)
        for i in 1:d
            best = nothing
            ties = 0
            for j in 1:n
                B[i, j] < 0 || continue
                t = r[j] / -B[i, j]
                if best === nothing || t < best[1]
                    best = (t, j)
                    ties = 1
                elseif t == best[1]
                    ties += 1
                end
            end
            if best === nothing
                Z = [j for j in 1:n if iszero(B[i, j])]
                Z in zero_sets && continue
                push!(normals, BigInt.(_primitive(Binv[i, :])))
                push!(zero_sets, Z)
                continue
            end
            if ties != 1
                strict || return nothing
                error("GKZSeries internal error: the weight passed the monomial test but is not generic on the lower hull")
            end
            t, j = best
            next = copy(basis)
            next[i] = j
            nkey = sort(next .- 1)
            neighbors[(key, basis[i] - 1)] = nkey
            nkey in seen && continue
            push!(seen, nkey)
            Bn = copy(B)
            Bin = copy(Binv)
            rn = r .+ t .* B[i, :]
            nd = absdet * abs(B[i, j])
            _pivot!(Bin, Bn, i, j)
            push!(queue, (next, Bin, Bn, rn, nd))
        end
    end
    order = sortperm(zero_sets)
    return _Triangulation(sort!(facets), dets, _ConeData(normals[order], zero_sets[order]), inverses, neighbors)
end

function _stanley_reisner_walk(initial::Vector{Vector{Int}}, n::Int, start::Vector{Int})
    containing = [Vector{Vector{Int}}() for _ in 1:n]
    for a in initial
        S = [j - 1 for j in 1:n if a[j] > 0]
        for v in S
            push!(containing[v+1], S)
        end
    end
    independent(sigma, v) = !any(S -> issubset(S, sigma), containing[v+1])
    all(v -> independent(start, v), start) || return nothing
    seen = Set([start])
    queue = [start]
    while !isempty(queue)
        sigma = popfirst!(queue)
        for (k, u) in enumerate(sigma)
            found = 0
            for v in 0:n-1
                v in sigma && continue
                tau = sort!(vcat(sigma[1:k-1], sigma[k+1:end], v))
                independent(tau, v) || continue
                found += 1
                tau in seen || (push!(seen, tau); push!(queue, tau))
            end
            found <= 1 || return nothing
        end
    end
    return sort!(collect(seen))
end

function _minimal_nonfaces(facets::Vector{Vector{Int}}, n::Int)
    f = length(facets)
    W = cld(f, 64)
    cover = [zeros(UInt64, W) for _ in 1:n]
    for (k, s) in enumerate(facets), j in s
        cover[j+1][(k-1)>>6+1] |= one(UInt64) << ((k - 1) & 63)
    end
    everything = zeros(UInt64, W)
    for k in 1:f
        everything[(k-1)>>6+1] |= one(UInt64) << ((k - 1) & 63)
    end
    nonempty(I) = any(!iszero, I)
    function first_facet(I)
        for (t, x) in enumerate(I)
            iszero(x) || return (t - 1) * 64 + trailing_zeros(x) + 1
        end
        return 0
    end
    function meet(S)
        I = copy(everything)
        for v in S
            I .&= cover[v+1]
        end
        return I
    end
    result = Tuple{Vector{Int},Int}[]
    fvector = zeros(Int, 1)
    function search(G::Vector{Int}, I::Vector{UInt64}, start::Int)
        length(fvector) <= length(G) && push!(fvector, 0)
        fvector[length(G)+1] += 1
        for v in start:n-1
            J = I .& cover[v+1]
            if nonempty(J)
                search(vcat(G, v), J, v + 1)
            else
                F = vcat(G, v)
                all(u -> nonempty(meet([x for x in F if x != u])), G) && push!(result, (F, first_facet(I)))
            end
        end
    end
    search(Int[], everything, 0)
    return (result, fvector)
end

function _rational_normal_curve(A::Matrix{BigInt})
    d, n = size(A)
    (d == 2 && n >= 2) || return nothing
    C = [QQ.(A[:, j]) for j in 1:n]
    diffs = [C[j] .- C[1] for j in 1:n]
    k = findfirst(v -> !iszero(v), diffs)
    k === nothing && return nothing
    v = diffs[k]
    i = findfirst(!iszero, v)
    t = QQ[]
    for j in 1:n
        s = diffs[j][i] / v[i]
        diffs[j] == s .* v || return nothing
        push!(t, s)
    end
    order = sortperm(t)
    ts = t[order]
    delta = ts[2] - ts[1]
    delta > 0 || return nothing
    all(j -> ts[j+1] - ts[j] == delta, 1:n-1) || return nothing
    return order
end

function _rnc_triangulation(A::Matrix{BigInt}, w::Vector{QQ}, order::Vector{Int}; strict::Bool=true)
    n = length(order)
    m = n - 1
    y = [w[order[k+1]] for k in 0:m]
    cross(a, b, c) = (b - a) * (y[c+1] - y[a+1]) - (c - a) * (y[b+1] - y[a+1])
    hull = Int[]
    for k in 0:m
        while length(hull) >= 2 && cross(hull[end-1], hull[end], k) <= 0
            pop!(hull)
        end
        push!(hull, k)
    end
    for (a, b) in zip(hull[1:end-1], hull[2:end])
        for k in a+1:b-1
            if iszero(cross(a, b, k))
                strict || return nothing
                error("GKZSeries internal error: the weight passed the monomial test but is not generic on the lower hull")
            end
        end
    end
    facets = Vector{Int}[]
    dets = Dict{Vector{Int},QQ}()
    for (a, b) in zip(hull[1:end-1], hull[2:end])
        sigma = sort([order[a+1] - 1, order[b+1] - 1])
        push!(facets, sigma)
        M = A[:, sigma .+ 1]
        dets[sigma] = QQ(abs(M[1, 1] * M[2, 2] - M[1, 2] * M[2, 1]))
    end
    ends = [order[1], order[n]]
    normals = Vector{BigInt}[]
    for (e, f) in (ends, reverse(ends))
        p = [A[2, e], -A[1, e]]
        p = p .÷ gcd(p...)
        sum(p .* A[:, f]) < 0 && (p = .-p)
        push!(normals, p)
    end
    zero_sets = [[ends[1]], [ends[2]]]
    perm = sortperm(zero_sets)
    return _Triangulation(sort!(facets), dets, _ConeData(normals[perm], zero_sets[perm]), Dict{Vector{Int},Tuple{Vector{Int},Matrix{QQ}}}(), Dict{Tuple{Vector{Int},Int},Vector{Int}}())
end

function _rnc_groebner(w::Vector{QQ}, order::Vector{Int}; counts::Union{Nothing,Vector{Int}}=nothing)
    n = length(order)
    m = n - 1
    y = [w[order[k+1]] for k in 0:m]
    exponent(T) = (e = zeros(Int, n); for k in T; e[order[k+1]] += 1; end; e)
    initial = Vector{Vector{Int}}()
    generators = Vector{Tuple{Vector{Int},Vector{Int}}}()
    standard = Dict{Int,Tuple{Vector{Int},QQ}}(0 => (Int[], zero(QQ)))
    for deg in 1:m
        groups = Dict{Int,Vector{Tuple{Vector{Int},QQ}}}()
        total = 0
        for (s, (S, c)) in standard
            first_new = isempty(S) ? 0 : S[end]
            for j in first_new:m
                T = vcat(S, j)
                keep = true
                for (p, e) in enumerate(T)
                    p > 1 && T[p-1] == e && continue
                    R = deleteat!(copy(T), p)
                    get(standard, s + j - e, (Int[-1], zero(QQ)))[1] == R || (keep = false; break)
                end
                keep || continue
                total += 1
                push!(get!(groups, s + j, Tuple{Vector{Int},QQ}[]), (T, c + y[j+1]))
            end
        end
        counts === nothing || push!(counts, total)
        next = Dict{Int,Tuple{Vector{Int},QQ}}()
        for (s, cands) in groups
            low = minimum(last.(cands))
            best = findall(x -> last(x) == low, cands)
            length(best) == 1 || throw(GKZUnsupportedError("the weight is not generic: in_w(I_A) is not a monomial ideal"))
            S = cands[best[1]]
            next[s] = S
            for (T, c) in cands
                T == S[1] && continue
                push!(initial, exponent(T))
                push!(generators, (exponent(T), exponent(S[1])))
            end
        end
        length(next) == m * deg + 1 || error("GKZSeries internal error: the number of standard monomials of degree $deg is not $(m * deg + 1)")
        standard = next
    end
    return (initial, generators)
end

function _unimodular_groebner(A::Matrix{BigInt}, w::Vector{QQ}, hull, g::BigInt)
    all(s -> hull.dets[s] == g, hull.facets) || return nothing
    d, n = size(A)
    AQ = Matrix{QQ}(A)
    initial = Vector{Vector{Int}}()
    generators = Vector{Tuple{Vector{Int},Vector{Int}}}()
    found, fvector = _minimal_nonfaces(hull.facets, n)
    for (F, start) in found
        b = vec(sum(AQ[:, F .+ 1]; dims=2))
        key = hull.facets[start]
        steps = 0
        while true
            basis, Binv = hull.inverses[key]
            lambda = Binv * b
            i = findfirst(<(0), lambda)
            if i === nothing
                u = zeros(Int, n)
                for (k, j) in enumerate(basis)
                    isone(denominator(lambda[k])) || error("GKZSeries internal error: a lattice point of a unimodular simplex is not integral")
                    u[j] = Int(numerator(lambda[k]))
                end
                e = zeros(Int, n)
                e[F .+ 1] .= 1
                any(j -> e[j] > 0 && u[j] > 0, 1:n) && error("GKZSeries internal error: the binomial of a minimal nonface has a common variable")
                sum(w[j] * e[j] for j in 1:n) > sum(w[j] * u[j] for j in 1:n) || error("GKZSeries internal error: the binomial of a minimal nonface does not decrease the weight")
                push!(initial, e)
                push!(generators, (e, u))
                break
            end
            steps += 1
            steps > length(hull.facets) && error("GKZSeries internal error: the walk to the simplex containing a degree does not end")
            key = get(hull.neighbors, (key, basis[i] - 1), nothing)
            key === nothing && error("GKZSeries internal error: a degree of a nonface is outside the cone")
        end
    end
    order = sortperm(initial)
    return (initial[order], generators[order], sort!([F for (F, _) in found]), fvector)
end

function _in_semigroup(A::Matrix{BigInt}, cone::_ConeData, eta::Vector{BigInt}, S::Vector{Int}, cache::Dict)
    all(iszero, eta) && return true
    d, n = size(A)
    containing = [k for k in eachindex(cone.normals) if issubset(S, cone.zero_sets[k])]
    isempty(containing) && return true
    ell = sum(cone.normals[k] for k in containing)
    level = [sum(ell[i] * A[i, j] for i in 1:d) for j in 1:n]
    tau = [j for j in 1:n if iszero(level[j])]
    target = sum(ell[i] * eta[i] for i in 1:d)
    target < 0 && return false
    key = (tau, eta)
    haskey(cache, key) && return cache[key]
    reducer = _LatticeReducer([A[:, j] for j in tau], d)
    others = Tuple{Vector{BigInt},BigInt}[(A[:, j], level[j]) for j in 1:n if !iszero(level[j])]
    result = _height_reach(reducer, others, eta, target)
    cache[key] = result
    return result
end

const _HEIGHT_SEARCH_LIMIT = 10_000_000

function _height_reach(reducer::_LatticeReducer, others::Vector{Tuple{Vector{BigInt},BigInt}}, b::Vector{BigInt}, target::BigInt)
    target < 0 && return false
    goal = _reduce(reducer, b)
    origin = _reduce(reducer, zeros(BigInt, length(b)))
    iszero(target) && return goal == origin
    steps = [(g, s) for (g, s) in others if s <= target]
    isempty(steps) && return false
    any(s -> s <= 0, last.(steps)) && error("GKZSeries internal error: a generator of positive height has height $(minimum(last.(steps)))")
    unit = reduce(gcd, last.(steps))
    iszero(mod(target, unit)) || return false
    reduced = div(target, unit)
    reduced <= _HEIGHT_SEARCH_LIMIT || throw(GKZResourceLimitError("the height $reduced of a semigroup membership (divided by the gcd $unit of the heights) exceeds $(_HEIGHT_SEARCH_LIMIT)"))
    t = Int(reduced)
    small = [(g, Int(div(s, unit))) for (g, s) in steps]
    width = maximum(last, small) + 1
    reach = [Set{Vector{BigInt}}() for _ in 1:width]
    push!(reach[1], origin)
    work = 0
    for k in 1:t
        current = Set{Vector{BigInt}}()
        for (g, s) in small
            s <= k || continue
            for x in reach[mod(k - s, width)+1]
                push!(current, _reduce(reducer, x .+ g))
            end
        end
        work += length(current) + 1
        work <= _HEIGHT_SEARCH_LIMIT || throw(GKZResourceLimitError("a semigroup membership needs more than $(_HEIGHT_SEARCH_LIMIT) reachable classes"))
        reach[mod(k, width)+1] = current
    end
    return goal in reach[mod(t, width)+1]
end

function _height_function(gens::Vector{Vector{BigInt}}, d::Int)
    h = zeros(BigInt, d)
    isempty(gens) && return h
    G = zeros(QQ, d, length(gens))
    for (j, g) in enumerate(gens)
        G[:, j] = QQ.(g)
    end
    r = rank_qq(G)
    r == 0 && return h
    P = nullspace_qq(Matrix(transpose(G)))
    seen = Set{Vector{Int}}()
    for T in _subsets(collect(1:length(gens)), r - 1)
        M = hcat(G[:, T], P)
        rank_qq(M) == d - 1 || continue
        y = _primitive(nullspace_qq(Matrix(transpose(M)))[:, 1])
        values = [sum(y .* g) for g in gens]
        if all(v -> v <= 0, values)
            y = .-y
            values = .-values
        end
        all(v -> v >= 0, values) || continue
        Z = [j for j in eachindex(values) if iszero(values[j])]
        Z in seen && continue
        push!(seen, Z)
        h .+= y
    end
    return h
end

function _signed_member(gens::Vector{Vector{BigInt}}, b::Vector{BigInt}, cache::Dict)
    all(iszero, b) && return true
    d = length(b)
    data = get!(cache, gens) do
        h = _height_function(gens, d)
        level = [sum(h .* g) for g in gens]
        any(<(0), level) && error("GKZSeries internal error: a height function is negative on a generator")
        tau = [g for (g, l) in zip(gens, level) if iszero(l)]
        others = Tuple{Vector{BigInt},BigInt}[(g, l) for (g, l) in zip(gens, level) if !iszero(l)]
        (h, _LatticeReducer(tau, d), others)
    end
    h, reducer, others = data
    return _height_reach(reducer, others, b, sum(h .* b; init=zero(BigInt)))
end

function _feasible_support(A::Matrix{BigInt}, eta::Vector{BigInt}, U::Vector{Int}, V::Vector{Int}, I::Vector{Int}, cache::Dict)
    b = copy(eta)
    for i in I
        b .+= A[:, i+1]
    end
    gens = Vector{BigInt}[]
    for j in V
        push!(gens, j in I ? .-A[:, j+1] : A[:, j+1])
    end
    for j in U
        push!(gens, A[:, j+1])
        push!(gens, .-A[:, j+1])
    end
    return _signed_member(gens, b, cache)
end

function _residue_classes(A::Matrix{BigInt}, sigma::Vector{Int}, known=nothing, single::Bool=false)
    d, n = size(A)
    AQ = Matrix{QQ}(A)
    cols = sigma .+ 1
    inverse = known === nothing ? hcat([_solve_qq(AQ[:, cols], [QQ(i == k) for i in 1:d]) for k in 1:d]...) : known
    inverse * AQ[:, cols] == [QQ(i == k) for i in 1:d, k in 1:d] || error("GKZSeries internal error: the stored inverse of a maximal simplex is wrong")
    single && return [(zeros(BigInt, d), zeros(BigInt, n))], inverse
    key(r) = _frac.(inverse * Vector{QQ}(r))
    reps = [(zeros(BigInt, d), zeros(BigInt, n))]
    seen = Set([key(reps[1][1])])
    queue = [reps[1]]
    while !isempty(queue)
        r, u = popfirst!(queue)
        for j in 1:n
            r2 = r .+ A[:, j]
            k = key(r2)
            k in seen && continue
            push!(seen, k)
            u2 = copy(u)
            u2[j] += 1
            push!(reps, (r2, u2))
            push!(queue, (r2, u2))
        end
    end
    return reps, inverse
end

function _link_faces(facets::Vector{Vector{Int}}, U::Vector{Int})
    faces = Set{Vector{Int}}()
    for sigma in facets
        issubset(U, sigma) || continue
        rest = setdiff(sigma, U)
        for k in 0:length(rest)
            for F in _subsets(rest, k)
                push!(faces, F)
            end
        end
    end
    return sort!(collect(faces))
end

function _projected_columns(A::Matrix{QQ}, U::Vector{Int}, V::Vector{Int})
    d = size(A, 1)
    isempty(U) && return A[:, V .+ 1]
    K = Matrix(transpose(nullspace_qq(Matrix(transpose(A[:, U .+ 1])))))
    return K * A[:, V .+ 1]
end

struct GKZPreprocessing
    A::Matrix{BigInt}
    w::Vector{QQ}
    MQ::Matrix{QQ}
    rows::Vector{Int}
    Ar::Matrix{BigInt}
    ArQ::Matrix{QQ}
    g::BigInt
    generators::Vector{Tuple{Vector{Int},Vector{Int}}}
    initial::Vector{Vector{Int}}
    facets::Vector{Vector{Int}}
    volume::BigInt
    indices::Vector{Tuple{Vector{Int},Int}}
    cone::_ConeData
    stored::Dict{Symbol,Any}
    residues::Dict{Vector{Int},Any}
end

const _BUILD_COUNTS = Dict(:triangulation => 0, :groebner => 0, :strata => 0, :realized => 0, :standard_pair_boxes => 0, :monomial_tables => 0, :scanned_monomials => 0, :monomial_lists => 0)

function GKZPreprocessing(A, w)
    M = _integer_matrix(A)
    wt = [parse_rational(x) for x in collect(w)]
    length(wt) == size(M, 2) || throw(GKZInputError("w has length $(length(wt)) but A has $(size(M, 2)) columns"))
    return _preprocess(M, wt)
end

function GKZSystem(A, beta, w)
    M = _integer_matrix(A)
    d0, n = size(M)
    b = [parse_rational(x) for x in collect(beta)]
    wt = [parse_rational(x) for x in collect(w)]
    length(b) == d0 || throw(GKZInputError("beta has length $(length(b)) but A has $d0 rows"))
    length(wt) == n || throw(GKZInputError("w has length $(length(wt)) but A has $n columns"))
    return _system(_preprocess(M, wt), b)
end

function GKZSystem(P::GKZPreprocessing, beta)
    b = [parse_rational(x) for x in collect(beta)]
    length(b) == size(P.A, 1) || throw(GKZInputError("beta has length $(length(b)) but A has $(size(P.A, 1)) rows"))
    return _system(P, b)
end

function _preprocess(M::Matrix{BigInt}, wt::Vector{QQ})
    d0, n = size(M)
    MQ = Matrix{QQ}(M)
    d = rank_qq(MQ)
    d > 0 || throw(GKZInputError("A has rank zero"))
    rows = _independent_rows(MQ)
    Ar = M[rows, :]
    ArQ = Matrix{QQ}(Ar)
    rank_qq(vcat(ArQ, ones(QQ, 1, n))) == d || throw(GKZUnsupportedError("A is not homogeneous: (1,...,1) is not in the row space"))
    g, kernel = _hermite_kernel(Ar)
    g > 0 || error("GKZSeries internal error: the independent rows do not span a lattice of rank $d")
    curve = _rational_normal_curve(Ar)
    walk = curve === nothing ? _integer_walk(Ar, ArQ, wt, g) : nothing
    walk === nothing || return _preprocess_walked(M, wt, MQ, rows, Ar, ArQ, g, walk)
    hull = curve === nothing ? _pivot_triangulation(ArQ, wt; strict=false) : _rnc_triangulation(Ar, wt, curve; strict=false)
    fast = (hull === nothing || curve !== nothing) ? nothing : _unimodular_groebner(Ar, wt, hull, g)
    stored = Dict{Symbol,Any}()
    if curve !== nothing
        initial, generators = _rnc_groebner(wt, curve)
        if hull !== nothing && all(s -> hull.dets[s] == g, hull.facets)
            found, stored[:face_vector] = _minimal_nonfaces(hull.facets, n)
            stored[:minimal_nonfaces] = sort!([F for (F, _) in found])
            stored[:minimal_nonfaces] == sort([[j - 1 for j in 1:n if e[j] > 0] for e in initial]) ||
                error("GKZSeries internal error: the minimal nonfaces differ from the supports of the initial monomials")
        end
    elseif fast === nothing
        initial, generators = _toric_groebner(Ar, wt, kernel)
    else
        initial, generators, stored[:minimal_nonfaces], stored[:face_vector] = fast
    end
    hull === nothing && (hull = curve === nothing ? _pivot_triangulation(ArQ, wt) : _rnc_triangulation(Ar, wt, curve))
    facets = hull.facets
    fast !== nothing || _stanley_reisner_walk(initial, n, facets[1]) == facets ||
        error("GKZSeries internal error: the lower hull and rad(in_w(I_A)) give different triangulations")
    all(sigma -> iszero(mod(numerator(hull.dets[sigma]), g)), facets) || error("GKZSeries internal error: the lattice index does not divide a maximal minor")
    indices = [(sigma, Int(numerator(hull.dets[sigma]) ÷ g)) for sigma in facets]
    volume = BigInt(sum(last.(indices); init=0))
    residues = Dict{Vector{Int},Any}()
    for sigma in facets
        known = nothing
        if haskey(hull.inverses, sigma)
            basis, Binv = hull.inverses[sigma]
            known = Binv[sortperm(basis), :]
        end
        reps, inverse = _residue_classes(Ar, sigma, known, numerator(hull.dets[sigma]) == g)
        length(reps) * g == numerator(hull.dets[sigma]) ||
            error("GKZSeries internal error: wrong number of residue classes for $sigma")
        residues[sigma] = (reps, inverse)
    end
    cells = _product_cells(Ar, hull.cone)
    cells === nothing || (stored[:product_cells] = cells)
    _BUILD_COUNTS[:triangulation] += 1
    _BUILD_COUNTS[:groebner] += 1
    return GKZPreprocessing(copy(M), copy(wt), MQ, rows, Ar, ArQ, g, generators, initial, facets, volume, indices, hull.cone, stored, residues)
end

function _preprocess_walked(M, wt, MQ, rows, Ar, ArQ, g, walk)
    facets, profile, cone, initial, generators, nonfaces = walk
    d = size(Ar, 1)
    for (e, u) in generators
        left = findall(!iszero, e)
        right = findall(!iszero, u)
        isempty(intersect(left, right)) || error("GKZSeries internal error: the binomial of a minimal nonface has a common variable")
        all(i -> sum(Ar[i, j] * e[j] for j in left) == sum(Ar[i, j] * u[j] for j in right; init=zero(BigInt)), 1:d) || error("GKZSeries internal error: a binomial from a minimal nonface is not homogeneous")
        sum(wt[j] * e[j] for j in left) > sum((wt[j] * u[j] for j in right); init=zero(QQ)) || error("GKZSeries internal error: the binomial of a minimal nonface does not decrease the weight")
    end
    stored = Dict{Symbol,Any}()
    stored[:minimal_nonfaces] = nonfaces
    faces = _faces_by_size(profile)
    faces === nothing || (stored[:face_vector] = faces)
    stored[:half_open_profile] = profile
    cells = _product_cells(Ar, cone)
    cells === nothing || (stored[:product_cells] = cells)
    _BUILD_COUNTS[:triangulation] += 1
    _BUILD_COUNTS[:groebner] += 1
    indices = [(sigma, 1) for sigma in facets]
    return GKZPreprocessing(copy(M), copy(wt), MQ, rows, Ar, ArQ, g, generators, initial, facets, BigInt(length(facets)), indices, cone, stored, Dict{Vector{Int},Any}())
end

function _system(P::GKZPreprocessing, b::Vector{QQ})
    n = size(P.A, 2)
    consistent = _consistent(P.MQ, b)
    br = b[P.rows]
    Ar, ArQ, g, facets, volume, indices = P.Ar, P.ArQ, P.g, P.facets, P.volume, P.indices
    lattices = ExponentLattice[]
    if consistent
        residues = _residues!(P)
        found = Dict{Vector{QQ},Tuple{Vector{QQ},Vector{Vector{Int}}}}()
        for sigma in facets
            reps, inverse = residues[sigma]
            for (r, u) in reps
                c = inverse * (br .- Vector{QQ}(r))
                lambda = Vector{QQ}(u)
                lambda[sigma .+ 1] .+= c
                label = _frac.(lambda)
                if haskey(found, label)
                    push!(found[label][2], sigma)
                else
                    found[label] = (lambda, [sigma])
                end
            end
        end
        sum((length(x[2]) for x in values(found)); init=0) == volume || error("GKZSeries internal error: the lattices do not account for the volume")
        cone = P.cone
        cache = Dict{Any,Bool}()
        for label in sort!(collect(keys(found)))
            lambda, given = found[label]
            count = length(given)
            U = [j - 1 for j in 1:n if !isone(denominator(lambda[j]))]
            V = [j - 1 for j in 1:n if isone(denominator(lambda[j]))]
            count == count_facets(facets, U) || error("GKZSeries internal error: simplex count differs for $label")
            etaQ = br .- ArQ[:, U .+ 1] * lambda[U .+ 1]
            all(x -> isone(denominator(x)), etaQ) || error("GKZSeries internal error: eta is not integral")
            eta = numerator.(etaQ)
            good = [F for F in _link_faces(facets, U) if _in_semigroup(Ar, cone, eta, sort!(vcat(F, U) .+ 1), cache)]
            position = Dict(v => k - 1 for (k, v) in enumerate(V))
            columns = _projected_columns(ArQ, U, V)
            N = RelativeFaceModule(columns, [[position[v] for v in F] for F in good]; nvertices=length(V))
            index_of = Dict(indices)
            push!(lattices, ExponentLattice(label, lambda, U, V, eta, count, good, N, [(copy(s), index_of[s]) for s in sort(given)]))
        end
    end
    return GKZSystem(copy(P.A), copy(b), copy(P.w), copy(P.rows), consistent, [vcat(a, b2) for (a, b2) in P.generators], deepcopy(P.initial), deepcopy(P.facets), P.volume, deepcopy(P.indices), lattices, deepcopy(P.stored))
end

count_facets(facets, U) = count(sigma -> issubset(U, sigma), facets)

system_rank(G::GKZSystem) = length(G.rows)
is_consistent(G::GKZSystem) = G.consistent
triangulation(G::GKZSystem) = deepcopy(G.facets)
initial_ideal(G::GKZSystem) = deepcopy(G.initial_monomials)
toric_ideal(G::GKZSystem) = [(a[1:length(G.w)], a[length(G.w)+1:end]) for a in G.toric_generators]
relative_face_modules(G::GKZSystem) = [_copy_module(L.module_) for L in G.lattices]
normalized_volume(G::GKZSystem) = G.volume
simplex_indices(G::GKZSystem) = deepcopy(G.indices)

function _copy_lattice(L::ExponentLattice)
    return ExponentLattice(copy(L.label), copy(L.lambda), copy(L.U), copy(L.V), copy(L.eta), L.simplex_count,
        deepcopy(L.good_faces), _copy_module(L.module_), deepcopy(L.simplices))
end

exponent_lattices(G::GKZSystem) = [_copy_lattice(L) for L in G.lattices]
relative_face_module(L::ExponentLattice) = L.module_

function _counted_profile(G::GKZSystem, L::ExponentLattice)
    (isempty(L.U) && Int[] in L.good_faces) || return nothing
    e = system_rank(G)
    faceset = Set(L.good_faces)
    all(sigma -> sigma in faceset, G.facets) || error("GKZSeries internal check failed: a maximal simplex is not a good face of a lattice whose empty face is good")
    f = zeros(Int, e + 1)
    for F in L.good_faces
        f[length(F)+1] += 1
    end
    P = zeros(Int, e + 1)
    for k in 0:e, j in 0:e-k
        P[k+j+1] += f[k+1] * binomial(e - k, j) * (isodd(j) ? -1 : 1)
    end
    if haskey(G.cache, :face_vector) && length(L.good_faces) == sum(G.cache[:face_vector])
        shared = G.cache[:face_vector]
        f[1:length(shared)] == shared && all(iszero, f[length(shared)+1:end]) || error("GKZSeries internal check failed: the faces of the lattice differ from the faces found with the minimal nonfaces")
    end
    any(<(0), P) && error("GKZSeries internal check failed: negative coefficient of the counted profile")
    sum(P) == length(G.facets) || error("GKZSeries internal check failed: the counted profile does not add up to the number of maximal simplices")
    return P
end

function logarithmic_profile(G::GKZSystem)
    P = zeros(Int, system_rank(G) + 1)
    for L in G.lattices
        Q = _counted_profile(G, L)
        Q === nothing && (Q = logarithmic_profile(L.module_))
        P[1:length(Q)] .+= Q
    end
    return P
end

function euler_koszul_ranks(G::GKZSystem)
    r = zeros(Int, system_rank(G) + 1)
    for L in G.lattices
        Q = _counted_profile(G, L)
        q = Q === nothing ? euler_koszul_ranks(L.module_) : [sum(Q)]
        r[1:length(q)] .+= q
    end
    return r
end

holonomic_rank(G::GKZSystem) = sum(logarithmic_profile(G))
function rank_jump(G::GKZSystem)
    G.consistent || return 0
    j = holonomic_rank(G) - Int(G.volume)
    j >= 0 || error("GKZSeries internal check failed: the rank jump $j of a consistent system is negative")
    return j
end
logarithm_free_dimension(G::GKZSystem) = sum((logarithm_free_dimension(L.module_) for L in G.lattices); init=0)
function _half_open_profile(Ar::Matrix{BigInt}, facets::Vector{Vector{Int}}, inverse_of)
    d, n = size(Ar)
    P = zeros(Int, d + 1)
    ArQ = Matrix{QQ}(Ar)
    for sigma in facets
        inverse = inverse_of(sigma)
        k = 0
        for i in 1:d
            sign = 0
            for j in 1:n
                x = sum(inverse[i, l] * ArQ[l, j] for l in 1:d)
                if !iszero(x)
                    sign = x > 0 ? 1 : -1
                    break
                end
            end
            sign == 0 && error("GKZSeries internal error: a row of A_sigma^{-1} A is zero")
            sign < 0 && (k += 1)
        end
        P[k+1] += 1
    end
    return P
end

function _half_open_applies(P::GKZPreprocessing, b::Vector{QQ})
    all(x -> x[2] == 1, P.indices) || return false
    _consistent(P.MQ, b) || return false
    br = b[P.rows]
    sigma = P.facets[1]
    inverse = _inverse_qq(P.ArQ[:, sigma .+ 1])
    all(x -> isone(denominator(x)), inverse * br) || return false
    eta = numerator.(br)
    return all(l -> sum(l .* eta; init=zero(BigInt)) >= 0, P.cone.normals)
end

function logarithmic_profile(P::GKZPreprocessing, beta)
    b = [parse_rational(x) for x in collect(beta)]
    length(b) == size(P.A, 1) || throw(GKZInputError("beta has length $(length(b)) but A has $(size(P.A, 1)) rows"))
    _half_open_applies(P, b) || return logarithmic_profile(_system(P, b))
    profile = haskey(P.stored, :half_open_profile) ? copy(P.stored[:half_open_profile]) : _half_open_profile(P.Ar, P.facets, sigma -> _residues!(P)[sigma][2])
    sum(profile) == P.volume || error("GKZSeries internal error: the half-open decomposition does not count every maximal simplex once")
    return profile
end

holonomic_rank(P::GKZPreprocessing, beta) = sum(logarithmic_profile(P, beta))
