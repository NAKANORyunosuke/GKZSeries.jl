const _Poly = Dict{Vector{Int},QQ}

struct _DegreeData
    monomials::Vector{Vector{Int}}
    births::Vector{Int}
    theta::Vector{Vector{QQ}}
    chosen::Vector{Int}
    functionals::Vector{Dict{Vector{Int},QQ}}
end

struct LatticeSeriesData
    lattice::Int
    lambda::Vector{QQ}
    U::Vector{Int}
    V::Vector{Int}
    B::Matrix{QQ}
    kernel::Matrix{QQ}
    good::Vector{Vector{Int}}
    omega::Dict{Vector{Int},QQ}
    minimal_points::Dict{Vector{Int},Vector{Vector{QQ}}}
    degrees::Vector{_DegreeData}
    groups::Vector{Vector{Vector{Int}}}
end

struct SeriesBasisElement
    data::LatticeSeriesData
    w::Vector{QQ}
    A::Matrix{QQ}
    degree::Int
    monomial::Vector{Int}
    birth::Int
    log_degree::Int
    functional::Dict{Vector{Int},QQ}
end

function _padd!(p::_Poly, e::Vector{Int}, c::QQ)
    iszero(c) && return p
    v = get(p, e, zero(QQ)) + c
    if iszero(v)
        delete!(p, e)
    else
        p[e] = v
    end
    return p
end

function _pmul(p::_Poly, q::_Poly, maxdeg::Int)
    out = _Poly()
    for (a, x) in p, (b, y) in q
        e = a .+ b
        sum(e) <= maxdeg && _padd!(out, e, x * y)
    end
    return out
end

_pconst(c, nv) = iszero(c) ? _Poly() : _Poly(zeros(Int, nv) => QQ(c))

function _pinverse(p::_Poly, nv::Int, maxdeg::Int)
    c0 = get(p, zeros(Int, nv), zero(QQ))
    iszero(c0) && error("GKZSeries internal error: the normalizing factor is not a unit")
    rest = _Poly(e => -x / c0 for (e, x) in p if sum(e) > 0)
    out = _pconst(1 / c0, nv)
    power = _pconst(1 / c0, nv)
    for _ in 1:maxdeg
        power = _pmul(power, rest, maxdeg)
        isempty(power) && break
        for (e, x) in power
            _padd!(out, e, x)
        end
    end
    return out
end

function _linear_form(L::LatticeSeriesData, j::Int)
    nv = length(L.V)
    p = _Poly()
    k = findfirst(==(j), L.V)
    if k !== nothing
        e = zeros(Int, nv)
        e[k] = 1
        p[e] = one(QQ)
    else
        u = findfirst(==(j), L.U)
        for k in 1:nv
            iszero(L.B[u, k]) && continue
            e = zeros(Int, nv)
            e[k] = 1
            p[e] = L.B[u, k]
        end
    end
    return p
end

function _hfactor(L::LatticeSeriesData, from::Vector{QQ}, to::Vector{QQ}, maxdeg::Int)
    nv = length(L.V)
    out = _pconst(1, nv)
    for j in eachindex(from)
        m = Int(from[j] - to[j])
        m <= 0 && continue
        lin = _linear_form(L, j - 1)
        for k in 0:m-1
            c = from[j] - k
            iszero(c) && continue
            factor = copy(lin)
            _padd!(factor, zeros(Int, nv), c)
            out = _pmul(out, factor, maxdeg)
        end
    end
    return out
end

function _normalizing_unit(L::LatticeSeriesData, v::Vector{QQ}, maxdeg::Int)
    num = _hfactor(L, L.lambda, v, maxdeg)
    den = _hfactor(L, v, L.lambda, maxdeg)
    return _pmul(num, _pinverse(den, length(L.V), maxdeg), maxdeg)
end

function _compositions_upto(n::Int, total::Int)
    out = Vector{Vector{Int}}()
    function rec(prefix, left)
        if length(prefix) == n
            push!(out, copy(prefix))
            return
        end
        for k in 0:left
            push!(prefix, k)
            rec(prefix, left - k)
            pop!(prefix)
        end
    end
    rec(Int[], total)
    return out
end

_negative_support(v::Vector{QQ}) = [j - 1 for j in eachindex(v) if isone(denominator(v[j])) && v[j] < 0]

function _fm_eliminate(cons::Vector{Tuple{Vector{QQ},QQ}}, k::Int)
    pos = [c for c in cons if c[1][k] > 0]
    neg = [c for c in cons if c[1][k] < 0]
    out = [c for c in cons if iszero(c[1][k])]
    for (a, b) in pos, (c, d) in neg
        s, t = -c[k], a[k]
        push!(out, (s .* a .+ t .* c, s * b + t * d))
    end
    return unique(out)
end

function _first_bounds(cons::Vector{Tuple{Vector{QQ},QQ}}, m::Int)
    projected = cons
    for k in m:-1:2
        projected = _fm_eliminate(projected, k)
    end
    lo, hi = nothing, nothing
    for (a, b) in projected
        if a[1] > 0
            hi = hi === nothing ? b / a[1] : min(hi, b / a[1])
        elseif a[1] < 0
            lo = lo === nothing ? b / a[1] : max(lo, b / a[1])
        elseif b < 0
            return (:empty, lo, hi)
        end
    end
    return (:ok, lo, hi)
end

function _lattice_points(cons::Vector{Tuple{Vector{QQ},QQ}}, m::Int)
    if m == 0
        return all(c -> c[2] >= 0, cons) ? [Int[]] : Vector{Int}[]
    end
    state, lo, hi = _first_bounds(cons, m)
    state == :empty && return Vector{Int}[]
    (lo === nothing || hi === nothing) && error("GKZSeries internal error: a stratum is unbounded below in the weight")
    out = Vector{Vector{Int}}()
    for t in Int(ceil(lo)):Int(floor(hi))
        rest = [(a[2:end], b - a[1] * t) for (a, b) in cons]
        for tail in _lattice_points(rest, m - 1)
            push!(out, vcat(t, tail))
        end
    end
    return out
end

function _stratum_constraints(lambda::Vector{QQ}, K::Matrix{QQ}, V::Vector{Int}, I::Vector{Int})
    cons = Tuple{Vector{QQ},QQ}[]
    for j in V
        row = K[j+1, :]
        if j in I
            push!(cons, (row, -1 - lambda[j+1]))
        else
            push!(cons, (-row, lambda[j+1]))
        end
    end
    return cons
end

function _stratum_weight_bound(cons, wk::Vector{QQ}, m::Int)
    rows = [a for (a, _) in cons]
    rhs = [b for (_, b) in cons]
    idx = collect(1:length(cons))
    vertices = Vector{Vector{QQ}}()
    for S in _subsets(idx, m)
        M = m == 0 ? zeros(QQ, 0, 0) : Matrix{QQ}(transpose(hcat(rows[S]...)))
        m > 0 && rank_qq(M) < m && continue
        c = m == 0 ? QQ[] : _solve_qq(M, rhs[S])
        all(k -> sum(rows[k] .* c; init=zero(QQ)) <= rhs[k], idx) && push!(vertices, c)
    end
    isempty(vertices) && return nothing
    low = minimum(sum(wk .* c; init=zero(QQ)) for c in vertices)
    total = maximum(sum(wk .* c; init=zero(QQ)) for c in vertices)
    m == 0 && return low, total
    for S in _subsets(idx, m - 1)
        M = m == 1 ? zeros(QQ, 0, 1) : Matrix{QQ}(transpose(hcat(rows[S]...)))
        rank_qq(M) == m - 1 || continue
        d = nullspace_qq(M)[:, 1]
        for s in (d, .-d)
            all(k -> sum(rows[k] .* s) <= 0, idx) || continue
            r = QQ.(_primitive(s))
            value = sum(wk .* r)
            value > 0 || error("GKZSeries internal error: a stratum of a good face is unbounded below in the weight")
            total += value
        end
    end
    return low, total
end

function _weight_step(wk::Vector{QQ})
    nz = [x for x in wk if !iszero(x)]
    isempty(nz) && return zero(QQ)
    return QQ(abs(reduce(gcd, numerator.(nz))), reduce(lcm, denominator.(nz)))
end

_kernel_weights(K::Matrix{QQ}, w::Vector{QQ}) = [sum(w[j] * K[j, i] for j in eachindex(w)) for i in axes(K, 2)]

function _points_below(lambda, K, V, I, wk, bound)
    cons = _stratum_constraints(lambda, K, V, I)
    push!(cons, (wk, bound))
    return [lambda .+ K * QQ.(c) for c in _lattice_points(cons, size(K, 2))]
end

function _minimal_points(lambda, K, V, I, w)
    wk = _kernel_weights(K, w)
    bounds = _stratum_weight_bound(_stratum_constraints(lambda, K, V, I), wk, size(K, 2))
    bounds === nothing && return nothing
    low, bound = bounds
    step = _weight_step(wk)
    b = iszero(step) ? bound : min(low, bound)
    pts = _points_below(lambda, K, V, I, wk, b)
    while isempty(pts) && b < bound
        b = min(bound, b + step)
        step *= 2
        pts = _points_below(lambda, K, V, I, wk, b)
    end
    isempty(pts) && return nothing
    values = [sum(w .* p) for p in pts]
    best = minimum(values)
    return best, sort([p for (p, x) in zip(pts, values) if x == best])
end

function _theta_columns(N::RelativeFaceModule, D::Int, index::Dict{Vector{Int},Int}, m::Int)
    W = Vector{Vector{QQ}}()
    D == 0 && return W
    for (a, _) in _monomials(N, D - 1), i in 1:nforms(N)
        col = zeros(QQ, m)
        for v in 1:N.n
            c = N.columns[i, v]
            iszero(c) && continue
            b = copy(a)
            b[v] += 1
            haskey(index, b) && (col[index[b]] += c)
        end
        any(!iszero, col) && push!(W, col)
    end
    return W
end

function _unit_vector(m::Int, k::Int)
    col = zeros(QQ, m)
    col[k] = 1
    return col
end


function _identity_qq(m::Int)
    M = zeros(QQ, m, m)
    for i in 1:m
        M[i, i] = 1
    end
    return M
end

function _degree_data(N::RelativeFaceModule, D::Int)
    mons = _monomials(N, D)
    m = length(mons)
    index = Dict(a => k for (k, (a, _)) in enumerate(mons))
    theta = _theta_columns(N, D, index, m)
    span = Vector{Vector{QQ}}()
    E = SparseEchelon()
    for col in theta
        add_sparse!(E, sparse_vector(col)) && push!(span, col)
    end
    nW = length(span)
    order = sort(collect(1:m), by=k -> (mons[k][2], mons[k][1]))
    chosen = Int[]
    for k in order
        if add_unit!(E, k)
            push!(span, _unit_vector(m, k))
            push!(chosen, k)
        end
    end
    length(span) == m || error("GKZSeries internal error: the chosen monomials do not complete a basis")
    functionals = Vector{Dict{Vector{Int},QQ}}()
    if m > 0
        aug = hcat(hcat(span...), _identity_qq(m))
        echelon!(aug) == collect(1:m) || error("GKZSeries internal error: singular basis matrix")
        for t in eachindex(chosen)
            row = aug[nW+t, m+1:2m]
            push!(functionals, Dict(mons[l][1] => row[l] for l in 1:m if !iszero(row[l])))
        end
    end
    return _DegreeData([a for (a, _) in mons], [r for (_, r) in mons], theta, chosen, functionals)
end

function _lattice_series_data(G::GKZSystem, li::Int)
    L = G.lattices[li]
    AQ = Matrix{QQ}(G.A[G.rows, :])
    kernel = kernel_basis_zz(G.A[G.rows, :])
    n = length(G.w)
    K = zeros(QQ, n, length(kernel))
    for (i, k) in enumerate(kernel)
        K[:, i] = QQ.(k)
    end
    B = zeros(QQ, length(L.U), length(L.V))
    if !isempty(L.U)
        AU = AQ[:, L.U .+ 1]
        gram = Matrix(transpose(AU) * AU)
        for (k, v) in enumerate(L.V)
            B[:, k] = -_solve_qq(gram, Vector(transpose(AU) * AQ[:, v+1]))
        end
    end
    omega = Dict{Vector{Int},QQ}()
    points = Dict{Vector{Int},Vector{Vector{QQ}}}()
    for I in L.good_faces
        found = _minimal_points(L.lambda, K, L.V, I, G.w)
        found === nothing && continue
        omega[I], points[I] = found
    end
    for I in L.good_faces
        if L.module_.birth[[findfirst(==(v), L.V) - 1 for v in I]] == length(I)
            haskey(omega, I) || error("GKZSeries internal error: a minimal good face is not realized")
        end
    end
    feasible = sort(collect(keys(omega)))
    best = minimum(values(omega))
    lambda = minimum(p for I in feasible if omega[I] == best for p in points[I])
    keys_sorted = sort(feasible, by=I -> (omega[I], length(I), I))
    groups = Vector{Vector{Vector{Int}}}()
    for I in keys_sorted
        if !isempty(groups) && (omega[groups[end][1]], length(groups[end][1])) == (omega[I], length(I))
            push!(groups[end], I)
        else
            push!(groups, [I])
        end
    end
    e = nforms(L.module_)
    degrees = [_degree_data(L.module_, D) for D in 0:e]
    return LatticeSeriesData(li - 1, lambda, L.U, L.V, B, K, copy(L.good_faces), omega, points, degrees, groups)
end

function series_data(G::GKZSystem)
    return get!(G.cache, :series_data) do
        [_lattice_series_data(G, li) for li in eachindex(G.lattices)]
    end::Vector{LatticeSeriesData}
end

canonical_base(G::GKZSystem) = [copy(L.lambda) for L in series_data(G)]

_qstring(x) = isone(denominator(x)) ? string(numerator(x)) : string(numerator(x), "/", denominator(x))

function _power_factor(name::String, e)
    iszero(e) && return ""
    isone(e) && return name
    return isone(denominator(e)) && e > 0 ? string(name, "^", numerator(e)) : string(name, "^(", _qstring(e), ")")
end

_join_signed(parts) = isempty(parts) ? "0" : replace(join(parts, " + "), " + -" => " - ")

function _log_polynomial_string(r::Dict{Vector{Int},QQ})
    keys_sorted = sort(collect(keys(r)), by = a -> (-sum(a), [-x for x in a]))
    parts = String[]
    for a in keys_sorted
        c = r[a]
        iszero(c) && continue
        logs = join([_power_factor("log(x$(j - 1))", QQ(a[j])) for j in eachindex(a) if a[j] > 0], "*")
        if isempty(logs)
            push!(parts, _qstring(c))
        else
            push!(parts, isone(c) ? logs : isone(-c) ? "-" * logs : _qstring(c) * "*" * logs)
        end
    end
    return parts
end

function _term_string(v::Vector{QQ}, r::Dict{Vector{Int},QQ})
    mono = join(filter(!isempty, [_power_factor("x$(j - 1)", v[j]) for j in eachindex(v)]), "*")
    parts = _log_polynomial_string(r)
    isempty(mono) && return _join_signed(parts)
    if length(parts) == 1 && all(iszero, first(keys(filter(p -> !iszero(p[2]), r))))
        c = first(values(filter(p -> !iszero(p[2]), r)))
        return isone(c) ? mono : isone(-c) ? "-" * mono : _qstring(c) * "*" * mono
    end
    return "(" * _join_signed(parts) * ")*" * mono
end

series_string(S, K) = _join_signed([_term_string(v, r) for (v, r) in truncated_series(S, K)])

function Base.show(io::IO, S::SeriesBasisElement)
    print(io, "SeriesBasisElement(lattice ", S.data.lattice, ", degree ", S.degree, ", log degree ", S.log_degree, ", monomial ", S.monomial, ")")
end

function series_basis(G::GKZSystem)
    return get!(G.cache, :series_basis) do
        out = SeriesBasisElement[]
        AQ = Matrix{QQ}(G.A[G.rows, :])
        n = length(G.w)
        for L in series_data(G)
            for (D, deg) in enumerate(L.degrees)
                for (t, k) in enumerate(deg.chosen)
                    mono = zeros(Int, n)
                    for (p, v) in enumerate(L.V)
                        mono[v+1] = deg.monomials[k][p]
                    end
                    r = deg.births[k]
                    push!(out, SeriesBasisElement(L, G.w, AQ, D - 1, mono, r, D - 1 - r, deg.functionals[t]))
                end
            end
        end
        out
    end::Vector{SeriesBasisElement}
end

function series_coefficient(S::SeriesBasisElement, v::AbstractVector)
    L = S.data
    vq = [parse_rational(x) for x in v]
    length(vq) == length(L.lambda) || throw(GKZInputError("the exponent has the wrong length"))
    all(isone(denominator(x)) for x in vq .- L.lambda) || throw(GKZInputError("the exponent is not in the lattice"))
    all(iszero, S.A * (vq .- L.lambda)) || throw(GKZInputError("the exponent is not in the lattice"))
    out = _Poly()
    I = _negative_support(vq)
    I in L.good || return out
    deg0 = S.degree - length(I)
    deg0 < 0 && return out
    pos = Dict(v => k for (k, v) in enumerate(L.V))
    unit = _normalizing_unit(L, vq, deg0)
    n = length(vq)
    forms = [_linear_form(L, j - 1) for j in 1:n]
    for alpha in _compositions_upto(n, deg0)
        p = unit
        for j in 1:n, _ in 1:alpha[j]
            p = _pmul(p, forms[j], deg0)
        end
        value = zero(QQ)
        for (e, x) in p
            sum(e) == deg0 || continue
            f = copy(e)
            for i in I
                f[pos[i]] += 1
            end
            value += x * get(S.functional, f, zero(QQ))
        end
        iszero(value) && continue
        out[alpha] = value / prod(factorial(big(a)) for a in alpha; init=big(1))
    end
    return out
end

function _support_points(L::LatticeSeriesData, w::Vector{QQ}, bound::QQ)
    wk = _kernel_weights(L.kernel, w)
    points = Set{Vector{QQ}}()
    for I in keys(L.omega), p in _points_below(L.lambda, L.kernel, L.V, I, wk, bound)
        push!(points, p)
    end
    return points
end

function truncated_series(S::SeriesBasisElement, K)
    L = S.data
    Kq = parse_rational(K)
    Kq >= 0 || throw(GKZInputError("the weight bound must be nonnegative"))
    terms = Tuple{Vector{QQ},Dict{Vector{Int},QQ}}[]
    for v in _support_points(L, S.w, Kq)
        c = series_coefficient(S, v)
        isempty(c) || push!(terms, (v, c))
    end
    sort!(terms, by=t -> (sum(S.w .* (t[1] .- L.lambda)), t[1]))
    return terms
end

function series_in_box(S::SeriesBasisElement, lower, upper)
    lam = S.data.lambda
    n = length(lam)
    lo = parse_rational.(collect(lower))
    hi = parse_rational.(collect(upper))
    (length(lo) == n && length(hi) == n) || throw(GKZInputError("the box must have $n coordinates"))
    all(lo .<= hi) || throw(GKZInputError("the lower corner of the box exceeds the upper corner"))
    K = sum(max(S.w[j] * (lo[j] - lam[j]), S.w[j] * (hi[j] - lam[j])) for j in 1:n)
    K < 0 && return Tuple{Vector{QQ},Dict{Vector{Int},QQ}}[]
    return [t for t in truncated_series(S, K) if all(lo .<= t[1] .<= hi)]
end

function _apply_shift(r::Dict{Vector{Int},QQ}, j::Int, c::QQ)
    out = Dict{Vector{Int},QQ}()
    for (a, x) in r
        _padd!(out, a, c * x)
        if a[j] > 0
            b = copy(a)
            b[j] -= 1
            _padd!(out, b, a[j] * x)
        end
    end
    return out
end

function _apply_falling(r, z::Vector{QQ}, u::Vector{Int})
    out = r
    for j in eachindex(u), k in 0:u[j]-1
        out = _apply_shift(out, j, z[j] + u[j] - k)
    end
    return out
end

function _witness(S::SeriesBasisElement)
    L = S.data
    support = [j - 1 for j in eachindex(S.monomial) if S.monomial[j] > 0]
    for I in sort(collect(keys(L.minimal_points)))
        (length(I) == S.birth && issubset(I, support)) || continue
        alpha = copy(S.monomial)
        for i in I
            alpha[i+1] -= 1
        end
        return I, L.minimal_points[I][1], alpha
    end
    error("GKZSeries internal error: no minimal good face of the birth inside the support")
end

_relative_extent(L::LatticeSeriesData, w::Vector{QQ}) = maximum(values(L.omega)) - sum(w .* L.lambda)

function check_series(G::GKZSystem, S::SeriesBasisElement, K)
    L = S.data
    terms = truncated_series(S, _relative_extent(L, S.w) + parse_rational(K))
    isempty(terms) && return (false, "no term in the truncation")
    for (v, r) in terms
        for i in axes(S.A, 1)
            acc = Dict{Vector{Int},QQ}()
            for j in eachindex(v)
                iszero(S.A[i, j]) && continue
                for (a, x) in r
                    a[j] > 0 || continue
                    b = copy(a)
                    b[j] -= 1
                    _padd!(acc, b, S.A[i, j] * a[j] * x)
                end
            end
            isempty(acc) || return (false, "Euler equation fails at $v")
        end
        maximum(sum(a) for a in keys(r)) <= S.log_degree || return (false, "logarithmic degree exceeds $(S.log_degree) at $v")
    end
    for (v, _) in terms, (up, um) in toric_ideal(G), shift in (up, um)
        z = v .- QQ.(shift)
        lhs = _apply_falling(series_coefficient(S, z .+ QQ.(up)), z, up)
        rhs = _apply_falling(series_coefficient(S, z .+ QQ.(um)), z, um)
        lhs == rhs || return (false, "toric equation $(up) - $(um) fails at z = $z")
    end
    I, v, alpha = _witness(S)
    unit = _normalizing_unit(L, v, 0)
    expected = get(unit, zeros(Int, length(L.V)), zero(QQ)) / prod(factorial(big(a)) for a in alpha; init=big(1))
    got = get(series_coefficient(S, v), alpha, zero(QQ))
    (!iszero(expected) && got == expected) || return (false, "the leading logarithmic coefficient at $v is $got, expected $expected")
    sum(alpha) == S.log_degree || return (false, "the witness has degree $(sum(alpha)), expected $(S.log_degree)")
    return (true, length(terms))
end

function check_basis_independence(G::GKZSystem)
    basis = series_basis(G)
    for li in eachindex(G.lattices)
        elems = [S for S in basis if S.data.lattice == li - 1]
        isempty(elems) && continue
        witnesses = unique([(_witness(S)[2], _witness(S)[3]) for S in elems])
        M = zeros(QQ, length(elems), length(witnesses))
        for (r, S) in enumerate(elems)
            coeffs = Dict(v => series_coefficient(S, v) for v in unique(first.(witnesses)))
            for (c, (v, alpha)) in enumerate(witnesses)
                M[r, c] = get(coeffs[v], alpha, zero(QQ))
            end
        end
        rank_qq(M) == length(elems) || return false
    end
    return true
end
