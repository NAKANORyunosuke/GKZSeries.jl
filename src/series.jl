const _Poly = Dict{Vector{Int},QQ}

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
    degrees::Vector{_DegreeBasis}
    basis::_ModuleBasis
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
    index::Int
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
        gap = from[j] - to[j]
        gap <= 0 && continue
        gap <= _LATTICE_POINT_LIMIT || throw(GKZResourceLimitError("the normalizing factor between two exponents has $gap linear factors (limit $(_LATTICE_POINT_LIMIT))"))
        m = Int(gap)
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

function _integer_normalizing_constant(lambda::Vector{QQ}, v::Vector{QQ})
    powers = Dict{BigInt,Int}()
    c = one(QQ)
    for j in eachindex(lambda)
        lambda[j] == v[j] && continue
        for (t, e) in ((numerator(lambda[j]), 1), (numerator(v[j]), -1))
            if t < 0
                t = -t - 1
                e = -e
                isodd(t) && (c = -c)
            end
            t > 0 && (powers[t] = get(powers, t, 0) + e)
        end
    end
    power = sum(values(powers))
    lo = big(0)
    for hi in sort!(collect(keys(powers)))
        if !iszero(power)
            n = hi - lo
            n <= _LATTICE_POINT_LIMIT || throw(GKZResourceLimitError("the normalizing constant has an interval of $n factors after cancellation (limit $(_LATTICE_POINT_LIMIT))"))
            c *= QQ(binomial(hi, n) * factorial(n))^power
        end
        power -= powers[hi]
        lo = hi
    end
    return c
end

function _normalizing_unit(L::LatticeSeriesData, v::Vector{QQ}, maxdeg::Int)
    if maxdeg == 0 && all(isinteger, L.lambda) && all(isinteger, v)
        return _pconst(_integer_normalizing_constant(L.lambda, v), length(L.V))
    end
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

const _LATTICE_POINT_LIMIT = 10_000_000

function _lattice_points(cons::Vector{Tuple{Vector{QQ},QQ}}, m::Int)
    if m == 0
        return all(c -> c[2] >= 0, cons) ? [BigInt[]] : Vector{BigInt}[]
    end
    state, lo, hi = _first_bounds(cons, m)
    state == :empty && return Vector{BigInt}[]
    (lo === nothing || hi === nothing) && error("GKZSeries internal error: a stratum is unbounded below in the weight")
    lowest = ceil(BigInt, lo)
    highest = floor(BigInt, hi)
    out = Vector{Vector{BigInt}}()
    lowest > highest && return out
    npoints = highest - lowest + 1
    npoints <= _LATTICE_POINT_LIMIT || throw(GKZResourceLimitError("the enumeration of the lattice points of a stratum needs $npoints values of a coordinate (limit $(_LATTICE_POINT_LIMIT))"))
    for k in 0:Int(npoints)-1
        t = lowest + k
        rest = [(a[2:end], b - a[1] * t) for (a, b) in cons]
        for tail in _lattice_points(rest, m - 1)
            push!(out, vcat(t, tail))
            length(out) <= _LATTICE_POINT_LIMIT || throw(GKZResourceLimitError("a stratum has more than $(_LATTICE_POINT_LIMIT) lattice points below the weight bound"))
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
    _BUILD_COUNTS[:monomial_tables] += 1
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
    if !isempty(chosen)
        aug = hcat(hcat(span...), _identity_qq(m))
        echelon!(aug) == collect(1:m) || error("GKZSeries internal error: singular basis matrix")
        for t in eachindex(chosen)
            row = aug[nW+t, m+1:2m]
            push!(functionals, Dict(mons[l][1] => row[l] for l in 1:m if !iszero(row[l])))
        end
    end
    return _DegreeData([a for (a, _) in mons], [r for (_, r) in mons], theta, chosen, functionals)
end

function _is_stanley_reisner(N::RelativeFaceModule)
    Int[] in N.faceset || return false
    return all(F -> all(v -> [u for u in F if u != v] in N.faceset, F), N.faces)
end

struct _QuotientContext
    forms::Vector{_Poly}
    nonfaces::Vector{Vector{Int}}
    nz::Int
    images::Dict{Vector{Int},_Poly}
end

function _quotient_context(N::RelativeFaceModule; change::Union{Nothing,Matrix{QQ}}=nothing, shared::Union{Nothing,Vector{Vector{Int}}}=nothing)
    K = nullspace_qq(N.columns)
    change === nothing || (K = K * change)
    nz = size(K, 2)
    forms = _Poly[]
    for j in 1:N.n
        p = _Poly()
        for k in 1:nz
            iszero(K[j, k]) || (p[[i == k ? 1 : 0 for i in 1:nz]] = K[j, k])
        end
        push!(forms, p)
    end
    nonfaces = Vector{Vector{Int}}()
    seen = Set{Vector{Int}}()
    for G in (shared === nothing ? N.faces : Vector{Int}[]), v in 0:N.n-1
        v in G && continue
        F = sort!(vcat(G, v))
        (F in N.faceset || F in seen) && continue
        push!(seen, F)
        all(u -> [x for x in F if x != u] in N.faceset, F) && push!(nonfaces, F)
    end
    if shared !== nothing
        all(F -> !(F in N.faceset) && all(u -> [x for x in F if x != u] in N.faceset, F), shared) || error("GKZSeries internal check failed: a shared minimal nonface is not a minimal nonface of the module")
        nonfaces = copy(shared)
    end
    images = Dict{Vector{Int},_Poly}(zeros(Int, N.n) => _Poly(zeros(Int, nz) => one(QQ)))
    return _QuotientContext(forms, sort!(nonfaces), nz, images)
end

function _image(ctx::_QuotientContext, a::Vector{Int})
    haskey(ctx.images, a) && return ctx.images[a]
    j = findfirst(>(0), a)
    b = copy(a)
    b[j] -= 1
    p = _pmul(_image(ctx, b), ctx.forms[j], sum(a))
    ctx.images[a] = p
    return p
end

function _z_monomials(nz::Int, k::Int)
    nz == 0 && return k == 0 ? [Int[]] : Vector{Int}[]
    return [c .- 1 for c in _compositions(k + nz, nz)]
end

function _degree_data_quotient(N::RelativeFaceModule, D::Int, ctx::_QuotientContext)
    _BUILD_COUNTS[:monomial_tables] += 1
    mons = _monomials(N, D)
    zmons = _z_monomials(ctx.nz, D)
    zindex = Dict(z => k for (k, z) in enumerate(zmons))
    E = SparseEchelon()
    for F in ctx.nonfaces
        length(F) <= D || continue
        a = zeros(Int, N.n)
        a[F .+ 1] .= 1
        base = _image(ctx, a)
        for c in _z_monomials(ctx.nz, D - length(F))
            v = Dict{Int,QQ}()
            for (z, x) in base
                k = zindex[z .+ c]
                y = get(v, k, zero(QQ)) + x
                iszero(y) ? delete!(v, k) : (v[k] = y)
            end
            add_sparse!(E, v)
        end
    end
    order = sort(collect(eachindex(mons)), by=k -> (mons[k][2], mons[k][1]))
    chosen = Int[]
    coords = Dict{Int,Dict{Int,QQ}}()
    for k in order
        v = Dict{Int,QQ}()
        for (z, x) in _image(ctx, mons[k][1])
            v[zindex[z]] = x
        end
        w = copy(v)
        reduce_sparse!(E, w)
        if !isempty(w) && maximum(keys(w)) > 0
            push!(chosen, k)
            v[-length(chosen)] = one(QQ)
            add_sparse!(E, v) || error("GKZSeries internal error: a chosen monomial is dependent in the quotient")
            coords[k] = Dict(length(chosen) => one(QQ))
        else
            coords[k] = Dict(-t => -x for (t, x) in w)
        end
    end
    functionals = [Dict{Vector{Int},QQ}() for _ in chosen]
    for k in eachindex(mons), (t, x) in coords[k]
        iszero(x) || (functionals[t][mons[k][1]] = x)
    end
    return _DegreeData([a for (a, _) in mons], [r for (_, r) in mons], Vector{QQ}[], chosen, functionals)
end

function _flow_cells(G::GKZSystem, L)
    cells = get(G.cache, :product_cells, nothing)
    cells === nothing && return nothing
    isempty(L.U) || return nothing
    sort(L.V) == collect(0:length(G.w)-1) || return nothing
    all(x -> isone(denominator(x)), L.lambda) || return nothing
    return cells
end

function _product_cells(A::Matrix{BigInt}, cone::_ConeData)
    d, n = size(A)
    m = length(cone.zero_sets)
    m >= 4 || return nothing
    ends = [[f for f in 1:m if !(x in cone.zero_sets[f])] for x in 1:n]
    all(e -> length(e) == 2, ends) || return nothing
    side = zeros(Int, m)
    side[1] = 1
    queue = [1]
    while !isempty(queue)
        f = popfirst!(queue)
        for e in ends
            f in e || continue
            g = e[1] == f ? e[2] : e[1]
            if side[g] == 0
                side[g] = 3 - side[f]
                push!(queue, g)
            elseif side[g] == side[f]
                return nothing
            end
        end
    end
    any(iszero, side) && return nothing
    left = [f for f in 1:m if side[f] == 1]
    right = [f for f in 1:m if side[f] == 2]
    p, q = length(left), length(right)
    (p >= 2 && q >= 2 && p * q == n) || return nothing
    cells = zeros(Int, p, q)
    for x in 1:n
        f, g = side[ends[x][1]] == 1 ? (ends[x][1], ends[x][2]) : (ends[x][2], ends[x][1])
        i, j = findfirst(==(f), left), findfirst(==(g), right)
        cells[i, j] == 0 || return nothing
        cells[i, j] = x
    end
    AQ = Matrix{QQ}(A)
    for i in 1:p, j in 1:q
        AQ[:, cells[i, j]] == AQ[:, cells[i, 1]] .+ AQ[:, cells[1, j]] .- AQ[:, cells[1, 1]] || return nothing
    end
    rank_qq(AQ) == p + q - 1 || return nothing
    return cells
end

function _flow_bellman_ford(nodes::Int, tails::Vector{Int}, heads::Vector{Int}, caps::Vector{BigInt}, costs::Vector{QQ}, sources::Vector{Int})
    dist = Vector{Union{Nothing,QQ}}(nothing, nodes)
    pred = zeros(Int, nodes)
    for s in sources
        dist[s] = zero(QQ)
    end
    for round in 1:nodes+1
        changed = false
        for k in eachindex(tails)
            u, v = tails[k], heads[k]
            (caps[k] > 0 && dist[u] !== nothing) || continue
            if dist[v] === nothing || dist[u] + costs[k] < dist[v]
                dist[v] = dist[u] + costs[k]
                pred[v] = k
                changed = true
            end
        end
        changed || return dist, pred
    end
    error("GKZSeries internal error: a stratum of a good face is unbounded below in the weight")
end

_mate(k::Int) = isodd(k) ? k + 1 : k - 1

function _has_directed_cycle(nodes::Int, edges::Vector{Tuple{Int,Int}})
    indegree = zeros(Int, nodes)
    out = [Int[] for _ in 1:nodes]
    for (u, v) in edges
        push!(out[u], v)
        indegree[v] += 1
    end
    queue = [u for u in 1:nodes if indegree[u] == 0]
    removed = 0
    while !isempty(queue)
        u = pop!(queue)
        removed += 1
        for v in out[u]
            indegree[v] -= 1
            indegree[v] == 0 && push!(queue, v)
        end
    end
    return removed < nodes
end

function _flow_minimal_points(cells::Matrix{Int}, lambda::Vector{QQ}, I::Vector{Int}, w::Vector{QQ})
    p, q = size(cells)
    n = p * q
    all(x -> isone(denominator(x)), lambda) || error("GKZSeries internal error: the flow of a stratum needs an integral base point")
    negative = Set(I .+ 1)
    S, T = p + q + 1, p + q + 2
    tails, heads, caps, costs = Int[], Int[], BigInt[], QQ[]
    function add!(u, v, cap, cost)
        append!(tails, (u, v))
        append!(heads, (v, u))
        append!(caps, (cap, zero(BigInt)))
        append!(costs, (cost, -cost))
        return length(tails) - 1
    end
    supply = zeros(BigInt, p + q)
    arcs = Vector{Tuple{Int,Int,QQ}}(undef, n)
    for i in 1:p, j in 1:q
        x = cells[i, j]
        c = numerator(lambda[x])
        supply[i] += c
        supply[p+j] -= c
        if x in negative
            arcs[x] = (p + j, i, -w[x])
            supply[i] += 1
            supply[p+j] -= 1
        else
            arcs[x] = (i, p + j, w[x])
        end
    end
    total = sum(max(s, zero(BigInt)) for s in supply)
    total == sum(max(-s, zero(BigInt)) for s in supply) || error("GKZSeries internal error: the supplies of a stratum do not add up to zero")
    arc_of = [add!(u, v, total + 1, c) for (u, v, c) in arcs]
    inner = length(tails)
    for u in 1:p+q
        supply[u] > 0 && add!(S, u, supply[u], zero(QQ))
        supply[u] < 0 && add!(u, T, -supply[u], zero(QQ))
    end
    sent = zero(BigInt)
    while sent < total
        dist, pred = _flow_bellman_ford(T, tails, heads, caps, costs, [S])
        dist[T] === nothing && return nothing
        path = Int[]
        v = T
        while v != S
            push!(path, pred[v])
            v = tails[pred[v]]
        end
        delta = minimum(caps[k] for k in path)
        for k in path
            caps[k] -= delta
            caps[_mate(k)] += delta
        end
        sent += delta
    end
    all(k -> caps[k] > 0, 1:2:inner) || error("GKZSeries internal error: the flow of a stratum exceeds the total supply on an arc")
    flow(c, x) = c[_mate(arc_of[x])]
    coordinates(c) = QQ[x in negative ? -(1 + flow(c, x)) : flow(c, x) for x in 1:n]
    dist, _ = _flow_bellman_ford(p + q, tails[1:inner], heads[1:inner], caps[1:inner], costs[1:inner], collect(1:p+q))
    pot = QQ[something(dist[u]) for u in 1:p+q]
    reduced = [costs[k] + pot[tails[k]] - pot[heads[k]] for k in 1:inner]
    all(k -> caps[k] == 0 || reduced[k] >= 0, 1:inner) || error("GKZSeries internal error: the flow of a stratum is not optimal")
    forward = [(tails[k], heads[k]) for k in 1:2:inner if iszero(reduced[k])]
    _has_directed_cycle(p + q, forward) && error("GKZSeries internal error: the minimal points of a stratum are not finite")
    zero_arcs = [k for k in 1:inner if iszero(reduced[k])]
    position = Dict(k => t for (t, k) in enumerate(zero_arcs))
    edges = [(tails[k], heads[k]) for k in zero_arcs]
    start = caps[1:inner]
    seen = Set([start])
    queue = [start]
    while !isempty(queue)
        state = popfirst!(queue)
        for cycle in _simple_cycles(p + q, edges, [state[k] for k in zero_arcs])
            next = copy(state)
            for t in cycle
                k = zero_arcs[t]
                haskey(position, _mate(k)) || error("GKZSeries internal error: the reverse of a zero arc is not a zero arc")
                next[k] -= 1
                next[_mate(k)] += 1
            end
            next in seen && continue
            push!(seen, next)
            push!(queue, next)
        end
    end
    points = [coordinates(c) for c in seen]
    values = [sum(w .* v) for v in points]
    best = minimum(values)
    all(==(best), values) || error("GKZSeries internal error: a point reached by a zero cycle has a different weight")
    length(unique(points)) == length(points) || error("GKZSeries internal error: two flows give the same point")
    return best, sort(points)
end

function _simple_cycles(nodes::Int, edges::Vector{Tuple{Int,Int}}, caps::Vector{BigInt})
    out = Vector{Vector{Int}}()
    adj = [Int[] for _ in 1:nodes]
    for (t, (u, _)) in enumerate(edges)
        caps[t] > 0 && push!(adj[u], t)
    end
    for s in 1:nodes
        stack = [(s, Int[], [s])]
        while !isempty(stack)
            u, path, visited = pop!(stack)
            for t in adj[u]
                v = edges[t][2]
                if v == s
                    push!(out, vcat(path, t))
                elseif v > s && !(v in visited)
                    push!(stack, (v, vcat(path, t), vcat(visited, v)))
                end
            end
        end
    end
    return out
end

function _lattice_degrees(G::GKZSystem, li::Int)
    store = get!(G.cache, :lattice_degrees) do
        Dict{Int,_ModuleBasis}()
    end::Dict{Int,_ModuleBasis}
    return get!(store, li) do
        _build_lattice_degrees(G, G.lattices[li])
    end
end

function _build_lattice_degrees(G::GKZSystem, L::ExponentLattice)
    get(G.cache, :degree_route, :basis) == :table && return _table_basis(L.module_, _build_lattice_table(G, L))
    N = L.module_
    counted = _counted_profile(G, L)
    top = counted === nothing ? nforms(N) : something(findlast(!iszero, counted), 1) - 1
    shared = nothing
    if isempty(L.U) && haskey(G.cache, :face_vector) && length(L.good_faces) == sum(G.cache[:face_vector]) && _is_stanley_reisner(N)
        shared = G.cache[:minimal_nonfaces]
        all(F -> !(F in N.faceset) && all(u -> [x for x in F if x != u] in N.faceset, F), shared) || error("GKZSeries internal check failed: a shared minimal nonface is not a minimal nonface of the module")
    end
    return _module_basis(N; top=top, counted=counted, nonfaces=shared)
end

function _build_lattice_table(G::GKZSystem, L::ExponentLattice)
    e = nforms(L.module_)
    faces = L.module_.faces
    rmax = isempty(faces) ? nothing : maximum(length(F) for F in faces if !any(H -> H != F && issubset(H, F), faces))
    degrees = _DegreeData[]
    vanished = false
    shared = isempty(L.U) && haskey(G.cache, :face_vector) && length(L.good_faces) == sum(G.cache[:face_vector]) ? G.cache[:minimal_nonfaces] : nothing
    ctx = _is_stanley_reisner(L.module_) ? _quotient_context(L.module_; shared=shared) : nothing
    counted = _counted_profile(G, L)
    top = counted === nothing ? e : something(findlast(!iszero, counted), 1) - 1
    for D in 0:e
        if vanished || D > top
            push!(degrees, _DegreeData(Vector{Int}[], Int[], Vector{QQ}[], Int[], Dict{Vector{Int},QQ}[]))
            continue
        end
        data = ctx === nothing ? _degree_data(L.module_, D) : _degree_data_quotient(L.module_, D, ctx)
        counted === nothing || length(data.chosen) == counted[D+1] || error("GKZSeries internal check failed: the quotient in degree $D has dimension $(length(data.chosen)) but the counted profile gives $(counted[D+1])")
        push!(degrees, data)
        vanished = rmax !== nothing && D >= rmax && isempty(data.chosen)
    end
    return degrees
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
    Ar = G.A[G.rows, :]
    cache = Dict()
    cells = _flow_cells(G, L)
    for I in L.good_faces
        if cells === nothing
            _feasible_support(Ar, L.eta, L.U, L.V, I, cache) || continue
            found = _minimal_points(L.lambda, K, L.V, I, G.w)
            found === nothing && error("GKZSeries internal error: no point was found in the stratum of a feasible support")
        else
            found = _flow_minimal_points(cells, L.lambda, I, G.w)
            found === nothing && continue
        end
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
    _BUILD_COUNTS[:strata] += length(L.good_faces)
    _BUILD_COUNTS[:realized] += length(omega)
    basis = _lattice_degrees(G, li)
    return LatticeSeriesData(li - 1, lambda, L.U, L.V, B, K, copy(L.good_faces), omega, points, basis.degrees, basis, groups)
end

function series_data(G::GKZSystem)
    return get!(G.cache, :series_data) do
        [_lattice_series_data(G, li) for li in eachindex(G.lattices)]
    end::Vector{LatticeSeriesData}
end

canonical_base(G::GKZSystem) = [copy(F.lambda) for F in _fake_points(G)]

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

function _copy_series_data(L::LatticeSeriesData)
    M = L.basis
    degrees = deepcopy(M.degrees)
    basis = _ModuleBasis(_copy_module(M.N), degrees, deepcopy(M.minimal), deepcopy(M.nonfaces), deepcopy(M.coordinates), deepcopy(M.table), deepcopy(M.closure))
    return LatticeSeriesData(L.lattice, copy(L.lambda), copy(L.U), copy(L.V), copy(L.B), copy(L.kernel), deepcopy(L.good), deepcopy(L.omega),
        deepcopy(L.minimal_points), L.degrees === M.degrees ? degrees : deepcopy(L.degrees), basis, deepcopy(L.groups))
end

function series_basis(G::GKZSystem)
    copies = IdDict{LatticeSeriesData,LatticeSeriesData}()
    return [SeriesBasisElement(get!(() -> _copy_series_data(S.data), copies, S.data), copy(S.w), copy(S.A), S.degree, copy(S.monomial), S.birth, S.log_degree, S.index) for S in _series_basis(G)]
end

function _series_basis(G::GKZSystem)
    return get!(G.cache, :series_basis) do
        [L.lambda for L in series_data(G)] == [F.lambda for F in _fake_points(G)] || error("GKZSeries internal error: the base point of the series differs from the one found from the fake exponents")
        out = SeriesBasisElement[]
        AQ = Matrix{QQ}(G.A[G.rows, :])
        n = length(G.w)
        for L in series_data(G)
            for (D, deg) in enumerate(L.degrees)
                for (t, a) in enumerate(deg.chosen)
                    mono = zeros(Int, n)
                    for (p, v) in enumerate(L.V)
                        mono[v+1] = a[p]
                    end
                    r = deg.births[t]
                    push!(out, SeriesBasisElement(L, G.w, AQ, D - 1, mono, r, D - 1 - r, t))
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
            value += x * get(_monomial_coordinates(L.basis, f), S.index, zero(QQ))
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
    return _series_terms(S, _support_points(L, S.w, Kq))
end

function _series_terms(S, points)
    L = S.data
    terms = Tuple{Vector{QQ},Dict{Vector{Int},QQ}}[]
    for v in points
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
    K < 0 && return Tuple{Vector{QQ},_Poly}[]
    if lo == hi
        c = _coefficient_or_zero(S, lo)
        return isempty(c) ? Tuple{Vector{QQ},_Poly}[] : [(lo, c)]
    end
    L = S.data
    B = L.kernel
    box = Tuple{Vector{QQ},QQ}[]
    for j in 1:n
        push!(box, (B[j, :], hi[j] - lam[j]), (-B[j, :], lam[j] - lo[j]))
    end
    points = Set{Vector{QQ}}()
    for I in keys(L.omega)
        cons = _stratum_constraints(lam, B, L.V, I)
        for c in _lattice_points(append!(cons, box), size(B, 2))
            push!(points, lam .+ B * QQ.(c))
        end
    end
    return _series_terms(S, points)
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

function _euler_failure(A::Matrix{BigInt}, beta::Vector{QQ}, v::Vector{QQ}, r::Dict{Vector{Int},QQ})
    for i in axes(A, 1)
        c = sum((A[i, j] * v[j] for j in eachindex(v)); init=zero(QQ)) - beta[i]
        acc = Dict{Vector{Int},QQ}()
        for (a, x) in r
            _padd!(acc, copy(a), c * x)
            for j in eachindex(v)
                (iszero(A[i, j]) || a[j] == 0) && continue
                b = copy(a)
                b[j] -= 1
                _padd!(acc, b, A[i, j] * a[j] * x)
            end
        end
        isempty(acc) || return i - 1
    end
    return nothing
end

function _coefficient_or_zero(S::SeriesBasisElement, z::Vector{QQ})
    d = z .- S.data.lambda
    all(x -> isone(denominator(x)), d) || return Dict{Vector{Int},QQ}()
    all(iszero, S.A * d) || return Dict{Vector{Int},QQ}()
    return series_coefficient(S, z)
end

function check_series(G::GKZSystem, S::SeriesBasisElement, K)
    L = S.data
    n = size(G.A, 2)
    (length(L.lambda) == n && length(S.w) == n && size(S.A, 2) == n) ||
        throw(GKZInputError("the series has $(length(L.lambda)) coordinates but A has $n columns"))
    bound = parse_rational(K)
    bound >= 0 || throw(GKZInputError("the weight bound must be nonnegative"))
    terms = truncated_series(S, _relative_extent(L, S.w) + bound)
    isempty(terms) && return (false, "no term in the truncation")
    for (v, r) in terms
        i = _euler_failure(G.A, G.beta, v, r)
        i === nothing || return (false, "Euler equation of row $i fails at $v")
        maximum(sum(a) for a in keys(r)) <= S.log_degree || return (false, "logarithmic degree exceeds $(S.log_degree) at $v")
    end
    for (v, _) in terms, (up, um) in toric_ideal(G), shift in (up, um)
        z = v .- QQ.(shift)
        lhs = _apply_falling(_coefficient_or_zero(S, z .+ QQ.(up)), z, up)
        rhs = _apply_falling(_coefficient_or_zero(S, z .+ QQ.(um)), z, um)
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
    basis = _series_basis(G)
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
