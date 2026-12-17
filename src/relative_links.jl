struct _LinkModel
    e::Int
    faces::Vector{Vector{Int}}
    hdims::Vector{Vector{Int}}
    offsets::Vector{Vector{Int}}
    totals::Vector{Int}
    M::Vector{Matrix{QQ}}
end

_hdim(L::_LinkModel, f::Int, z::Int) = 0 <= z < length(L.hdims[f]) ? L.hdims[f][z+1] : 0
_total(L::_LinkModel, z::Int) = 0 <= z < length(L.totals) ? L.totals[z+1] : 0

function _extend_columns(S::Matrix{QQ}, C::Matrix{QQ})
    picked = Int[]
    current = S
    r = rank_qq(current)
    for j in axes(C, 2)
        trial = hcat(current, C[:, j:j])
        rt = rank_qq(trial)
        if rt > r
            push!(picked, j)
            current = trial
            r = rt
        end
    end
    return C[:, picked]
end

function _sdr(dims::Vector{Int}, d::Vector{Matrix{QQ}})
    top = length(dims)
    sig = Vector{Matrix{QQ}}(undef, top)
    pro = Vector{Matrix{QQ}}(undef, top)
    chi = Vector{Matrix{QQ}}(undef, top)
    B = zeros(QQ, dims[1], 0)
    Cprev = zeros(QQ, 0, 0)
    for z in 0:top-1
        n = dims[z+1]
        dz = z + 1 < top ? d[z+1] : zeros(QQ, 0, n)
        Zb = nullspace_qq(dz)
        Hb = _extend_columns(B, Zb)
        Cb = _extend_columns(hcat(B, Hb), _identity_qq(n))
        P = hcat(B, Hb, Cb)
        size(P, 2) == n || error("GKZSeries: internal check failed: the splitting of a link complex is incomplete")
        Pinv = n == 0 ? zeros(QQ, 0, 0) : _inverse_qq(P)
        nb, nh = size(B, 2), size(Hb, 2)
        sig[z+1] = Hb
        pro[z+1] = Pinv[nb+1:nb+nh, :]
        chi[z+1] = z == 0 ? zeros(QQ, 0, n) : Cprev * Pinv[1:nb, :]
        B = z + 1 < top ? dz * Cb : zeros(QQ, 0, 0)
        Cprev = Cb
    end
    return sig, pro, chi
end

function _link_model(N::RelativeFaceModule, s::Int, t::Int)
    e = nforms(N)
    rel = [G for G in N.faces if s < N.birth[G] <= t]
    relset = Set(rel)
    faces = sort!(unique!(reduce(vcat, [_subfaces(G) for G in rel]; init=Vector{Vector{Int}}())); by=F -> (length(F), F))
    index = Dict(F => k for (k, F) in enumerate(faces))
    ybasis = Vector{Vector{Vector{Vector{Int}}}}()
    for F in faces
        above = [H for H in rel if issubset(F, H)]
        top = maximum(length(H) - length(F) for H in above)
        push!(ybasis, [sort!([H for H in above if length(H) - length(F) == z]) for z in 0:top])
    end
    sig = Vector{Vector{Matrix{QQ}}}()
    pro = Vector{Vector{Matrix{QQ}}}()
    chi = Vector{Vector{Matrix{QQ}}}()
    for (f, F) in enumerate(faces)
        levels = ybasis[f]
        d = Matrix{QQ}[]
        for z in 0:length(levels)-2
            pos = Dict(H => k for (k, H) in enumerate(levels[z+2]))
            m = zeros(QQ, length(levels[z+2]), length(levels[z+1]))
            for (k, H) in enumerate(levels[z+1]), v in 0:N.n-1
                v in H && continue
                Hv = sort!(vcat(H, v))
                Hv in relset || continue
                m[pos[Hv], k] += isodd(count(h -> h < v, H)) ? -1 : 1
            end
            push!(d, m)
        end
        a, b, c = _sdr(length.(levels), d)
        push!(sig, a)
        push!(pro, b)
        push!(chi, c)
    end
    zmax = maximum(length(levels) for levels in ybasis; init=0)
    hdims = [[size(sig[f][z+1], 2) for z in 0:length(ybasis[f])-1] for f in eachindex(faces)]
    offsets = [zeros(Int, length(faces)) for _ in 0:zmax]
    totals = zeros(Int, zmax + 1)
    for z in 0:zmax
        acc = 0
        for f in eachindex(faces)
            offsets[z+1][f] = acc
            acc += 0 <= z < length(hdims[f]) ? hdims[f][z+1] : 0
        end
        totals[z+1] = acc
    end
    function partial(f, v, z)
        F = faces[f]
        g = index[filter(x -> x != v, F)]
        src = ybasis[f][z+1]
        dst = Dict(H => k for (k, H) in enumerate(ybasis[g][z+2]))
        sgn = isodd(count(x -> x < v, F)) ? -1 : 1
        m = zeros(QQ, length(dst), length(src))
        for (k, H) in enumerate(src)
            m[dst[H], k] = isodd(length(H)) ? -sgn : sgn
        end
        return g, m
    end
    M = Matrix{QQ}[]
    for z in 0:zmax-1
        Mz = zeros(QQ, totals[z+2], totals[z+1])
        for f in eachindex(faces)
            h = z < length(hdims[f]) ? hdims[f][z+1] : 0
            h == 0 && continue
            cols = offsets[z+1][f]+1:offsets[z+1][f]+h
            cur = Dict(f => sig[f][z+1])
            while !isempty(cur)
                y = Dict{Int,Matrix{QQ}}()
                for (g, X) in cur, v in faces[g]
                    g2, m = partial(g, v, z)
                    y[g2] = haskey(y, g2) ? y[g2] + m * X : m * X
                end
                next = Dict{Int,Matrix{QQ}}()
                for (g2, Y) in y
                    hg = hdims[g2][z+2]
                    if hg > 0
                        rows = offsets[z+2][g2]+1:offsets[z+2][g2]+hg
                        Mz[rows, cols] += pro[g2][z+2] * Y
                    end
                    X2 = -(chi[g2][z+2] * Y)
                    all(iszero, X2) || (next[g2] = X2)
                end
                cur = next
            end
        end
        push!(M, Mz)
    end
    return _LinkModel(e, faces, hdims, offsets, totals, M)
end

function _link_model_cached(N::RelativeFaceModule, s::Int, t::Int)
    return get!(() -> _link_model(N, s, t), N.links, (s, t))
end

function _wedge_inclusion(N::RelativeFaceModule, F::Vector{Int}, D::Int)
    e = nforms(N)
    U = nullspace_qq(Matrix{QQ}(transpose(N.columns[:, F .+ 1])))
    Js = _combinations(e, D)
    Is = _combinations(size(U, 2), D)
    m = zeros(QQ, length(Js), length(Is))
    for (b, I) in enumerate(Is), (a, J) in enumerate(Js)
        m[a, b] = D == 0 ? one(QQ) : _det_qq(U[J .+ 1, I .+ 1])
    end
    return m
end

function _link_kernel(N::RelativeFaceModule, L::_LinkModel, z::Int, D::Int)
    z < 0 && return 0
    z >= length(L.totals) && return 0
    wedge = Dict{Int,Matrix{QQ}}()
    for (f, F) in enumerate(L.faces)
        _hdim(L, f, z) > 0 || continue
        length(F) <= L.e - D || continue
        wedge[f] = _wedge_inclusion(N, F, D)
    end
    ncols = sum((_hdim(L, f, z) * size(w, 2) for (f, w) in wedge); init=0)
    ncols == 0 && return 0
    z + 1 >= length(L.totals) && return ncols
    amb = binomial(L.e, D)
    rows = _total(L, z + 1) * amb
    big = zeros(QQ, rows, ncols)
    col = 0
    for f in sort!(collect(keys(wedge)))
        w = wedge[f]
        h = _hdim(L, f, z)
        block = L.M[z+1][:, L.offsets[z+1][f]+1:L.offsets[z+1][f]+h]
        big[:, col+1:col+h*size(w, 2)] = kron(block, w)
        col += h * size(w, 2)
    end
    return ncols - rank_qq(big)
end

function _link_rank_count(N::RelativeFaceModule, L::_LinkModel, z::Int, D::Int)
    z < 0 && return 0
    return sum((_hdim(L, f, z) * binomial(L.e - length(F), D) for (f, F) in enumerate(L.faces) if length(F) <= L.e - D); init=0)
end

function _frame_rows(N::RelativeFaceModule, vertices::Vector{Int})
    e = nforms(N)
    nodes = QQ[]
    x = 0
    while length(nodes) < e
        x += 1
        row = [QQ(x)^k for k in 0:e-1]
        all(v -> !iszero(sum(row[k] * N.columns[k, v+1] for k in 1:e)), vertices) && push!(nodes, QQ(x))
    end
    return Matrix{QQ}([nodes[i]^k for i in 1:e, k in 0:e-1])
end

function _row_basis(R::Matrix{QQ})
    picked = Int[]
    r = 0
    for i in axes(R, 1)
        rt = rank_qq(R[vcat(picked, i), :])
        if rt > r
            push!(picked, i)
            r = rt
        end
    end
    return R[picked, :]
end

const CYCLE_LIMIT = 14

function _cycle_kernel(N::RelativeFaceModule, L::_LinkModel, z::Int, D::Int; count_only::Bool=false)
    z < 0 && return 0
    total = _total(L, z)
    total == 0 && return 0
    Mz = z + 1 < length(L.totals) ? L.M[z+1] : zeros(QQ, 0, total)
    T = nullspace_qq(Mz)
    dimT = size(T, 2)
    D == 0 && return count_only ? 0 : dimT
    D > L.e && return 0
    dimT == 0 && return 0
    gamma = Dict{Int,Matrix{QQ}}()
    for v in 0:N.n-1
        rows = Int[]
        for (f, F) in enumerate(L.faces)
            v in F || continue
            h = _hdim(L, f, z)
            append!(rows, L.offsets[z+1][f]+1:L.offsets[z+1][f]+h)
        end
        isempty(rows) && continue
        g = _row_basis(T[rows, :])
        size(g, 1) > 0 && (gamma[v] = g)
    end
    vertices = sort!(collect(keys(gamma)))
    Fr = _frame_rows(N, vertices)
    alpha = Fr * N.columns
    e = L.e
    lefts = _combinations(e, D)
    rights = Tuple{Int,Vector{Int},Int}[]
    for v in vertices, I in _combinations(e, D - 1), k in 1:size(gamma[v], 1)
        push!(rights, (v, I, k))
    end
    lindex = Dict(J => k for (k, J) in enumerate(lefts))
    edges = Tuple{Int,Int,Int,QQ}[]
    for (r, (v, I, k)) in enumerate(rights), i in 0:e-1
        i in I && continue
        a = alpha[i+1, v+1]
        iszero(a) && continue
        J = sort!(vcat(I, i))
        push!(edges, (lindex[J], r, isodd(count(j -> j < i, I)) ? -1 : 1, a))
    end
    nE = length(edges)
    nL = length(lefts)
    adj = [Tuple{Int,Int}[] for _ in 1:nL+length(rights)]
    for (k, (J, r, _, _)) in enumerate(edges)
        push!(adj[J], (nL + r, k))
        push!(adj[nL+r], (J, k))
    end
    g = Vector{Union{Nothing,QQ}}(nothing, nL + length(rights))
    tree = falses(nE)
    for root in eachindex(adj)
        g[root] === nothing || continue
        g[root] = one(QQ)
        queue = [root]
        while !isempty(queue)
            x = popfirst!(queue)
            for (y, k) in adj[x]
                g[y] === nothing || continue
                a = edges[k][4]
                g[y] = x <= nL ? a * g[x] : g[x] / a
                tree[k] = true
                push!(queue, y)
            end
        end
    end
    cuts = [k for k in 1:nE if !tree[k]]
    b = length(cuts)
    count_only && return b
    b > CYCLE_LIMIT && throw(GKZResourceLimitError("the cycle graph has $b independent cycles (limit $CYCLE_LIMIT); use the link or direct backend"))
    lambda = [edges[k][4] * g[edges[k][1]] / g[nL+edges[k][2]] for k in cuts]
    cons = Vector{Vector{QQ}}()
    mu = 0
    for J in 1:nL
        ks = [k for k in 1:nE if edges[k][1] == J]
        isempty(ks) && (mu += dimT; continue)
        GJ = Matrix{QQ}(reduce(vcat, [gamma[rights[edges[k][2]][1]][rights[edges[k][2]][3]:rights[edges[k][2]][3], :] for k in ks]))
        mu += dimT - rank_qq(GJ)
        Lk = nullspace_qq(Matrix{QQ}(transpose(GJ)))
        for c in axes(Lk, 2)
            row = zeros(QQ, 2nE)
            for (a, k) in enumerate(ks)
                row[k] = Lk[a, c]
            end
            push!(cons, row)
        end
    end
    for r in eachindex(rights)
        row = zeros(QQ, 2nE)
        for k in 1:nE
            edges[k][2] == r && (row[nE+k] = edges[k][3])
        end
        push!(cons, row)
    end
    for k in 1:nE
        tree[k] || continue
        row = zeros(QQ, 2nE)
        row[k] = -1
        row[nE+k] = 1
        push!(cons, row)
    end
    C = isempty(cons) ? zeros(QQ, 0, 2nE) : Matrix{QQ}(reduce(hcat, cons)')
    Psi = nullspace_qq(C)
    prows = reduce(vcat, [[k, nE + k] for k in cuts]; init=Int[])
    projected = Psi[prows, :]
    P = _extend_columns(zeros(QQ, 2b, 0), projected)
    ell = size(P, 2)
    mu += size(Psi, 2) - ell
    ell == 0 && return mu
    for m in 0:ell
        for c in 0:min(m, ell ÷ 2)
            rest = ell - 2c
            j0 = m - c
            j0 <= rest || continue
            for S2 in _combinations(b, c)
                others = setdiff(0:b-1, S2)
                rest <= length(others) || continue
                for S1i in _combinations(length(others), rest)
                    S1 = others[S1i .+ 1]
                    for J0i in _combinations(rest, j0)
                        J0 = S1[J0i .+ 1]
                        free = setdiff(S1, J0)
                        value = zero(QQ)
                        for mask in 0:(1<<length(free))-1
                            extra = [free[i] for i in eachindex(free) if (mask >> (i - 1)) & 1 == 1]
                            A0 = vcat(J0, extra)
                            rows = Int[]
                            for j in 0:b-1
                                if j in S2
                                    push!(rows, 2j + 1, 2j + 2)
                                elseif j in A0
                                    push!(rows, 2j + 1)
                                elseif j in S1
                                    push!(rows, 2j + 2)
                                end
                            end
                            p = _det_qq(P[rows, :])
                            iszero(p) && continue
                            term = isodd(length(A0)) ? -p : p
                            for j in extra
                                term *= lambda[j+1]
                            end
                            value += term
                        end
                        iszero(value) || return mu + m
                    end
                end
            end
        end
    end
    error("GKZSeries: internal check failed: every cycle polynomial vanishes")
end

function _backend_homology(N::RelativeFaceModule, s::Int, t::Int, p::Int, D::Int, backend::Symbol)
    D > nforms(N) && return 0
    s >= t && return 0
    any(G -> s < N.birth[G] <= t, N.faces) || return 0
    L = _link_model_cached(N, s, t)
    kernel = backend == :link ? _link_kernel : _cycle_kernel
    z = D - p
    return kernel(N, L, z, D) + kernel(N, L, z - 1, D) - _link_rank_count(N, L, z - 1, D)
end

function cycle_count(N::RelativeFaceModule, s::Integer, t::Integer, p::Integer, D::Integer)
    _check_interval(N, s, t)
    (p < 0 || D < 0 || p > D || D > nforms(N) || s >= t) && return 0
    any(G -> s < N.birth[G] <= t, N.faces) || return 0
    L = _link_model_cached(N, Int(s), Int(t))
    return max(_cycle_kernel(N, L, Int(D - p), Int(D); count_only=true), _cycle_kernel(N, L, Int(D - p - 1), Int(D); count_only=true))
end

function interval_homology(N::RelativeFaceModule, s::Integer, t::Integer, p::Integer, D::Integer; backend::Symbol=:direct)
    _check_interval(N, s, t)
    (p < 0 || D < 0 || p > D) && return 0
    backend == :direct && return _homology(N, Int(s), Int(t), Int(p), Int(D))
    backend in (:link, :cycles) || throw(GKZInputError("unknown backend $backend; use :direct, :link or :cycles"))
    return _backend_homology(N, Int(s), Int(t), Int(p), Int(D), backend)
end
