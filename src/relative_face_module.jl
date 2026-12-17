struct KoszulDegree
    basis::Vector{Vector{Tuple{Vector{Int},Vector{Int}}}}
    birth::Vector{Vector{Int}}
    differential::Vector{Matrix{QQ}}
end

mutable struct RelativeFaceModule
    columns::Matrix{QQ}
    n::Int
    faces::Vector{Vector{Int}}
    faceset::Set{Vector{Int}}
    birth::Dict{Vector{Int},Int}
    degrees::Dict{Int,KoszulDegree}
    table::Union{Nothing,Dict{NTuple{4,Int},Int}}
    cache::Dict{NTuple{4,Int},Int}
    links::Dict{Tuple{Int,Int},Any}
end

function _subfaces(G::Vector{Int})
    k = length(G)
    out = Vector{Vector{Int}}()
    for mask in 0:(1<<k)-1
        push!(out, [G[i] for i in 1:k if (mask >> (i - 1)) & 1 == 1])
    end
    return out
end

function _as_matrix(columns, nvertices)
    if columns isa AbstractMatrix
        A = Matrix{QQ}(undef, size(columns)...)
        for i in axes(columns, 1), j in axes(columns, 2)
            A[i, j] = parse_rational(columns[i, j])
        end
    else
        rows = collect(columns)
        if isempty(rows)
            A = zeros(QQ, 0, 0)
        else
            widths = unique(length.(rows))
            length(widths) == 1 || throw(GKZInputError("rows of columns have different lengths"))
            A = Matrix{QQ}(undef, length(rows), widths[1])
            for i in eachindex(rows), j in 1:widths[1]
                A[i, j] = parse_rational(rows[i][j])
            end
        end
    end
    if nvertices === nothing
        size(A, 1) == 0 && throw(GKZInputError("nvertices is required when there are no forms"))
        return A
    end
    nvertices >= 0 || throw(GKZInputError("nvertices must be nonnegative"))
    if size(A, 2) != nvertices
        (size(A, 1) == 0) || throw(GKZInputError("columns has $(size(A, 2)) columns but nvertices = $nvertices"))
        A = zeros(QQ, 0, nvertices)
    end
    return A
end

function RelativeFaceModule(columns, good_faces; nvertices::Union{Nothing,Integer}=nothing)
    A = _as_matrix(columns, nvertices)
    e, n = size(A)
    rank_qq(A) == e || throw(GKZInputError("the projected columns must have full row rank"))
    faces = Vector{Vector{Int}}()
    for F in good_faces
        G = sort!(Int[v for v in F])
        allunique(G) || throw(GKZInputError("face $(G) repeats a vertex"))
        all(v -> 0 <= v < n, G) || throw(GKZInputError("face $(G) has a vertex outside 0:$(n-1)"))
        rank_qq(A[:, G .+ 1]) == length(G) || throw(GKZInputError("the columns of face $(G) are dependent"))
        push!(faces, G)
    end
    sort!(unique!(faces))
    faceset = Set(faces)
    for G in faces, F in _subfaces(G)
        F in faceset || continue
        for v in G
            v in F && continue
            sort!(vcat(F, v)) in faceset || throw(GKZInputError("the good faces are not order-convex at $(F) ⊂ $(G)"))
        end
    end
    birth = Dict{Vector{Int},Int}()
    for G in faces
        birth[G] = minimum(length(F) for F in _subfaces(G) if F in faceset)
    end
    return RelativeFaceModule(A, n, faces, faceset, birth, Dict{Int,KoszulDegree}(), nothing, Dict{NTuple{4,Int},Int}(), Dict{Tuple{Int,Int},Any}())
end

nforms(N::RelativeFaceModule) = size(N.columns, 1)
nvertices(N::RelativeFaceModule) = N.n
good_faces(N::RelativeFaceModule) = copy(N.faces)
births(N::RelativeFaceModule) = [(G, N.birth[G]) for G in N.faces]
minimal_good_faces(N::RelativeFaceModule) = [G for G in N.faces if N.birth[G] == length(G)]

function _compositions(m::Int, k::Int)
    k == 1 && return [[m]]
    out = Vector{Vector{Int}}()
    for first in 1:m-k+1
        for rest in _compositions(m - first, k - 1)
            push!(out, vcat(first, rest))
        end
    end
    return out
end

function _monomials(N::RelativeFaceModule, m::Int)
    out = Vector{Tuple{Vector{Int},Int}}()
    m < 0 && return out
    for F in N.faces
        k = length(F)
        if k == 0
            m == 0 && push!(out, (zeros(Int, N.n), N.birth[F]))
            continue
        end
        m < k && continue
        for comp in _compositions(m, k)
            a = zeros(Int, N.n)
            a[F .+ 1] = comp
            push!(out, (a, N.birth[F]))
        end
    end
    return out
end

function _combinations(e::Int, p::Int)
    p == 0 && return [Int[]]
    out = Vector{Vector{Int}}()
    function rec(start, acc)
        if length(acc) == p
            push!(out, copy(acc))
            return
        end
        for i in start:e-1
            push!(acc, i)
            rec(i + 1, acc)
            pop!(acc)
        end
    end
    rec(0, Int[])
    return out
end

_support(a::Vector{Int}) = [v - 1 for v in eachindex(a) if a[v] > 0]

function _koszul_degree(N::RelativeFaceModule, D::Int)
    haskey(N.degrees, D) && return N.degrees[D]
    e = nforms(N)
    basis = Vector{Vector{Tuple{Vector{Int},Vector{Int}}}}()
    birth = Vector{Vector{Int}}()
    for p in 0:min(D, e)
        mons = _monomials(N, D - p)
        bp = Tuple{Vector{Int},Vector{Int}}[]
        br = Int[]
        for I in _combinations(e, p), (a, b) in mons
            push!(bp, (a, I))
            push!(br, b)
        end
        push!(basis, bp)
        push!(birth, br)
    end
    differential = Matrix{QQ}[]
    for p in 1:length(basis)-1
        index = Dict{Tuple{Vector{Int},Vector{Int}},Int}()
        for (k, x) in enumerate(basis[p])
            index[x] = k
        end
        mat = zeros(QQ, length(basis[p]), length(basis[p+1]))
        for (col, (a, I)) in enumerate(basis[p+1])
            for (pos, i) in enumerate(I)
                sign = isodd(pos - 1) ? -1 : 1
                J = [I[k] for k in eachindex(I) if k != pos]
                for v in 0:N.n-1
                    c = N.columns[i+1, v+1]
                    iszero(c) && continue
                    b = copy(a)
                    b[v+1] += 1
                    _support(b) in N.faceset || continue
                    row = index[(b, J)]
                    mat[row, col] += sign * c
                end
            end
        end
        push!(differential, mat)
    end
    data = KoszulDegree(basis, birth, differential)
    N.degrees[D] = data
    return data
end

function _select(data::KoszulDegree, p::Int, s::Int, t::Int)
    p + 1 > length(data.birth) && return Int[]
    return [k for (k, b) in enumerate(data.birth[p+1]) if s < b <= t]
end

function _homology(N::RelativeFaceModule, s::Int, t::Int, p::Int, D::Int)
    data = _koszul_degree(N, D)
    p + 1 > length(data.basis) && return 0
    src = _select(data, p, s, t)
    isempty(src) && return 0
    rank_out = p == 0 ? 0 : rank_qq(data.differential[p][_select(data, p - 1, s, t), src])
    rank_in = p + 2 > length(data.basis) ? 0 : rank_qq(data.differential[p+1][src, _select(data, p + 1, s, t)])
    return length(src) - rank_out - rank_in
end

function _check_interval(N::RelativeFaceModule, s::Int, t::Int)
    e = nforms(N)
    (-1 <= s <= t <= e) || throw(GKZInputError("interval ($s, $t] is outside -1 ≤ s ≤ t ≤ e = $e"))
end

function interval_homology_table(N::RelativeFaceModule)
    N.table === nothing || return N.table
    e = nforms(N)
    table = Dict{NTuple{4,Int},Int}()
    for D in 0:e, s in -1:e, t in s+1:e, p in 0:D
        v = _homology(N, s, t, p, D)
        v == 0 || (table[(s, t, p, D)] = v)
    end
    N.table = table
    return table
end

function _c(N::RelativeFaceModule, s, t, p, D)
    (p < 0 || s >= t || p > D) && return 0
    N.table === nothing || return get(N.table, (s, t, p, D), 0)
    return get!(() -> _homology(N, s, t, p, D), N.cache, (s, t, p, D))
end

function quotient_dimensions(N::RelativeFaceModule)
    e = nforms(N)
    return Dict(r => [_c(N, r, e, 0, D) for D in 0:e] for r in -1:e)
end

function logarithmic_profile(N::RelativeFaceModule)
    e = nforms(N)
    h = quotient_dimensions(N)
    P = zeros(Int, e + 1)
    for r in 0:e, D in r:e
        P[D-r+1] += h[r-1][D+1] - h[r][D+1]
    end
    return P
end

function cumulative_dimensions(N::RelativeFaceModule)
    e = nforms(N)
    h = quotient_dimensions(N)
    return [sum(h[max(D - q - 1, -1)][D+1] for D in 0:e) for q in 0:e]
end

logarithm_free_dimension(N::RelativeFaceModule) = length(minimal_good_faces(N))
solution_dimension(N::RelativeFaceModule) = sum(logarithmic_profile(N))

function koszul_dimensions(N::RelativeFaceModule)
    e = nforms(N)
    out = Dict{Tuple{Int,Int},Int}()
    for D in 0:e, p in 0:D
        v = _c(N, -1, e, p, D)
        v == 0 || (out[(p, D)] = v)
    end
    return out
end

function euler_koszul_ranks(N::RelativeFaceModule)
    e = nforms(N)
    out = zeros(Int, e + 1)
    for ((p, D), v) in koszul_dimensions(N)
        out[p+1] += v
    end
    return out
end

function image_rank_direct(N::RelativeFaceModule, p::Integer, s::Integer, t::Integer, D::Integer)
    _check_interval(N, s, t)
    (p < 0 || D < 0 || p > D || s < 0) && return 0
    data = _koszul_degree(N, D)
    p + 1 > length(data.basis) && return 0
    srcs = _select(data, p, -1, s)
    isempty(srcs) && return 0
    srct = _select(data, p, -1, t)
    Z = p == 0 ? begin
        I = zeros(QQ, length(srcs), length(srcs))
        for i in eachindex(srcs)
            I[i, i] = 1
        end
        I
    end : nullspace_qq(data.differential[p][_select(data, p - 1, -1, s), srcs])
    position = Dict(k => i for (i, k) in enumerate(srct))
    Zt = zeros(QQ, length(srct), size(Z, 2))
    for (i, k) in enumerate(srcs)
        Zt[position[k], :] = Z[i, :]
    end
    B = p + 2 > length(data.basis) ? zeros(QQ, length(srct), 0) :
        data.differential[p+1][srct, _select(data, p + 1, -1, t)]
    return rank_qq(hcat(Zt, B)) - rank_qq(B)
end
