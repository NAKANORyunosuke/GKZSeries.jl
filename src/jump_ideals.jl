function _exponents(n::Int, D::Int)
    D < 0 && return Vector{Vector{Int}}()
    n == 0 && return D == 0 ? [Int[]] : Vector{Vector{Int}}()
    out = Vector{Vector{Int}}()
    for k in D:-1:0
        for rest in _exponents(n - 1, D - k)
            push!(out, vcat(k, rest))
        end
    end
    return out
end

struct _TildeModule
    A::Matrix{QQ}
    good::Set{Vector{Int}}
    V::Vector{Int}
    bases::Dict{Int,Vector{Vector{Int}}}
    index::Dict{Int,Dict{Vector{Int},Int}}
end

function _TildeModule(A::Matrix{QQ}, L::ExponentLattice)
    return _TildeModule(A, Set(L.good_faces), L.V, Dict{Int,Vector{Vector{Int}}}(), Dict{Int,Dict{Vector{Int},Int}}())
end

function _tilde_basis(T::_TildeModule, D::Int)
    haskey(T.bases, D) && return T.bases[D]
    n = size(T.A, 2)
    basis = [a for a in _exponents(n, D) if [v for v in T.V if a[v+1] > 0] in T.good]
    T.bases[D] = basis
    T.index[D] = Dict(a => k for (k, a) in enumerate(basis))
    return basis
end

_tilde_dim(T::_TildeModule, D::Int) = length(_tilde_basis(T, D))

function _tilde_mult(T::_TildeModule, i::Int, x::Vector{QQ}, D::Int)
    src = _tilde_basis(T, D)
    _tilde_basis(T, D + 1)
    idx = T.index[D+1]
    y = zeros(QQ, length(T.bases[D+1]))
    for (k, a) in enumerate(src)
        iszero(x[k]) && continue
        for j in axes(T.A, 2)
            c = T.A[i, j]
            iszero(c) && continue
            b = copy(a)
            b[j] += 1
            pos = get(idx, b, 0)
            pos == 0 && continue
            y[pos] += c * x[k]
        end
    end
    return y
end

struct _FreeModule
    d::Int
    degrees::Vector{Int}
    bases::Dict{Int,Vector{Tuple{Int,Vector{Int}}}}
    index::Dict{Int,Dict{Tuple{Int,Vector{Int}},Int}}
end

_FreeModule(d::Int, degrees::Vector{Int}) = _FreeModule(d, degrees, Dict{Int,Vector{Tuple{Int,Vector{Int}}}}(), Dict{Int,Dict{Tuple{Int,Vector{Int}},Int}}())

function _free_basis(F::_FreeModule, D::Int)
    haskey(F.bases, D) && return F.bases[D]
    basis = Tuple{Int,Vector{Int}}[]
    for (j, g) in enumerate(F.degrees)
        for mu in _exponents(F.d, D - g)
            push!(basis, (j, mu))
        end
    end
    F.bases[D] = basis
    F.index[D] = Dict(b => k for (k, b) in enumerate(basis))
    return basis
end

_free_dim(F::_FreeModule, D::Int) = length(_free_basis(F, D))

function _free_mult(F::_FreeModule, i::Int, x::Vector{QQ}, D::Int)
    src = _free_basis(F, D)
    _free_basis(F, D + 1)
    idx = F.index[D+1]
    y = zeros(QQ, length(F.bases[D+1]))
    for (k, (j, mu)) in enumerate(src)
        iszero(x[k]) && continue
        nu = copy(mu)
        nu[i] += 1
        y[idx[(j, nu)]] += x[k]
    end
    return y
end

_dim(T::_TildeModule, D) = _tilde_dim(T, D)
_dim(F::_FreeModule, D) = _free_dim(F, D)
_mult(T::_TildeModule, i, x, D) = _tilde_mult(T, i, x, D)
_mult(F::_FreeModule, i, x, D) = _free_mult(F, i, x, D)

function _map_columns(F::_FreeModule, images::Vector{Vector{QQ}}, target, D::Int, cache::Dict)
    haskey(cache, D) && return cache[D]
    cols = Vector{Vector{QQ}}()
    for (j, mu) in _free_basis(F, D)
        if all(iszero, mu)
            push!(cols, images[j])
        else
            i = findfirst(!iszero, mu)
            nu = copy(mu)
            nu[i] -= 1
            prev = _map_columns(F, images, target, D - 1, cache)
            _free_basis(F, D - 1)
            pos = F.index[D-1][(j, nu)]
            push!(cols, _mult(target, i, prev[pos], D - 1))
        end
    end
    cache[D] = cols
    return cols
end

function _columns_matrix(cols::Vector{Vector{QQ}}, rows::Int)
    M = zeros(QQ, rows, length(cols))
    for (k, c) in enumerate(cols)
        M[:, k] .= c
    end
    return M
end

function _new_generators(kernel::Dict{Int,Matrix{QQ}}, module_, d::Int, D::Int)
    K = kernel[D]
    out = Vector{Vector{QQ}}()
    size(K, 2) == 0 && return out
    rows = size(K, 1)
    E = SparseEchelon()
    if haskey(kernel, D - 1)
        for c in eachcol(kernel[D-1]), i in 1:d
            add_sparse!(E, sparse_vector(_mult(module_, i, collect(c), D - 1)))
            length(E) == rows && return out
        end
    end
    for c in eachcol(K)
        length(E) == rows && break
        v = collect(c)
        add_sparse!(E, sparse_vector(v)) && push!(out, v)
    end
    return out
end

function _lattice_resolution(A::Matrix{QQ}, L::ExponentLattice)
    d = size(A, 1)
    e = nforms(L.module_)
    T = _TildeModule(A, L)
    whole = Dict(D => Matrix{QQ}(I_qq(_tilde_dim(T, D))) for D in 0:e)
    gens = Vector{Tuple{Int,Vector{QQ}}}()
    for D in 0:e
        for v in _new_generators(whole, T, d, D)
            push!(gens, (D, v))
        end
    end
    steps = Vector{Tuple{_FreeModule,Vector{Vector{QQ}},Any}}()
    target = T
    while !isempty(gens) && length(steps) <= d
        F = _FreeModule(d, [g for (g, _) in gens])
        images = [v for (_, v) in gens]
        push!(steps, (F, images, target))
        if length(steps) == 1 && length(images) == L.simplex_count
            gens = Vector{Tuple{Int,Vector{QQ}}}()
            break
        end
        cache = Dict{Int,Vector{Vector{QQ}}}()
        kernel = Dict{Int,Matrix{QQ}}()
        for D in 0:e
            cols = _map_columns(F, images, target, D, cache)
            M = _columns_matrix(cols, _dim(target, D))
            kernel[D] = isempty(cols) ? zeros(QQ, 0, 0) : nullspace_qq(M)
        end
        gens = Vector{Tuple{Int,Vector{QQ}}}()
        for D in 0:e
            for v in _new_generators(kernel, F, d, D)
                push!(gens, (D, v))
            end
        end
        target = F
    end
    isempty(gens) || error("GKZSeries internal check failed: the resolution does not stop after d steps")
    return steps
end

I_qq(n::Int) = [QQ(i == j) for i in 1:n, j in 1:n]

struct JumpIdeals
    variables::Vector{Int}
    betti::Vector{Tuple{Int,Int,Int}}
    generic_ranks::Vector{Int}
    differentials::Vector{Matrix}
    I::Dict{Tuple{Int,Int},Vector{Vector{Tuple{Vector{Int},QQ}}}}
    J::Dict{Tuple{Int,Int},Vector{Vector{Tuple{Vector{Int},QQ}}}}
end

function _degrevlex_less(a::Vector{Int}, b::Vector{Int})
    sum(a) != sum(b) && return sum(a) < sum(b)
    for k in length(a):-1:1
        a[k] != b[k] && return a[k] > b[k]
    end
    return false
end

function _canonical_terms(f)
    terms = [(Int.(collect(e)), QQ(c)) for (e, c) in zip(AbstractAlgebra.exponent_vectors(f), AbstractAlgebra.coefficients(f))]
    sort!(terms, lt=(x, y) -> _degrevlex_less(y[1], x[1]))
    lead = terms[1][2]
    return [(e, c / lead) for (e, c) in terms]
end

function _minors(M::Matrix, k::Int, R)
    k <= 0 && return [one(R)]
    rows = [i for i in axes(M, 1) if any(!iszero, M[i, :])]
    cols = [j for j in axes(M, 2) if any(!iszero, M[:, j])]
    (k > length(rows) || k > length(cols)) && return typeof(one(R))[]
    out = typeof(one(R))[]
    for r in _subsets(rows, k), c in _subsets(cols, k)
        m = AbstractAlgebra.det(AbstractAlgebra.matrix(R, M[r, c]))
        iszero(m) || push!(out, m)
    end
    return out
end

function _ideal_basis(gens, d::Int)
    isempty(gens) && return Vector{Vector{Tuple{Vector{Int},QQ}}}()
    any(g -> AbstractAlgebra.is_constant(g), gens) && return [[(zeros(Int, d), one(QQ))]]
    R = AbstractAlgebra.parent(gens[1])
    y = AbstractAlgebra.gens(R)
    G = Groebner.groebner(gens; ordering=Groebner.DegRevLex(y...))
    basis = [_canonical_terms(g) for g in G if !iszero(g)]
    sort!(basis, lt=(x, z) -> _degrevlex_less(x[1][1], z[1][1]))
    return basis
end

jump_ideals(G::GKZSystem) = deepcopy(_jump_ideals(G))

function _jump_ideals(G::GKZSystem)
    haskey(G.cache, :jump_ideals) && return G.cache[:jump_ideals]
    is_consistent(G) || throw(GKZInputError("the Euler equations are inconsistent: there are no exponent lattices"))
    A = _reduced_matrix(G)
    d = system_rank(G)
    R, y = AbstractAlgebra.polynomial_ring(AbstractAlgebra.QQ, ["y$i" for i in 1:d])
    blocks = Vector{Vector{Matrix}}()
    degrees = [Int[] for _ in 0:d]
    resolutions = []
    for L in G.lattices
        steps = _lattice_resolution(A, L)
        push!(resolutions, steps)
        kos = koszul_dimensions(L.module_)
        for (p, (F, _, _)) in enumerate(steps)
            for D in unique(F.degrees)
                count(==(D), F.degrees) == get(kos, (p - 1, D), 0) ||
                    error("GKZSeries internal check failed: the resolution has $(count(==(D), F.degrees)) generators in homological degree $(p-1) and degree $D, but H_$(p-1) has dimension $(get(kos, (p - 1, D), 0))")
            end
        end
        sum(values(kos); init=0) == sum(length(F.degrees) for (F, _, _) in steps; init=0) ||
            error("GKZSeries internal check failed: the resolution misses Koszul homology")
        mats = Matrix[]
        for p in 2:length(steps)
            F, images, target = steps[p]
            M = fill(zero(R), length(target.degrees), length(F.degrees))
            for (j, v) in enumerate(images)
                for (k, (row, mu)) in enumerate(_free_basis(target, F.degrees[j]))
                    iszero(v[k]) && continue
                    M[row, j] += v[k] * prod(y[i]^mu[i] for i in 1:d; init=one(R))
                end
            end
            push!(mats, M)
        end
        push!(blocks, mats)
        for (p, (F, _, _)) in enumerate(steps)
            append!(degrees[p], F.degrees)
        end
    end
    r = [length(x) for x in degrees]
    r == euler_koszul_ranks(G) || error("GKZSeries internal check failed: the ranks of the resolution differ from the Euler-Koszul ranks")
    counts = [[p + 1 <= length(s) ? length(s[p+1][1].degrees) : 0 for p in 0:d] for s in resolutions]
    diffs = Matrix[]
    for p in 1:d
        M = fill(zero(R), r[p], r[p+1])
        roff = 0
        coff = 0
        for (li, mats) in enumerate(blocks)
            if p <= length(mats)
                X = mats[p]
                M[roff+1:roff+size(X, 1), coff+1:coff+size(X, 2)] .= X
            end
            roff += counts[li][p]
            coff += counts[li][p+1]
        end
        push!(diffs, M)
    end
    vol = Int(G.volume)
    rho = Int[]
    prev = 0
    for p in 0:d
        x = p == 0 ? r[1] - vol : r[p+1] - prev
        x < 0 && error("GKZSeries internal check failed: negative generic rank")
        push!(rho, x)
        prev = x
    end
    rho[end] == 0 || error("GKZSeries internal check failed: the last generic rank is not zero")
    Is = Dict{Tuple{Int,Int},Vector{Vector{Tuple{Vector{Int},QQ}}}}()
    Js = Dict{Tuple{Int,Int},Vector{Vector{Tuple{Vector{Int},QQ}}}}()
    zeroR = zero(R)
    for p in 0:d
        next = p < d ? diffs[p+1] : fill(zeroR, r[p+1], 0)
        for j in 1:rho[p+1]
            Is[(p, j)] = _ideal_basis(_minors(next, rho[p+1] - j + 1, R), d)
        end
        prevM = p >= 1 ? diffs[p] : fill(zeroR, 0, r[1])
        both = fill(zeroR, size(next, 1) + size(prevM, 1), size(next, 2) + size(prevM, 2))
        both[1:size(next, 1), 1:size(next, 2)] .= next
        both[size(next, 1)+1:end, size(next, 2)+1:end] .= prevM
        for k in 1:r[p+1]
            Js[(p, k)] = _ideal_basis(_minors(both, r[p+1] - k + 1, R), d)
        end
    end
    betti = Tuple{Int,Int,Int}[]
    for p in 0:d, D in sort!(unique(degrees[p+1]))
        push!(betti, (p, D, count(==(D), degrees[p+1])))
    end
    result = JumpIdeals(copy(G.rows) .- 1, betti, rho, diffs, Is, Js)
    G.cache[:jump_ideals] = result
    return result
end
