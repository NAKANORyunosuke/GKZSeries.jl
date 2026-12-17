struct LeadingGroup
    lattice::Int
    weight::QQ
    cardinality::Int
    supports::Vector{Vector{Int}}
    realized_supports::Vector{Vector{Int}}
    exponents::Vector{Vector{QQ}}
    dimensions::Vector{Int}
    coefficient_space::Vector{Vector{Vector{Int}}}
    joint::Vector{NTuple{3,Int}}
end

coefficient_modules(G::GKZSystem) = [(g.lattice, g.weight, g.cardinality, g.coefficient_space) for g in leading_groups(G)]

function _local_support(L::LatticeSeriesData, a::Vector{Int})
    return [L.V[k] for k in eachindex(a) if a[k] > 0]
end

function _theta_echelon(thetas, m::Int, selected)
    E = SparseEchelon()
    for k in 1:m
        selected(k) && add_unit!(E, k)
    end
    for col in thetas
        add_sparse!(E, copy(col))
    end
    return E
end

_quotient_dimension(thetas, m::Int, selected) = m - length(_theta_echelon(thetas, m, selected))

function _leading_groups(G::GKZSystem, L::LatticeSeriesData)
    u = length(L.groups)
    dims = [zeros(Int, length(L.degrees)) for _ in 1:u]
    joints = [NTuple{3,Int}[] for _ in 1:u]
    realized = [Set{Vector{Int}}() for _ in 1:u]
    spaces = [[Vector{Int}[] for _ in L.degrees] for _ in 1:u]
    for (Dp, deg) in enumerate(L.degrees)
        D = Dp - 1
        sup = [_local_support(L, a) for a in deg.monomials]
        m = length(deg.monomials)
        thetas = [sparse_vector(col) for col in deg.theta]
        inside(k, i) = any(I -> issubset(I, sup[k]), (I for a in 1:i for I in L.groups[a]))
        hstar(i, j) = _quotient_dimension(thetas, m, k -> inside(k, i) || deg.births[k] <= j - 1)
        H = [hstar(i, j) for i in 0:u, j in 0:D+1]
        H[u+1, 1] == 0 || error("GKZSeries internal error: the feasible minimal supports do not generate M in degree $D")
        for a in 1:u
            dims[a][Dp] = H[a, 1] - H[a+1, 1]
            for b in 1:D+1
                mab = H[a, b] - H[a+1, b] - H[a, b+1] + H[a+1, b+1]
                mab < 0 && error("GKZSeries internal error: negative joint multiplicity")
                mab > 0 && push!(joints[a], (D - length(L.groups[a][1]), D - b + 1, mab))
            end
            E = _theta_echelon(thetas, m, k -> inside(k, a - 1))
            for k in sort(collect(1:m), by = k -> (deg.births[k], deg.monomials[k]))
                any(I -> issubset(I, sup[k]), L.groups[a]) || continue
                add_unit!(E, k) || continue
                g = zeros(Int, length(L.lambda))
                for (i, j) in enumerate(L.V)
                    g[j + 1] = deg.monomials[k][i]
                end
                push!(spaces[a][Dp], g)
            end
            length(spaces[a][Dp]) == dims[a][Dp] || error("GKZSeries internal error: the basis of a leading coefficient space has the wrong size")
            wa = L.omega[L.groups[a][1]]
            lower(k) = any(I -> issubset(I, sup[k]), (I for b in 1:a-1 if L.omega[L.groups[b][1]] < wa for I in L.groups[b]))
            below = _quotient_dimension(thetas, m, lower)
            for I in L.groups[a]
                after = _quotient_dimension(thetas, m, k -> lower(k) || issubset(I, sup[k]))
                after < below && push!(realized[a], I)
            end
        end
    end
    out = LeadingGroup[]
    for a in 1:u
        I0 = L.groups[a][1]
        rs = sort(collect(realized[a]))
        exps = sort(unique(vcat([L.minimal_points[I] for I in rs]...)))
        push!(out, LeadingGroup(L.lattice, L.omega[I0], length(I0), L.groups[a], rs, exps, dims[a], spaces[a], joints[a]))
    end
    return out
end

function leading_groups(G::GKZSystem)
    return get!(G.cache, :leading_groups) do
        vcat(LeadingGroup[], [_leading_groups(G, L) for L in series_data(G)]...)
    end::Vector{LeadingGroup}
end

function actual_exponents(G::GKZSystem)
    out = Tuple{Int,Vector{QQ}}[]
    for g in leading_groups(G), v in g.exponents
        push!(out, (g.lattice, v))
    end
    return sort(unique(out))
end

function _pad_add!(p::Vector{Int}, k::Int, c::Int)
    while length(p) < k + 1
        push!(p, 0)
    end
    p[k+1] += c
    return p
end

function leading_logarithmic_profile(G::GKZSystem)
    p = zeros(Int, length(logarithmic_profile(G)))
    for g in leading_groups(G), (lead, _, c) in g.joint
        _pad_add!(p, lead, c)
    end
    return p
end

function joint_logarithmic_profile(G::GKZSystem)
    size_ = length(logarithmic_profile(G))
    J = zeros(Int, size_, size_)
    for g in leading_groups(G), (lead, full, c) in g.joint
        J[lead+1, full+1] += c
    end
    return J
end

function _faces_of(facets::Vector{Vector{Int}})
    faces = Set{Vector{Int}}()
    for sigma in facets, k in 0:length(sigma), F in _subsets(sigma, k)
        push!(faces, F)
    end
    return sort(collect(faces), by=F -> (length(F), F))
end

function _admissible(gens::Vector{Vector{Int}}, a::Vector{Int}, sigma::Vector{Int})
    for g in gens
        all(j -> (j - 1) in sigma || g[j] <= a[j], eachindex(g)) && return false
    end
    return true
end

function standard_pairs(G::GKZSystem)
    return get!(G.cache, :standard_pairs) do
        gens = G.initial_monomials
        n = length(G.w)
        if isempty(gens)
            [(zeros(Int, n), collect(0:n-1))]
        else
            top = [maximum(g[j] for g in gens) for j in 1:n]
            out = Tuple{Vector{Int},Vector{Int}}[]
            for sigma in _faces_of(G.facets)
                rest = [j for j in 0:n-1 if !(j in sigma)]
                any(j -> top[j+1] == 0, rest) && continue
                ranges = [0:top[j+1]-1 for j in rest]
                for t in Iterators.product(ranges...)
                    a = zeros(Int, n)
                    for (k, j) in enumerate(rest)
                        a[j+1] = t[k]
                    end
                    _admissible(gens, a, sigma) || continue
                    maximal = true
                    for j in rest
                        b = copy(a)
                        b[j+1] = 0
                        if _admissible(gens, b, sort(vcat(sigma, j)))
                            maximal = false
                            break
                        end
                    end
                    maximal && push!(out, (a, sigma))
                end
            end
            sort!(out, by=p -> (length(p[2]), p[2], p[1]))
        end
    end::Vector{Tuple{Vector{Int},Vector{Int}}}
end

function fake_exponents(G::GKZSystem)
    return get!(G.cache, :fake_exponents) do
        A = Matrix{QQ}(G.A[G.rows, :])
        beta = G.beta[G.rows]
        out = Vector{QQ}[]
        for (a, sigma) in standard_pairs(G)
            rhs = beta .- A * QQ.(a)
            cols = sigma .+ 1
            As = A[:, cols]
            rank_qq(hcat(As, reshape(rhs, :, 1))) == rank_qq(As) || continue
            v = QQ.(a)
            if !isempty(sigma)
                gram = Matrix(transpose(As) * As)
                v[cols] = _solve_qq(gram, Vector(transpose(As) * rhs))
            end
            A * v == beta || error("GKZSeries internal error: a fake exponent does not satisfy the Euler equations")
            push!(out, v)
        end
        sort(unique(out))
    end::Vector{Vector{QQ}}
end

function unrealized_fake_exponents(G::GKZSystem)
    actual = Set(v for (_, v) in actual_exponents(G))
    return [v for v in fake_exponents(G) if !(v in actual)]
end

function _sorted_terms(p::_Poly)
    terms = [(e, c) for (e, c) in p]
    sort!(terms, lt=(x, y) -> _degrevlex_less(y[1], x[1]))
    return terms
end

function fake_indicial_ideal(G::GKZSystem)
    n = length(G.w)
    unit(j) = [k == j ? 1 : 0 for k in 1:n]
    out = Vector{Vector{Tuple{Vector{Int},QQ}}}()
    for i in G.rows
        p = _Poly()
        for j in 1:n
            _padd!(p, unit(j), QQ(G.A[i, j]))
        end
        _padd!(p, zeros(Int, n), -G.beta[i])
        push!(out, _sorted_terms(p))
    end
    for u in G.initial_monomials
        p = _pconst(1, n)
        for j in 1:n, k in 0:u[j]-1
            q = _padd!(_padd!(_Poly(), unit(j), one(QQ)), zeros(Int, n), QQ(-k))
            p = _pmul(p, q, sum(u))
        end
        push!(out, _sorted_terms(p))
    end
    return out
end
