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

coefficient_modules(G::GKZSystem) = [(g.lattice, g.weight, g.cardinality, deepcopy(g.coefficient_space)) for g in _all_leading_groups(G)]

function _local_support(V::Vector{Int}, a::Vector{Int})
    return [V[k] for k in eachindex(a) if a[k] > 0]
end

function _image_echelon(images, selected)
    E = SparseEchelon()
    for k in eachindex(images)
        selected(k) && add_sparse!(E, copy(images[k]))
    end
    return E
end

_quotient_dimension(images, r::Int, selected) = r - length(_image_echelon(images, selected))

function _leading_kernel(B::_ModuleBasis, V::Vector{Int}, n::Int, groups::Vector{Vector{Vector{Int}}}, weights::Vector{QQ})
    B.table === nothing || return _leading_kernel_table(B.table, V, n, groups, weights)
    u = length(groups)
    degrees = B.degrees
    position = Dict(v => k for (k, v) in enumerate(V))
    nv = length(V)
    local_(I) = sort([position[i] - 1 for i in I])
    lgroups = [[local_(I) for I in g] for g in groups]
    exponent(I) = (a = zeros(Int, nv); a[I .+ 1] .= 1; a)
    dims = [zeros(Int, length(degrees)) for _ in 1:u]
    joints = [NTuple{3,Int}[] for _ in 1:u]
    realized = [Set{Vector{Int}}() for _ in 1:u]
    spaces = [[Vector{Int}[] for _ in degrees] for _ in 1:u]
    previous = [Dict{Int,QQ}[] for _ in 0:u]
    picked = [Tuple{Vector{Int},Dict{Int,QQ}}[] for _ in 1:u]
    for (Dp, deg) in enumerate(degrees)
        D = Dp - 1
        r = length(deg.chosen)
        stages = [Dict{Int,QQ}[] for _ in 0:u]
        if r > 0
            E = SparseEchelon()
            for i in 1:u
                length(E) == r && break
                for I in lgroups[i]
                    length(I) == D || continue
                    v = copy(_monomial_coordinates(B, exponent(I)))
                    add_sparse!(E, copy(v)) && push!(stages[i+1], v)
                end
                for x in previous[i+1], j in 1:nv
                    v = _shift(B, j, x, D - 1)
                    isempty(v) && continue
                    add_sparse!(E, copy(v)) && push!(stages[i+1], v)
                end
            end
        end
        previous = stages
        current = [Tuple{Vector{Int},Dict{Int,QQ}}[] for _ in 1:u]
        if r == 0
            picked = current
            continue
        end
        H = zeros(Int, u + 1, D + 2)
        for j in 0:D+1
            F = SparseEchelon()
            for t in 1:r
                deg.births[t] <= j - 1 && add_unit!(F, t)
            end
            H[1, j+1] = r - length(F)
            for i in 1:u
                for v in stages[i+1]
                    add_sparse!(F, copy(v))
                end
                H[i+1, j+1] = r - length(F)
            end
        end
        H[u+1, 1] == 0 || error("GKZSeries internal error: the feasible minimal supports do not generate M in degree $D")
        prefix(a) = (F = SparseEchelon(); for i in 1:a, v in stages[i+1]; add_sparse!(F, copy(v)); end; F)
        for a in 1:u
            dims[a][Dp] = H[a, 1] - H[a+1, 1]
            for b in 1:D+1
                mab = H[a, b] - H[a+1, b] - H[a, b+1] + H[a+1, b+1]
                mab < 0 && error("GKZSeries internal error: negative joint multiplicity")
                mab > 0 && push!(joints[a], (D - length(groups[a][1]), D - b + 1, mab))
            end
            if dims[a][Dp] > 0
                F = prefix(a - 1)
                for (mono, x) in _space_candidates(B, D, lgroups[a], picked[a])
                    add_sparse!(F, copy(x)) || continue
                    push!(current[a], (mono, x))
                    g = zeros(Int, n)
                    for (i, j) in enumerate(V)
                        g[j + 1] = mono[i]
                    end
                    push!(spaces[a][Dp], g)
                end
            end
            length(spaces[a][Dp]) == dims[a][Dp] || error("GKZSeries internal error: the basis of a leading coefficient space has the wrong size")
            D == length(groups[a][1]) || continue
            wa = weights[a]
            lowest = something(findfirst(b -> weights[b] >= wa, 1:a), a)
            all(b -> (weights[b] < wa) == (b < lowest), 1:a-1) || error("GKZSeries internal error: the leading groups are not sorted by weight")
            F = prefix(lowest - 1)
            below = r - length(F)
            for (I, J) in zip(groups[a], lgroups[a])
                G = SparseEchelon(Dict(k => copy(v) for (k, v) in F.rows))
                add_sparse!(G, copy(_monomial_coordinates(B, exponent(J))))
                r - length(G) < below && push!(realized[a], I)
            end
        end
        picked = current
    end
    return dims, joints, realized, spaces
end

function _leading_kernel_table(degrees::Vector{_DegreeData}, V::Vector{Int}, n::Int, groups::Vector{Vector{Vector{Int}}}, weights::Vector{QQ})
    u = length(groups)
    dims = [zeros(Int, length(degrees)) for _ in 1:u]
    joints = [NTuple{3,Int}[] for _ in 1:u]
    realized = [Set{Vector{Int}}() for _ in 1:u]
    spaces = [[Vector{Int}[] for _ in degrees] for _ in 1:u]
    for (Dp, deg) in enumerate(degrees)
        isempty(deg.chosen) && continue
        D = Dp - 1
        sup = [_local_support(V, a) for a in deg.monomials]
        r = length(deg.chosen)
        images = [Dict{Int,QQ}(t => f[a] for (t, f) in enumerate(deg.functionals) if haskey(f, a)) for a in deg.monomials]
        inside(k, i) = any(I -> issubset(I, sup[k]), (I for a in 1:i for I in groups[a]))
        hstar(i, j) = _quotient_dimension(images, r, k -> inside(k, i) || deg.births[k] <= j - 1)
        H = [hstar(i, j) for i in 0:u, j in 0:D+1]
        H[u+1, 1] == 0 || error("GKZSeries internal error: the feasible minimal supports do not generate M in degree $D")
        for a in 1:u
            dims[a][Dp] = H[a, 1] - H[a+1, 1]
            for b in 1:D+1
                mab = H[a, b] - H[a+1, b] - H[a, b+1] + H[a+1, b+1]
                mab < 0 && error("GKZSeries internal error: negative joint multiplicity")
                mab > 0 && push!(joints[a], (D - length(groups[a][1]), D - b + 1, mab))
            end
            E = _image_echelon(images, k -> inside(k, a - 1))
            for k in sort(collect(eachindex(images)), by = k -> (deg.births[k], deg.monomials[k]))
                any(I -> issubset(I, sup[k]), groups[a]) || continue
                _BUILD_COUNTS[:scanned_monomials] += 1
                add_sparse!(E, copy(images[k])) || continue
                g = zeros(Int, n)
                for (i, j) in enumerate(V)
                    g[j + 1] = deg.monomials[k][i]
                end
                push!(spaces[a][Dp], g)
            end
            length(spaces[a][Dp]) == dims[a][Dp] || error("GKZSeries internal error: the basis of a leading coefficient space has the wrong size")
            D == length(groups[a][1]) || continue
            wa = weights[a]
            lower(k) = any(I -> issubset(I, sup[k]), (I for b in 1:a-1 if weights[b] < wa for I in groups[b]))
            below = _quotient_dimension(images, r, lower)
            for I in groups[a]
                after = _quotient_dimension(images, r, k -> lower(k) || issubset(I, sup[k]))
                after < below && push!(realized[a], I)
            end
        end
    end
    return dims, joints, realized, spaces
end

function _leading_groups(G::GKZSystem, L::LatticeSeriesData)
    weights = QQ[L.omega[g[1]] for g in L.groups]
    dims, joints, realized, spaces = _leading_kernel(L.basis, L.V, length(L.lambda), L.groups, weights)
    out = LeadingGroup[]
    for a in eachindex(L.groups)
        I0 = L.groups[a][1]
        rs = sort(collect(realized[a]))
        exps = sort(unique(vcat([L.minimal_points[I] for I in rs]...)))
        push!(out, LeadingGroup(L.lattice, L.omega[I0], length(I0), L.groups[a], rs, exps, dims[a], spaces[a], joints[a]))
    end
    return out
end

leading_groups(G::GKZSystem) = deepcopy(_all_leading_groups(G))

function _all_leading_groups(G::GKZSystem)
    return get!(G.cache, :leading_groups) do
        vcat(LeadingGroup[], [_leading_groups(G, L) for L in series_data(G)]...)
    end::Vector{LeadingGroup}
end

struct _FakePoints
    lattice::Int
    lambda::Vector{QQ}
    points::Vector{Vector{QQ}}
end

struct _FakeLeading
    lattice::Int
    weights::Vector{QQ}
    groups::Vector{Vector{Vector{Int}}}
    points::Vector{Vector{Vector{QQ}}}
    realized::Vector{Vector{Vector{Int}}}
    exponents::Vector{Vector{Vector{QQ}}}
    dimensions::Vector{Vector{Int}}
    spaces::Vector{Vector{Vector{Vector{Int}}}}
    joint::Vector{Vector{NTuple{3,Int}}}
end

function _fake_points(G::GKZSystem)
    return get!(G.cache, :fake_points) do
        G.consistent || return _FakePoints[]
        index = Dict(L.label => li for (li, L) in enumerate(G.lattices))
        found = [Vector{QQ}[] for _ in G.lattices]
        for v in _fake_exponents(G)
            li = get(index, _frac.(v), nothing)
            li === nothing && error("GKZSeries internal error: a fake exponent lies in no exponent lattice")
            L = G.lattices[li]
            I = _negative_support(v)
            local_ = [searchsortedfirst(L.V, j) - 1 for j in I]
            local_ in L.module_.faceset || continue
            push!(found[li], v)
        end
        out = _FakePoints[]
        for (li, E) in enumerate(found)
            isempty(E) && error("GKZSeries internal error: no fake exponent has a good negative support in lattice $(li - 1)")
            weight(v) = sum(G.w .* v)
            best = minimum(weight, E)
            push!(out, _FakePoints(li - 1, minimum(v for v in E if weight(v) == best), sort(E)))
        end
        out
    end::Vector{_FakePoints}
end

function _fake_lattice_leading(G::GKZSystem, F::_FakePoints)
    L = G.lattices[F.lattice+1]
    key(v) = (sum(G.w .* v), length(_negative_support(v)))
    ordered = sort(F.points, by=v -> (key(v), v))
    weights = QQ[]
    groups = Vector{Vector{Vector{Int}}}()
    points = Vector{Vector{Vector{QQ}}}()
    for v in ordered
        if isempty(weights) || (weights[end], length(groups[end][1])) != key(v)
            push!(weights, key(v)[1])
            push!(groups, Vector{Int}[])
            push!(points, Vector{QQ}[])
        end
        I = _negative_support(v)
        I in groups[end] || push!(groups[end], I)
        push!(points[end], v)
    end
    for g in groups
        sort!(g)
    end
    dims, joints, realized, spaces = _leading_kernel(_lattice_degrees(G, F.lattice + 1), L.V, length(G.w), groups, weights)
    rs = [sort(collect(x)) for x in realized]
    exps = [sort([v for v in points[a] if _negative_support(v) in rs[a]]) for a in eachindex(groups)]
    return _FakeLeading(F.lattice, weights, groups, points, rs, exps, dims, spaces, joints)
end

function _fake_leading(G::GKZSystem)
    return get!(G.cache, :fake_leading) do
        [_fake_lattice_leading(G, F) for F in _fake_points(G)]
    end::Vector{_FakeLeading}
end

function actual_exponents(G::GKZSystem)
    out = Tuple{Int,Vector{QQ}}[]
    for F in _fake_leading(G), E in F.exponents, v in E
        push!(out, (F.lattice, copy(v)))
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
    p = zeros(Int, system_rank(G) + 1)
    for F in _fake_leading(G), joint in F.joint, (lead, _, c) in joint
        _pad_add!(p, lead, c)
    end
    return p
end

function joint_logarithmic_profile(G::GKZSystem)
    size_ = system_rank(G) + 1
    J = zeros(Int, size_, size_)
    for F in _fake_leading(G), joint in F.joint, (lead, full, c) in joint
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

function _squarefree(G::GKZSystem)
    squarefree = all(g -> all(<=(1), g), G.initial_monomials)
    unimodular = all(x -> x[2] == 1, G.indices)
    squarefree == unimodular || error("GKZSeries internal error: the initial ideal is squarefree but the triangulation is not unimodular, or the converse")
    return squarefree
end

standard_pairs(G::GKZSystem) = [(copy(a), copy(sigma)) for (a, sigma) in _standard_pairs(G)]

function _standard_pairs(G::GKZSystem)
    return get!(G.cache, :standard_pairs) do
        if _squarefree(G)
            n = length(G.w)
            [(zeros(Int, n), copy(sigma)) for sigma in sort(G.facets)]
        else
            _standard_pairs_box(G)
        end
    end::Vector{Tuple{Vector{Int},Vector{Int}}}
end

function _standard_pairs_box(G::GKZSystem)
    _BUILD_COUNTS[:standard_pair_boxes] += 1
    gens = G.initial_monomials
    n = length(G.w)
    isempty(gens) && return [(zeros(Int, n), collect(0:n-1))]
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
    return sort!(out, by=p -> (length(p[2]), p[2], p[1]))
end

_fake_exponents(G::GKZSystem) = get!(() -> _fake_from_pairs(G, _standard_pairs(G)), G.cache, :fake_exponents)::Vector{Vector{QQ}}

fake_exponents(G::GKZSystem) = [copy(v) for v in _fake_exponents(G)]

_fake_from_box(G::GKZSystem) = _fake_from_pairs(G, _standard_pairs_box(G))

function _fake_from_pairs(G::GKZSystem, pairs::Vector{Tuple{Vector{Int},Vector{Int}}})
    G.consistent || return Vector{QQ}[]
    full = Matrix{QQ}(G.A)
    A = Matrix{QQ}(G.A[G.rows, :])
    beta = G.beta[G.rows]
    out = Vector{QQ}[]
    for (a, sigma) in pairs
        rhs = beta .- A * QQ.(a)
        cols = sigma .+ 1
        As = A[:, cols]
        rank_qq(hcat(As, reshape(rhs, :, 1))) == rank_qq(As) || continue
        v = QQ.(a)
        if !isempty(sigma)
            gram = Matrix(transpose(As) * As)
            v[cols] = _solve_qq(gram, Vector(transpose(As) * rhs))
        end
        full * v == G.beta || error("GKZSeries internal error: a fake exponent does not satisfy the Euler equations")
        push!(out, v)
    end
    return sort(unique(out))
end

function unrealized_fake_exponents(G::GKZSystem)
    actual = Set(v for F in _fake_leading(G) for E in F.exponents for v in E)
    return [copy(v) for v in _fake_exponents(G) if !(v in actual)]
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
    G.consistent || return push!(out, [(zeros(Int, n), one(QQ))])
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
