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

function _weight_rows(w::Vector{QQ})
    n = length(w)
    shifted = w .- minimum(w)
    scale = lcm(denominator.(shifted)...)
    ints = numerator.(shifted .* scale)
    all(x -> x <= typemax(Int) ÷ 4, ints) || throw(GKZUnsupportedError("the weight vector is too large for the monomial order"))
    rows = [Int.(ints), ones(Int, n)]
    for j in n:-1:2
        r = zeros(Int, n)
        r[j] = -1
        push!(rows, r)
    end
    return rows
end

function _toric_groebner(A::Matrix{BigInt}, w::Vector{QQ})
    d, n = size(A)
    kernel = kernel_basis_zz(A)
    isempty(kernel) && return (Vector{Vector{Int}}(), Vector{Tuple{Vector{Int},Vector{Int}}}())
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
    G = Groebner.groebner(images; ordering=Groebner.MatrixOrdering(y, _weight_rows(w)))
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

function _in_semigroup(A::Matrix{BigInt}, cone::_ConeData, eta::Vector{BigInt}, S::Vector{Int}, cache::Dict)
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
    goal = _reduce(reducer, eta)
    others = [j for j in 1:n if !iszero(level[j])]
    reach = Vector{Set{Vector{BigInt}}}(undef, Int(target) + 1)
    reach[1] = Set([_reduce(reducer, zeros(BigInt, d))])
    for k in 1:Int(target)
        current = Set{Vector{BigInt}}()
        for j in others
            step = Int(level[j])
            step <= k || continue
            for x in reach[k-step+1]
                push!(current, _reduce(reducer, x .+ A[:, j]))
            end
        end
        reach[k+1] = current
    end
    result = goal in reach[Int(target)+1]
    cache[key] = result
    return result
end

function _residue_classes(A::Matrix{BigInt}, sigma::Vector{Int})
    d, n = size(A)
    AQ = Matrix{QQ}(A)
    cols = sigma .+ 1
    inverse = hcat([_solve_qq(AQ[:, cols], [QQ(i == k) for i in 1:d]) for k in 1:d]...)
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

function GKZSystem(A, beta, w)
    M = _integer_matrix(A)
    d0, n = size(M)
    b = [parse_rational(x) for x in collect(beta)]
    wt = [parse_rational(x) for x in collect(w)]
    length(b) == d0 || throw(GKZInputError("beta has length $(length(b)) but A has $d0 rows"))
    length(wt) == n || throw(GKZInputError("w has length $(length(wt)) but A has $n columns"))
    MQ = Matrix{QQ}(M)
    d = rank_qq(MQ)
    d > 0 || throw(GKZInputError("A has rank zero"))
    consistent = _consistent(MQ, b)
    rows = _independent_rows(MQ)
    Ar = M[rows, :]
    ArQ = Matrix{QQ}(Ar)
    br = b[rows]
    rank_qq(vcat(ArQ, ones(QQ, 1, n))) == d || throw(GKZUnsupportedError("A is not homogeneous: (1,...,1) is not in the row space"))
    initial, generators = _toric_groebner(Ar, wt)
    facets = _lower_hull_facets(ArQ, wt)
    _stanley_reisner_facets(initial, n, d) == facets ||
        error("GKZSeries internal error: the lower hull and rad(in_w(I_A)) give different triangulations")
    dets = [abs(_det_qq(ArQ[:, sigma .+ 1])) for sigma in _subsets(collect(0:n-1), d)]
    g = gcd([numerator(x) for x in dets if !iszero(x)]...)
    indices = [(sigma, Int(numerator(abs(_det_qq(ArQ[:, sigma .+ 1]))) ÷ g)) for sigma in facets]
    volume = BigInt(sum(last.(indices); init=0))
    lattices = ExponentLattice[]
    if consistent
        found = Dict{Vector{QQ},Tuple{Vector{QQ},Vector{Vector{Int}}}}()
        for sigma in facets
            reps, inverse = _residue_classes(Ar, sigma)
            length(reps) * g == numerator(abs(_det_qq(ArQ[:, sigma .+ 1]))) ||
                error("GKZSeries internal error: wrong number of residue classes for $sigma")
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
        cone = _cone_facets(Ar)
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
            push!(lattices, ExponentLattice(label, lambda, U, V, eta, count, good, N, [(s, index_of[s]) for s in sort(given)]))
        end
    end
    return GKZSystem(M, b, wt, rows, consistent, [vcat(a, b2) for (a, b2) in generators], initial, facets, volume, indices, lattices, Dict{Symbol,Any}())
end

count_facets(facets, U) = count(sigma -> issubset(U, sigma), facets)

system_rank(G::GKZSystem) = length(G.rows)
is_consistent(G::GKZSystem) = G.consistent
triangulation(G::GKZSystem) = copy(G.facets)
initial_ideal(G::GKZSystem) = copy(G.initial_monomials)
toric_ideal(G::GKZSystem) = [(a[1:length(G.w)], a[length(G.w)+1:end]) for a in G.toric_generators]
relative_face_modules(G::GKZSystem) = [L.module_ for L in G.lattices]
normalized_volume(G::GKZSystem) = G.volume
simplex_indices(G::GKZSystem) = copy(G.indices)
exponent_lattices(G::GKZSystem) = copy(G.lattices)
relative_face_module(L::ExponentLattice) = L.module_

function logarithmic_profile(G::GKZSystem)
    P = zeros(Int, system_rank(G) + 1)
    for L in G.lattices
        Q = logarithmic_profile(L.module_)
        P[1:length(Q)] .+= Q
    end
    return P
end

function euler_koszul_ranks(G::GKZSystem)
    r = zeros(Int, system_rank(G) + 1)
    for L in G.lattices
        q = euler_koszul_ranks(L.module_)
        r[1:length(q)] .+= q
    end
    return r
end

holonomic_rank(G::GKZSystem) = sum(logarithmic_profile(G))
rank_jump(G::GKZSystem) = holonomic_rank(G) - Int(G.volume)
logarithm_free_dimension(G::GKZSystem) = sum((logarithm_free_dimension(L.module_) for L in G.lattices); init=0)
