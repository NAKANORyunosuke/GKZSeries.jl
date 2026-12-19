struct GKZSpectralSequence
    lattices::Vector{SpectralSequenceData}
    E1::Dict{NTuple{3,Int},Int}
    pages::Vector{Dict{NTuple{3,Int},Int}}
    differential_ranks::Dict{NTuple{4,Int},Int}
    E_infinity::Dict{NTuple{3,Int},Int}
    cancellation_pages::Vector{Int}
    coefficient_images::Dict{Tuple{Int,Int},Int}
    ranks::Vector{Int}
end

function _add_into!(target::Dict, source::Dict)
    for (k, v) in source
        target[k] = get(target, k, 0) + v
    end
    return target
end

function spectral_sequence(G::GKZSystem; verify::Bool=false)
    data = [spectral_sequence(L.module_; verify=verify) for L in G.lattices]
    d = system_rank(G)
    E1 = Dict{NTuple{3,Int},Int}()
    differentials = Dict{NTuple{4,Int},Int}()
    survivors = Dict{NTuple{3,Int},Int}()
    pagecount = maximum((length(S.pages) for S in data); init=1)
    pages = [Dict{NTuple{3,Int},Int}() for _ in 1:pagecount]
    pages_seen = Set{Int}()
    for S in data
        _add_into!(E1, S.E1)
        _add_into!(differentials, S.differential_ranks)
        _add_into!(survivors, S.survivors)
        for k in 1:pagecount
            _add_into!(pages[k], S.pages[min(k, length(S.pages))])
        end
        for ((p, a, b, D), v) in S.differential_ranks
            v > 0 && push!(pages_seen, b - a)
        end
    end
    images = Dict{Tuple{Int,Int},Int}()
    ranks = zeros(Int, d + 1)
    for ((p, a, D), v) in survivors
        ranks[p+1] += v
        p == 0 && (images[(a, D)] = get(images, (a, D), 0) + v)
    end
    if verify
        ranks == euler_koszul_ranks(G) || error("GKZSeries internal check failed: the spectral sequence gives ranks $ranks but the Koszul homology gives $(euler_koszul_ranks(G))")
        P = zeros(Int, d + 1)
        for ((a, D), v) in images
            P[D-a+1] += v
        end
        P == logarithmic_profile(G) || error("GKZSeries internal check failed: the surviving coefficient images give $P but the profile is $(logarithmic_profile(G))")
    end
    return GKZSpectralSequence(data, E1, pages, differentials, survivors, sort!(collect(pages_seen)), images, ranks)
end

struct LatticeContribution
    lattice::Int
    simplex_count::Int
    profile::Vector{Int}
    ranks::Vector{Int}
    koszul::Dict{Tuple{Int,Int},Int}
    excess::Int
    cohen_macaulay::Bool
end

function _contribution(index::Int, N::RelativeFaceModule, f::Int)
    P = logarithmic_profile(N)
    r = euler_koszul_ranks(N)
    excess = sum(P) - f
    cm = length(r) < 2 || r[2] == 0
    excess >= 0 || error("GKZSeries internal check failed: negative excess for lattice $index")
    (excess > 0) == !cm || error("GKZSeries internal check failed: the excess $excess of lattice $index disagrees with H_1")
    return LatticeContribution(index, f, P, r, koszul_dimensions(N), excess, cm)
end

function lattice_contributions(G::GKZSystem)
    out = [_contribution(i - 1, L.module_, L.simplex_count) for (i, L) in enumerate(G.lattices)]
    jump = rank_jump(G)
    sum((c.excess for c in out); init=0) == jump || error("GKZSeries internal check failed: the excesses do not add up to the rank jump")
    alternating = sum((isodd(p) ? c.ranks[p+1] : -c.ranks[p+1] for c in out for p in 1:length(c.ranks)-1); init=0)
    alternating == jump || error("GKZSeries internal check failed: the alternating sum $alternating of the higher Euler–Koszul ranks differs from the rank jump $jump")
    return out
end

struct LinkData
    lattice::Int
    face::Vector{Int}
    span::Vector{Int}
    module_::RelativeFaceModule
    profile::Vector{Int}
    ranks::Vector{Int}
    cohen_macaulay::Bool
end

struct Stratum
    span::Vector{Int}
    dimension::Int
    profile::Vector{Int}
    ranks::Vector{Int}
end

struct ParameterNeighborhood
    epsilon::QQ
    facets::Vector{Vector{Int}}
    inverses::Vector{Matrix{QQ}}
    links::Vector{LinkData}
    jump_arrangement::Vector{Vector{Int}}
    strata::Vector{Stratum}
end

function _column_rank(A::Matrix{QQ}, S::Vector{Int})
    isempty(S) && return 0
    return rank_qq(A[:, S .+ 1])
end

_span_contains(A::Matrix{QQ}, X::Vector{Int}, S::Vector{Int}) = _column_rank(A, sort!(union(X, S))) == _column_rank(A, X)

function _strata(G::GKZSystem, links::Vector{LinkData})
    A = _reduced_matrix(G)
    d = system_rank(G)
    out = Stratum[]
    for S in sort!(unique([l.span for l in links]))
        profile = zeros(Int, d + 1)
        ranks = zeros(Int, d + 1)
        for l in links
            _span_contains(A, l.span, S) || continue
            any(i -> _span_contains(A, setdiff(l.span, [i]), S), l.face) && continue
            profile .+= _padded(l.profile, d + 1)
            ranks .+= _padded(l.ranks, d + 1)
        end
        push!(out, Stratum(S, length(S), profile, ranks))
    end
    return out
end

_dist_zz(x::QQ) = min(x - floor(x), ceil(x) - x)

function _padded(v::Vector{Int}, n::Int)
    out = zeros(Int, n)
    out[1:length(v)] .= v
    return out
end

function _reduced_matrix(G::GKZSystem)
    return Matrix{QQ}(G.A[G.rows, :])
end

function _inverse_qq(M::Matrix{QQ})
    d = size(M, 1)
    return hcat([_solve_qq(M, [QQ(i == k) for i in 1:d]) for k in 1:d]...)
end

function _link(G::GKZSystem, index::Int, F::Vector{Int})
    L = G.lattices[index+1]
    A = _reduced_matrix(G)
    span = sort!(vcat(F, L.U))
    VF = [v for v in 0:length(G.w)-1 if !(v in span)]
    position = Dict(v => k - 1 for (k, v) in enumerate(VF))
    good = Vector{Vector{Int}}()
    for H in L.good_faces
        issubset(F, H) || continue
        push!(good, [position[v] for v in H if !(v in F)])
    end
    columns = _projected_columns(A, span, VF)
    N = RelativeFaceModule(columns, good; nvertices=length(VF))
    c = _contribution(index, N, count(sigma -> issubset(span, sigma), G.facets))
    return LinkData(index, copy(F), span, N, c.profile, c.ranks, c.cohen_macaulay)
end

function _copy_link(l::LinkData)
    return LinkData(l.lattice, copy(l.face), copy(l.span), _copy_module(l.module_), copy(l.profile), copy(l.ranks), l.cohen_macaulay)
end

function parameter_neighborhood(G::GKZSystem)
    H = _parameter_neighborhood(G)
    return ParameterNeighborhood(H.epsilon, copy.(H.facets), copy.(H.inverses), _copy_link.(H.links),
        copy.(H.jump_arrangement), deepcopy(H.strata))
end

function _parameter_neighborhood(G::GKZSystem)
    haskey(G.cache, :neighborhood) && return G.cache[:neighborhood]
    is_consistent(G) || throw(GKZInputError("the Euler equations are inconsistent: there are no exponent lattices"))
    A = _reduced_matrix(G)
    epsilon = QQ(1, 2)
    for L in G.lattices, j in L.U
        epsilon = min(epsilon, _dist_zz(L.lambda[j+1]) / 2)
    end
    for i in eachindex(G.lattices), k in i+1:length(G.lattices)
        u = G.lattices[i].lambda .- G.lattices[k].lambda
        epsilon = min(epsilon, maximum(_dist_zz.(u)) / 2)
    end
    inverses = [_inverse_qq(A[:, sigma .+ 1]) for sigma in G.facets]
    links = LinkData[]
    for (i, L) in enumerate(G.lattices)
        for F in _link_faces(G.facets, L.U)
            push!(links, _link(G, i - 1, F))
        end
    end
    arrangement = sort!(unique([l.span for l in links if !l.cohen_macaulay]))
    result = ParameterNeighborhood(epsilon, G.facets, inverses, links, arrangement, _strata(G, links))
    G.cache[:neighborhood] = result
    return result
end

struct NearbyParameter
    eta::Vector{QQ}
    method::String
    pairs::Vector{Tuple{Int,Vector{Int}}}
    labels::Vector{Vector{QQ}}
    profile::Vector{Int}
    ranks::Vector{Int}
end

function _restricted_eta(G::GKZSystem, eta)
    x = [parse_rational(v) for v in collect(eta)]
    length(x) == size(G.A, 1) || throw(GKZInputError("eta has length $(length(x)) but A has $(size(G.A, 1)) rows"))
    AQ = Matrix{QQ}(G.A)
    rank_qq(hcat(AQ, reshape(x, :, 1))) == rank_qq(AQ) || throw(GKZInputError("eta is not in the column space of A"))
    return x, x[G.rows]
end

function _span_coordinates(A::Matrix{QQ}, S::Vector{Int}, eta::Vector{QQ})
    d = size(A, 1)
    isempty(S) && return all(iszero, eta) ? QQ[] : nothing
    M = A[:, S .+ 1]
    rank_qq(hcat(M, reshape(eta, :, 1))) == length(S) || return nothing
    K = Matrix(transpose(M)) * M
    return _solve_qq(K, Matrix(transpose(M)) * eta)
end

function nearby_parameter(G::GKZSystem, eta; verify::Bool=false)
    full, x = _restricted_eta(G, eta)
    H = _parameter_neighborhood(G)
    A = _reduced_matrix(G)
    d = system_rank(G)
    inside = all(maximum(abs.(Minv * x); init=zero(QQ)) < H.epsilon for Minv in H.inverses)
    shifted = G.beta .+ full
    if !inside
        G2 = GKZSystem(G.A, shifted, G.w)
        return NearbyParameter(full, "direct", Tuple{Int,Vector{Int}}[], Vector{QQ}[], logarithmic_profile(G2), euler_koszul_ranks(G2))
    end
    pairs = Tuple{Int,Vector{Int}}[]
    labels = Vector{QQ}[]
    chosen = LinkData[]
    profile = zeros(Int, d + 1)
    ranks = zeros(Int, d + 1)
    for l in H.links
        c = _span_coordinates(A, l.span, x)
        c === nothing && continue
        coordinate = Dict(v => c[k] for (k, v) in enumerate(l.span))
        all(i -> !iszero(coordinate[i]), l.face) || continue
        lambda = copy(G.lattices[l.lattice+1].lambda)
        for v in l.span
            lambda[v+1] += coordinate[v]
        end
        push!(pairs, (l.lattice, copy(l.face)))
        push!(labels, _frac.(lambda))
        push!(chosen, l)
        profile .+= _padded(l.profile, d + 1)
        ranks .+= _padded(l.ranks, d + 1)
    end
    if verify
        G2 = GKZSystem(G.A, shifted, G.w)
        direct = Dict(L.label => L for L in G2.lattices)
        Set(keys(direct)) == Set(labels) || error("GKZSeries internal check failed: the lattices near beta differ from the lattices at beta+eta")
        for (label, l) in zip(labels, chosen)
            L2 = direct[label]
            L2.U == l.span || error("GKZSeries internal check failed: U differs at the lattice $label")
            position = Dict(v => k - 1 for (k, v) in enumerate(L2.V))
            sort!([sort!([position[v] for v in F]) for F in L2.good_faces]) == good_faces(l.module_) ||
                error("GKZSeries internal check failed: the good faces differ at the lattice $label")
        end
        profile == logarithmic_profile(G2) || error("GKZSeries internal check failed: the neighborhood formula gives the profile $profile but the direct computation gives $(logarithmic_profile(G2))")
        ranks == euler_koszul_ranks(G2) || error("GKZSeries internal check failed: the neighborhood formula gives the ranks $ranks but the direct computation gives $(euler_koszul_ranks(G2))")
    end
    return NearbyParameter(full, "neighborhood", pairs, labels, profile, ranks)
end
