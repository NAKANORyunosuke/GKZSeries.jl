const QQt = Rational{BigInt}

include(joinpath(@__DIR__, "fixtures", "gkz_series.jl"))

qvec(v) = QQt[parse_rational(String(x)) for x in v]
ivec(v) = Int[Int(x) for x in v]

function lattice_elements(G, lam)
    return [S for S in series_basis(G) if S.data.lambda == lam]
end

@testset "Series fixtures" begin
    for c in SERIES_CASES
        @testset "$(c.id)" begin
            G = GKZSystem(ivec.(c.A), String.(c.beta), String.(c.w))
            B = series_basis(G)
            @test Set(canonical_base(G)) == Set(qvec(L.lambda) for L in c.lattices)
            @test length(B) == sum((length(L.log_degrees) for L in c.lattices); init=0)
            for L in c.lattices
                @test [S.log_degree for S in lattice_elements(G, qvec(L.lambda))] == ivec(L.log_degrees)
            end
            for t in c.coefficients
                S = lattice_elements(G, qvec(t.lambda))[t.index + 1]
                expected = Dict(ivec(a) => parse_rational(String(x)) for (a, x) in t.terms)
                @test series_coefficient(S, qvec(t.exponent)) == expected
            end
            if c.standard_pairs !== nothing
                @test standard_pairs(G) == [(ivec(a), ivec(s)) for (a, s) in c.standard_pairs]
            end
            if c.fake_exponents !== nothing
                @test Set(fake_exponents(G)) == Set(qvec(v) for v in c.fake_exponents)
            end
            if c.actual_exponents !== nothing
                lams = canonical_base(G)
                got = Set((lams[l + 1], v) for (l, v) in actual_exponents(G))
                @test got == Set((qvec(l), qvec(v)) for (l, v) in c.actual_exponents)
                @test Set(unrealized_fake_exponents(G)) == setdiff(Set(fake_exponents(G)), Set(last.(got)))
            end
            if c.leading_profile !== nothing
                @test leading_logarithmic_profile(G) == ivec(c.leading_profile)
            end
            if c.joint_profile !== nothing
                @test joint_logarithmic_profile(G) == permutedims(hcat([ivec(r) for r in c.joint_profile]...))
            end
            if c.span !== nothing
                for sp in c.span
                    elems = lattice_elements(G, qvec(sp.lambda))
                    target = qvec(sp.exponent)
                    points = unique(vcat([first.(truncated_series(S, parse_rational(String(sp.bound)))) for S in elems]..., [target]))
                    row(S) = [get(series_coefficient(S, p), zeros(Int, length(target)), zero(QQt)) for p in points]
                    M = permutedims(hcat([row(S) for S in elems]...))
                    e = [p == target ? one(QQt) : zero(QQt) for p in points]
                    @test GKZSeries.rank_qq(vcat(M, permutedims(e))) == GKZSeries.rank_qq(M)
                end
            end
            if c.display !== nothing
                for d in c.display
                    S = lattice_elements(G, qvec(d.lambda))[d.index + 1]
                    @test series_string(S, parse_rational(String(d.bound))) == d.text
                end
            end
            for g in leading_groups(G)
                @test length.(g.coefficient_space) == g.dimensions
            end
            @test all(S -> check_series(G, S, 2)[1], B)
            @test check_basis_independence(G)
        end
    end
end

@testset "Leading data on the fixtures" begin
    for c in GKZ_CASES
        c.status == "ok" || continue
        c.consistent || continue
        G = GKZSystem(c.A, c.beta, c.w)
        P = logarithmic_profile(G)
        J = joint_logarithmic_profile(G)
        @test vec(sum(J, dims=1)) == P
        @test vec(sum(J, dims=2)) == leading_logarithmic_profile(G)
        Pl = leading_logarithmic_profile(G)
        @test all(sum(Pl[1:j]) >= sum(P[1:j]) for j in eachindex(P))
        @test count(p -> length(p[2]) == system_rank(G), standard_pairs(G)) == normalized_volume(G)
        fake = Set(fake_exponents(G))
        @test all(v -> v in fake, last.(actual_exponents(G)))
        @test length(series_basis(G)) == holonomic_rank(G)
        @test check_basis_independence(G)
        @test all(S -> check_series(G, S, 1)[1], series_basis(G))
    end
end

@testset "series in a box" begin
    G = GKZSystem([[1, 1]], ["1/2"], ["0", "1"])
    S = series_basis(G)[1]
    T = series_in_box(S, ["-7/2", "2"], ["1/2", "4"])
    @test [t[1] for t in T] == [[-3 // 2, 2], [-5 // 2, 3], [-7 // 2, 4]]
    @test [t[2][[0, 0]] for t in T] == [-1 // 8, 1 // 16, -5 // 128]
    @test series_in_box(S, ["-3/2", "2"], [-3 // 2, 2]) == [first(T)]
    @test isempty(series_in_box(S, [0, 0], [0, 0]))
    @test_throws GKZInputError series_in_box(S, [1, 0], [0, 0])
    @test_throws GKZInputError series_in_box(S, [0], [0])
end

@testset "equal weights with different cardinalities" begin
    G = GKZSystem([[1, 1, 1, 1, 1], [0, 1, 5, 10, 11]], ["-1", "-2"], ["10", "6", "5", "8", "8"])
    @test sort(triangulation(G)) == [[0, 1], [1, 2], [2, 4]]
    lams = canonical_base(G)
    li = findfirst(l -> all(isinteger, l), lams) - 1
    groups = [g for g in leading_groups(G) if g.lattice == li]
    w0 = -2 // 1
    @test Dict(only(g.supports) => g.weight - w0 for g in groups) ==
          Dict([1] => 0, [2, 4] => 0, [2] => 5, [1, 2] => 8)
    g24 = only(g for g in groups if g.supports == [[2, 4]])
    @test g24.realized_supports == [[2, 4]]
    got = Set(v for (l, v) in actual_exponents(G) if l == li)
    @test [1, -2, 0, 0, 0] in got
    @test [0, 0, -2, 3, -2] in got
    joint = Dict{Tuple{Int,Int},Int}()
    for g in groups, (l, q, c) in g.joint
        joint[(l, q)] = get(joint, (l, q), 0) + c
    end
    @test joint == Dict((0, 0) => 2, (1, 1) => 1)
end

@testset "feasible negative supports" begin
    for (A, b, w, good, feasible) in [
        ([[1, 1, 1], [0, 1, 2]], ["0", "0"], ["0", "1", "0"], 5, 3),
        ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"], 7, 6),
        ([[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1]], ["0", "0", "0"], ["0", "0", "0", "1"], 12, 2),
        ([[1, 1, 1, 1, 1], [1, 2, 3, 1, 0], [2, 0, 0, 1, 3]], ["1", "-1", "-1"], ["0", "3", "7", "1", "5"], 10, 6),
        ([[1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1], [1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0]], ["0", "0", "0", "0"], ["0", "1", "3", "7", "2", "5"], 32, 6)]
        G = GKZSystem(A, b, w)
        @test sum(length(L.good_faces) for L in G.lattices) == good
        @test sum(length(D.omega) for D in GKZSeries.series_data(G)) == feasible
    end
    G = GKZSystem([[1, 1, 1], [0, 2, 5]], ["1", "5"], ["0", "1", "0"])
    li = findfirst(L -> all(isone ∘ denominator, L.label), G.lattices)
    @test [0] in G.lattices[li].good_faces
    @test !haskey(GKZSeries.series_data(G)[li].omega, [0])
end

@testset "signed semigroup membership" begin
    m(gens, b) = GKZSeries._signed_member([BigInt.(g) for g in gens], BigInt.(b), Dict())
    @test m([[1], [-1]], [5])
    @test !m([[2], [-2]], [3])
    @test m([[2], [-2]], [-4])
    @test !m([[2, 0], [0, 1]], [1, 0])
    @test m([[1, 1]], [2, 2])
    @test !m([[1, 1]], [2, 1])
    @test !m([[1, 1]], [-1, -1])
    @test m([[1, 0], [-1, 0], [0, 1]], [-3, 2])
    @test !m([[1, 0], [-1, 0], [0, 1]], [0, -1])
    @test m([[2, 1], [0, 1], [-2, -1]], [0, 3])
    @test !m([[2, 1], [0, 1], [-2, -1]], [1, 3])
    @test m(Vector{Int}[], [0, 0])
    @test !m(Vector{Int}[], [0, 1])
    @test !m([[5]], [3])
    @test m([[5]], [0])
    @test !m([[1], [0]], [-1])
    shared = Dict()
    gens = [BigInt[2], BigInt[3]]
    @test [GKZSeries._signed_member(gens, BigInt[t], shared) for t in -2:9] == [t >= 0 && t != 1 for t in -2:9]
    gens = [BigInt[2, 0], BigInt[0, 1], BigInt[3, 3]]
    brute(b1, b2) = any(z -> b1 - 3z >= 0 && iseven(b1 - 3z) && b2 - 3z >= 0, 0:max(b1, 0))
    @test all(GKZSeries._signed_member(gens, BigInt[b1, b2], shared) == brute(b1, b2) for b1 in -2:9, b2 in -2:9)
    big63 = big(2)^63
    @test !GKZSeries._signed_member([BigInt[1], BigInt[big63]], BigInt[-big63], Dict())
    @test GKZSeries._signed_member([BigInt[big63], BigInt[-big63]], BigInt[3 * big63], Dict())
    @test !GKZSeries._signed_member([BigInt[big63]], BigInt[big63 - 1], Dict())
    @test GKZSeries._signed_member([BigInt[1, 0], BigInt[0, big63]], BigInt[0, 0], Dict())
    @test_throws GKZResourceLimitError GKZSeries._signed_member([BigInt[1]], BigInt[big(2)^62], Dict())
    @test_throws GKZResourceLimitError GKZSeries._signed_member([BigInt[1]], BigInt[GKZSeries._HEIGHT_SEARCH_LIMIT + 1], Dict())
end

@testset "a regular matrix with a large entry and beta = 0" begin
    for m in (big(1), big(2)^63)
        G = GKZSystem([[1, 1], [0, m]], [0, 0], [0, 0])
        @test isempty(toric_ideal(G))
        D = GKZSeries.series_data(G)
        @test [sort(collect(keys(L.omega))) for L in D] == [[Int[]]]
        @test canonical_base(G) == [zeros(QQt, 2)]
        B = series_basis(G)
        @test length(B) == 1
        @test truncated_series(only(B), 5) == [(zeros(QQt, 2), Dict(zeros(Int, 2) => one(QQt)))]
        @test series_string(only(B), 5) == "1"
        @test check_series(G, only(B), 2)[1]
    end
end

@testset "dual coordinates in the quotient by the Euler relations" begin
    systems = [
        GKZSystem([[1, 1, 1], [0, 1, 2]], ["0", "0"], ["0", "1", "0"]),
        GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"]),
        GKZSystem([[1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1], [1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0]], ["0", "0", "0", "0"], ["0", "1", "3", "7", "2", "5"]),
        GKZSystem([[1, 1, 1, 1, 1], [0, 1, 5, 10, 11]], ["-1", "-2"], ["10", "6", "5", "8", "8"]),
        GKZSystem([[1, 0], [1, 1]], ["-1", "-3/2"], ["0", "0"]),
        GKZSystem([[1, 1], [0, 1]], ["0", "0"], ["0", "0"]),
        GKZSystem([[1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1], [1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0]], ["0", "0", "0", "0"], ["9214", "92069", "-97335", "-21714", "-3424", "-49233"]),
    ]
    used = 0
    withU = 0
    for G in systems, L in G.lattices
        N = L.module_
        GKZSeries._is_stanley_reisner(N) || continue
        used += 1
        isempty(L.U) || (withU += 1)
        ctx = GKZSeries._quotient_context(N)
        nz = ctx.nz
        C = zeros(GKZSeries.QQ, nz, nz)
        for i in 1:nz, j in 1:nz
            C[i, j] = i == j ? 2 : (j == i + 1 ? -3 : 0)
        end
        other = GKZSeries._quotient_context(N; change=C)
        for D in 0:nforms(N)
            old = GKZSeries._degree_data(N, D)
            new = GKZSeries._degree_data_quotient(N, D, ctx)
            @test new.monomials == old.monomials
            @test new.chosen == old.chosen
            @test new.functionals == old.functionals
            @test GKZSeries._degree_data_quotient(N, D, other).functionals == new.functionals
            for col in old.theta, f in new.functionals
                @test iszero(sum((x * col[k] for (k, a) in enumerate(new.monomials) for x in (get(f, a, zero(GKZSeries.QQ)),)); init=zero(GKZSeries.QQ)))
            end
            for (t, k) in enumerate(new.chosen), (s, f) in enumerate(new.functionals)
                @test get(f, new.monomials[k], zero(GKZSeries.QQ)) == (s == t ? 1 : 0)
            end
        end
    end
    @test used >= 5
    @test withU >= 1
    @test any(G -> any(L -> GKZSeries._is_stanley_reisner(L.module_) && GKZSeries._quotient_context(L.module_).nz == 0, G.lattices), systems)
    @test any(G -> any(L -> GKZSeries._is_stanley_reisner(L.module_) && any(F -> length(F) == 1, GKZSeries._quotient_context(L.module_).nonfaces), G.lattices), systems)
    @test any(G -> any(L -> GKZSeries._is_stanley_reisner(L.module_) && isempty(GKZSeries._quotient_context(L.module_).nonfaces), G.lattices), systems)
    @test !GKZSeries._is_stanley_reisner(RelativeFaceModule([["1", "0"], ["0", "1"]], [[0], [0, 1]]))
end

@testset "leading data from the fake exponents" begin
    function lauricella(s)
        m = s + 1
        A = [vcat(ones(Int, m), zeros(Int, m)), vcat(zeros(Int, m), ones(Int, m))]
        for i in 0:s-1
            r = zeros(Int, 2m)
            r[i+1] = 1
            r[m+i+1] = 1
            push!(A, r)
        end
        return A, fill("0", s + 2), string.(vcat([i * i + i for i in 0:s], [i % 3 for i in 0:s]))
    end
    function public(G, order)
        out = Dict{Symbol,Any}()
        for (name, f) in order
            out[name] = f(G)
        end
        return out
    end
    fast = [:base => canonical_base, :actual => actual_exponents, :unrealized => unrealized_fake_exponents,
        :lead => leading_logarithmic_profile, :joint => joint_logarithmic_profile, :fake => fake_exponents]
    slow = [:groups => G -> [[getfield(g, k) for k in fieldnames(LeadingGroup)] for g in leading_groups(G)],
        :modules => coefficient_modules,
        :basis => G -> [(S.data.lambda, S.degree, S.monomial, S.index) for S in series_basis(G)]]
    for s in 2:4
        G = GKZSystem(lauricella(s)...)
        strata = GKZSeries._BUILD_COUNTS[:strata]
        boxes = GKZSeries._BUILD_COUNTS[:standard_pair_boxes]
        @test standard_pairs(G) == [(zeros(Int, 2s + 2), sigma) for sigma in sort(triangulation(G))]
        @test length(standard_pairs(G)) == s + 1
        @test fake_exponents(G) == [zeros(QQt, 2s + 2)]
        @test canonical_base(G) == [zeros(QQt, 2s + 2)]
        @test actual_exponents(G) == [(0, zeros(QQt, 2s + 2))]
        @test isempty(unrealized_fake_exponents(G))
        @test leading_logarithmic_profile(G) == vcat([1, s], zeros(Int, s + 1))
        J = joint_logarithmic_profile(G)
        @test J[1, 1] == 1 && J[2, 2] == s && sum(J) == s + 1
        @test GKZSeries._BUILD_COUNTS[:strata] == strata
        @test GKZSeries._BUILD_COUNTS[:standard_pair_boxes] == boxes
        @test !haskey(G.cache, :series_data)
        @test GKZSeries._standard_pairs_box(G) == standard_pairs(G)
        @test sum(length(g.supports) for g in leading_groups(G)) > 1
        @test GKZSeries._BUILD_COUNTS[:strata] > strata
    end
    G = GKZSystem([[1, 1, 1, 0, 0, 0, 0, 0, 0], [0, 0, 0, 1, 1, 1, 0, 0, 0], [0, 0, 0, 0, 0, 0, 1, 1, 1], [1, 0, 0, 1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0, 0, 1, 0]],
        fill("0", 5), ["0", "1", "1", "1", "0", "1", "1", "1", "0"])
    @test fake_exponents(G) == [zeros(QQt, 9)]
    @test actual_exponents(G) == [(0, zeros(QQt, 9))]
    @test leading_logarithmic_profile(G) == [1, 4, 1, 0, 0, 0]
    @test [joint_logarithmic_profile(G)[k, k] for k in 1:3] == [1, 4, 1]
    @test !haskey(G.cache, :series_data)
    @test any(p -> length(p) > 1, values(GKZSeries.series_data(G)[1].minimal_points))
    G = GKZSystem([[1, 1, 1], [0, 1, 2]], ["0", "0"], ["0", "1", "0"])
    @test triangulation(G) == [[0, 2]]
    @test standard_pairs(G) == [([0, 0, 0], [0, 2]), ([0, 1, 0], [0, 2])]
    half = QQt[-1//2, 1, -1//2]
    @test canonical_base(G) == [zeros(QQt, 3), half]
    @test actual_exponents(G) == [(0, zeros(QQt, 3)), (1, half)]
    @test isempty(unrealized_fake_exponents(G))
    @test leading_logarithmic_profile(G) == [2, 0, 0]
    @test !haskey(G.cache, :series_data)
    @test_throws GKZUnsupportedError GKZSystem([[1, 1, 1], [0, 1, 2]], ["0", "0"], ["0", "0", "0"])
    for (A, b, w, pairs, volume) in [
        ([[1, 1], [2, 2]], ["1", "3"], ["1", "0"], [([0, 0], [1])], 1),
        ([[2, 2], [1, 1]], ["3", "1"], ["1", "0"], [([0, 0], [1])], 1),
        ([[1, 1, 1], [0, 1, 2], [2, 2, 2]], ["0", "0", "1"], ["1", "0", "1"], [([0, 0, 0], [0, 1]), ([0, 0, 0], [1, 2])], 2)]
        G = GKZSystem(A, b, w)
        n = length(w)
        @test !is_consistent(G)
        @test standard_pairs(G) == pairs
        @test fake_exponents(G) == Vector{QQt}[]
        @test GKZSeries._fake_from_box(G) == Vector{QQt}[]
        @test fake_indicial_ideal(G) == [[(zeros(Int, n), one(QQt))]]
        @test canonical_base(G) == Vector{QQt}[]
        @test actual_exponents(G) == Tuple{Int,Vector{QQt}}[]
        @test unrealized_fake_exponents(G) == Vector{QQt}[]
        @test leading_logarithmic_profile(G) == zeros(Int, system_rank(G) + 1)
        @test joint_logarithmic_profile(G) == zeros(Int, system_rank(G) + 1, system_rank(G) + 1)
        @test isempty(leading_groups(G)) && isempty(coefficient_modules(G)) && isempty(series_basis(G))
        @test isempty(exponent_lattices(G))
        @test logarithmic_profile(G) == zeros(Int, system_rank(G) + 1)
        @test euler_koszul_ranks(G) == zeros(Int, system_rank(G) + 1)
        @test holonomic_rank(G) == 0
        @test normalized_volume(G) == volume
        @test rank_jump(G) == 0
        @test holonomic_rank(G) - normalized_volume(G) == -volume
        @test lattice_contributions(G) == LatticeContribution[]
    end
    for (A, b) in [([[1, 1], [2, 2]], ["1", "2"]), ([[2, 2], [1, 1]], ["2", "1"]), ([[1, 1]], ["1"])]
        G = GKZSystem(A, b, ["1", "0"])
        @test is_consistent(G)
        @test standard_pairs(G) == [([0, 0], [1])]
        @test fake_exponents(G) == [QQt[0, 1]]
        @test GKZSeries._fake_from_box(G) == [QQt[0, 1]]
        @test all(v -> Matrix{QQt}(G.A) * v == G.beta, fake_exponents(G))
        @test canonical_base(G) == [QQt[0, 1]]
        @test actual_exponents(G) == [(0, QQt[0, 1])]
        @test isempty(unrealized_fake_exponents(G))
        @test holonomic_rank(G) == 1 && rank_jump(G) == 0
        @test [c.excess for c in lattice_contributions(G)] == [0]
        @test length(series_basis(G)) == 1
        @test all(S -> check_series(G, S, 2)[1], series_basis(G))
    end
    cases = [
        ([[1, 1, 1, 1, 1], [0, 1, 5, 10, 11]], ["-1", "-2"], ["10", "6", "5", "8", "8"]),
        ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"]),
        ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1/2", "1/3"], ["1", "0", "10", "2"]),
        ([[1, 1, 1], [0, 2, 5]], ["1", "5"], ["0", "1", "0"]),
        ([[1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1], [1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0]], ["-1", "0", "1/2", "0"], ["0", "1", "3", "7", "2", "5"]),
    ]
    for (A, b, w) in cases
        G1 = GKZSystem(A, b, w)
        G2 = GKZSystem(A, b, w)
        first = public(G1, vcat(fast, slow))
        second = public(G2, vcat(slow, fast))
        @test first == second
        old = Tuple{Int,Vector{QQt}}[]
        for g in leading_groups(G1), v in g.exponents
            push!(old, (g.lattice, v))
        end
        @test actual_exponents(G1) == sort(unique(old))
        @test canonical_base(G1) == [L.lambda for L in GKZSeries.series_data(G1)]
        @test fake_exponents(G1) == GKZSeries._fake_from_box(G1)
        lead = zeros(Int, length(logarithmic_profile(G1)))
        for g in leading_groups(G1), (l, _, c) in g.joint
            lead[l+1] += c
        end
        @test leading_logarithmic_profile(G1) == lead
        nonzero_old = Dict((g.lattice, g.weight, g.cardinality) => (g.dimensions, g.coefficient_space, g.joint) for g in leading_groups(G1) if any(>(0), g.dimensions))
        nonzero_new = Dict((F.lattice, F.weights[a], length(F.groups[a][1])) => (F.dimensions[a], F.spaces[a], F.joint[a]) for F in GKZSeries._fake_leading(G1) for a in eachindex(F.groups) if any(>(0), F.dimensions[a]))
        @test nonzero_new == nonzero_old
    end
end

@testset "returned values do not share the caches" begin
    scramble!(x) = x
    function scramble!(x::AbstractArray)
        for i in eachindex(x)
            x[i] isa Number ? (x[i] = 7) : scramble!(x[i])
        end
        x isa Vector && empty!(x)
        return x
    end
    scramble!(x::Tuple) = foreach(scramble!, x)
    scramble!(g::LeadingGroup) = foreach(k -> scramble!(getfield(g, k)), fieldnames(LeadingGroup))
    scramble!(S::SeriesBasisElement) = (scramble!(S.monomial); scramble!(S.w); scramble!(S.A))
    scramble!(L::ExponentLattice) = foreach(k -> k == :module_ || scramble!(getfield(L, k)), fieldnames(ExponentLattice))
    snapshot(G) = (fake=fake_exponents(G), unrealized=unrealized_fake_exponents(G), actual=actual_exponents(G),
        base=canonical_base(G), pairs=standard_pairs(G), lead=leading_logarithmic_profile(G), joint=joint_logarithmic_profile(G),
        profile=logarithmic_profile(G), triangulation=triangulation(G), initial=initial_ideal(G), indices=simplex_indices(G),
        lattices=[[getfield(L, k) for k in fieldnames(ExponentLattice) if k != :module_] for L in exponent_lattices(G)],
        groups=[[getfield(g, k) for k in fieldnames(LeadingGroup)] for g in leading_groups(G)], modules=coefficient_modules(G),
        basis=[(S.data.lambda, S.degree, S.monomial, S.birth, S.log_degree, S.index, S.w, S.A) for S in series_basis(G)],
        strings=[series_string(S, 2) for S in series_basis(G)])
    fast = [fake_exponents, unrealized_fake_exponents, actual_exponents, canonical_base, standard_pairs]
    slow = [series_basis, leading_groups, coefficient_modules, triangulation, initial_ideal, simplex_indices, exponent_lattices]
    orders = [fast, reverse(fast), [canonical_base, actual_exponents, fake_exponents, standard_pairs, unrealized_fake_exponents],
        [standard_pairs, fake_exponents, canonical_base], vcat(slow, fast), vcat(fast, slow)]
    gauss = ([[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1]], [0, 0, 0], [0, 0, 0, 1])
    cases = [gauss,
        ([[1, 1, 1, 1, 1], [0, 1, 5, 10, 11]], ["-1", "-2"], ["10", "6", "5", "8", "8"]),
        ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"]),
        ([[1, 1, 1], [0, 2, 5]], ["1", "5"], ["0", "1", "0"]),
        ([[1, 1]], ["1/2"], ["0", "1"])]
    for (A, b, w) in cases
        expected = snapshot(GKZSystem(A, b, w))
        for order in orders
            G = GKZSystem(A, b, w)
            strata = GKZSeries._BUILD_COUNTS[:strata]
            for f in order
                scramble!(f(G))
            end
            if all(f -> f in fast, order)
                @test GKZSeries._BUILD_COUNTS[:strata] == strata
                @test !haskey(G.cache, :series_data)
            end
            got = snapshot(G)
            @test got == expected
            @test all(S -> check_series(G, S, 1)[1], series_basis(G))
        end
    end
    G = GKZSystem(gauss...)
    v = only(fake_exponents(G))
    v[1] = 7
    @test actual_exponents(G) == [(0, zeros(QQt, 4))]
    @test canonical_base(G) == [zeros(QQt, 4)]
    @test length(series_basis(G)) == 2
    G = GKZSystem(gauss...)
    v = last(only(actual_exponents(G)))
    v[1] = 7
    @test fake_exponents(G) == [zeros(QQt, 4)]
    G = GKZSystem(gauss...)
    empty!(standard_pairs(G))
    @test fake_exponents(G) == [zeros(QQt, 4)]
    @test length(standard_pairs(G)) == 2
end

@testset "constant terms of the normalizing factors" begin
    h(a, b) = prod((big(k) for k in b+1:a if !iszero(k)); init=big(1))
    for a in -16:16, b in -16:16
        @test GKZSeries._integer_normalizing_constant(QQt[a], QQt[b]) == h(a, b) // h(b, a)
    end
    m = big(2)^100
    @test GKZSeries._integer_normalizing_constant(QQt[m, m], QQt[m - 2, m - 2]) == (m * (m - 1))^2
    @test GKZSeries._integer_normalizing_constant(QQt[m, -m], QQt[-m, m]) == 1
    @test_throws GKZResourceLimitError GKZSeries._integer_normalizing_constant(QQt[10_000_001], QQt[0])
    @test_throws GKZResourceLimitError GKZSeries._integer_normalizing_constant(QQt[2m, 0], QQt[m, m])
end

@testset "minimum-cost flows with large supplies" begin
    A = [[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1]]
    for m in (big(2), big(3), big(10_000_003), big(2)^60 + 1, big(2)^61 + 1, big(2)^100, big(2)^100 + 1)
        G = GKZSystem(A, [-m, 0, 0], [0, 0, 0, 1])
        cells = G.cache[:product_cells]
        L = only(G.lattices)
        @test GKZSeries._flow_cells(G, L) !== nothing
        @test GKZSeries._flow_minimal_points(cells, L.lambda, [0], G.w) == (0, [QQt[-m, 0, 0, 0]])
        D = only(GKZSeries.series_data(G))
        @test D.omega == Dict([0] => 0, [0, 1, 2] => 1, [1, 2] => m)
        @test D.minimal_points == Dict([0] => [QQt[-m, 0, 0, 0]], [0, 1, 2] => [QQt[1 - m, -1, -1, 1]], [1, 2] => [QQt[0, -m, -m, m]])
        @test canonical_base(G) == [QQt[-m, 0, 0, 0]]
        @test length(series_basis(G)) == 2
        S1, S2 = series_basis(G)
        v = [-m, 0, 0, 0]
        lead = [(QQt.(v), Dict(zeros(Int, 4) => QQt(1)))]
        @test series_coefficient(S1, v) == Dict(zeros(Int, 4) => QQt(1))
        @test truncated_series(S1, 0) == lead
        @test series_string(S1, 0) == "x0^(-$m)"
        @test series_in_box(S1, v, v) == lead
        @test truncated_series(S1, 2) == lead
        @test series_string(S1, 2) == "x0^(-$m)"
        @test isempty(truncated_series(S2, 0)) && series_string(S2, 0) == "0" && isempty(series_in_box(S2, v, v))
        m > 2 && @test isempty(truncated_series(S2, 2)) && series_string(S2, 2) == "0"
        u = [0, -m, -m, m]
        c = Dict(zeros(Int, 4) => (isodd(m) ? 1 : -1) // m)
        @test series_coefficient(S2, u) == c
        @test check_basis_independence(G)
        @test series_in_box(S2, u, u) == [(QQt.(u), c)]
        @test isempty(series_in_box(S1, u, u))
        for z in (u .+ [1, 0, 0, 0], u .+ [1, -1, -1, 1] .// 2)
            @test isempty(series_in_box(S2, z, z))
            @test_throws GKZInputError series_coefficient(S2, z)
        end
        m > 2^40 && @test_throws GKZResourceLimitError truncated_series(S1, m)
        if m < 2^62
            K = D.kernel
            for I in keys(D.omega)
                @test GKZSeries._minimal_points(L.lambda, K, L.V, I, G.w) == (D.omega[I], D.minimal_points[I])
            end
        end
    end
    h = big(2)^100
    interval(lo, hi) = [(QQt[-1], QQt(-lo)), (QQt[1], QQt(hi))]
    @test GKZSeries._lattice_points(interval(h, h + 1), 1) == [[h], [h + 1]]
    @test GKZSeries._lattice_points(interval(h + 1, h), 1) == Vector{BigInt}[]
    @test GKZSeries._lattice_points(interval(h, 0), 1) == Vector{BigInt}[]
    @test GKZSeries._lattice_points([(QQt[-1], QQt(-h - 1) // 2), (QQt[1], QQt(h + 1) // 2)], 1) == Vector{BigInt}[]
    @test GKZSeries._lattice_points([(QQt[-1, 0], QQt(-h)), (QQt[1, 0], QQt(h)), (QQt[0, -1], QQt(h)), (QQt[0, 1], QQt(1 - h))], 2) == [[h, -h], [h, 1 - h]]
    @test_throws GKZResourceLimitError GKZSeries._lattice_points(interval(1, h), 1)
    @test GKZSeries._has_directed_cycle(3, [(1, 2), (2, 3), (3, 1)])
    @test !GKZSeries._has_directed_cycle(3, [(1, 2), (2, 3), (1, 3)])
    @test !GKZSeries._has_directed_cycle(2, [(1, 2), (1, 2)])
end

@testset "substitution into the equations of the given system" begin
    G = GKZSystem([[1]], [0], [0])
    H = GKZSystem([[1]], [7], [0])
    S = only(series_basis(H))
    @test series_string(S, 0) == "x0^7"
    @test check_series(H, S, 1) == (true, 1)
    @test check_series(GKZSystem([[1]], [7], [0]), S, 1) == (true, 1)
    @test check_series(GKZSystem([[2]], [14], [0]), S, 1) == (true, 1)
    @test check_series(GKZSystem([[1], [2]], [7, 14], [0]), S, 1) == (true, 1)
    @test !check_series(G, S, 1)[1]
    @test check_series(G, only(series_basis(G)), 1) == (true, 1)
    @test !check_series(H, only(series_basis(G)), 1)[1]
    G2 = GKZSystem([[1], [2]], [7, 15], [0])
    H2 = GKZSystem([[1], [2]], [7, 14], [0])
    @test !is_consistent(G2)
    @test check_series(H2, only(series_basis(H2)), 1) == (true, 1)
    @test !check_series(G2, only(series_basis(H2)), 1)[1]
    @test !check_series(GKZSystem([[2], [1]], [15, 7], [0]), only(series_basis(H2)), 1)[1]
    @test_throws GKZInputError check_series(GKZSystem([[1, 1]], [7], [0, 1]), S, 1)
    A = [[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1]]
    w = [0, 0, 0, 1]
    for b in (["0", "0", "0"], ["1/2", "1/3", "1/5"], ["-2", "-1", "-1"])
        G = GKZSystem(A, b, w)
        basis = series_basis(G)
        @test !isempty(basis)
        same = GKZSystem(A, b, w)
        b3 = parse_rational.(b)
        dependent = GKZSystem(vcat([A[2], A[1], A[3]], [[1, 2, 1, 2]]), vcat(b3[[2, 1, 3]], [b3[1] + b3[2]]), w)
        bad = GKZSystem(vcat(A, [[1, 2, 1, 2]]), vcat(b3, [b3[1] + b3[2] + 1]), w)
        shifted = GKZSystem(A, vcat([b3[1] + 1], b3[2:3]), w)
        @test is_consistent(dependent) && !is_consistent(bad)
        for S in basis
            @test check_series(G, S, 1)[1]
            @test check_series(same, S, 1)[1]
            @test check_series(dependent, S, 1)[1]
            @test !check_series(bad, S, 1)[1]
            @test !check_series(shifted, S, 1)[1]
        end
    end
end

@testset "series bases do not share the lattice data with the cache" begin
    G = GKZSystem([[1]], [0], [0])
    S = only(series_basis(G))
    @test series_string(S, 0) == "1"
    S.data.lambda[1] = 7
    R = only(series_basis(G))
    @test canonical_base(G) == [QQt[0]]
    @test series_string(R, 0) == "1"
    @test check_series(G, R, 1) == (true, 1)
    empty!(S.data.lambda)
    R = only(series_basis(G))
    @test series_string(R, 0) == "1"
    @test series_coefficient(R, [0]) == Dict(Int[0] => QQt(1))
    view(G) = [(S.data.lattice, S.data.lambda, S.degree, S.monomial, S.birth, S.log_degree, S.index,
        truncated_series(S, GKZSeries._relative_extent(S.data, S.w) + 2), series_string(S, 2),
        [series_coefficient(S, v) for I in sort(collect(keys(S.data.minimal_points))) for v in S.data.minimal_points[I]]) for S in series_basis(G)]
    function wreck!(S)
        L = S.data
        M = L.basis
        fill!(L.lambda, 7)
        isempty(L.U) || fill!(L.U, 0)
        fill!(L.V, 0)
        fill!(L.B, 7)
        fill!(L.kernel, 7)
        foreach(F -> empty!(F), L.good)
        empty!(L.omega)
        empty!(L.minimal_points)
        foreach(d -> (empty!(d.chosen); empty!(d.births)), L.degrees)
        empty!(L.degrees)
        empty!(M.coordinates)
        M.coordinates[[0]] = Dict(1 => QQt(7))
        M.table = nothing
        M.closure = nothing
        empty!(M.minimal)
        empty!(L.groups)
        return nothing
    end
    gauss = ([[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1]], [0, 0, 0], [0, 0, 0, 1])
    cases = [gauss,
        ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"]),
        ([[1, 1, 1], [0, 2, 5]], ["1", "5"], ["0", "1", "0"]),
        ([[1, 1]], ["1/2"], ["0", "1"])]
    for (A, b, w) in cases
        expected = view(GKZSystem(A, b, w))
        G = GKZSystem(A, b, w)
        B = series_basis(G)
        @test all(S -> any(T -> T.data === S.data, B), B)
        @test all(S -> all(T -> (T.data === S.data) == (T.data.lattice == S.data.lattice), B), B)
        @test all(S -> all(T -> T.data !== S.data, series_basis(G)), B)
        foreach(S -> series_string(S, 1), B)
        foreach(wreck!, B)
        @test view(G) == expected
        @test all(S -> check_series(G, S, 1)[1], series_basis(G))
        @test [L.U for L in exponent_lattices(G)] == [L.U for L in exponent_lattices(GKZSystem(A, b, w))]
        @test logarithmic_profile(G) == logarithmic_profile(GKZSystem(A, b, w))
    end
end
