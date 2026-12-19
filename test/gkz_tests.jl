const ERRORS = Dict("invalid" => GKZInputError, "unsupported" => GKZUnsupportedError)

@testset "GKZ fixture $(c.id)" for c in GKZ_CASES
    if c.status != "ok"
        @test_throws ERRORS[c.status] GKZSystem(c.A, c.beta, c.w)
        continue
    end
    G = GKZSystem(c.A, c.beta, c.w)
    @test is_consistent(G) == c.consistent
    @test system_rank(G) == c.rank
    @test normalized_volume(G) == c.normalized_volume
    @test triangulation(G) == c.facets
    @test logarithmic_profile(G) == c.logarithmic_profile
    @test holonomic_rank(G) == c.holonomic_rank
    @test rank_jump(G) == c.rank_jump
    @test euler_koszul_ranks(G) == c.euler_koszul_ranks
    @test logarithm_free_dimension(G) == c.logarithm_free_dimension
    Ls = exponent_lattices(G)
    @test length(Ls) == length(c.lattices)
    for (L, x) in zip(Ls, c.lattices)
        N = relative_face_module(L)
        @test L.label == parse_rational.(x.label)
        @test L.U == x.U
        @test L.simplex_count == x.simplex_count
        @test nforms(N) == x.e
        @test L.good_faces == x.good_faces
        @test logarithmic_profile(N) == x.profile
        @test euler_koszul_ranks(N) == x.euler_koszul_ranks
        A = [parse_rational(v) for v in hcat(c.A...)']
        @test A[G.rows, :] * L.lambda == G.beta[G.rows]
        @test all(v -> !isone(denominator(v)), L.lambda[L.U .+ 1])
    end
    @test sum((L.simplex_count for L in Ls); init=0) == (c.consistent ? c.normalized_volume : 0)
    S = simplex_indices(G)
    @test first.(S) == c.facets
    @test sum(last.(S); init=0) == c.normalized_volume
    for L in Ls
        @test first.(L.simplices) == [F for F in c.facets if issubset(L.U, F)]
        @test length(L.simplices) == L.simplex_count
        @test all(x -> x in S, L.simplices)
    end
    @test !c.consistent || all(count(L -> any(x -> x[1] == F, L.simplices), Ls) == k for (F, k) in S)
    ek = euler_koszul_ranks(G)
    @test holonomic_rank(G) - normalized_volume(G) == sum((isodd(p) ? ek[p+1] : -ek[p+1]) for p in 1:length(ek)-1; init=0) || !c.consistent
    @test rank_jump(G) == sum((isodd(p) ? ek[p+1] : -ek[p+1]) for p in 1:length(ek)-1; init=0)
    @test rank_jump(G) >= 0
    @test c.consistent || (rank_jump(G) == 0 && holonomic_rank(G) == 0 && isempty(lattice_contributions(G)))
    @test sum((x.excess for x in lattice_contributions(G)); init=0) == rank_jump(G)
    if c.id == "gkz-quartic-jump"
        @test (holonomic_rank(G), normalized_volume(G), rank_jump(G)) == (5, 4, 1)
    end
end

@testset "GKZ ideals" begin
    G = GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["5", "1", "1", "4"])
    @test sort(initial_ideal(G)) == sort([[1, 0, 0, 1], [1, 0, 2, 0], [0, 1, 0, 2], [2, 0, 1, 0]])
    @test sort([a for (a, b) in toric_ideal(G)]) == sort(initial_ideal(G))
    @test all(sum(a) == sum(b) && [a[2] + 3a[3] + 4a[4]] == [b[2] + 3b[3] + 4b[4]] for (a, b) in toric_ideal(G))
    @test length(relative_face_modules(G)) == 2
    @test simplex_indices(G) == [([0, 1], 1), ([1, 2], 2), ([2, 3], 1)]
    @test simplex_indices(GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"])) == [([0, 1], 1), ([1, 3], 3)]
    @test logarithmic_profile.(relative_face_modules(G)) == [[4, 0, 0], [1]]
    @test isempty(toric_ideal(GKZSystem([[1, 1], [0, 1]], ["0", "0"], ["0", "0"])))
end

@testset "GKZ invariance" begin
    base = GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["5", "1", "1", "4"])
    rowop = GKZSystem([[1, 1, 1, 1], [1, 2, 4, 5]], ["1", "3"], ["5", "1", "1", "4"])
    shifted = GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["7/2", "-1/2", "-1/2", "5/2"])
    for G in (rowop, shifted)
        @test logarithmic_profile(G) == logarithmic_profile(base)
        @test euler_koszul_ranks(G) == euler_koszul_ranks(base)
        @test triangulation(G) == triangulation(base)
        @test [L.label for L in exponent_lattices(G)] == [L.label for L in exponent_lattices(base)]
        @test [L.good_faces for L in exponent_lattices(G)] == [L.good_faces for L in exponent_lattices(base)]
    end
    perm = [3, 0, 2, 1]
    permuted = GKZSystem([[1, 1, 1, 1], [4, 0, 3, 1]], ["1", "2"], ["4", "5", "1", "1"])
    @test logarithmic_profile(permuted) == logarithmic_profile(base)
    @test euler_koszul_ranks(permuted) == euler_koszul_ranks(base)
    @test sort([sort([perm[v+1] for v in F]) for F in triangulation(permuted)]) == triangulation(base)
    coarse = GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"])
    @test holonomic_rank(coarse) == holonomic_rank(base)
    @test euler_koszul_ranks(coarse) == euler_koszul_ranks(base)
    @test normalized_volume(coarse) == normalized_volume(base)
end

@testset "fake indicial ideal" begin
    G = GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["5", "1", "1", "4"])
    F = fake_indicial_ideal(G)
    @test F[1] == [([1, 0, 0, 0], 1), ([0, 1, 0, 0], 1), ([0, 0, 1, 0], 1), ([0, 0, 0, 1], 1), ([0, 0, 0, 0], -1)]
    @test F[2] == [([0, 1, 0, 0], 1), ([0, 0, 1, 0], 3), ([0, 0, 0, 1], 4), ([0, 0, 0, 0], -2)]
    k = findfirst(==([1, 0, 2, 0]), initial_ideal(G))
    @test F[2+k] == [([1, 0, 2, 0], 1), ([1, 0, 1, 0], -1)]
    for c in GKZ_CASES
        c.status == "ok" || continue
        H = GKZSystem(c.A, c.beta, c.w)
        gens = fake_indicial_ideal(H)
        if !is_consistent(H)
            @test gens == [[(zeros(Int, length(c.w)), 1)]]
            @test isempty(fake_exponents(H))
            continue
        end
        @test length(gens) == system_rank(H) + length(initial_ideal(H))
        for v in fake_exponents(H), f in gens
            @test iszero(sum(c * prod(v[j]^e[j] for j in eachindex(e)) for (e, c) in f))
        end
    end
end

@testset "repeated columns and codimension four" begin
    R = GKZSystem([[1, 1, 1], [0, 0, 1]], ["1/2", "1/3"], ["1", "0", "0"])
    @test holonomic_rank(R) == 1
    @test normalized_volume(R) == 1
    @test triangulation(R) == [[1, 2]]
    @test simplex_indices(R) == [([1, 2], 1)]
    @test fake_exponents(R) == [[0 // 1, 1 // 6, 1 // 3]]
    @test euler_koszul_ranks(R) == [1, 0, 0]
    @test holonomic_rank(GKZSystem([[1, 1, 1], [0, 0, 1]], ["0", "0"], ["1", "0", "0"])) == 1
    for beta in (["0", "0"], ["1/2", "1/3"], ["-1", "-2"], ["2", "7"])
        C = GKZSystem([[1, 1, 1, 1, 1, 1], [0, 1, 2, 3, 4, 5]], beta, ["0", "1", "3", "7", "15", "31"])
        @test normalized_volume(C) == 5
        @test triangulation(C) == [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5]]
        @test holonomic_rank(C) == 5
        @test euler_koszul_ranks(C) == [5, 0, 0]
    end
end

@testset "profile counted from the faces" begin
    general(G) = begin
        P = zeros(Int, system_rank(G) + 1)
        for L in G.lattices
            Q = logarithmic_profile(L.module_)
            P[1:length(Q)] .+= Q
        end
        P
    end
    product(a, b, w) = GKZSystem([[Int(r <= a ? i == r : j == r - a - 1) for i in 0:a for j in 0:b] for r in 0:a+b], zeros(Int, a + b + 1), w)
    W = [9214, 92069, -97335, -21714, -3424, -49233, -29157, 48375, 14354, -57615, -2204, -67425]
    for (G, want) in [(product(1, 5, W), [1, 5, 0, 0, 0, 0, 0, 0]), (product(2, 3, W), [1, 6, 3, 0, 0, 0, 0]), (product(1, 2, W[1:6]), [1, 2, 0, 0, 0])]
        @test all(L -> GKZSeries._counted_profile(G, L) !== nothing, G.lattices)
        @test logarithmic_profile(G) == want
        @test holonomic_rank(G) == sum(want)
        @test rank_jump(G) == 0
        @test all(L -> isempty(L.module_.supports) && isempty(L.module_.degrees), G.lattices)
        @test general(G) == want
        @test euler_koszul_ranks(G) == vcat(sum(want), zeros(Int, length(want) - 1))
    end
    Q = GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"])
    @test all(L -> GKZSeries._counted_profile(Q, L) === nothing, Q.lattices)
    @test rank_jump(Q) == 1
    C = GKZSystem([[1, 1, 1], [0, 2, 5]], ["1", "5"], ["0", "1", "0"])
    @test logarithmic_profile(C) == general(C)
    Z = GKZSystem([[1, 1, 1], [0, 1, 2]], ["0", "0"], ["0", "1", "0"])
    @test logarithmic_profile(Z) == general(Z)
    @test holonomic_rank(Z) == 2
end

@testset "lower hull by pivoting" begin
    Q = GKZSeries.QQ
    cases = [
        ([[1, 1, 1], [0, 1, 2]], ["0", "1", "0"]),
        ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "0", "10", "2"]),
        ([[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1]], ["0", "0", "0", "1"]),
        ([[1, 1, 1, 1, 1], [1, 2, 3, 1, 0], [2, 0, 0, 1, 3]], ["0", "3", "7", "1", "5"]),
        ([[1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1], [1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0]], ["0", "1", "3", "7", "2", "5"]),
        ([[1, 1, 1, 1, 0, 0, 0, 0], [0, 0, 0, 0, 1, 1, 1, 1], [1, 0, 0, 0, 1, 0, 0, 0], [0, 1, 0, 0, 0, 1, 0, 0], [0, 0, 1, 0, 0, 0, 1, 0]], ["0", "1", "3", "7", "2", "5", "11", "4"]),
        ([[1, 1, 1, 1, 1, 1, 1, 1], [0, 4, 4, 0, 3, 4, 0, 1], [0, 0, 4, 4, 0, 1, 3, 4]], ["101/100", "0", "1", "1/1000", "10", "10", "10", "10"]),
        ([[2, 2, 2]], ["3", "1", "2"]),
        ([[-1, -1, -1]], ["3", "1", "2"]),
        ([[1, 1, 1, 1], [0, 1, 1, 2]], ["0", "1", "3", "0"]),
        ([[1, 1, 1, 1], [0, 1, 1, 2]], ["0", "1/2", "1/3", "0"]),
    ]
    for (A, w) in cases
        G = GKZSystem(A, zeros(Int, length(A)), w)
        Ar = Matrix{Q}(G.A[G.rows, :])
        T = GKZSeries._pivot_triangulation(Ar, G.w)
        @test T.facets == GKZSeries._lower_hull_facets(Ar, G.w)
        @test T.facets == GKZSeries._stanley_reisner_facets(G.initial_monomials, length(G.w), size(Ar, 1))
        @test GKZSeries._stanley_reisner_walk(G.initial_monomials, length(G.w), T.facets[1]) == T.facets
        @test all(s -> T.dets[s] == abs(GKZSeries._det_qq(Ar[:, s .+ 1])), T.facets)
        cone = GKZSeries._cone_facets(G.A[G.rows, :])
        o = sortperm(cone.zero_sets)
        @test T.cone.zero_sets == cone.zero_sets[o]
        @test T.cone.normals == cone.normals[o]
        @test all(c -> gcd(c...) == 1, T.cone.normals)
    end
    A = Matrix{Q}([1 1 1; 0 1 2])
    @test_throws ErrorException GKZSeries._pivot_triangulation(A, Q[0, 0, 0])
    @test_throws GKZUnsupportedError GKZSystem([[1, 1, 1], [0, 1, 2]], ["0", "0"], ["0", "0", "0"])
    W = [9214, 92069, -97335, -21714, -3424, -49233, -29157, 48375, 14354, -57615, -2204, -67425, 13491, -31557, 47345, 64420, -54297, 60371, 45023, -51030, -6965, 93501, 92117, -76068, 39209]
    for (a, b) in [(1, 1), (1, 3), (2, 2), (2, 3), (3, 3), (4, 4)]
        A = Matrix{Q}(reduce(vcat, [permutedims([Q(r <= a ? i == r : j == r - a - 1) for i in 0:a for j in 0:b]) for r in 0:a+b]))
        T = GKZSeries._pivot_triangulation(A, Q.(W[1:(a+1)*(b+1)]))
        @test length(T.facets) == binomial(a + b, a)
        @test length(T.cone.normals) == a + b + 2
        @test all(isone, values(T.dets))
    end
end

@testset "lattice index from the Hermite form" begin
    big = 10^15
    cases = [
        ([[1, 1, 1], [0, 1, 2]], ["0", "0"], ["0", "1", "0"], [([0, 2], 2)], 2, 1),
        ([[1, 1, 1], [0, 3, 6]], ["0", "0"], ["0", "1", "0"], [([0, 2], 2)], 2, 3),
        ([[1, 1, 1], [0, 1, 2], [1, 2, 3]], ["0", "0", "0"], ["0", "1", "0"], [([0, 2], 2)], 2, 1),
        ([[1, 1, 1], [0, 1, 2], [1, 2, 3]], ["0", "0", "1"], ["0", "1", "0"], [([0, 2], 2)], 2, 1),
        ([[1, 1, 1], [2, 0, 1]], ["0", "0"], ["0", "0", "1"], [([0, 1], 2)], 2, 1),
        ([[1, 1], [0, 2]], ["0", "0"], ["0", "0"], [([0, 1], 1)], 1, 2),
        ([[1, 1, 1], [0, big, 2big]], ["0", "0"], ["0", "1", "0"], [([0, 2], 2)], 2, big),
    ]
    for (A, b, w, indices, volume, g) in cases
        G = GKZSystem(A, b, w)
        @test simplex_indices(G) == indices
        @test normalized_volume(G) == volume
        Ar = G.A[G.rows, :]
        @test GKZSeries._hermite_kernel(Ar)[1] == g
        d, n = size(Ar)
        @test g == gcd([numerator(GKZSeries._det_qq(Matrix{GKZSeries.QQ}(Ar[:, S .+ 1]))) for S in GKZSeries._subsets(collect(0:n-1), d)]...)
        is_consistent(G) && @test sum(L.simplex_count for L in G.lattices) == volume
    end
    qs(x) = isone(denominator(x)) ? string(numerator(x)) : string(numerator(x), "/", denominator(x))
    for (A, b, w) in [([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"]), ([[1, 1, 1, 1, 1, 1, 1, 1], [0, 4, 4, 0, 3, 4, 0, 1], [0, 0, 4, 4, 0, 1, 3, 4]], ["1", "2", "2"], ["101/100", "0", "1", "1/1000", "10", "10", "10", "10"])]
        G = GKZSystem(A, b, w)
        Ar = G.A[G.rows, :]
        d, n = size(Ar)
        @test GKZSeries._hermite_kernel(Ar)[1] == gcd([numerator(GKZSeries._det_qq(Matrix{GKZSeries.QQ}(Ar[:, S .+ 1]))) for S in GKZSeries._subsets(collect(0:n-1), d)]...)
        bq = [GKZSeries.parse_rational(x) for x in b]
        H = GKZSystem(vcat([3 .* A[1], A[2] .+ A[1]], A[3:end]), vcat([qs(3bq[1]), qs(bq[2] + bq[1])], b[3:end]), w)
        @test simplex_indices(H) == simplex_indices(G)
        @test normalized_volume(H) == normalized_volume(G)
        @test sum(L.simplex_count for L in G.lattices) == normalized_volume(G)
    end
end

@testset "reduced Groebner basis from the minimal nonfaces" begin
    Q = GKZSeries.QQ
    W = [9214, 92069, -97335, -21714, -3424, -49233, -29157, 48375, 14354, -57615, -2204, -67425, 13491, -31557, 47345, 64420]
    product_matrix(a, b) = [[Int(r <= a ? i == r : j == r - a - 1) for i in 0:a for j in 0:b] for r in 0:a+b]
    cases = [
        ([[1, 1, 1], [0, 1, 2]], ["0", "1", "0"], false),
        ([[1, 1, 1], [0, 1, 2]], ["0", "-1", "0"], true),
        ([[1, 1, 1], [0, 2, 4]], ["0", "-1", "0"], true),
        ([[1, 1, 1], [0, 1, 1]], ["0", "0", "1"], true),
        ([[1, 1, 1, 1], [0, 1, 1, 2]], ["0", "1", "3", "0"], false),
        ([[1, 1, 1, 1], [0, 1, 1, 2]], ["0", "-1", "3", "0"], true),
        ([[1, 1], [0, 2]], ["0", "0"], true),
        ([[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1]], ["0", "0", "0", "1"], true),
        ([[1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1], [1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0]], ["0", "1", "3", "7", "2", "5"], true),
        ([[1, 1, 1, 1, 0, 0, 0, 0], [0, 0, 0, 0, 1, 1, 1, 1], [1, 0, 0, 0, 1, 0, 0, 0], [0, 1, 0, 0, 0, 1, 0, 0], [0, 0, 1, 0, 0, 0, 1, 0]], ["0", "1", "3", "7", "2", "5", "11", "4"], true),
        (product_matrix(2, 2), string.(W[1:9]), true),
        (product_matrix(2, 3), string.(W[1:12]), true),
        (product_matrix(1, 3), ["1/2", "1/3", "0", "5/7", "2", "1/11", "3", "1"], true),
        ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "0", "10", "2"], false),
        ([[1, 1, 1, 1, 1, 1, 1, 1], [0, 4, 4, 0, 3, 4, 0, 1], [0, 0, 4, 4, 0, 1, 3, 4]], ["101/100", "0", "1", "1/1000", "10", "10", "10", "10"], false),
    ]
    for (A, w, unimodular) in cases
        G = GKZSystem(A, zeros(Int, length(A)), w)
        Ar = G.A[G.rows, :]
        g, kernel = GKZSeries._hermite_kernel(Ar)
        hull = GKZSeries._pivot_triangulation(Matrix{Q}(Ar), G.w)
        fast = GKZSeries._unimodular_groebner(Ar, G.w, hull, g)
        @test (fast !== nothing) == unimodular
        @test haskey(G.cache, :minimal_nonfaces) == unimodular
        fast === nothing && continue
        initial, generators, nonfaces, fvector = fast
        ini, gens = GKZSeries._toric_groebner(Ar, G.w, kernel)
        @test sort(initial) == sort(ini)
        @test sort(generators) == sort(gens)
        @test sort(initial_ideal(G)) == sort(ini)
        @test sort(toric_ideal(G)) == sort(gens)
        n = length(G.w)
        @test nonfaces == sort([[j - 1 for j in 1:n if e[j] > 0] for e in initial])
        @test sum(fvector) == length(GKZSeries._link_faces(G.facets, Int[]))
        for (e, u) in generators
            @test Ar * e == Ar * u
            @test sum(G.w .* e) > sum(G.w .* u)
            @test any(s -> issubset([j - 1 for j in 1:n if u[j] > 0], s), G.facets)
            F = [j - 1 for j in 1:n if e[j] > 0]
            @test all(e .<= 1)
            @test !any(s -> issubset(F, s), G.facets)
            @test all(v -> any(s -> issubset(setdiff(F, [v]), s), G.facets), F)
        end
    end
    @test isempty(toric_ideal(GKZSystem([[1, 1], [0, 2]], ["0", "0"], ["0", "0"])))
    @test_throws GKZUnsupportedError GKZSystem([[1, 1, 1], [0, 1, 2]], ["0", "0"], ["0", "0", "0"])
    @test_throws GKZUnsupportedError GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["4", "1", "1", "4"])
    G = GKZSystem(product_matrix(2, 2), zeros(Int, 5), string.(W[1:9]))
    L = G.lattices[1]
    N = L.module_
    shared = GKZSeries._quotient_context(N; shared=G.cache[:minimal_nonfaces])
    @test shared.nonfaces == GKZSeries._quotient_context(N).nonfaces
    @test GKZSeries._counted_profile(G, L) == logarithmic_profile(G)
end

@testset "a product of simplices with a tie first in degree three" begin
    A = [[1, 1, 1, 0, 0, 0, 0, 0, 0], [0, 0, 0, 1, 1, 1, 0, 0, 0], [0, 0, 0, 0, 0, 0, 1, 1, 1], [1, 0, 0, 1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0, 0, 1, 0]]
    @test_throws GKZUnsupportedError GKZSystem(A, zeros(Int, 5), ["3", "1", "4", "4", "0", "2", "0", "3", "0"])
    G = GKZSystem([[1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1], [1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0]], zeros(Int, 4), ["0", "1", "3", "7", "2", "5"])
    @test sort(initial_ideal(G)) == sort([[0, 1, 0, 1, 0, 0], [0, 0, 1, 1, 0, 0], [0, 1, 0, 0, 0, 1]])
end

@testset "large weights on homogeneous toric fibers" begin
    A = [[1, 1, 1, 1], [0, 1, 4, 5]]
    w = [1, 0, 10, 2]
    m = big(typemax(Int64)) ÷ 40
    G = GKZSystem(A, [0, 0], w)
    expected = [[4, 0, 0, 1], [0, 1, 1, 0], [3, 0, 1, 0], [2, 0, 2, 0], [1, 0, 3, 0], [0, 0, 4, 0]]
    for u in (m .* w, m .* w + A[2], (m .* w + A[2]) .// 7)
        H = GKZSystem(A, [0, 0], u)
        @test H.w == u
        @test triangulation(H) == [[0, 1], [1, 3]]
        @test sort(initial_ideal(H)) == sort(expected)
        @test sort(toric_ideal(H)) == sort(toric_ideal(G))
        @test sort(fake_exponents(H)) == sort(fake_exponents(G))
        @test sort(actual_exponents(H)) == sort(actual_exponents(G))
        M = GKZSeries._integer_matrix(A)
        @test sort(first(GKZSeries._toric_groebner_plain(M, H.w))) == sort(expected)
        @test sort(first(GKZSeries._toric_groebner_steps(M, H.w, GKZSeries.kernel_basis_zz(M); combined=false))) == sort(expected)
    end
    u = [1, 0, 0, 1]
    @test sort(initial_ideal(GKZSystem(A, [0, 0], (typemax(Int64) ÷ 4) .* u))) == sort(initial_ideal(GKZSystem(A, [0, 0], u)))
    @test_throws GKZResourceLimitError GKZSystem(A, [0, 0], [0, 0, m, 1])
    @test_throws GKZResourceLimitError GKZSeries._toric_groebner(BigInt[1 1 1; 0 1 2^34], GKZSeries.QQ[0, 1, 0])
    @test_throws GKZUnsupportedError GKZSystem(A, [0, 0], m .* A[2])
end

@testset "toric ideal with a reduced kernel basis and fewer saturation variables" begin
    Q = GKZSeries.QQ
    @test !GKZSeries._invertible_closure([BigInt[1, -2, 1]], [1], 3)
    @test GKZSeries._invertible_closure([BigInt[1, -2, 1]], [2], 3)
    @test GKZSeries._saturation_set([BigInt[1, -2, 1]], 3) == [2]
    cases = [
        ([[1, 1, 1, 1, 1, 1, 1, 1], [0, 4, 4, 0, 3, 4, 0, 1], [0, 0, 4, 4, 0, 1, 3, 4]], ["101/100", "0", "1", "1/1000", "10", "10", "10", "10"]),
        ([[1, 1, 1, 1, 1], [1, 2, 3, 1, 0], [2, 0, 0, 1, 3]], ["0", "3", "7", "1", "5"]),
        ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "0", "10", "2"]),
        ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1/2", "0", "10/3", "2"]),
        ([[1, 1, 1], [0, 1000000, 2000000]], ["0", "1", "0"]),
        ([[1, 1, 1, 1, 1], [0, 1, 5, 10, 11]], ["10", "6", "5", "8", "8"]),
        ([[1, 1, 1, 1], [0, 1, 3, 4]], ["4", "1", "1", "4"]),
    ]
    for (A, w) in cases
        M = GKZSeries._integer_matrix(A)
        wt = [GKZSeries.parse_rational(x) for x in w]
        g, kernel = GKZSeries._hermite_kernel(M)
        red = GKZSeries._lll_rows(kernel)
        @test all(u -> iszero(M * u), red)
        @test GKZSeries._same_lattice(red, kernel, size(M, 2))
        @test GKZSeries._invertible_closure(red, GKZSeries._saturation_set(red, size(M, 2)), size(M, 2))
        outcome(f) = try f() catch err; err isa GKZUnsupportedError ? :unsupported : rethrow() end
        plain = outcome(() -> GKZSeries._toric_groebner_plain(M, wt, kernel))
        for (l, p, c) in [(true, false, false), (false, true, false), (false, false, true), (true, true, true)]
            r = outcome(() -> GKZSeries._toric_groebner_steps(M, wt, kernel; lll=l, partial=p, combined=c))
            if plain === :unsupported
                @test r === :unsupported
            else
                @test r !== :unsupported && sort(r[1]) == sort(plain[1]) && sort(r[2]) == sort(plain[2])
            end
        end
    end
    @test isempty(GKZSeries._toric_groebner(BigInt[1 1; 0 1], Q[0, 0])[1])
end

@testset "rational normal curve by a stack on the lower hull and matchings by degree" begin
    Q = GKZSeries.QQ
    curve(A) = GKZSeries._rational_normal_curve(GKZSeries._integer_matrix(A))
    @test curve([[1, 1, 1, 1], [0, 1, 2, 3]]) == [1, 2, 3, 4]
    @test curve([[1, 1, 1, 1], [3, 0, 2, 1]]) == [1, 3, 4, 2]
    @test curve([[1, 1, 1], [0, 2, 4]]) == [1, 2, 3]
    @test curve([[5, 7, 9, 11], [1, 1, 1, 1]]) == [1, 2, 3, 4]
    @test curve([[1, 1, 1, 1], [0, 1, 3, 4]]) === nothing
    @test curve([[1, 1, 1, 1], [0, 1, 1, 2]]) === nothing
    @test curve([[1, 1, 1], [0, 1, 0], [0, 0, 1]]) === nothing
    @test_throws GKZUnsupportedError GKZSystem([[1, 1, 1, 1], [0, 1, 2, 3]], ["0", "0"], ["0", "1", "2", "0"])
    G = GKZSystem([[1, 1, 1, 1], [0, 1, 2, 3]], ["0", "0"], ["0", "1", "3", "0"])
    @test G.facets == [[0, 3]]
    @test sort(initial_ideal(G)) == sort([[1, 0, 1, 0], [0, 1, 1, 0], [0, 0, 2, 0], [0, 3, 0, 0]])
    @test sort(toric_ideal(G)) == sort([([1, 0, 1, 0], [0, 2, 0, 0]), ([0, 1, 1, 0], [1, 0, 0, 1]), ([0, 0, 2, 0], [0, 1, 0, 1]), ([0, 3, 0, 0], [2, 0, 0, 1])])
    @test normalized_volume(G) == 3
    G = GKZSystem([[1, 1, 1, 1], [0, 1, 2, 3]], ["0", "0"], ["0", "-1", "-1", "0"])
    @test G.facets == [[0, 1], [1, 2], [2, 3]]
    @test haskey(G.cache, :minimal_nonfaces)
    @test sort(initial_ideal(G)) == sort([[1, 0, 1, 0], [1, 0, 0, 1], [0, 1, 0, 1]])
    W = [9214, 92069, -97335, -21714, -3424, -49233, -29157, 48375, 14354, -57615, -2204, -67425, 13491, -31557, 47345, 64420]
    for n in [11, 16]
        G = GKZSystem([ones(Int, n), collect(0:n-1)], ["0", "0"], string.(W[1:n]))
        @test (length(G.facets), length(toric_ideal(G)), maximum(sum(e) for e in initial_ideal(G))) == (n == 11 ? (3, 50, 3) : (4, 113, 3))
    end
    for (A, w) in [([[1, 1, 1, 1, 1], [4, 0, 3, 1, 2]], ["2", "7", "1/2", "-3", "5/3"]), ([[2, 5, 8, 11, 14], [1, 2, 3, 4, 5]], ["0", "3", "1", "4", "1"]), ([[2, 5, 8, 11, 14], [1, 2, 3, 4, 5]], ["0", "3", "1", "5", "1"]), ([[1, 1, 1, 1, 1, 1], [0, 1, 2, 3, 4, 5]], ["9", "0", "0", "1", "7", "3"])]
        M = GKZSeries._integer_matrix(A)
        Ar = M[GKZSeries._independent_rows(Matrix{Q}(M)), :]
        wt = [GKZSeries.parse_rational(x) for x in w]
        order = GKZSeries._rational_normal_curve(Ar)
        @test order !== nothing
        outcome(f) = try f() catch err; err isa GKZUnsupportedError ? :unsupported : rethrow() end
        plain = outcome(() -> GKZSeries._toric_groebner_plain(Ar, wt, GKZSeries._hermite_kernel(Ar)[2]))
        fast = outcome(() -> GKZSeries._rnc_groebner(wt, order))
        @test (plain === :unsupported) == (fast === :unsupported)
        plain === :unsupported && continue
        @test sort(fast[1]) == sort(plain[1]) && sort(fast[2]) == sort(plain[2])
        h1 = GKZSeries._pivot_triangulation(Matrix{Q}(Ar), wt)
        h2 = GKZSeries._rnc_triangulation(Ar, wt, order)
        @test h1.facets == h2.facets && h1.cone.normals == h2.cone.normals && h1.cone.zero_sets == h2.cone.zero_sets
        @test all(s -> h1.dets[s] == h2.dets[s], h1.facets)
    end
    counts = Int[]
    GKZSeries._rnc_groebner(Q[0, 3, 1, 5, 1], [1, 2, 3, 4, 5]; counts=counts)
    @test length(counts) == 4
    @test_throws GKZUnsupportedError GKZSeries._rnc_groebner(Q[0, 3, 1, 4, 1], [1, 2, 3, 4, 5])
end

@testset "preprocessing of (A, w) reused over beta" begin
    A = [[1, 1, 1, 1], [0, 1, 3, 4]]
    w = ["1", "0", "10", "2"]
    before = copy(GKZSeries._BUILD_COUNTS)
    P = GKZPreprocessing(A, w)
    for b in (["1", "2"], ["1/2", "1/3"], ["0", "0"], ["1", "3"])
        G = GKZSystem(P, b)
        H = GKZSystem(A, b, w)
        @test triangulation(G) == triangulation(H)
        @test sort(initial_ideal(G)) == sort(initial_ideal(H))
        @test [(L.label, L.U, L.eta, L.good_faces) for L in exponent_lattices(G)] == [(L.label, L.U, L.eta, L.good_faces) for L in exponent_lattices(H)]
        @test holonomic_rank(G) == holonomic_rank(H)
        G.facets[1] = [-1]
    end
    @test GKZSeries._BUILD_COUNTS[:triangulation] - before[:triangulation] == 5
    @test GKZSystem(P, ["1", "2"]).facets == GKZSystem(A, ["1", "2"], w).facets
    @test_throws GKZInputError GKZSystem(P, ["1", "2", "3"])
    @test_throws GKZUnsupportedError GKZPreprocessing([[1, 1, 1], [0, 1, 2]], ["0", "0", "0"])
    @test_throws GKZInputError GKZPreprocessing([[1, 1, 1], [0, 1, 2]], ["0", "0"])
    D = GKZPreprocessing([[1, 1, 1], [0, 1, 2], [1, 2, 3]], ["0", "-1", "0"])
    @test is_consistent(GKZSystem(D, ["1", "2", "3"]))
    @test !is_consistent(GKZSystem(D, ["1", "2", "4"]))
end

@testset "minimal points of strata by flows on a product of simplices" begin
    A = [[Int(k == i) for i in 0:2 for j in 0:2] for k in 0:2]
    append!(A, [[Int(k == j) for i in 0:2 for j in 0:2] for k in 0:2])
    w = ["0", "1", "1", "1", "0", "1", "1", "1", "0"]
    G = GKZSystem(A, zeros(Int, 6), w)
    @test haskey(G.cache, :product_cells)
    L = GKZSeries.series_data(G)[1]
    @test L.omega[[0, 4, 8]] == 3
    @test L.minimal_points[[0, 4, 8]] == [GKZSeries.QQ[-1, 0, 1, 1, -1, 0, 0, 1, -1], GKZSeries.QQ[-1, 1, 0, 0, -1, 1, 1, 0, -1]]
    H = GKZSystem(A, [1, 0, 0, 1, 0, 0], w)
    K = deepcopy(H)
    delete!(K.cache, :product_cells)
    @test [(S.omega, S.minimal_points, S.lambda) for S in GKZSeries.series_data(H)] == [(S.omega, S.minimal_points, S.lambda) for S in GKZSeries.series_data(K)]
    half = GKZSystem(A, ["1/2", "1/2", "0", "1/2", "1/2", "0"], w)
    @test all(L -> GKZSeries._flow_cells(half, L) === nothing, half.lattices)
    @test !haskey(GKZSystem([[1, 1, 1], [0, 1, 2]], [0, 0], ["0", "-1", "0"]).cache, :product_cells)
end

@testset "logarithmic profile by half-open cones" begin
    square = [[1, 1, 0, 0], [0, 0, 1, 1], [1, 0, 1, 0], [0, 1, 0, 1]]
    P = GKZPreprocessing(square, ["0", "1", "2", "4"])
    @test GKZSeries._half_open_applies(P, GKZSeries.QQ[0, 0, 0, 0])
    @test logarithmic_profile(P, [0, 0, 0, 0]) == [1, 1, 0, 0]
    @test holonomic_rank(P, [0, 0, 0, 0]) == 2
    rows = [[Int(i == r) for i in 0:2 for j in 0:2] for r in 0:2]
    cols = [[Int(j == r) for i in 0:2 for j in 0:2] for r in 0:2]
    Q = GKZPreprocessing(vcat(rows, cols), string.([9214, 92069, -97335, -21714, -3424, -49233, -29157, 48375, 14354]))
    @test logarithmic_profile(Q, zeros(Int, 6)) == [1, 4, 1, 0, 0, 0]
    cubic = GKZPreprocessing([[1, 1, 1, 1], [0, 1, 2, 3]], ["0", "-1", "-1", "0"])
    @test logarithmic_profile(cubic, [0, 0]) == [1, 2, 0]
    @test logarithmic_profile(cubic, [2, 3]) == [1, 2, 0]
    conic = GKZPreprocessing([[1, 1, 1], [0, 1, 2]], ["0", "-1", "0"])
    @test !GKZSeries._half_open_applies(conic, GKZSeries.QQ[-1, 0])
    @test logarithmic_profile(conic, [-1, 0]) == logarithmic_profile(GKZSystem([[1, 1, 1], [0, 1, 2]], [-1, 0], ["0", "-1", "0"]))
    @test !GKZSeries._half_open_applies(conic, GKZSeries.QQ[1//2, 0])
    @test_throws GKZInputError logarithmic_profile(conic, [0, 0, 0])
end

@testset "integer walk over a unimodular triangulation" begin
    rows = [[Int(i == r) for i in 0:2 for j in 0:2] for r in 0:2]
    cols = [[Int(j == r) for i in 0:2 for j in 0:2] for r in 0:2]
    product = vcat(rows, cols)
    w = string.([9214, 92069, -97335, -21714, -3424, -49233, -29157, 48375, 14354])
    P = GKZPreprocessing(product, w)
    @test P.stored[:half_open_profile] == [1, 4, 1, 0, 0, 0]
    @test P.stored[:face_vector] == [1, 9, 27, 37, 24, 6]
    @test length(P.facets) == 6 && P.volume == 6
    @test isempty(P.residues)
    G = GKZSystem(P, zeros(Int, 6))
    @test length(P.residues) == 6
    @test length(G.lattices[1].good_faces) == 104
    @test logarithmic_profile(G) == [1, 4, 1, 0, 0, 0]
    @test initial_ideal(G) == initial_ideal(GKZSystem(product, zeros(Int, 6), w))
    @test all(s -> !any(t -> t === s, P.facets), first.(G.lattices[1].simplices))
    A = [[1, 1, 1, 1, 1], [1, 2, 2, 4, 3], [0, 0, 1, 0, 0]]
    v = ["0", "-15", "4", "12", "-5"]
    M = GKZSeries._integer_matrix(A)
    Ar = M[GKZSeries._independent_rows(Matrix{GKZSeries.QQ}(M)), :]
    g, _ = GKZSeries._hermite_kernel(Ar)
    wq = [GKZSeries.parse_rational(x) for x in v]
    @test GKZSeries._integer_walk(Ar, Matrix{GKZSeries.QQ}(Ar), wq, g) === nothing
    Q = GKZPreprocessing(A, v)
    @test !haskey(Q.stored, :half_open_profile) && haskey(Q.stored, :minimal_nonfaces)
    @test logarithmic_profile(Q, [0, 0, 0]) == logarithmic_profile(GKZSystem(A, [0, 0, 0], v))
end

@testset "half-open cones decided by the facet normals" begin
    A = [[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1]]
    P = GKZPreprocessing(A, [0, 0, 0, 1])
    for m in (0, 1, 30, 60, big(2)^62, big(2)^100)
        b = [m, 0, 0]
        @test GKZSeries._half_open_applies(P, GKZSeries.parse_rational.(b))
        @test logarithmic_profile(P, b) == [1, 1, 0, 0]
        @test holonomic_rank(P, b) == 2
    end
    alloc(b) = (GKZSeries._half_open_applies(P, b); @allocated GKZSeries._half_open_applies(P, b))
    sizes = [alloc(GKZSeries.parse_rational.([m, 0, 0])) for m in (0, 30, 60, big(2)^62)]
    @test maximum(sizes) <= 2 * minimum(sizes)
    @test maximum(sizes) < 1_000_000
    old(P, bq) = GKZSeries._consistent(P.MQ, bq) &&
        all(x -> isone(denominator(x)), GKZSeries._inverse_qq(P.ArQ[:, P.facets[1] .+ 1]) * bq[P.rows]) &&
        GKZSeries._in_semigroup(P.Ar, P.cone, numerator.(bq[P.rows]), Int[], Dict{Any,Bool}())
    member(P, bq) = all(x -> isone(denominator(x)), bq[P.rows]) &&
        GKZSeries._signed_member([P.Ar[:, j] for j in axes(P.Ar, 2)], numerator.(bq[P.rows]), Dict())
    pm(a, b) = [[Int(r <= a ? i == r : j == r - a - 1) for i in 0:a for j in 0:b] for r in 0:a+b]
    configurations = [
        (A, [0, 0, 0, 1], Iterators.product(-1:3, -1:2, -1:2)),
        (pm(1, 2), [0, 1, 3, 2, 0, 1], Iterators.product(-1:2, -1:1, 0:1, -1:1)),
        ([[1, 1, 1, 1], [0, 1, 2, 3]], [0, -1, -1, 0], Iterators.product(-1:3, -2:8)),
        ([[1, 1, 1], [0, 1, 2], [1, 2, 3]], [0, -1, 0], [(x, y, x + y + t) for x in -1:3 for y in -2:5 for t in -1:1]),
        ([[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1], [1, 2, 1, 2]], [0, 0, 0, 1], [(x, y, z, x + y + t) for x in -1:2 for y in -1:2 for z in -1:1 for t in 0:1]),
    ]
    applied = 0
    rejected = 0
    for (M, w, grid) in configurations
        Q = GKZPreprocessing(M, w)
        @test all(x -> x[2] == 1, Q.indices)
        betas = vec(Any[collect(t) for t in grid])
        push!(betas, vcat(["1/2"], fill("0", length(M) - 1)))
        for b in betas
            bq = GKZSeries.parse_rational.(b)
            new = GKZSeries._half_open_applies(Q, bq)
            @test new == old(Q, bq)
            @test new == (GKZSeries._consistent(Q.MQ, bq) && member(Q, bq))
            @test logarithmic_profile(Q, b) == logarithmic_profile(GKZSystem(Q, b))
            new ? (applied += 1) : (rejected += 1)
        end
    end
    @test applied > 50 && rejected > 50
    D = vcat(A, [[1, 2, 1, 2]])
    Q = GKZPreprocessing(D, [0, 0, 0, 1])
    for b in ([1, 0, 0, 2], [1, 1, 0, 3], [-1, 0, 0, 0])
        @test !GKZSeries._half_open_applies(Q, GKZSeries.parse_rational.(b))
        @test logarithmic_profile(Q, b) == [0, 0, 0, 0]
        @test holonomic_rank(Q, b) == 0
    end
    @test GKZSeries._half_open_applies(Q, GKZSeries.parse_rational.([1, 0, 0, 1]))
    @test logarithmic_profile(Q, [1, 0, 0, 1]) == [1, 1, 0, 0]
    on_facet = [2, 1, 0]
    outside = [-1, 0, 0]
    off_lattice = ["1/2", "0", "0"]
    @test GKZSeries._half_open_applies(P, GKZSeries.parse_rational.(on_facet))
    @test !GKZSeries._half_open_applies(P, GKZSeries.parse_rational.(outside))
    @test !GKZSeries._half_open_applies(P, GKZSeries.parse_rational.(off_lattice))
    @test !GKZSeries._half_open_applies(P, GKZSeries.parse_rational.([big(2)^62, big(2)^62 + 1, 0]))
end

@testset "relative face modules do not return their caches" begin
    fresh() = GKZSystem([[1, 1], [0, 1]], [-1, 0], [0, 0])
    function snapshot(G)
        N = only(relative_face_modules(G))
        return (table=interval_homology_table(N), faces=good_faces(N), minimal=minimal_good_faces(N), births=births(N),
            consistent=is_consistent(G), profile=logarithmic_profile(G), rank=holonomic_rank(G), jump=rank_jump(G))
    end
    want = snapshot(fresh())
    @test (want.consistent, want.profile, want.rank, want.jump) == (true, [1, 0, 0], 1, 0)
    G = fresh()
    N = only(relative_face_modules(G))
    T = interval_homology_table(N)
    @test !isempty(T)
    empty!(T)
    @test snapshot(G) == want
    T = interval_homology_table(N)
    T[first(keys(T))] = 7
    T[(9, 9, 9, 9)] = 1
    @test snapshot(G) == want
    empty!(interval_homology_table(N))
    @test snapshot(G) == want
    mutations = [N -> (first(good_faces(N))[1] = 9), N -> (first(minimal_good_faces(N))[1] = 9),
        N -> (first(first(births(N)))[1] = 9), N -> empty!(first(good_faces(N))), N -> push!(first(minimal_good_faces(N)), 1),
        N -> empty!(good_faces(N)), N -> empty!(births(N))]
    for mutate! in mutations
        G = fresh()
        N = only(relative_face_modules(G))
        mutate!(N)
        @test snapshot(G) == want
        mutate!(N)
        @test snapshot(G) == want
        mutate!(N)
        @test snapshot(G) == snapshot(fresh())
    end
end

@testset "heights divided by their gcd in the semigroup membership" begin
    function probe(m)
        P = GKZPreprocessing([[1, 1], [0, m]], [0, 0])
        b = [1, 0]
        direct = logarithmic_profile(P, b)
        GKZSystem(P, b)
        bytes = @allocated G = GKZSystem(P, b)
        return direct, logarithmic_profile(G), holonomic_rank(G), bytes
    end
    probe(1)
    sizes = Int[]
    for m in (10_000, 100_000, 10_000_001, big(2)^64)
        direct, profile, rank, bytes = probe(m)
        @test direct == [1, 0, 0]
        @test profile == [1, 0, 0]
        @test rank == 1
        push!(sizes, bytes)
    end
    @test maximum(sizes) <= 2 * minimum(sizes)
    @test maximum(sizes) < 1_000_000
    member(gens, b) = GKZSeries._signed_member([BigInt.(g) for g in gens], BigInt.(b), Dict())
    h = big(2)^64
    @test member([[h]], [h])
    @test member([[h]], [3h])
    @test !member([[h]], [h + 1])
    @test !member([[h]], [2h - 1])
    @test !member([[2]], [big(2)^100 + 1])
    @test !member([[6], [10]], [big(2)^100 + 1])
    brute1(t) = any(4a + 6b + 9c == t for a in 0:t÷4 for b in 0:t÷6 for c in 0:t÷9)
    shared = Dict()
    @test all(t -> GKZSeries._signed_member([BigInt[4], BigInt[6], BigInt[9]], BigInt[t], shared) == brute1(t), -3:60)
    reducer = GKZSeries._LatticeReducer([BigInt[0, 2]], 2)
    others = Tuple{Vector{BigInt},BigInt}[(BigInt[1, 1], big(4)), (BigInt[1, 0], big(6)), (BigInt[0, 1], big(9))]
    brute2(x, y, t) = any(4a + 6b + 9c == t && a + b == x && iseven(a + c - y) for a in 0:max(t ÷ 4, 0) for b in 0:max(t ÷ 6, 0) for c in 0:max(t ÷ 9, 0))
    @test all(GKZSeries._height_reach(reducer, others, BigInt[x, y], big(t)) == brute2(x, y, t) for x in 0:5, y in -1:2, t in -1:40)
    scaled = [(g, h * s) for (g, s) in others]
    @test all(GKZSeries._height_reach(reducer, scaled, BigInt[x, y], h * t) == brute2(x, y, t) for x in 0:5, y in -1:2, t in 0:40)
    @test !GKZSeries._height_reach(reducer, scaled, BigInt[2, 0], h * 8 + 2)
    limit = GKZSeries._HEIGHT_SEARCH_LIMIT
    @test_throws GKZResourceLimitError member([[2]], [2 * (limit + 1)])
    @test_throws GKZResourceLimitError member([[h]], [h * (limit + 1)])
    @test_throws GKZResourceLimitError member([[2]], [big(2)^100])
    @test_throws GKZResourceLimitError member([[1]], [limit + 1])
end

@testset "zero right-hand side of the semigroup membership" begin
    cache = Dict()
    @test GKZSeries._signed_member([BigInt[1, 0], BigInt[0, 1], BigInt[-1, -1]], BigInt[0, 0], cache)
    @test isempty(cache)
    @test GKZSeries._signed_member(Vector{BigInt}[], BigInt[0, 0], cache)
    @test !GKZSeries._signed_member(Vector{BigInt}[], BigInt[0, 1], cache)
    P = GKZPreprocessing([[1, 1, 1, 1], [0, 1, 3, 4]], [1, 0, 10, 2])
    cache = Dict{Any,Bool}()
    @test GKZSeries._in_semigroup(P.Ar, P.cone, BigInt[0, 0], [1], cache)
    @test isempty(cache)
    A = BigInt[1 1; 0 1]
    @test !GKZSeries._feasible_support(A, BigInt[0, 0], Int[], [0, 1], [0], Dict())
    @test GKZSeries._feasible_support(A, BigInt[0, 0], Int[], [0, 1], Int[], Dict())
    @test GKZSeries._signed_member([BigInt[1, 0], BigInt[-1, 0], BigInt[0, 1]], BigInt[2, 0], Dict())
    @test !GKZSeries._signed_member([BigInt[1, 0], BigInt[-1, 0], BigInt[0, 1]], BigInt[0, -1], Dict())
    for (m, terms) in ((3, nothing), (7, 4608))
        eye(k) = [Int(i == j) for i in 1:k, j in 1:k]
        A = hcat(eye(m + 2), vcat(ones(Int, 2, m), -eye(m)))
        b = vcat([-1 // 3, -1 // 5], fill(-1 // 2, m))
        w = vcat(zeros(Int, m + 2), ones(Int, m))
        G = GKZSystem(A, b, w)
        @test holonomic_rank(G) == 2^m
        S = series_basis(G)
        @test length(S) == 2^m
        terms === nothing || @test sum(s -> length(truncated_series(s, 2)), S) == terms
    end
end
