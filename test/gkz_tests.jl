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
