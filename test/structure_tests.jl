include(joinpath(@__DIR__, "fixtures", "gkz_structure.jl"))

svec(v) = Rational{BigInt}[parse_rational(String(x)) for x in v]
iv(v) = Int[Int(x) for x in v]

@testset "Structure fixtures" begin
    for c in STRUCTURE_CASES
        @testset "$(c.id)" begin
            G = GKZSystem(iv.(c.A), String.(c.beta), String.(c.w))
            C = lattice_contributions(G)
            @test length(C) == length(c.contributions)
            for (x, y) in zip(C, c.contributions)
                @test x.lattice == y.lattice
                @test x.simplex_count == y.simplex_count
                @test x.profile == iv(y.profile)
                @test x.ranks == iv(y.ranks)
                @test x.excess == y.excess
                @test x.cohen_macaulay == y.cohen_macaulay
            end
            S = spectral_sequence(G; verify=true)
            @test S.ranks == iv(c.spectral.ranks)
            @test S.E_infinity == Dict((p, a, D) => v for (p, a, D, v) in c.spectral.E_infinity)
            @test S.coefficient_images == Dict((a, D) => v for (a, D, v) in c.spectral.coefficient_images)
            @test S.cancellation_pages == iv(c.spectral.cancellation_pages)
            @test S.pages[end] == Dict((a, p, D) => v for (p, a, D, v) in c.spectral.E_infinity)
            H = parameter_neighborhood(G)
            @test H.epsilon == parse_rational(c.neighborhood.epsilon)
            @test H.jump_arrangement == [iv(s) for s in c.neighborhood.jump_arrangement]
            @test length(H.links) == length(c.neighborhood.links)
            for (x, y) in zip(H.links, c.neighborhood.links)
                @test (x.lattice, x.face, x.span) == (y.lattice, iv(y.face), iv(y.span))
                @test x.profile == iv(y.profile)
                @test x.ranks == iv(y.ranks)
                @test x.cohen_macaulay == y.cohen_macaulay
            end
            @test [(s.span, s.dimension, s.profile, s.ranks) for s in H.strata] ==
                  [(iv(s.span), s.dimension, iv(s.profile), iv(s.ranks)) for s in c.neighborhood.strata]
            JI = jump_ideals(G)
            ji = c.jump_ideals
            poly(f) = [(iv(e), parse_rational(String(x))) for (e, x) in f]
            @test JI.betti == [Tuple(iv(b)) for b in ji.betti]
            @test JI.generic_ranks == iv(ji.generic_ranks)
            @test JI.I == Dict((Int(p), Int(j)) => [poly(f) for f in B] for (p, j, B) in ji.I)
            @test JI.J == Dict((Int(p), Int(k)) => [poly(f) for f in B] for (p, k, B) in ji.J)
            for t in c.nearby
                R = nearby_parameter(G, String.(t.eta); verify=true)
                @test R.method == t.method
                @test R.profile == iv(t.profile)
                @test R.ranks == iv(t.ranks)
                @test R.pairs == [(Int(l), iv(F)) for (l, F) in t.pairs]
                @test R.labels == [svec(v) for v in t.labels]
            end
        end
    end
    G = GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["0", "1", "2", "0"])
    @test_throws GKZInputError nearby_parameter(G, ["1"])
    L = GKZSystem([[1, 1], [2, 2]], ["1", "2"], ["0", "1"])
    @test_throws GKZInputError nearby_parameter(L, ["1", "0"])
    @test nearby_parameter(L, ["1/10", "1/5"]).profile == logarithmic_profile(GKZSystem([[1, 1], [2, 2]], ["11/10", "11/5"], ["0", "1"]))
    I = GKZSystem([[1, 1]], ["1/2"], ["0", "1"])
    @test parameter_neighborhood(I).epsilon == 1 // 4
end

@testset "the higher Euler–Koszul ranks against the rank jump" begin
    A, b, w = [[1, 1], [0, 1]], [-1, 0], [0, 0]
    @test only(lattice_contributions(GKZSystem(A, b, w))).ranks == [1, 0, 0]
    G = GKZSystem(A, b, w)
    N = only(G.lattices).module_
    interval_homology_table(N)
    N.table[(-1, 2, 2, 2)] = 1
    @test rank_jump(G) == 0
    @test euler_koszul_ranks(N) == [1, 0, 1]
    @test_throws ErrorException lattice_contributions(G)
    @test isempty(lattice_contributions(GKZSystem([[1, 1], [2, 2]], ["1", "1"], ["0", "1"])))
end
