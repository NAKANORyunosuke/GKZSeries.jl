const RESULT_OWNERSHIP = (
    values = [:parse_rational, :nforms, :nvertices, :interval_homology, :cycle_count, :image_rank_direct,
        :logarithm_free_dimension, :solution_dimension, :system_rank, :is_consistent, :normalized_volume,
        :holonomic_rank, :rank_jump, :series_string, :check_series, :check_basis_independence, :rank_drop],
    owners = [:GKZPreprocessing, :GKZSystem, :RelativeFaceModule],
    results = [:ExponentLattice, :SeriesBasisElement, :LeadingGroup, :SpectralSequenceData, :GKZSpectralSequence,
        :LatticeContribution, :LinkData, :Stratum, :ParameterNeighborhood, :NearbyParameter, :JumpIdeals, :ColumnJumpIdeals],
    computed = [:quotient_dimensions, :logarithmic_profile, :cumulative_dimensions, :koszul_dimensions,
        :euler_koszul_ranks, :spectral_sequence, :fake_indicial_ideal, :series_coefficient, :truncated_series,
        :series_in_box, :leading_logarithmic_profile, :joint_logarithmic_profile, :lattice_contributions, :column_jump_ideals],
    copied = [:good_faces, :births, :minimal_good_faces, :interval_homology_table, :triangulation, :initial_ideal,
        :toric_ideal, :simplex_indices, :exponent_lattices, :relative_face_modules, :canonical_base, :coefficient_modules,
        :series_basis, :leading_groups, :actual_exponents, :standard_pairs, :fake_exponents, :unrealized_fake_exponents,
        :parameter_neighborhood, :nearby_parameter, :jump_ideals],
    borrowed = [:relative_face_module],
)

function check_copies(change!, f, view, A, b, w)
    P = GKZPreprocessing(A, w)
    G = GKZSystem(P, b)
    reference = GKZSystem(A, b, w)
    expected = view(f(reference))
    for _ in 1:2
        x = f(G)
        @test view(x) == expected
        change!(x)
        @test view(f(G)) == expected
        @test triangulation(G) == triangulation(reference)
        @test logarithmic_profile(G) == logarithmic_profile(reference)
        @test view(f(GKZSystem(P, b))) == expected
    end
end

@testset "exponents and series from the same preprocessing" begin
    A, b, w = [[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1]], [0, 0, 0], [0, 0, 0, 1]
    check_copies(fake_exponents, identity, A, b, w) do E
        only(E)[1] = 7
    end
    check_copies(actual_exponents, identity, A, b, w) do E
        empty!(last(only(E)))
    end
    check_copies(series_basis, B -> [series_string(S, 2) for S in B], A, b, w) do B
        first(B).data.lambda[1] = 7
    end
end

@testset "lattices and their relative face modules" begin
    A, b, w = [[1, 1], [0, 1]], [-1, 0], [0, 0]
    modules = (G -> only(relative_face_modules(G)), G -> relative_face_module(only(exponent_lattices(G))),
        G -> only(series_basis(G)).data.basis.N)
    for f in modules
        check_copies(f, N -> (N.columns, good_faces(N), births(N), interval_homology_table(N)), A, b, w) do N
            empty!(interval_homology_table(N))
            empty!(first(good_faces(N)))
            fill!(N.columns, 7)
            empty!(N.faces)
            empty!(N.table)
        end
    end
    G = GKZSystem(A, b, w)
    interval_homology_table(only(G.lattices).module_)
    @test all(f -> f(G).table === nothing, modules)
    @test check_basis_independence(G)
end

@testset "the neighborhood and the parameters computed from it" begin
    A, b, w = [[1]], [0], [0]
    pairs(G) = nearby_parameter(G, [1//4])
    check_copies(pairs, R -> (R.pairs, R.labels, R.profile, R.ranks), A, b, w) do R
        empty!(only(R.pairs)[2])
        empty!(only(R.labels))
        empty!(R.profile)
        empty!(R.ranks)
    end
    G = GKZSystem(A, b, w)
    empty!(only(pairs(G).pairs)[2])
    @test nearby_parameter(G, [0]; verify=true).profile == [1, 0]
    H = parameter_neighborhood(G)
    empty!(H.links)
    first(H.facets)[1] = 9
    @test triangulation(G) == [[0]]
    @test nearby_parameter(G, [0]).profile == [1, 0]
    link(l) = (l.face, l.span, l.module_.columns, good_faces(l.module_), l.profile, l.ranks)
    view(H) = (H.facets, H.inverses, link.(H.links), H.jump_arrangement, [(s.span, s.profile, s.ranks) for s in H.strata])
    A, b, w = [[1, 1, 1, 1], [0, 1, 3, 4]], [1, 2], [1, 0, 10, 2]
    check_copies(parameter_neighborhood, view, A, b, w) do H
        empty!(first(H.facets))
        first(H.inverses)[1] += 1
        for l in H.links
            empty!(l.face)
            empty!(l.span)
            empty!(l.module_.faces)
            empty!(l.profile)
            empty!(l.ranks)
        end
        empty!(H.links)
        empty!(H.jump_arrangement)
        for s in H.strata
            empty!(s.span)
            empty!(s.profile)
            empty!(s.ranks)
        end
    end
end

@testset "the jump ideals and the resolution" begin
    view(J) = (J.variables, J.betti, J.generic_ranks, J.differentials, J.I, J.J)
    A, b, w = [[1, 1, 1, 1], [0, 1, 3, 4]], [1, 2], [1, 0, 10, 2]
    check_copies(jump_ideals, view, A, b, w) do J
        empty!(J.variables)
        empty!(J.betti)
        empty!(J.generic_ranks)
        M = first(J.differentials)
        GKZSeries.AbstractAlgebra.zero!(first(x for x in M if !iszero(x)))
        M[1] += 1
        for ideals in (J.I, J.J)
            for B in values(ideals), p in B, (e, _) in p
                empty!(e)
            end
            empty!(ideals)
        end
    end
    G = GKZSystem(A, b, w)
    for (f, key) in [(series_basis, :series_basis), (parameter_neighborhood, :neighborhood), (jump_ideals, :jump_ideals)]
        f(G)
        saved = G.cache[key]
        f(G)
        @test G.cache[key] === saved
    end
end
