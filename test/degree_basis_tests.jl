const QQd = Rational{BigInt}

function _old_coordinates(d, a)
    return Dict{Int,QQd}(t => f[a] for (t, f) in enumerate(d.functionals) if haskey(f, a))
end

function _same_as_table(B, T)
    length(B.degrees) == length(T) || return false
    for (Dp, d) in enumerate(T)
        B.degrees[Dp].chosen == [d.monomials[k] for k in d.chosen] || return false
        B.degrees[Dp].births == [d.births[k] for k in d.chosen] || return false
        all(a -> GKZSeries._monomial_coordinates(B, a) == _old_coordinates(d, a), d.monomials) || return false
    end
    return true
end

@testset "degree basis from the previous degree" begin
    @testset "hand calculations" begin
        N = RelativeFaceModule([["1", "0", "1"], ["0", "1", "1"]], [Int[], [0], [1], [2], [0, 1], [1, 2], [0, 2]])
        B = GKZSeries._module_basis(N)
        @test [d.chosen for d in B.degrees] == [[[0, 0, 0]], [[0, 0, 1]], [[0, 0, 2]]]
        @test GKZSeries._monomial_coordinates(B, [0, 1, 0]) == Dict(1 => QQd(-1))
        @test GKZSeries._monomial_coordinates(B, [1, 0, 0]) == Dict(1 => QQd(-1))
        @test GKZSeries._monomial_coordinates(B, [1, 1, 0]) == Dict(1 => QQd(1))
        @test GKZSeries._monomial_coordinates(B, [1, 0, 1]) == Dict(1 => QQd(-1))
        @test GKZSeries._monomial_coordinates(B, [2, 0, 0]) == Dict(1 => QQd(1))
        @test GKZSeries._monomial_coordinates(B, [0, 1, 1]) == Dict(1 => QQd(-1))
        @test GKZSeries._monomial_coordinates(B, [1, 1, 1]) == Dict{Int,QQd}()
        @test B.nonfaces == [[0, 1, 2]]

        N = RelativeFaceModule([["1", "0", "1"], ["0", "1", "1"]], [[0], [0, 1], [0, 2], [1, 2]])
        B = GKZSeries._module_basis(N)
        @test B.minimal == [[0], [1, 2]]
        @test [d.chosen for d in B.degrees] == [Vector{Int}[], [[1, 0, 0]], [[1, 0, 1], [0, 1, 1]]]
        @test [d.births for d in B.degrees] == [Int[], [1], [1, 2]]
        @test GKZSeries._monomial_coordinates(B, [1, 1, 0]) == Dict(1 => QQd(-1))
        @test GKZSeries._monomial_coordinates(B, [2, 0, 0]) == Dict(1 => QQd(-1))
        @test GKZSeries._monomial_coordinates(B, [0, 1, 1]) == Dict(2 => QQd(1))
        @test B.degrees[3].shifts == [[Dict(1 => QQd(-1))], [Dict(1 => QQd(-1))], [Dict(1 => QQd(1))]]
        @test B.degrees[3].generators == Dict([1, 2] => Dict(2 => QQd(1)))
        @test logarithmic_profile(N) == [2, 1, 0]

        N = RelativeFaceModule([["1", "1"]], [Int[], [0], [1]])
        B = GKZSeries._module_basis(N)
        @test [d.chosen for d in B.degrees] == [[[0, 0]], [[0, 1]]]
        @test GKZSeries._monomial_coordinates(B, [1, 0]) == Dict(1 => QQd(-1))
        @test B.degrees[2].shifts == [[Dict(1 => QQd(-1))], [Dict(1 => QQd(1))]]

        N = RelativeFaceModule([["1", "0"], ["0", "1"]], [[0], [1], [0, 1]])
        B = GKZSeries._module_basis(N)
        @test [d.chosen for d in B.degrees] == [Vector{Int}[], [[0, 1], [1, 0]], Vector{Int}[]]
        @test B.degrees[3].stats[:dimension] == 0

        B = GKZSeries._module_basis(RelativeFaceModule(Vector{String}[], Vector{Int}[]; nvertices=0))
        @test [d.chosen for d in B.degrees] == [Vector{Int}[]]
        B = GKZSeries._module_basis(RelativeFaceModule(Vector{String}[], [Int[]]; nvertices=0))
        @test [d.chosen for d in B.degrees] == [[Int[]]]
        B = GKZSeries._module_basis(RelativeFaceModule([["1", "0"], ["0", "1"]], [Int[]]))
        @test [d.chosen for d in B.degrees] == [[[0, 0]], Vector{Int}[], Vector{Int}[]]
        @test B.nonfaces == [[0], [1]]
    end

    @testset "same choice and dual coordinates as the table of all monomials" begin
        for c in RELATIVE_FACE_CASES
            N = RelativeFaceModule(c.columns, c.good_faces; nvertices=c.nvertices)
            @test _same_as_table(GKZSeries._module_basis(N), GKZSeries._module_table(N))
        end
        N = RelativeFaceModule([["1/2", "0", "3/4", "1"], ["0", "2/3", "1", "-5/2"]], [[0, 1], [0, 2], [1, 2], [2], [0, 3], [3]])
        @test _same_as_table(GKZSeries._module_basis(N), GKZSeries._module_table(N))
        N = RelativeFaceModule([["1", "0", "0", "1"], ["0", "1", "0", "1"], ["0", "0", "1", "1"]], [[0, 1], [0, 1, 2], [1, 2], [0, 2], [0, 1, 3], [0, 3], [1, 3]])
        B = GKZSeries._module_basis(N)
        @test _same_as_table(B, GKZSeries._module_table(N))
        @test sum(d.stats[:merged] for d in B.degrees) > 0
    end

    @testset "internal checks stop on a wrong multiplication matrix" begin
        N = RelativeFaceModule([["1", "0", "1"], ["0", "1", "1"]], [Int[], [0], [1], [2], [0, 1], [1, 2], [0, 2]])
        B = GKZSeries._module_basis(N)
        B.degrees[3].shifts[1][1][1] += 1
        empty!(B.coordinates)
        @test_throws ErrorException GKZSeries._check_degree(B, 2)
        B = GKZSeries._module_basis(N)
        B.degrees[2].shifts[3][1][1] = QQd(2)
        empty!(B.coordinates)
        @test_throws ErrorException GKZSeries._check_degree(B, 1)
    end

    @testset "series data from the degree basis and from the table" begin
        product(a, b) = [[Int(r <= a ? i == r : j == r - a - 1) for i in 0:a for j in 0:b] for r in 0:a+b]
        systems = [
            ([[1, 1, 1, 1, 1], [0, 1, 5, 10, 11]], ["-1", "-2"], ["10", "6", "5", "8", "8"]),
            ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"]),
            ([[1, 1, 1, 1], [0, 1, 3, 4]], ["1/2", "1/3"], ["1", "0", "10", "2"]),
            ([[1, 1, 1], [0, 2, 5]], ["1", "5"], ["0", "1", "0"]),
            (product(2, 1), ["-1", "0", "1/2", "0"], ["0", "1", "3", "7", "2", "5"]),
            (product(2, 2), fill("0", 5), ["0", "1", "1", "1", "0", "1", "1", "1", "0"]),
        ]
        for (A, b, w) in systems
            G1 = GKZSystem(A, b, w)
            G2 = GKZSystem(A, b, w)
            G2.cache[:degree_route] = :table
            tables = GKZSeries._BUILD_COUNTS[:monomial_tables]
            scanned = GKZSeries._BUILD_COUNTS[:scanned_monomials]
            lists = GKZSeries._BUILD_COUNTS[:monomial_lists]
            groups1 = [[getfield(g, k) for k in fieldnames(LeadingGroup)] for g in leading_groups(G1)]
            basis1 = [(S.data.lattice, S.degree, S.monomial, S.birth, S.index, truncated_series(S, GKZSeries._relative_extent(S.data, S.w) + 1)) for S in series_basis(G1)]
            @test check_basis_independence(G1)
            @test GKZSeries._BUILD_COUNTS[:monomial_tables] == tables
            @test GKZSeries._BUILD_COUNTS[:scanned_monomials] == scanned
            @test GKZSeries._BUILD_COUNTS[:monomial_lists] == lists
            @test length(leading_logarithmic_profile(G1)) == length(logarithmic_profile(G1))
            @test coefficient_modules(G1) == coefficient_modules(G2)
            groups2 = [[getfield(g, k) for k in fieldnames(LeadingGroup)] for g in leading_groups(G2)]
            basis2 = [(S.data.lattice, S.degree, S.monomial, S.birth, S.index, truncated_series(S, GKZSeries._relative_extent(S.data, S.w) + 1)) for S in series_basis(G2)]
            @test GKZSeries._BUILD_COUNTS[:monomial_tables] > tables
            @test groups1 == groups2
            @test basis1 == basis2
            @test actual_exponents(G1) == actual_exponents(G2)
            @test joint_logarithmic_profile(G1) == joint_logarithmic_profile(G2)
            for li in eachindex(G1.lattices)
                @test _same_as_table(GKZSeries._lattice_degrees(G1, li), GKZSeries._lattice_degrees(G2, li).table)
            end
        end
    end
end
