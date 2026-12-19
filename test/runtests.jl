using Test
using GKZSeries

include(joinpath(@__DIR__, "fixtures", "relative_face.jl"))
include(joinpath(@__DIR__, "fixtures", "gkz_systems.jl"))
include(joinpath(@__DIR__, "fixtures", "gkz_column.jl"))

@testset "GKZSeries" begin
    @testset "rational parsing" begin
        @test parse_rational("-3/4") == -3 // 4
        @test parse_rational("7") == 7 // 1
        @test_throws GKZInputError parse_rational("0.5")
        @test_throws GKZInputError parse_rational("1/0")
        @test_throws GKZUnsupportedError parse_rational(0.5)
    end

    @testset "finite rational inputs" begin
        for x in (1//0, -1//0, big(1)//0, -big(1)//0)
            @test_throws GKZInputError parse_rational(x)
            @test_throws GKZInputError GKZSystem([[1]], [x], [0])
            @test_throws GKZInputError GKZPreprocessing([[1]], [x])
            @test_throws GKZInputError column_jump_ideals([[x]], [[0]], -1, 1, 0, 1; nvariables=1)
        end
        @test parse_rational(big(2)^90//3) == big(2)^90//3
    end

    @testset "sparse faces and combinations" begin
        k = 8sizeof(Int)
        F = collect(0:k-1)
        A = [Int(i == j) for i in F, j in F]
        @test births(RelativeFaceModule(A, [F])) == [(F, k)]
        @test_throws GKZInputError RelativeFaceModule(A, [Int[], F])
        @test_throws GKZResourceLimitError GKZSeries._subfaces(F)
        @test_throws GKZInputError column_jump_ideals(A, [Int[], F], -1, k, 0, 1; nvariables=1)
        for n in 0:9, r in 0:n+1
            v = collect(0:n-1)
            subsets = sort!([x for x in GKZSeries._subfaces(v) if length(x) == r])
            @test GKZSeries._combinations(n, r) == GKZSeries._subsets(v, r) == subsets
        end
        @test GKZSeries._combinations(k, k) == [F]
        @test length(GKZSeries._subsets(F, k-1)) == k
    end

    @testset "integer indices" begin
        faces = [Int[], [0]]
        N = RelativeFaceModule([[1]], faces)
        for T in (Int, Int32, BigInt)
            @test interval_homology(N, T(-1), T(1), T(0), T(0)) == 1
            @test cycle_count(N, T(-1), T(1), T(0), T(0)) == 0
            @test image_rank_direct(N, T(0), T(0), T(1), T(0)) == 1
            @test column_jump_ideals([[1]], faces, T(-1), 1, T(0), T(1); nvariables=1).generic_rank == 1
        end
        huge = big(2)^100
        @test_throws GKZInputError interval_homology(N, -huge, 1, 0, 0)
        @test image_rank_direct(N, 0, 0, 1, huge) == 0
        for backend in (:support, :direct, :link, :cycles)
            @test interval_homology(N, -1, 1, 0, huge; backend=backend) == 0
        end
    end

    @testset "matrices and determinantal divisors" begin
        data(X) = begin
            J = column_jump_ideals(X, [Int[], [0]], -1, 2, 1, 2; nvariables=1)
            (J.generic_rank, J.ideals, J.split_ideals, J.orders)
        end
        @test first(data([1 0; 0 1])) == 1
        X = Any[1 0; 0 1]
        X[1, 1] = [([1], 1), ([0], -1)]
        for M in ([1 0; 0 1], [1//2 0 0; 0 1 0], X)
            @test data(M) == data([collect(r) for r in eachrow(M)])
        end
        rows = [[i == mod(j, 10) ? [([1], 1)] : 0 for j in 0:20] for i in 0:9]
        J = column_jump_ideals(rows, [Int[], ([j] for j in 0:20)...], -1, 0, 0, 1; nvariables=1)
        @test J.generic_rank == 10
        @test J.orders == collect(10:-1:1)
        @test J.ideals[1] == [[([10], 1)]]
        @test_throws GKZInputError rank_drop(J, [1//0])
        @test_throws GKZResourceLimitError column_jump_ideals(ones(Int, 108, 3), [[0,1,2]], -1, 3, 0, 1; nvariables=2)
    end

    @testset "box and weight bounds" begin
        for m in (0, 10^8)
            G = GKZSystem([[1,1]], [1//2], [m,m+1])
            S = only(series_basis(G))
            @test series_in_box(S, [-1//2,0], [1//2,1]) == truncated_series(S, 1)
        end
        G = GKZSystem([[1,1,1],[0,1,2]], [0,0], [0,-1,0])
        for S in series_basis(G)
            @test_throws GKZInputError check_series(G, S, -1//2)
            @test check_series(G, S, 0)[1]
        end
    end

    @testset "column $(c.id)" for c in COLUMN_CASES
        poly(f) = [(Int.(e), parse_rational(String(x))) for (e, x) in f]
        J = column_jump_ideals(c.columns, c.good_faces, c.interval[1], c.interval[2], c.p, c.D; nvariables=c.nvariables)
        @test J.generic_rank == c.generic_rank
        @test J.ideals == Dict(Int(j) => [poly(f) for f in B] for (j, B) in c.ideals)
        @test J.split_ideals == [(Int.(F), [poly(f) for f in B]) for (F, B) in c.split_ideals]
        @test c.orders === nothing ? J.orders === nothing : J.orders == Int.(c.orders)
        for (x, v) in c.rank_drops
            @test rank_drop(J, String.(x)) == v
        end
        @test_throws GKZInputError column_jump_ideals(c.columns, c.good_faces, c.interval[1], c.interval[2], c.D, c.D; nvariables=c.nvariables)
    end

    @testset "backends" begin
        N = RelativeFaceModule([["1", "0"], ["0", "1"]], [[0], [1], [0, 1]])
        @test_throws GKZInputError interval_homology(N, -1, 2, 0, 1; backend=:other)
    end

    @testset "support complex $(c.id)" for c in RELATIVE_FACE_CASES
        N = RelativeFaceModule(c.columns, c.good_faces; nvertices=c.nvertices)
        e = c.e
        for D in 0:e+1
            data = GKZSeries._support_degree(N, D)
            for p in 0:min(D, e)
                @test length(data.basis[p+1]) == sum((binomial(e - length(F), p) for F in good_faces(N) if length(F) == D - p); init=0)
            end
            for p in 1:length(data.basis)-1
                @test GKZSeries._birth_pairs(data, p) == GKZSeries._birth_pairs(data, p; ties=:reverse)
            end
            for p in 2:length(data.basis)-1
                ok = true
                for col in data.differential[p]
                    image = Dict{Int,GKZSeries.QQ}()
                    for (r, x) in col, (q, y) in data.differential[p-1][r]
                        image[q] = get(image, q, zero(GKZSeries.QQ)) + x * y
                    end
                    ok &= all(iszero, values(image))
                end
                @test ok
            end
        end
    end

    @testset "input checks" begin
        @test_throws GKZInputError RelativeFaceModule([["1", "1"]], [[0, 1]])
        @test_throws GKZInputError RelativeFaceModule([["1", "0"], ["0", "1"]], [[0], [0, 1, 1]])
        @test_throws GKZInputError RelativeFaceModule([["1", "0", "1"], ["0", "1", "1"]], [[], [0, 1]])
        @test_throws GKZInputError RelativeFaceModule([["1", "0"], ["2", "0"]], [[0]])
        @test_throws GKZInputError RelativeFaceModule(Vector{String}[], [Int[]])
        N0 = RelativeFaceModule(Vector{String}[], Vector{Int}[]; nvertices=0)
        N1 = RelativeFaceModule(Vector{String}[], [Int[]]; nvertices=0)
        @test solution_dimension(N0) == 0
        @test solution_dimension(N1) == 1
    end

    @testset "fixture $(c.id)" for c in RELATIVE_FACE_CASES
        N = RelativeFaceModule(c.columns, c.good_faces; nvertices=c.nvertices)
        e = c.e
        @test nforms(N) == e
        @test births(N) == c.births
        @test minimal_good_faces(N) == c.minimal_good_faces
        h = quotient_dimensions(N)
        @test h == c.h
        @test logarithmic_profile(N) == c.profile
        @test koszul_dimensions(N) == Dict((p, D) => v for (p, D, v) in c.koszul)
        @test interval_homology_table(N) == Dict((s, t, p, D) => v for (s, t, p, D, v) in c.intervals)
        want = Dict((s, t, p, D) => v for (s, t, p, D, v) in c.intervals)
        for s in -1:e, t in s+1:e, D in 0:e, p in 0:D
            w = get(want, (s, t, p, D), 0)
            @test interval_homology(N, s, t, p, D; backend=:link) == w
            @test interval_homology(N, s, t, p, D; backend=:direct) == w
            if cycle_count(N, s, t, p, D) <= 14
                @test interval_homology(N, s, t, p, D; backend=:cycles) == w
            else
                @test_throws GKZResourceLimitError interval_homology(N, s, t, p, D; backend=:cycles)
            end
        end
        Nr = RelativeFaceModule(c.columns, c.good_faces; nvertices=c.nvertices)
        @test all(interval_homology(Nr, s, t, p, D) == get(want, (s, t, p, D), 0) for s in e:-1:-1 for t in e:-1:s+1 for D in e:-1:0 for p in D:-1:0)
        @test interval_homology_table(Nr) == want
        @test all(((D, p),) -> 1 <= p <= min(D, e), keys(Nr.pairs))
        @test length(Nr.pairs) <= count(((D, p),) -> length(GKZSeries._support_degree(Nr, D).basis) > p, [(D, p) for D in 0:e for p in 1:e])
        ss = spectral_sequence(N; verify=true)
        @test ss.E1 == Dict((r, p, D) => v for (r, p, D, v) in c.E1)
        @test ss.differential_ranks == Dict((p, a, b, D) => v for (p, a, b, D, v) in c.differential_ranks)
        @test ss.survivors == Dict((p, a, D) => v for (p, a, D, v) in c.survivors)
        P = logarithmic_profile(N)
        @test sum(P) == sum(h[-1])
        @test P[1] == logarithm_free_dimension(N)
        @test cumulative_dimensions(N) == cumsum(P)
        for D in 0:e
            chi_e1 = sum((isodd(p) ? -v : v for ((r, p, DD), v) in ss.E1 if DD == D); init=0)
            chi = sum((isodd(p) ? -v : v for ((p, DD), v) in koszul_dimensions(N) if DD == D); init=0)
            @test chi_e1 == chi
        end
        Pt = zeros(Int, e + 1)
        for ((p, a, D), v) in ss.survivors
            p == 0 && (Pt[D-a+1] += v)
        end
        @test Pt == P
        for p in 0:e+1
            @test interval_homology(N, -1, e, p, e + 1) == 0
        end
    end

    include("gkz_tests.jl")
    include("series_tests.jl")
    include("degree_basis_tests.jl")
    include("structure_tests.jl")
    include("ownership_tests.jl")

    @testset "ownership of public results" begin
        exports = vcat([:GKZSeries, :GKZInputError, :GKZUnsupportedError, :GKZResourceLimitError], values(RESULT_OWNERSHIP)...)
        @test sort(exports) == sort(names(GKZSeries))
    end
end
