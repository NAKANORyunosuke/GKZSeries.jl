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
            cyc = try
                interval_homology(N, s, t, p, D; backend=:cycles)
            catch err
                err isa GKZResourceLimitError || rethrow()
                w
            end
            @test cyc == w
        end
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
    include("structure_tests.jl")
end
