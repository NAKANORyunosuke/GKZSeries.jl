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
            @test length(B) == sum(length(L.log_degrees) for L in c.lattices)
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
