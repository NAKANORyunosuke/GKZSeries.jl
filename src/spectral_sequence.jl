struct SpectralSequenceData
    e::Int
    E1::Dict{NTuple{3,Int},Int}
    image_ranks::Dict{NTuple{4,Int},Int}
    differential_ranks::Dict{NTuple{4,Int},Int}
    pages::Vector{Dict{NTuple{3,Int},Int}}
    survivors::Dict{NTuple{3,Int},Int}
end

function spectral_sequence(N::RelativeFaceModule; verify::Bool=false)
    e = nforms(N)
    c(p, s, t, D) = _c(N, s, t, p, D)
    R = Dict{NTuple{4,Int},Int}()
    Rv(p, s, t, D) = p < 0 ? 0 : get(R, (p, s, t, D), 0)
    for D in 0:e, s in -1:e, t in s:e
        for p in 0:D
            v = c(p, -1, t, D) + c(p - 1, -1, s, D) - c(p, s, t, D) - Rv(p - 1, s, t, D)
            v == 0 || (R[(p, s, t, D)] = v)
        end
    end
    if verify
        for D in 0:e, s in -1:e, t in s:e, p in 0:D
            direct = image_rank_direct(N, p, s, t, D)
            direct == Rv(p, s, t, D) || error("GKZSeries internal check failed: R_$p($s,$t;$D) = $(Rv(p, s, t, D)) by Theorem 8.1 but $direct directly")
        end
    end
    d = Dict{NTuple{4,Int},Int}()
    for D in 0:e, p in 0:D, a in 0:e, b in a+1:e
        v = Rv(p, a, b - 1, D) - Rv(p, a - 1, b - 1, D) - Rv(p, a, b, D) + Rv(p, a - 1, b, D)
        v < 0 && error("GKZSeries internal check failed: negative differential rank d_$p($a,$b;$D)")
        v == 0 || (d[(p, a, b, D)] = v)
    end
    paired = Dict{NTuple{4,Int},Int}()
    for D in 0:e, q in 1:min(D, e)
        for ((a, b), v) in _pairs(N, D, q)
            a < b && (paired[(q - 1, a, b, D)] = v)
        end
    end
    paired == d || error("GKZSeries internal check failed: the differential ranks from the reduction in birth order differ from the difference formula")
    dv(p, a, b, D) = (p < 0 || a < 0 || b > e) ? 0 : get(d, (p, a, b, D), 0)
    E1 = Dict{NTuple{3,Int},Int}()
    for D in 0:e, p in 0:D, r in 0:e
        v = c(p, r - 1, r, D)
        v == 0 || (E1[(r, p, D)] = v)
    end
    pages = [E1]
    for k in 1:e
        prev = pages[end]
        next = Dict{NTuple{3,Int},Int}()
        for D in 0:e, p in 0:D, r in 0:e
            v = get(prev, (r, p, D), 0) - dv(p - 1, r - k, r, D) - dv(p, r, r + k, D)
            v < 0 && error("GKZSeries internal check failed: negative page dimension")
            v == 0 || (next[(r, p, D)] = v)
        end
        push!(pages, next)
    end
    survivors = Dict{NTuple{3,Int},Int}()
    for D in 0:e, p in 0:D, a in 0:e
        v = c(p, a - 1, a, D) - sum((dv(p, a, b, D) for b in a+1:e); init=0) -
            sum((dv(p - 1, b, a, D) for b in 0:a-1); init=0)
        v < 0 && error("GKZSeries internal check failed: negative survivor count")
        v == 0 || (survivors[(p, a, D)] = v)
    end
    Dict((r, p, D) => v for ((p, r, D), v) in survivors) == pages[end] || error("GKZSeries internal check failed: last page differs from the survivors")
    return SpectralSequenceData(e, E1, R, d, pages, survivors)
end
