function _hermite_rows!(M::Matrix{BigInt}, ncols::Int)
    m = size(M, 1)
    pivots = Tuple{Int,Int}[]
    r = 1
    for c in 1:ncols
        r > m && break
        while true
            best = 0
            for i in r:m
                iszero(M[i, c]) && continue
                if best == 0 || abs(M[i, c]) < abs(M[best, c])
                    best = i
                end
            end
            best == 0 && break
            if best != r
                M[r, :], M[best, :] = M[best, :], M[r, :]
            end
            done = true
            for i in r+1:m
                iszero(M[i, c]) && continue
                q = fld(M[i, c], M[r, c])
                M[i, :] .-= q .* M[r, :]
                iszero(M[i, c]) || (done = false)
            end
            done && break
        end
        iszero(M[r, c]) && continue
        if M[r, c] < 0
            M[r, :] .= .-M[r, :]
        end
        for i in 1:r-1
            q = fld(M[i, c], M[r, c])
            iszero(q) || (M[i, :] .-= q .* M[r, :])
        end
        push!(pivots, (r, c))
        r += 1
    end
    return pivots
end

function _hermite_kernel(A::AbstractMatrix{<:Integer})
    d, n = size(A)
    M = zeros(BigInt, n, d + n)
    for j in 1:n
        for i in 1:d
            M[j, i] = A[i, j]
        end
        M[j, d+j] = 1
    end
    pivots = _hermite_rows!(M, d)
    k = length(pivots)
    index = k == d ? prod((M[r, c] for (r, c) in pivots); init=one(BigInt)) : zero(BigInt)
    return (index, [M[i, d+1:d+n] for i in k+1:n])
end

kernel_basis_zz(A::AbstractMatrix{<:Integer}) = _hermite_kernel(A)[2]

struct _LatticeReducer
    basis::Vector{Vector{BigInt}}
    pivots::Vector{Int}
end

function _LatticeReducer(generators::Vector{Vector{BigInt}}, dim::Int)
    isempty(generators) && return _LatticeReducer(Vector{BigInt}[], Int[])
    M = zeros(BigInt, length(generators), dim)
    for (i, g) in enumerate(generators)
        M[i, :] = g
    end
    pivots = _hermite_rows!(M, dim)
    return _LatticeReducer([M[r, :] for (r, _) in pivots], [c for (_, c) in pivots])
end

function _reduce(R::_LatticeReducer, x::Vector{BigInt})
    y = copy(x)
    for (b, c) in zip(R.basis, R.pivots)
        q = fld(y[c], b[c])
        iszero(q) || (y .-= q .* b)
    end
    return y
end

function _solve_qq(M::Matrix{QQ}, b::Vector{QQ})
    n = size(M, 1)
    aug = hcat(M, reshape(b, n, 1))
    piv = echelon!(aug)
    piv == collect(1:n) || error("GKZSeries internal error: singular system")
    return aug[:, n+1]
end

function _det_qq(M::Matrix{QQ})
    n = size(M, 1)
    n == 0 && return one(QQ)
    B = copy(M)
    det = one(QQ)
    for c in 1:n
        piv = findfirst(i -> !iszero(B[i, c]), c:n)
        piv === nothing && return zero(QQ)
        piv += c - 1
        if piv != c
            B[c, :], B[piv, :] = B[piv, :], B[c, :]
            det = -det
        end
        det *= B[c, c]
        for i in c+1:n
            f = B[i, c] / B[c, c]
            iszero(f) || (B[i, :] .-= f .* B[c, :])
        end
    end
    return det
end

_frac(x::QQ) = x - floor(x)

function _subsets(v::Vector{Int}, k::Int)
    out = Vector{Vector{Int}}()
    function rec(start, acc)
        if length(acc) == k
            push!(out, copy(acc))
            return
        end
        need = k - length(acc)
        for i in start:length(v)-need+1
            push!(acc, v[i])
            rec(i + 1, acc)
            pop!(acc)
        end
    end
    rec(1, Int[])
    return out
end
