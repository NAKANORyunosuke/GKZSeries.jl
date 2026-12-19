const RATIONAL_PATTERN = r"^-?[0-9]+(/[0-9]+)?$"

parse_rational(x::Integer) = QQ(x)
function parse_rational(x::Rational)
    iszero(denominator(x)) && throw(GKZInputError("zero denominator"))
    return QQ(x)
end

function parse_rational(x::AbstractString)
    s = strip(x)
    occursin(RATIONAL_PATTERN, s) || throw(GKZInputError("not an exact rational number: \"$x\""))
    parts = split(s, '/')
    num = parse(BigInt, parts[1])
    den = length(parts) == 2 ? parse(BigInt, parts[2]) : BigInt(1)
    iszero(den) && throw(GKZInputError("zero denominator: \"$x\""))
    return num // den
end

parse_rational(x) = throw(GKZUnsupportedError("coefficient of type $(typeof(x)) is not an exact rational number"))

function echelon!(A::Matrix{QQ})
    m, n = size(A)
    pivots = Int[]
    r = 1
    for c in 1:n
        r > m && break
        piv = 0
        for i in r:m
            if !iszero(A[i, c])
                piv = i
                break
            end
        end
        piv == 0 && continue
        if piv != r
            for j in c:n
                A[r, j], A[piv, j] = A[piv, j], A[r, j]
            end
        end
        x = A[r, c]
        for j in c:n
            A[r, j] /= x
        end
        for i in 1:m
            i == r && continue
            f = A[i, c]
            iszero(f) && continue
            for j in c:n
                A[i, j] -= f * A[r, j]
            end
        end
        push!(pivots, c)
        r += 1
    end
    return pivots
end

function rank_qq(A::AbstractMatrix{QQ})
    (size(A, 1) == 0 || size(A, 2) == 0) && return 0
    4 * count(!iszero, A) <= length(A) && return _rank_sparse(A)
    B = Matrix{QQ}(A)
    m, n = size(B)
    r = 0
    for c in 1:n
        r == m && break
        piv = 0
        for i in r+1:m
            if !iszero(B[i, c])
                piv = i
                break
            end
        end
        piv == 0 && continue
        r += 1
        if piv != r
            for j in c:n
                B[r, j], B[piv, j] = B[piv, j], B[r, j]
            end
        end
        x = B[r, c]
        for i in r+1:m
            f = B[i, c]
            iszero(f) && continue
            q = f / x
            for j in c:n
                B[i, j] -= q * B[r, j]
            end
        end
    end
    return r
end

function nullspace_qq(A::AbstractMatrix{QQ})
    m, n = size(A)
    if m == 0
        Z = zeros(QQ, n, n)
        for i in 1:n
            Z[i, i] = 1
        end
        return Z
    end
    R = Matrix{QQ}(A)
    piv = echelon!(R)
    free = setdiff(1:n, piv)
    Z = zeros(QQ, n, length(free))
    for (k, f) in enumerate(free)
        Z[f, k] = 1
        for (i, pc) in enumerate(piv)
            Z[pc, k] = -R[i, f]
        end
    end
    return Z
end

struct SparseEchelon
    rows::Dict{Int,Dict{Int,QQ}}
end

SparseEchelon() = SparseEchelon(Dict{Int,Dict{Int,QQ}}())

Base.length(E::SparseEchelon) = length(E.rows)

function sparse_vector(v::AbstractVector{QQ})
    d = Dict{Int,QQ}()
    for (i, x) in enumerate(v)
        iszero(x) || (d[i] = x)
    end
    return d
end

function reduce_sparse!(E::SparseEchelon, v::Dict{Int,QQ})
    while !isempty(v)
        p = maximum(keys(v))
        b = get(E.rows, p, nothing)
        b === nothing && return v
        c = v[p]
        for (i, x) in b
            y = get(v, i, zero(QQ)) - c * x
            iszero(y) ? delete!(v, i) : (v[i] = y)
        end
    end
    return v
end

function add_sparse!(E::SparseEchelon, v::Dict{Int,QQ})
    reduce_sparse!(E, v)
    isempty(v) && return false
    p = maximum(keys(v))
    c = v[p]
    map!(x -> x / c, values(v))
    E.rows[p] = v
    return true
end

function add_unit!(E::SparseEchelon, k::Int)
    return add_sparse!(E, Dict{Int,QQ}(k => one(QQ)))
end

function _rank_sparse(A::AbstractMatrix{QQ})
    m, n = size(A)
    E = SparseEchelon()
    for j in 1:n
        add_sparse!(E, sparse_vector(view(A, :, j)))
        length(E) == m && break
    end
    return length(E)
end
