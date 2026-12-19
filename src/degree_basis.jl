struct _DegreeData
    monomials::Vector{Vector{Int}}
    births::Vector{Int}
    theta::Vector{Vector{QQ}}
    chosen::Vector{Int}
    functionals::Vector{Dict{Vector{Int},QQ}}
end

struct _DegreeBasis
    chosen::Vector{Vector{Int}}
    births::Vector{Int}
    shifts::Vector{Vector{Dict{Int,QQ}}}
    generators::Dict{Vector{Int},Dict{Int,QQ}}
    stats::Dict{Symbol,Int}
end

_empty_degree_basis() = _DegreeBasis(Vector{Int}[], Int[], Vector{Dict{Int,QQ}}[], Dict{Vector{Int},Dict{Int,QQ}}(), Dict{Symbol,Int}())

mutable struct _ModuleBasis
    N::RelativeFaceModule
    degrees::Vector{_DegreeBasis}
    minimal::Vector{Vector{Int}}
    nonfaces::Vector{Vector{Int}}
    coordinates::Dict{Vector{Int},Dict{Int,QQ}}
    table::Union{Nothing,Vector{_DegreeData}}
    closure::Union{Nothing,Set{Vector{Int}}}
end

function _axpy!(y::Dict{Int,QQ}, c::QQ, x::Dict{Int,QQ})
    iszero(c) && return y
    for (k, v) in x
        z = get(y, k, zero(QQ)) + c * v
        iszero(z) ? delete!(y, k) : (y[k] = z)
    end
    return y
end

function _closure(B::_ModuleBasis)
    B.closure === nothing || return B.closure
    faces = B.N.faces
    top = [F for F in faces if !any(G -> length(G) > length(F) && issubset(F, G), faces)]
    out = Set{Vector{Int}}()
    for F in top, G in _subfaces(F)
        push!(out, G)
    end
    B.closure = out
    return out
end

function _closure_nonfaces(N::RelativeFaceModule, closure::Set{Vector{Int}})
    out = Vector{Vector{Int}}()
    for G in closure, v in (isempty(G) ? 0 : G[end] + 1):N.n-1
        H = vcat(G, v)
        H in closure && continue
        all(u -> [x for x in H if x != u] in closure, H) && push!(out, H)
    end
    return sort!(out)
end

function _shift(B::_ModuleBasis, j::Int, x::Dict{Int,QQ}, D::Int)
    out = Dict{Int,QQ}()
    D + 2 > length(B.degrees) && return out
    cols = B.degrees[D+2].shifts
    isempty(cols) && return out
    for (k, c) in x
        _axpy!(out, c, cols[j][k])
    end
    return out
end

function _generator(B::_ModuleBasis, F::Vector{Int})
    length(F) + 1 > length(B.degrees) && return Dict{Int,QQ}()
    return get(B.degrees[length(F)+1].generators, F, Dict{Int,QQ}())
end

function _compose(B::_ModuleBasis, F::Vector{Int}, extra::Vector{Int})
    x = _generator(B, F)
    D = length(F)
    for v in extra
        x = _shift(B, v + 1, x, D)
        D += 1
    end
    return x
end

function _monomial_coordinates(B::_ModuleBasis, a::Vector{Int})
    D = sum(a; init=0)
    D + 1 > length(B.degrees) && return Dict{Int,QQ}()
    if B.table !== nothing
        deg = B.table[D+1]
        return Dict{Int,QQ}(t => f[a] for (t, f) in enumerate(deg.functionals) if haskey(f, a))
    end
    found = get(B.coordinates, a, nothing)
    found === nothing || return found
    sup = _support(a)
    sup in B.N.faceset || return Dict{Int,QQ}()
    F = B.minimal[findfirst(G -> issubset(G, sup), B.minimal)]
    rest = copy(a)
    rest[F .+ 1] .-= 1
    j = findlast(>(0), rest)
    if j === nothing
        x = _generator(B, F)
    else
        b = copy(a)
        b[j] -= 1
        x = _shift(B, j, _monomial_coordinates(B, b), D - 1)
    end
    B.coordinates[copy(a)] = x
    return x
end

function _module_basis(N::RelativeFaceModule; top::Int=nforms(N), counted=nothing, nonfaces=nothing)
    e = nforms(N)
    minimal = sort(minimal_good_faces(N))
    B = _ModuleBasis(N, _DegreeBasis[], minimal, Vector{Int}[], Dict{Vector{Int},Dict{Int,QQ}}(), nothing, nothing)
    B.nonfaces = nonfaces === nothing ? _closure_nonfaces(N, _closure(B)) : nonfaces
    rmax = isempty(minimal) ? nothing : maximum(length, minimal)
    vanished = false
    for D in 0:e
        if vanished || D > top
            push!(B.degrees, _empty_degree_basis())
            continue
        end
        t = @elapsed data = _degree_basis(B, D)
        push!(B.degrees, data)
        data.stats[:nanoseconds] = round(Int, t * 1e9)
        t = @elapsed _check_degree(B, D)
        data.stats[:check_nanoseconds] = round(Int, t * 1e9)
        counted === nothing || length(data.chosen) == counted[D+1] || error("GKZSeries internal check failed: the quotient in degree $D has dimension $(length(data.chosen)) but the counted profile gives $(counted[D+1])")
        vanished = rmax !== nothing && D >= rmax && isempty(data.chosen)
    end
    return B
end

function _degree_basis(B::_ModuleBasis, D::Int)
    N = B.N
    n = N.n
    prev = D >= 1 ? B.degrees[D] : _empty_degree_basis()
    h = length(prev.chosen)
    index = Dict{Vector{Int},Int}()
    mons = Vector{Vector{Int}}()
    lifts = [zeros(Int, h) for _ in 1:n]
    raw = 0
    dropped = 0
    merged = 0
    function candidate!(c)
        haskey(index, c) && (merged += 1)
        return get!(index, c) do
            push!(mons, c)
            length(mons)
        end
    end
    for j in 1:n, (k, b) in enumerate(prev.chosen)
        raw += 1
        c = copy(b)
        c[j] += 1
        _support(c) in N.faceset || (dropped += 1; continue)
        lifts[j][k] = candidate!(c)
    end
    gens = [F for F in B.minimal if length(F) == D]
    for F in gens
        raw += 1
        c = zeros(Int, n)
        c[F .+ 1] .= 1
        candidate!(c)
    end
    m = length(mons)
    births = [N.birth[_support(c)] for c in mons]
    order = sort(collect(1:m), by=k -> (births[k], mons[k]))
    rank = invperm(order)
    function lift!(row::Dict{Int,QQ}, j::Int, c::QQ, x::Dict{Int,QQ})
        for (k, y) in x
            l = lifts[j][k]
            l == 0 && continue
            p = rank[l]
            z = get(row, p, zero(QQ)) + c * y
            iszero(z) ? delete!(row, p) : (row[p] = z)
        end
        return row
    end
    rows = Dict{Int,QQ}[]
    function relation!(row::Dict{Int,QQ})
        isempty(row) || push!(rows, row)
    end
    function lift_relation!(row::Dict{Int,QQ}, c::QQ, mu::Vector{Int}, F::Vector{Int})
        j = mu[1]
        a = zeros(Int, n)
        a[F .+ 1] .= 1
        a[mu[2:end] .+ 1] .+= 1
        return lift!(row, j + 1, c, _monomial_coordinates(B, a))
    end
    if D >= 2 && !isempty(prev.shifts)
        for k in eachindex(B.degrees[D-1].chosen), i in 1:n, j in i+1:n
            xi = prev.shifts[i][k]
            xj = prev.shifts[j][k]
            (isempty(xi) && isempty(xj)) && continue
            row = Dict{Int,QQ}()
            lift!(row, i, one(QQ), xj)
            lift!(row, j, -one(QQ), xi)
            relation!(row)
        end
    end
    for (p, F) in enumerate(B.minimal), G in B.minimal[p+1:end]
        length(union(F, G)) == D || continue
        row = Dict{Int,QQ}()
        lift_relation!(row, one(QQ), setdiff(G, F), F)
        lift_relation!(row, -one(QQ), setdiff(F, G), G)
        relation!(row)
    end
    for F in B.minimal, H in B.nonfaces
        length(union(F, H)) == D || continue
        relation!(lift_relation!(Dict{Int,QQ}(), one(QQ), setdiff(H, F), F))
    end
    if D >= 1
        for F in B.minimal
            length(F) == D - 1 || continue
            x = _generator(B, F)
            for i in 1:nforms(N)
                row = Dict{Int,QQ}()
                for v in 1:n
                    iszero(N.columns[i, v]) || lift!(row, v, N.columns[i, v], x)
                end
                relation!(row)
            end
        end
    end
    relations = length(rows)
    nonzeros = sum(length, rows; init=0)
    sort!(rows, by=length)
    E = SparseEchelon()
    for row in rows
        length(E) == m && break
        add_sparse!(E, row)
    end
    chosen = [p for p in 1:m if !haskey(E.rows, p)]
    position = Dict(p => t for (t, p) in enumerate(chosen))
    coords = Vector{Dict{Int,QQ}}(undef, m)
    for p in 1:m
        if haskey(position, p)
            coords[p] = Dict{Int,QQ}(position[p] => one(QQ))
        else
            v = Dict{Int,QQ}()
            for (k, c) in E.rows[p]
                k == p && continue
                _axpy!(v, -c, coords[k])
            end
            coords[p] = v
        end
    end
    shifts = [[lifts[j][k] == 0 ? Dict{Int,QQ}() : coords[rank[lifts[j][k]]] for k in 1:h] for j in 1:n]
    generators = Dict{Vector{Int},Dict{Int,QQ}}()
    for F in gens
        c = zeros(Int, n)
        c[F .+ 1] .= 1
        generators[F] = coords[rank[index[c]]]
    end
    stats = Dict(:raw => raw, :dropped => dropped, :merged => merged, :candidates => m, :relations => relations, :nonzeros => nonzeros, :dimension => length(chosen))
    return _DegreeBasis([mons[order[p]] for p in chosen], [births[order[p]] for p in chosen], shifts, generators, stats)
end

function _check_degree(B::_ModuleBasis, D::Int)
    N = B.N
    n = N.n
    deg = B.degrees[D+1]
    for (t, a) in enumerate(deg.chosen)
        _monomial_coordinates(B, a) == Dict{Int,QQ}(t => one(QQ)) || error("GKZSeries internal check failed: the dual coordinates of the chosen monomials in degree $D are not the identity")
    end
    if D >= 2
        mid = B.degrees[D]
        if !isempty(mid.shifts)
            for k in eachindex(B.degrees[D-1].chosen), i in 1:n, j in i+1:n
                _shift(B, i, mid.shifts[j][k], D - 1) == _shift(B, j, mid.shifts[i][k], D - 1) || error("GKZSeries internal check failed: the multiplication matrices in degree $D do not commute")
            end
        end
    end
    if D >= 1
        prev = B.degrees[D]
        for k in eachindex(prev.chosen), i in 1:nforms(N)
            y = Dict{Int,QQ}()
            for v in 1:n
                iszero(N.columns[i, v]) || _axpy!(y, N.columns[i, v], _shift(B, v, Dict{Int,QQ}(k => one(QQ)), D - 1))
            end
            isempty(y) || error("GKZSeries internal check failed: an Euler relation does not vanish in degree $D")
        end
        for F in B.minimal
            length(F) == D - 1 || continue
            for i in 1:nforms(N)
                y = Dict{Int,QQ}()
                for v in 1:n
                    iszero(N.columns[i, v]) || _axpy!(y, N.columns[i, v], _compose(B, F, [v - 1]))
                end
                isempty(y) || error("GKZSeries internal check failed: the image of θ_$(i-1) g_$F does not vanish")
            end
        end
    end
    for F in B.minimal, H in B.nonfaces
        length(union(F, H)) == D || continue
        isempty(_compose(B, F, setdiff(H, F))) || error("GKZSeries internal check failed: the image of s^(H∖F) g_F does not vanish for F = $F, H = $H")
    end
    for (p, F) in enumerate(B.minimal), G in B.minimal[p+1:end]
        length(union(F, G)) == D || continue
        _compose(B, F, setdiff(G, F)) == _compose(B, G, setdiff(F, G)) || error("GKZSeries internal check failed: the generators $F and $G do not agree on their least common multiple")
    end
    return nothing
end

function _module_table(N::RelativeFaceModule)
    e = nforms(N)
    faces = N.faces
    rmax = isempty(faces) ? nothing : maximum(length(F) for F in faces if !any(H -> H != F && issubset(H, F), faces))
    out = _DegreeData[]
    vanished = false
    for D in 0:e
        if vanished
            push!(out, _DegreeData(Vector{Int}[], Int[], Vector{QQ}[], Int[], Dict{Vector{Int},QQ}[]))
            continue
        end
        data = _degree_data(N, D)
        push!(out, data)
        vanished = rmax !== nothing && D >= rmax && isempty(data.chosen)
    end
    return out
end

function _table_basis(N::RelativeFaceModule, table::Vector{_DegreeData})
    degrees = [_DegreeBasis([d.monomials[k] for k in d.chosen], [d.births[k] for k in d.chosen], Vector{Dict{Int,QQ}}[], Dict{Vector{Int},Dict{Int,QQ}}(), Dict{Symbol,Int}()) for d in table]
    return _ModuleBasis(N, degrees, sort(minimal_good_faces(N)), Vector{Int}[], Dict{Vector{Int},Dict{Int,QQ}}(), table, nothing)
end

function _space_candidates(B::_ModuleBasis, D::Int, faces::Vector{Vector{Int}}, previous::Vector{Tuple{Vector{Int},Dict{Int,QQ}}})
    N = B.N
    found = Dict{Vector{Int},Dict{Int,QQ}}()
    for (b, x) in previous, j in 1:N.n
        c = copy(b)
        c[j] += 1
        haskey(found, c) && continue
        _support(c) in N.faceset || continue
        found[c] = _shift(B, j, x, D - 1)
    end
    for I in faces, F in B.minimal
        J = sort(union(I, F))
        length(J) == D || continue
        J in N.faceset || continue
        c = zeros(Int, N.n)
        c[J .+ 1] .= 1
        haskey(found, c) && continue
        found[c] = _monomial_coordinates(B, c)
    end
    return sort([(c, x) for (c, x) in found], by=t -> (N.birth[_support(t[1])], t[1]))
end
