@doc """
    GKZInputError(msg)

Raised when the input violates an assumption of the mathematical specification,
for example dependent columns on a face or a set of good faces that is not order-convex.
""" GKZInputError

@doc """
    GKZUnsupportedError(msg)

Raised when the input satisfies the assumptions but lies outside the implemented range,
for example a coefficient that is not an exact rational number.
""" GKZUnsupportedError

@doc """
    GKZResourceLimitError(msg)

Raised when a computation reaches a limit set by the user. It never means that a space is zero.
""" GKZResourceLimitError

@doc """
    parse_rational(x) -> Rational{BigInt}

Read an exact rational number from an integer, a rational number or a string of the form
`"-3/4"` or `"7"`. Floating-point numbers raise `GKZUnsupportedError`.
""" parse_rational

@doc """
    RelativeFaceModule(columns, good_faces; nvertices = nothing)

The relative face module `N = ℂ[K, L]` of one exponent lattice.

`columns` is the `e × n` matrix `A'` of projected columns, given as a matrix or as a list of rows,
with exact rational entries. `good_faces` is the set `S = K ∖ L` of good faces, each a list of
vertex labels in `0:n-1`. The set must be order-convex, and the columns of each face must be
linearly independent. `[]` (no good face) and `[[]]` (only the empty face) are different inputs.
`nvertices` is required when `e = 0`.

The monomials whose support belongs to `S` form a basis of `N`. The birth of a good face is the
least cardinality of a good face contained in it, and `N_r` is spanned by the monomials whose
support has birth at most `r`.
""" RelativeFaceModule

@doc """
    nforms(N)

The number `e` of Euler forms `Θ` after elimination of the nonintegral coordinates.
""" nforms

@doc """
    nvertices(N)

The number `n` of vertices.
""" nvertices

@doc """
    good_faces(N)

The good faces, sorted lexicographically. Each call returns new vectors; changing them does not
change `N`.
""" good_faces

@doc """
    births(N)

The pairs `(G, birth(G))` for all good faces `G`, with new vectors `G` on each call.
""" births

@doc """
    minimal_good_faces(N)

The good faces `G` with `birth(G) = |G|`. Their monomials generate `N`. Each call returns new
vectors.
""" minimal_good_faces

@doc """
    interval_homology(N, s, t, p, D; backend = :support)

`dim H_p(Θ; N_t/N_s)_D` for `-1 ≤ s ≤ t ≤ e`. The default backend `:support` uses the subcomplex
of the Koszul complex spanned by the squarefree monomials `s^F` tensored with `∧E_F^⊥`, where
`E_F^⊥` is the space of linear forms vanishing on the columns of the face `F`; the inclusion is a
quasi-isomorphism ([VK] Lemma 3.5). The backend `:direct` uses the whole Koszul complex on the
monomial basis. Both use exact linear algebra over the rationals.

The backends `:link` and `:cycles` compute the same number from the relative links of the faces of
the birth interval ([VK] Theorem 3.3, Corollary 3.4). `:link` uses the ranks of the transferred
differentials of the complex `C^D`.
`:cycles` counts the kernels by the vanishing orders of cycle polynomials ([VK] Proposition 4.4)
and throws
`GKZResourceLimitError` when the cycle graph has more than 14 independent cycles.
""" interval_homology

@doc """
    interval_homology_table(N)

All nonzero `c_p(s,t;D) = dim H_p(Θ; N_t/N_s)_D` with `-1 ≤ s < t ≤ e` and `0 ≤ p ≤ D ≤ e`,
as a dictionary keyed by `(s, t, p, D)`. The table is computed once and kept in `N`; each call
returns a new dictionary, so changing it changes neither `N` nor the system it belongs to.
""" interval_homology_table

@doc """
    quotient_dimensions(N)

The numbers `h_r(D) = dim H_0(Θ; N/N_r)_D` as a dictionary `r => [h_r(0), …, h_r(e)]`
for `-1 ≤ r ≤ e`.
""" quotient_dimensions

@doc """
    logarithmic_profile(N)
    logarithmic_profile(G::GKZSystem)

For a relative face module, the coefficients `[P_0, …, P_e]` of the contribution of this lattice to
the logarithmic profile. For a GKZ system, the sum `[P_0, …, P_d]` over all exponent lattices.
The profile of one lattice is

    P(t) = Σ_{0 ≤ r ≤ D ≤ e} (h_{r-1}(D) - h_r(D)) t^(D-r).

`P_q` is the number of series of logarithmic degree exactly `q` in a basis adapted to the
filtration by the full logarithmic degree.
""" logarithmic_profile

@doc """
    cumulative_dimensions(N)

The numbers `C_q = Σ_D h_{D-q-1}(D)` for `0 ≤ q ≤ e`, the dimensions of the spaces of series of
logarithmic degree at most `q` supported on this lattice.
""" cumulative_dimensions

@doc """
    logarithm_free_dimension(N)

The number of minimal good faces, equal to the dimension of the logarithm-free series on this lattice.
""" logarithm_free_dimension

@doc """
    solution_dimension(N)

`P(1) = dim H_0(Θ; N)`, the contribution of this lattice to the holonomic rank.
""" solution_dimension

@doc """
    koszul_dimensions(N)

The nonzero `dim H_p(Θ; N)_D` as a dictionary keyed by `(p, D)`.
""" koszul_dimensions

@doc """
    euler_koszul_ranks(N)

The vector `[Σ_D dim H_p(Θ; N)_D for p = 0, …, e]`, the contribution of this lattice to
`rank H_p(E - β; S_A)`.
""" euler_koszul_ranks

@doc """
    image_rank_direct(N, p, s, t, D)

`dim im(H_p(Θ; N_s)_D → H_p(Θ; N_t)_D)` computed directly from cycles and boundaries.
""" image_rank_direct

@doc """
    SpectralSequenceData

The result of `spectral_sequence`. Fields:

- `E1[(r, p, D)]`: `dim H_p(Θ; N_r/N_{r-1})_D`.
- `image_ranks[(p, s, t, D)]`: `R_p(s,t;D)`.
- `differential_ranks[(p, a, b, D)]`: the rank of the differential on page `b - a` from birth `b`
  in homological degree `p + 1` to birth `a` in homological degree `p`.
- `pages[k]`: the dimensions on page `k`, keyed by `(r, p, D)`.
- `survivors[(p, a, D)]`: the dimensions on the last page.

Zero entries are omitted.
""" SpectralSequenceData

@doc """
    GKZSystem(A, beta, w)

The A-hypergeometric system with integer matrix `A`, parameter `beta` and weight `w`.
`beta` and `w` are exact rational numbers (integers, rationals or strings such as `"1/2"`).

The rows of `A` may be dependent. If the Euler equations are inconsistent, the solution space is
zero and the system has no exponent lattice. `A` must be homogeneous, that is, `(1, …, 1)` must
lie in its row space, and the initial ideal `in_w(I_A)` with respect to the terms of maximal weight
must be a monomial ideal; otherwise `GKZUnsupportedError` is raised.

The constructor computes the toric ideal, the regular triangulation `Δ_w`, the normalized volume,
the exponent lattices and, for each lattice, its good faces and relative face module.
""" GKZSystem

@doc """
    GKZPreprocessing(A, w)

The part of the construction of `GKZSystem` that depends only on `A` and `w`: the independent
rows, the lattice index, the reduced Gröbner basis of the toric ideal, the initial ideal, the
regular triangulation with its indices and normalized volume, the facets of the cone and the
residue classes of each maximal simplex. When every maximal simplex has index one and the walk over
the triangulation runs with integer tableaux, the residue classes are built by the first
`GKZSystem(P, beta)`, and `logarithmic_profile(P, beta)` and `holonomic_rank(P, beta)` use the
distribution counted during the walk. `A` and `w` are copied, so later changes to them do not
affect the object. `GKZSystem(P, beta)` builds the system for a parameter `beta` from `P`; the
result equals `GKZSystem(A, beta, w)`, and its arrays are copies, so changing them does not affect
`P` or later systems. Nothing is cached elsewhere: dropping `P` releases the data.
The same `GKZUnsupportedError` and `GKZInputError` as for `GKZSystem(A, beta, w)` are raised for
`A` and `w`; `GKZSystem(P, beta)` raises `GKZInputError` if `beta` has the wrong length.
""" GKZPreprocessing

@doc """
    logarithmic_profile(P::GKZPreprocessing, beta)
    holonomic_rank(P::GKZPreprocessing, beta)

The logarithmic profile and the holonomic rank of `GKZSystem(P, beta)`. If every maximal simplex
of the triangulation has index 1 and `beta` lies in the semigroup `ℕA`, which is then decided by
the signs of `beta` on the inward normals of the facets of the cone, the profile is
`Σ_σ t^{k_σ}` over the maximal simplices `σ`, where `k_σ` is the number of rows of `A_σ^{-1}A`
whose first nonzero entry is negative; the good faces and relative face modules are not built.
Otherwise the system is built and the general computation is used.
""" logarithmic_profile(::GKZPreprocessing, ::Any)

@doc """
    ExponentLattice

An exponent lattice `λ + ker_ℤ A` with a nonzero contribution. Fields: `label` (the fractional
parts of `λ`), `lambda` (a representative with `Aλ = β`), `U` (the nonintegral coordinates),
`V`, `eta = β - A_U λ_U`, `simplex_count` (the number of facets of `Δ_w` containing `U`),
`good_faces` (in the original column indices) and `simplices` (the facets `σ` that give the lattice,
with their indices `[ℤA : ℤA_σ]`). `relative_face_module(L)` returns its relative face module, whose
vertices are the positions in `V`.
""" ExponentLattice

@doc """
    system_rank(G)

The rank `d` of `A`.
""" system_rank

@doc """
    is_consistent(G)

Whether the Euler equations are consistent. If not, every solution is zero.
""" is_consistent

@doc """
    toric_ideal(G)

The reduced Gröbner basis of the toric ideal `I_A` for the weight order, as pairs of exponent vectors
`(u⁺, u⁻)` of the binomials `∂^{u⁺} - ∂^{u⁻}` with `∂^{u⁺}` the initial term.
""" toric_ideal

@doc """
    initial_ideal(G)

The exponent vectors of the minimal generators of `in_w(I_A)` read off from the Gröbner basis.
""" initial_ideal

@doc """
    triangulation(G)

The facets of the regular triangulation `Δ_w`, sorted lexicographically.
""" triangulation

@doc """
    normalized_volume(G)

The normalized volume of `A` with respect to the lattice `ℤA`.
""" normalized_volume

@doc """
    simplex_indices(G)

The facets `σ` of `Δ_w` with their indices `[ℤA : ℤA_σ] = |det A_σ| / g`, where `g` is the greatest
common divisor of the maximal minors of `A`. Their sum is `normalized_volume(G)`.
""" simplex_indices

@doc """
    exponent_lattices(G)

The exponent lattices with a nonzero contribution, sorted by label. Each call returns new
lattices, including their faces, simplices and relative face modules.
""" exponent_lattices

@doc """
    relative_face_module(L::ExponentLattice)
    relative_face_modules(G)

`relative_face_module(L)` returns the module of the given lattice `L`. Each call of
`relative_face_modules(G)` gives a separate copy of each module with empty caches. Keep the
returned module to reuse its tables across several computations.
""" relative_face_modules

@doc """
    holonomic_rank(G)

`P(1)`, the dimension of the space of formal series solutions in the direction of `w`.
""" holonomic_rank

@doc """
    rank_jump(G)

When the Euler equations are consistent, `P(1) - vol(A)`, which is nonnegative ([HG] Corollary 5.4);
a negative value stops with an internal check failure. When they are inconsistent, the solution
space is zero, there is no lattice, and the value is `0`, the sum of the empty lattice
contributions. The volume is not subtracted in this case; `is_consistent(G)` distinguishes it from
a consistent system without a jump, and `holonomic_rank(G) - normalized_volume(G)` gives the
signed difference.
""" rank_jump

@doc """
    spectral_sequence(N; verify = false)

The dimensions and the ranks of the differentials of the spectral sequence of the filtration of
`K(Θ; N)` by generating degree. The image ranks `R_p(s,t)` and the ranks `d_p(a,b)` are obtained
from the interval homologies by the formulas of the filtration. With `verify = true`, each
`R_p(s,t;D)` is also computed by `image_rank_direct`, and a disagreement raises an error.
""" spectral_sequence

@doc """
    SeriesBasisElement

One element `Φ_Λ(a)` of the basis of formal series solutions of one exponent lattice. The fields
`degree` (the generating degree `D`), `monomial` (the chosen monomial, in the original indices),
`birth` and `log_degree` (`D - birth`) describe it, and `data.lattice` is the 0-based lattice index.
""" SeriesBasisElement

@doc """
    canonical_base(G)

The base point `λ` of each exponent lattice, chosen by the following rule:
among the lowest points of the realized good strata, the lexicographically smallest.
It is computed from the fake exponents of the lattice whose negative support is a good face; the
lowest points of all the strata are not computed.
""" canonical_base

@doc """
    series_string(S, K)

The terms of `truncated_series(S, K)` as a string such as
`x0^(1/2) + 1/2*x0^(-1/2)*x1`, with `log(xj)` for the logarithms
(see the section Algorithms of the manual).
""" series_string

@doc """
    coefficient_modules(G)

For each leading group, the tuple `(lattice, weight, cardinality, spaces)`, where `spaces[D+1]`
lists monomials whose classes form a basis of the leading coefficient space
`A_a/A_{a-1}` in degree `D` (see the section Algorithms of the manual).
""" coefficient_modules

@doc """
    series_basis(G)

A basis of the space of formal series solutions of `G` in the direction of `w`, made lattice by
lattice from the relative face modules ([HG] Propositions 2.5 and 3.4). Its length is `holonomic_rank(G)`.
The base point `λ` of each lattice is the one of [`canonical_base`](@ref).

The basis is computed once and kept in `G`. Each call copies the data of each lattice, including
its relative face module, once. Elements of the same lattice share these data within the returned
basis. Changes to the result leave `G` and the results of other calls unchanged.
""" series_basis

@doc """
    series_coefficient(S, v)

The coefficient of `x^v` in the series `S`, as a `Dict` sending `α` to the coefficient of
`Y^α`, where `Y_j = log x_j`. The exponent `v` must lie in the lattice of `S`.

If `λ` and `v` are integral and only the constant term of the normalizing factor is needed,
common factors cancel before multiplication. A remaining interval of more than `10^7` factors
raises `GKZResourceLimitError`. In the other cases the limit applies to each `|λ_j - v_j|`.
""" series_coefficient

@doc """
    truncated_series(S, K)

All terms `(v, coefficient)` of `S` with `w·(v - λ) ≤ K` and a nonzero coefficient, sorted by
weight. Every such term is listed.

The exponents and the bounds of the enumeration are exact integers and rationals of any size. A
stratum whose interval is empty contributes nothing however large its bounds are. The enumeration
stops with `GKZResourceLimitError` if more than `10^7` points would be enumerated. The limits
of `series_coefficient` also apply to the individual terms.
""" truncated_series

@doc """
    series_in_box(S, lower, upper)

All terms `(v, c)` of the series `S` whose exponent satisfies `lower ≤ v ≤ upper` coordinatewise, in
the order of `truncated_series`. The box inequalities are imposed before enumerating lattice points.
The corners are vectors of exact rationals. On the box the weight
`w·(v - λ)` is at most `Σ_j max(w_j(lower_j - λ_j), w_j(upper_j - λ_j))`, so the terms are those of
`truncated_series` with this bound that lie in the box. If the corners coincide, only that
point is checked. A point outside the lattice or with zero coefficient gives an empty result.
""" series_in_box

@doc """
    check_series(G, S, K)

For a nonnegative rational `K`, substitutes the truncation of `S` into the equations of `G`, checks the logarithmic degree, and
checks one leading coefficient against the formula. Returns `(true, number_of_terms)` or
`(false, reason)`.

The Euler equations are taken from the input matrix `A` and the parameter `β` of `G`, on all of
its rows: for every term `x^v p_v(log x)` and every row `i`, all coefficients of
`((Av)_i - β_i) p_v(Y) + Σ_j a_ij ∂p_v/∂Y_j` must vanish. When the Euler equations of `G` are
inconsistent, every nonzero series fails. The toric equations are those of the Gröbner basis of
the toric ideal of `G`; a coefficient of `S` at an exponent outside its lattice is zero. The series
`S` may come from another system; its number of coordinates must be the number of columns of `A`.
""" check_series

@doc """
    check_basis_independence(G)

Whether the series of `series_basis(G)` are linearly independent, checked on the leading
coefficients of each lattice. The check uses `series_coefficient` at selected exponents and
can raise `GKZResourceLimitError` under the same limits on the normalizing factors.
""" check_basis_independence

@doc """
    leading_groups(G)

The groups of feasible good faces with the same lowest weight and cardinality ([HG] Proposition
3.6), with the realized supports, the actual exponents, the dimensions of the leading coefficient
spaces by degree, and the joint multiplicities `(leading log degree, log degree, count)`.

A support is realized, and its lowest points are actual exponents, when some series has a term of
least weight at a lowest point of its stratum ([HG] §6.2, first paragraph). For a weight that is
generic with respect to the lattice these agree with the exponents in the sense of [SST] by
Okuyama (arXiv:2609.02449v3, Theorem 7.11 (2)); for other weights,
lowest points of several strata may share the least weight.
""" leading_groups

@doc """
    actual_exponents(G)

The pairs `(lattice, v)` of the leading exponents of the series solutions. The candidates are the
fake exponents `v` whose negative support `I(v)` is a good face; `v` is kept when `e_{I(v)}` does not
lie in the submodule generated by the candidates of strictly smaller weight, tested on the
coefficient quotient in degree `|I(v)|`. The lowest points of all the strata are not computed.

See `leading_groups` for the definition.
""" actual_exponents

@doc """
    leading_logarithmic_profile(G)

The coefficients of `P_lead(t)`, the distribution of the logarithmic degrees of the terms of
least weight over a basis as in [HG] Proposition 3.6. The series whose terms of least weight have
logarithmic degree at most `q` do not form a subspace in general. Cumulatively `P_lead` dominates
`logarithmic_profile(G)`.
""" leading_logarithmic_profile

@doc """
    joint_logarithmic_profile(G)

The matrix whose entry `(l+1, q+1)` counts the basis elements with leading logarithmic degree
`l` and logarithmic degree `q`.
""" joint_logarithmic_profile

@doc """
    standard_pairs(G)

The standard pairs `(a, σ)` of `in_w(I_A)`, sorted by `(|σ|, σ, a)`. When `in_w(I_A)` is squarefree
they are the pairs `(0, σ)` of the maximal simplices, and the faces are not enumerated.
""" standard_pairs

@doc """
    fake_exponents(G)

The fake exponents of `G`: the solutions of `Av = β` with `v_j = a_j` off `σ`, over the
standard pairs `(a, σ)` (SST Theorem 3.2.10). Each of them satisfies `Av = β` on every row of
`A`. The list is empty when the Euler equations are inconsistent. The standard pairs do not
depend on `β`, and `standard_pairs(G)` is the same as for a consistent system.
""" fake_exponents

@doc """
    fake_indicial_ideal(G)

Generators of the fake indicial ideal of [SST] §3.1 in the variables `s_0, …, s_{n-1}` standing for
`θ_j = x_j ∂_j`: first the linear forms `Σ_j a_ij s_j - β_i` (one for each kept row of `A`), then the
distraction `[s]_u = ∏_j ∏_{0 ≤ k < u_j} (s_j - k)` of each minimal generator `∂^u` of `in_w(I_A)`, in the
order of `initial_ideal(G)`. Each polynomial is a list of `(exponents, coefficient)` in decreasing degree
reverse lexicographic order. The zeros of the ideal are the fake exponents ([SST] Theorem 3.2.10).
When the Euler equations are inconsistent, a combination of the Euler operators of all the rows is a
nonzero constant, the ideal is the unit ideal, and the only generator returned is `1`.
""" fake_indicial_ideal

@doc """
    unrealized_fake_exponents(G)

The fake exponents that are not actual exponents.

See `leading_groups` for the definition.
""" unrealized_fake_exponents

@doc """
    spectral_sequence(G::GKZSystem; verify=false)

The spectral sequences of the generating degree filtrations of all the relative face modules of
`G`, added over the exponent lattices. The fields are `lattices` (one `SpectralSequenceData` per
lattice), `E1`, `pages` (the last one is `E_∞`), `differential_ranks`, `E_infinity` (the numbers
`n_{p,a,D}`), `cancellation_pages` (the pages with a nonzero differential), `coefficient_images`
(`n_{0,a,D}`, the dimension of the image of `N_a` in `M_D` modulo that of `N_{a-1}`) and `ranks`
(`r_p`). With `verify=true` the ranks of the images are also computed by direct linear algebra,
and `ranks` and the profile are compared with `euler_koszul_ranks(G)` and `logarithmic_profile(G)`.
""" spectral_sequence(::GKZSystem)

@doc """
    lattice_contributions(G)

For each exponent lattice: the generic rank `f_Λ`, the profile, the ranks of the Koszul homology,
the dimensions `dim H_p(Θ;N_Λ)_D`, the excess `P_Λ(1) - f_Λ` and whether `N_Λ` is Cohen–Macaulay
at its homogeneous maximal ideal ([HG] Corollary 5.4). The excesses add up to `rank_jump(G)`, and
this is checked. When the Euler equations are inconsistent, there is no lattice, the list is
empty and both sides are `0`.
""" lattice_contributions

@doc """
    parameter_neighborhood(G)

The data of [HG] §5.3: the radius `epsilon` of the neighborhood `‖A_σ^{-1} η‖_∞ < epsilon` of
zero, the inverses `A_σ^{-1}` for the facets `σ`, the link modules `L_{Λ,F}` for every lattice
`Λ` and every face `F` of `Δ_Λ` with their profiles, ranks and Cohen–Macaulay property, and the
spans `F ∪ U_Λ` of the links that are not Cohen–Macaulay. Near `β`, the rank-jumping parameters
form the union of the spaces spanned by the columns in these spans ([HG] Corollary 5.11).
Each call copies the neighborhood, including its links and their relative face modules.
""" parameter_neighborhood

@doc """
    nearby_parameter(G, eta; verify=false)

The profile and the Euler–Koszul ranks at `β + eta`. If `eta` lies in the neighborhood of
`parameter_neighborhood(G)`, they are computed from the links of `G` ([HG] Theorem 5.10), and the
pairs `(lattice, F)` and the labels of the lattices at `β + eta` are returned; otherwise the
system at `β + eta` is computed directly and `method` is `"direct"`. With `verify=true` the
neighborhood formula is compared with the direct computation. The faces in `pairs` are copies,
so changing them leaves the neighborhood of `G` unchanged.
""" nearby_parameter

@doc """
    jump_ideals(G)

The ideals of minors of the graded minimal free resolution of the parameter module
`⊕_Λ ℚ[s_U] ⊗ N_Λ` over `ℚ[y]`, `y = b - β`, where `y` acts by `As` ([HG] Corollary 5.8).
`J[(p,k)]` vanishes at `β + η` exactly when the `p`-th Euler–Koszul rank at `β + η` is at least
`k`, and `I[(p,j)] = I_{ρ_p - j + 1}(φ_{p+1})`. Each ideal is given by its reduced Gröbner basis
for the degree reverse lexicographic order, every polynomial as a list of `(exponent, coefficient)`
pairs with leading coefficient one. The fields `betti`, `generic_ranks` and `differentials`
describe the resolution. The resolution is computed once for `G`. Each call returns a copy of
its matrices and of the ideals, including the exponent vectors of the polynomials.
""" jump_ideals

@doc """
    column_jump_ideals(columns, good_faces, s, t, p, D; nvariables)

The jump ideals `J_{p,j}(Q,D) = I_{ρ-j+1}(δ)`, `j = 1, …, ρ`, of the Koszul
differential `δ : K_{p+1}(Θ;Q_R)_D → K_p(Θ;Q_R)_D` of `Q = N_t/N_s` when the projected columns
vary in `R = ℚ[u_1, …, u_m]` with the good faces fixed ([VK] Theorem 4.5, Corollaries 4.8, 4.9). Each entry of
`columns` is a rational number or a list of terms `(exponents, coefficient)`. `ρ` is the generic
rank of `δ`. The field `split_ideals` gives, for each maximal face of `(s,t]`, the ideal of maximal
minors of its columns (by [VK] Remark 3.1 these faces suffice for the hypothesis of [VK]), and for `m = 1` the field `orders` gives the orders `ν_j` at `u = 0`
(their differences are the orders of the elementary divisors at `u = 0`). Ideals are reduced Gröbner bases as in [`jump_ideals`](@ref); no radical
is taken. In one variable the differential is reduced to Smith form. The limit on enumerating
minors also applies to the splitting condition for each maximal face.
""" column_jump_ideals

@doc """
    rank_drop(J, point)

The drop `ρ - rank δ(u_0)` of the rank of the differential at a rational point `u_0`, computed as the
number of ideals `J_{p,j}` that vanish at `u_0` (an ideal of `i`-minors vanishes at `u_0` exactly when `i > rank δ(u_0)`). Throws
`GKZInputError` if the columns of a face of the interval become dependent at `u_0`.
""" rank_drop

@doc """
    cycle_count(N, s, t, p, D)

The number of independent cycles of the cycle graphs that the `cycles` backend of
[`interval_homology`](@ref) uses for `c_p(s,t;D)`. The backend refuses more than 14.
""" cycle_count

@doc """
    GKZSeries

Formal series solutions and structure analysis of homogeneous GKZ (A-hypergeometric) systems in
exact arithmetic, for resonant parameters as well.

[HG] R. Nakano, Logarithmic series solutions and rank jumps of homogeneous A-hypergeometric systems,
GKZSeries-papers, tag v1 (commit 007bdc8),
https://github.com/NAKANORyunosuke/GKZSeries-papers/tree/007bdc8e6fc882da8b592709bda2360a47fe681d.

[VK] R. Nakano, Variation of the columns in the Koszul complexes for logarithmic series solutions of
homogeneous A-hypergeometric systems, GKZSeries-papers, tag v1 (commit 007bdc8).

[SST] M. Saito, B. Sturmfels and N. Takayama, Gröbner Deformations of Hypergeometric Differential
Equations, Springer, 2000.
""" GKZSeries

