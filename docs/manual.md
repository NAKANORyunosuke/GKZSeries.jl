# GKZSeries.jl manual

Formal series solutions and structure analysis of homogeneous GKZ systems in Julia, in exact arithmetic.

## 1. Installation

GKZSeries.jl requires Julia 1.10 or later and depends on Groebner.jl and AbstractAlgebra.jl, which are
used for Gröbner bases only. The package directory follows the layout of the Julia General Registry
(`Project.toml`, `src/`, `test/`).

```julia
using Pkg
Pkg.develop(path = "path/to/GKZSeries.jl")   # or Pkg.add(url = ...) once the repository is public
Pkg.test("GKZSeries")
```

## 2. Quick start

```julia
using GKZSeries
G = GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"])
triangulation(G)          # [[0, 1], [1, 3]]
normalized_volume(G)      # 4
holonomic_rank(G)         # 5
rank_jump(G)              # 1
logarithmic_profile(G)    # [5, 0, 0]
euler_koszul_ranks(G)     # [5, 1, 0]
B = series_basis(G)
series_string(B[3], 12)   # "x0^(-1)*x1^2"
check_series(G, B[2], 12) # substitution into the equations up to weight 12
```

## 3. Mathematical background

Let `A` be an integer matrix of rank `d` with `n` columns whose row space contains `(1, …, 1)`, let `β` be a
rational vector and let `w` be a weight for which the initial ideal `in_w(I_A)` of the toric ideal is a
monomial ideal. The package computes the formal series solutions of the GKZ system `H_A(β)` in the
direction of `w` and the algebraic data that controls their logarithms, for every parameter `β`,
resonant or not.

The computation follows [HG].

- The weight `w` gives the regular triangulation `Δ_w` ([HG] §2.1, [St] Theorem 8.3). The solutions
  split along exponent lattices `Λ` ([HG] Lemma 2.2). For each lattice, the set `U` of nonintegral
  coordinates and the good faces of `Δ_w` relative to `U` define a module of Stanley–Reisner type
  `N_Λ` of a relative simplicial complex, which we call the relative face module.
- The births of the good faces give a filtration `N_r` of `N_Λ` by generating degrees ([HG] Lemma 3.1).
  With the forms `Θ` of the Euler operators, `h_r(D) = dim H_0(Θ; N_Λ/N_r)_D`, and these numbers give
  the generating function `P(t)` of the logarithmic degrees of the coefficients, the holonomic rank
  `P(1)` and the cumulative numbers `C_q` ([HG] Theorem 1.1).
- Bases of series adapted to the filtrations are constructed lattice by lattice ([HG] Propositions 2.5
  and 3.4), with the leading coefficients and their logarithmic degrees ([HG] Proposition 3.6).
- A support is realized, and the lowest points of its stratum are actual exponents, when some series has a
  term of least weight at a lowest point of the stratum ([HG] §6.2, first paragraph). For a weight that is
  generic with respect to the lattice, these agree with the exponents in the sense of [SST] by
  [Ok] Theorem 7.11 (2); for other weights, lowest points of several strata may share the least weight.
- The Koszul homology of `Θ` on `N_Λ` gives the ranks of all Euler–Koszul homology modules
  ([HG] Theorem 4.5, Corollary 5.3). The rank jump is the sum of the contributions of the lattices, and
  a lattice contributes exactly when `N_Λ` is not Cohen–Macaulay ([HG] Lemma 5.1, Corollary 5.4).
- Near `β`, the same data at `β + η` come from links of faces ([HG] Lemma 5.9, Theorem 5.10,
  Corollary 5.11), and the parameters where the Euler–Koszul ranks jump are cut out by ideals of minors
  of a minimal free resolution ([HG] Lemma 5.7, Corollary 5.8).
- Standard pairs and fake exponents follow [SST] Theorem 3.2.10.
- The numbers `c_p(s,t;D)` can also be computed from the relative links of the faces of the birth
  interval ([VK] Theorem 3.3, Corollary 3.4) and from the vanishing orders of cycle polynomials
  ([VK] Proposition 4.4). When the projected columns vary, the jump ideals of the Koszul differential
  follow [VK] Theorem 4.5 and Corollaries 4.8 and 4.9. The spectral sequence of the filtration follows
  [VK] Theorem 5.4.

References

- [HG] R. Nakano, *Logarithmic series solutions and rank jumps of homogeneous A-hypergeometric systems*, GKZSeries-papers, tag v1 (commit 007bdc8), https://github.com/NAKANORyunosuke/GKZSeries-papers/tree/007bdc8e6fc882da8b592709bda2360a47fe681d.
- [VK] R. Nakano, *Variation of the columns in the Koszul complexes for logarithmic series solutions of homogeneous A-hypergeometric systems*, GKZSeries-papers, tag v1 (commit 007bdc8).
- [SST] M. Saito, B. Sturmfels and N. Takayama, *Gröbner Deformations of Hypergeometric Differential Equations*, Springer, 2000.
- [St] B. Sturmfels, *Gröbner Bases and Convex Polytopes*, American Mathematical Society, 1996.
- [Ok] G. Okuyama, *Finite directional coefficient modules over Euler fibers of A-hypergeometric systems*, preprint, arXiv:2609.02449v3.

## 4. Input assumptions

- `A` is an integer matrix. Its rows may be dependent; the package keeps a maximal set of independent
  rows, and the Euler equations must be consistent for the lattices to exist (otherwise
  `is_consistent` is false and the space of solutions is zero).
- If the Euler equations are inconsistent, a linear combination of the Euler operators of all rows
  is a nonzero constant. Then `fake_indicial_ideal` returns the single generator `1`, and
  `fake_exponents`, `unrealized_fake_exponents`, `actual_exponents`, `canonical_base`, `series_basis`,
  `exponent_lattices` and `lattice_contributions` are empty. The profiles and the Euler–Koszul ranks are
  zero, `holonomic_rank` and `rank_jump` are 0, and `normalized_volume` is unchanged. `standard_pairs`
  does not depend on `β` and is the same as for a consistent system. These results do not depend on the
  order of the rows.
- The row space of `A` contains `(1, …, 1)` (homogeneity). Otherwise the input is refused as
  unsupported.
- `β` and `w` are exact rational numbers, given as integers, rationals or strings such as `"-3/4"`.
  Floating-point numbers are refused. Symbolic parameters are not supported.
- `w` must be generic: `in_w(I_A)` must be a monomial ideal for the convention that the initial term is
  the term of largest weight. Otherwise the input is refused; the package never perturbs `w`.
- Indices of columns, faces, lattices and degrees are integers starting at 0.
- Weight bounds for truncation and substitution must be nonnegative exact rationals.
  A box uses exact rational corners. The enumeration intersects each stratum with the box
  before computing coefficients.
- Three kinds of stops are distinguished: invalid input, unsupported input and a resource limit. A
  resource limit never means that a space is zero.
- For the relative face module, the projected columns must have full row rank, the columns of every
  good face must be independent and the good faces must be closed under passing to larger faces in
  between (order-convex).

## 5. API reference

| Purpose | Function |
|---|---|
| Relative face module from projected columns and good faces | `RelativeFaceModule(columns, good_faces; nvertices)` |
| `e`, good faces, births, minimal good faces | `nforms`, `good_faces`, `births`, `minimal_good_faces` |
| `c_p(s,t;D) = dim H_p(Θ; N_t/N_s)_D` | `interval_homology(N, s, t, p, D; backend = :support)` (also `:direct`, `:link`, `:cycles`) |
| Number of independent cycles of the `cycles` backend | `cycle_count(N, s, t, p, D)` |
| All nonzero `c_p(s,t;D)`, `h_r(D)` | `interval_homology_table(N)`, `quotient_dimensions(N)` |
| `P(t)`, `C_q`, logarithm-free solutions, `P(1)` | `logarithmic_profile`, `cumulative_dimensions`, `logarithm_free_dimension`, `solution_dimension` |
| Koszul homology `dim H_p(Θ;N)_D` and its sums | `koszul_dimensions`, `euler_koszul_ranks` |
| Spectral sequence of the filtration by births | `spectral_sequence(N; verify = false)`, `image_rank_direct(N, p, s, t, D)` |
| GKZ system | `GKZSystem(A, beta, w)`, `is_consistent`, `system_rank` |
| Toric ideal, initial ideal, triangulation, volume | `toric_ideal`, `initial_ideal`, `triangulation`, `normalized_volume` |
| Facets with their lattice indices `[ℤA : ℤA_σ]` | `simplex_indices` |
| Exponent lattices and their modules | `exponent_lattices`, `relative_face_modules`, `relative_face_module(L)` |
| Profile, holonomic rank, rank jump, Euler–Koszul ranks | `logarithmic_profile(G)`, `holonomic_rank`, `rank_jump`, `euler_koszul_ranks(G)` |
| Base points and series bases | `canonical_base`, `series_basis` |
| Coefficients and truncations | `series_coefficient(S, v)`, `truncated_series(S, K)`, `series_in_box(S, lower, upper)`, `series_string(S, K)` |
| Checks of a series and a basis | `check_series(G, S, K)`, `check_basis_independence(G)` |
| Leading data | `leading_groups`, `coefficient_modules`, `leading_logarithmic_profile`, `joint_logarithmic_profile` |
| Exponents | `standard_pairs`, `fake_indicial_ideal`, `fake_exponents`, `actual_exponents`, `unrealized_fake_exponents` |
| Structure | `spectral_sequence(G)`, `lattice_contributions`, `parameter_neighborhood`, `nearby_parameter(G, eta)` |
| Jump ideals of the parameter | `jump_ideals(G)` |
| Column variation | `column_jump_ideals(columns, faces, s, t, p, D; nvariables)`, `rank_drop(J, point)` |

Every function has a docstring (`?name` in the REPL). Errors are `GKZInputError`, `GKZUnsupportedError`
and `GKZResourceLimitError`. The semigroup memberships for the good faces and the realized negative
supports stop with `GKZResourceLimitError` when the height of the target or the number of reachable
classes, with the heights divided by the gcd of the usable generator heights, exceeds `10^7`.

`check_series(G, S, K)` substitutes `S` into the Euler equations of `G` (all rows, with the matrix
and the parameter of `G`) and the toric equations of `G`. For an inconsistent `G` every nonzero
series fails. Bounds and exponents of any size are exact. The enumeration in `truncated_series`
stops with `GKZResourceLimitError` if more than `10^7` points would be enumerated.

For a box with equal corners, `series_in_box` checks only that point. It returns an empty
list if the point is outside the lattice or its coefficient is zero. The independence check
`check_basis_independence` also uses individual coefficients.

When the base exponent `λ` and the requested exponent `v` are integral and only the constant
term of the normalizing factor is needed, `series_coefficient` cancels common factors before
multiplication. It raises `GKZResourceLimitError` if a remaining interval has more than `10^7`
factors. In the other cases the limit applies to each `|λ_j - v_j|`.

### Reusing computations

`GKZPreprocessing(A, w)` owns the data used to build systems for different parameters. Each
`GKZSystem(P, beta)` has its own arrays and caches. Keep the system to reuse its computed bases,
neighborhood and resolution. The fields of these two objects and of `RelativeFaceModule` are internal.

You may edit the arrays and dictionaries returned by the functions, including those in the result
fields listed below. For example, sorting the facets of `parameter_neighborhood(G)` or editing a
face in `nearby_parameter(G, eta).pairs` leaves subsequent computations on `G` unchanged.

Each call of `series_basis(G)` copies the data of each lattice once. Elements of the same lattice
share these data within that basis. Likewise, `relative_face_module(L)` returns the module of the
lattice `L` you pass in. The modules returned by `exponent_lattices(G)`, `relative_face_modules(G)`
and `parameter_neighborhood(G)` start with empty caches. Keep a module to reuse its tables.

### Components of the results

| Result | Fields |
|---|---|
| `ExponentLattice` | `label`, `lambda`, `U`, `V`, `eta`, `simplex_count` (`f_Λ`), `good_faces` (original labels), `module_`, `simplices` (facets giving the lattice, with their indices) |
| `SpectralSequenceData` (module) | `E1[(r,p,D)]`, `differential_ranks[(p,a,b,D)]`, `survivors[(p,a,D)]`, `pages`, `image_ranks[(p,s,t,D)]` |
| `GKZSpectralSequence` | `lattices`, `E1`, `differential_ranks`, `E_infinity`, `pages`, `cancellation_pages`, `coefficient_images`, `ranks` |
| `LatticeContribution` | `lattice`, `simplex_count`, `profile`, `ranks`, `koszul`, `excess`, `cohen_macaulay` |
| `ParameterNeighborhood` | `epsilon`, `facets`, `inverses`, `links`, `jump_arrangement`, `strata` |
| `NearbyParameter` | `eta`, `method`, `pairs`, `labels`, `profile`, `ranks` |
| `JumpIdeals` | `variables`, `betti`, `generic_ranks`, `differentials`, `I[(p,j)]`, `J[(p,k)]` |
| `ColumnJumpIdeals` | `nvariables`, `interval`, `p`, `D`, `generic_rank`, `ideals[j]`, `split_ideals`, `orders` |

An ideal is a list of polynomials, each a list of `(exponents, coefficient)` in decreasing degree reverse
lexicographic order with leading coefficient one, and the list is the reduced Gröbner basis.

## 6. Algorithms

The three implementations share the mathematical specification but not code; where the principle of a step can be changed, it differs between the languages.

| Step | Principle |
|---|---|
| Toric ideal | Saturation by elimination of `t·x_1⋯x_n - 1` from the binomials of a lattice basis of `ker A` (Groebner.jl) |
| `in_w(I_A)` and genericity | A Gröbner basis for a matrix order equivalent to `w` on each toric fiber. Each element must have a unique term of largest weight |
| Triangulation | The lower hull and the radical of `in_w(I_A)`, compared with each other |
| Residue classes `ℤA/ℤA_σ` | Breadth-first search adding columns `a_j`, classes told apart by fractional parts of `A_σ^{-1} r` |
| Semigroup membership | Reduction to faces of the cone and dynamic programming on the values of the support functions |
| Lattice points of strata | Fourier–Motzkin elimination in coordinates of a basis of `ker_ℤ A` |
| Koszul homology `c_p(s,t;D)` | Ranks of exact rational matrices on monomial bases restricted by births |
| Coefficient spaces `M_D` | Degree by degree: candidates `s_j b` and `s^F`, the relations of degree `D` lifted through the coordinates of degree `D-1`, elimination with the last candidate as pivot and back substitution, which give the multiplication matrices; coordinates of a monomial are composed lazily and memoized |
| Minimal free resolution for the jump ideals | Linear algebra degree by degree |
| Jump ideals of a column variation | Constant pivots followed by Smith form in one variable or minors in several variables |

### Reduction to faces of the cone

We denote by `a_i` the column of `A` with the index `i` and by `cone(A)` the cone spanned by the columns
of `A` over the nonnegative real numbers. For a set `S` of indices, we denote by `τ(S)` the smallest face of
`cone(A)` containing the columns `a_j` with `j ∈ S`. We also denote by `τ(S)` the set of the indices `i` with `a_i ∈ τ(S)`. The good faces are
decided by membership in `ℕA + ℤA_S` ([HG] Lemma 2.2), and this implementation reduces the membership to
faces of the cone by the equality

    ℕA + ℤA_S = ℕA + ℤA_{τ(S)}.

The proof of the equality uses neither saturation nor normality of the semigroup `ℕA`.

*Proof.* Since the columns of `A` lie on an affine hyperplane not containing the origin, the cone `cone(A)`
is pointed. If `S` is empty, then `τ(S)` is the face `{0}`, which contains no column, and both sides are
equal to `ℕA`. Suppose that `S` is not empty, and we set `u = Σ_{j∈S} a_j`. If a face of `cone(A)` contains
a sum of elements of `cone(A)`, then the face contains each of the summands. Hence the smallest face of
`cone(A)` containing `u` is `τ(S)`, and `u` lies in the relative interior of `τ(S)`. Let `i` be an element of
`τ(S)`. Since `a_i` lies in `τ(S)`, the vector `mu − a_i` lies in `τ(S)` for every sufficiently large integer
`m`. Then `mu − a_i` is a linear combination of the columns in `τ(S)` with nonnegative rational
coefficients, and hence there exists a positive integer `k` such that `k(mu − a_i) ∈ ℕA`. Thus we have
`−a_i = k(mu − a_i) + (k − 1)a_i − kmu ∈ ℕA + ℤA_S`. Since `ℕA + ℤA_S` is closed under addition and contains
`±a_i` for every `i ∈ τ(S)`, we have `ℤA_{τ(S)} ⊆ ℕA + ℤA_S`. The converse inclusion is clear. □

## 7. Examples

```julia
using GKZSeries
H = GKZSystem([[1, 1, 1, 1], [0, 1, 0, 1], [0, 0, 1, 1]], ["0", "0", "0"], ["0", "0", "0", "1"])
logarithmic_profile(H)                     # [1, 1, 0, 0]: one solution without and one with a logarithm
series_string(series_basis(H)[2], 2)       # "log(x0) - log(x1) - log(x2) + log(x3)"

G = GKZSystem([[1, 1, 1, 1], [0, 1, 3, 4]], ["1", "2"], ["1", "0", "10", "2"])
[c.excess for c in lattice_contributions(G)]  # the rank jump 1 is the excess of one lattice
nearby_parameter(G, [1, 0]).ranks             # Euler–Koszul ranks at β + (1, 0)
jump_ideals(G).J                              # where the ranks jump near β

N = RelativeFaceModule([["1", "0", "1"], ["0", "1", "1"]], [[0], [1], [0, 2], [1, 2]]; nvertices = 3)
interval_homology(N, -1, 2, 0, 2)
interval_homology(N, -1, 2, 0, 2; backend = :link)
```

## 8. Validation

Every value tested comes from hand computation, the literature or an independent reference
implementation of the author (not distributed), never from the output of this package. Agreement of the
three implementations (Risa/Asir, Macaulay2, Julia), which are written independently from the same
mathematical specification and use different principles where possible, is used as an additional check
and never as the only evidence.

- Shared test cases: 43 relative face modules (expected values from hand computation, [VK] Example 6.1 and
  the reference implementation), 24 GKZ systems with `d ≤ 3` and `n ≤ 4` (hand computation and examples of [HG]),
  12 series cases (hand computation; the binomial series and the Γ-series of the conic, of the Gauss system and
  of the Appell `F_1` system from the literature), 2 structure cases and 3 cases of the jump ideals of a column
  variation.
- Lattice indices of the facets, the facets giving each lattice, the fake indicial ideal (the fake exponents
  are zeros of its generators), expansions in boxes and invariance under a permutation of the columns are
  checked in all three languages.
- Holonomic ranks agree with the `Dmodules` package of Macaulay2 on all hand cases and on 394 parameters.
- A sweep of 851 parameters (`d ≤ 5`, `n ≤ 8`, including Appell `F_1` and Lauricella `F_D` with three
  variables) checks: agreement of the three implementations on profiles, ranks, volumes, base points,
  fake and actual exponents, standard pairs and the coefficients of 3081 series; substitution of every
  truncated series into the Euler and toric equations; linear independence of the bases; the leading
  data against initial forms of the series; invariance under row operations, column permutations and
  changes of `w` within the same chamber; the formulas of [HG] §5.3 against direct computation at 7841
  nearby parameters; and the jump ideals pointwise.
- At relative weight 1 the coefficient rows have rank 2600 and 472 are empty. Extending 489
  series to the largest minimum weight of a stratum in their lattice gives rank 3081 over the
  rationals. Each extension agrees with the original truncation on restriction.
- Each test suite also checks internal identities between ranks, profiles, Koszul homology and the
  spectral sequence of the filtration.

## 9. Benchmarks

Times in seconds on the inputs below (the conic, the quartic with a rank jump, the Gauss system, five points in the plane, Appell `F_1`, Lauricella `F_D` in three variables and an octagon of eight points). The backends compare the direct computation of `c_p(s,t;D)` with the `link` and `cycles` computations on every cell. The numbers describe these inputs only; no uniform speed-up is claimed. Each input and language was stopped after 300 seconds (420 seconds for Julia, including loading and a warm-up run), and "stopped" would mark a step that did not finish; in this run every step finished. The Risa/Asir times are CPU times, which can exceed the wall-clock time.

### Input sizes (Julia)

| input | (d, n, n-d) | volume | lattices | relative faces | max cycles | cells beyond the cycle limit | holonomic rank | max log degree |
|---|---|---|---|---|---|---|---|---|
| conic-resonant | (2, 3, 1) | 2 | 2 | 5 | 1 | 0 | 2 | 0 |
| quartic-jump | (2, 4, 2) | 4 | 3 | 7 | 0 | 0 | 5 | 0 |
| gauss-resonant | (3, 4, 1) | 2 | 1 | 12 | 10 | 0 | 2 | 1 |
| plane-five | (3, 5, 2) | 4 | 2 | 10 | 22 | 12 | 4 | 1 |
| appell-f1 | (4, 6, 2) | 3 | 1 | 32 | 43 | 40 | 3 | 1 |
| lauricella-fd3 | (5, 8, 3) | 4 | 1 | 80 | 231 | 66 | 4 | 1 |
| octagon | (3, 8, 5) | 32 | 28 | 54 | 10 | 0 | 33 | 1 |

### Stages (Julia)

| input | construction | Gröbner basis | lattice enumeration | semigroup membership | coefficient modules | log degrees | series basis | spectral sequence | total | max RSS (MB) |
|---|---|---|---|---|---|---|---|---|---|---|
| conic-resonant | 0.001 | 0.002 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.003 | 1103.145 |
| quartic-jump | 1.310 | 0.002 | 0.000 | 0.000 | 0.100 | 0.000 | 0.046 | 0.000 | 1.460 | 1108.957 |
| gauss-resonant | 0.431 | 0.197 | 0.000 | 0.000 | 0.129 | 0.000 | 0.000 | 0.000 | 0.761 | 1111.953 |
| plane-five | 1.319 | 0.002 | 0.001 | 0.000 | 0.065 | 0.000 | 0.050 | 0.000 | 1.434 | 1116.164 |
| appell-f1 | 0.460 | 0.337 | 0.001 | 0.000 | 0.135 | 0.000 | 0.000 | 0.037 | 0.972 | 1121.461 |
| lauricella-fd3 | 0.480 | 0.342 | 0.001 | 0.001 | 0.130 | 0.000 | 0.001 | 0.055 | 1.007 | 1165.887 |
| octagon | 2.197 | 0.014 | 0.002 | 0.000 | 1.356 | 0.000 | 0.120 | 0.000 | 3.712 | 1170.422 |

### Backends for the interval homology `c_p(s,t;D)`


All cells `(s,t,p,D)` of every relative face module of the input, on fresh modules (no shared caches). The cycles column omits the cells beyond the cycle limit; the number of cycles is computed before the timing, on another module.
| input | language | cells | direct | link | cycles (cells) |
|---|---|---|---|---|---|
| conic-resonant | Julia | 37 | 0.000 | 0.000 | 0.000 (37) |
| quartic-jump | Julia | 38 | 0.000 | 0.000 | 0.000 (38) |
| gauss-resonant | Julia | 100 | 0.001 | 0.001 | 0.045 (100) |
| plane-five | Julia | 109 | 0.000 | 0.001 | 0.007 (97) |
| appell-f1 | Julia | 225 | 0.003 | 0.042 | 0.022 (185) |
| lauricella-fd3 | Julia | 441 | 0.077 | 0.192 | 0.356 (375) |
| octagon | Julia | 247 | 0.001 | 0.001 | 0.006 (247) |

## 10. Limitations

- Only rational parameters are supported.
- All computations are exact; the cost grows quickly with `n`, with the volume and with the number of
  good faces. The `cycles` backend refuses cycle graphs with more than 14 independent cycles.
- Enumeration for a column variation is limited to 200000 candidate minors per ideal,
  including the splitting condition for each maximal face. For the differential in one variable,
  products of monic Smith factors give the determinantal ideals without enumerating minors.
- The hand-computed test cases of GKZ systems are small (`d ≤ 3`, `n ≤ 4`); larger systems are covered
  by the sweep only.
- Truncated substitution checks a series only up to the chosen weight.
- For the matrix order, the package clears denominators and common factors after subtracting the minimum. If needed it first subtracts a vector in the row space of `A`. These transformations preserve comparisons on each fiber. The original weight determines the series cuts. On 64-bit systems, the order allows weights up to `2^31` and input binomials of degree up to `2^32 - 1`, so their weighted degrees fit in a signed 64-bit integer. Larger inputs to this order raise `GKZResourceLimitError`.
- Explicit subface enumeration is limited to 1048576 subfaces per face. The constructor can instead scan the given good faces.

## 11. Citation information

Please cite the papers and the package.

- [HG] R. Nakano, *Logarithmic series solutions and rank jumps of homogeneous A-hypergeometric systems*, GKZSeries-papers, tag v1 (commit 007bdc8), https://github.com/NAKANORyunosuke/GKZSeries-papers/tree/007bdc8e6fc882da8b592709bda2360a47fe681d.
- [VK] R. Nakano, *Variation of the columns in the Koszul complexes for logarithmic series solutions of homogeneous A-hypergeometric systems*, GKZSeries-papers, tag v1 (commit 007bdc8).

```bibtex
@misc{GKZSeries,
  author = {Nakano, Ryunosuke},
  title  = {GKZSeries: formal series solutions of homogeneous GKZ systems},
  year   = {2026},
  note   = {Risa/Asir, Macaulay2 and Julia packages}
}
```
