# GKZSeries.jl

Formal series solutions and structure analysis of homogeneous GKZ (A-hypergeometric) systems in Julia.
The package computes, in exact arithmetic and for every rational parameter, resonant or not, the exponent lattices, the
distribution of the logarithmic degrees of all coefficients, bases of formal series solutions in the direction of a weight,
the holonomic rank, the ranks of all Euler–Koszul homology modules and the structure of the rank jumps.

## Installation

GKZSeries.jl requires Julia 1.10 or later and depends on Groebner.jl and AbstractAlgebra.jl, which are
used for Gröbner bases only. The package directory follows the layout of the Julia General Registry
(`Project.toml`, `src/`, `test/`).

```julia
using Pkg
Pkg.develop(path = "path/to/GKZSeries.jl")   # or Pkg.add(url = ...) once the repository is public
Pkg.test("GKZSeries")
```

## Quick start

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

The full manual, with the mathematical background, the API reference, the algorithms, the validation, benchmarks and
limitations, is `docs/manual.md`.

## Citation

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
