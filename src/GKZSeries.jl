module GKZSeries

export GKZInputError, GKZUnsupportedError, GKZResourceLimitError
export RelativeFaceModule, nforms, nvertices, good_faces, births, minimal_good_faces
export interval_homology, interval_homology_table, quotient_dimensions, cycle_count
export logarithmic_profile, cumulative_dimensions, logarithm_free_dimension, solution_dimension
export koszul_dimensions, euler_koszul_ranks
export SpectralSequenceData, spectral_sequence, image_rank_direct
export parse_rational
export GKZSystem, GKZPreprocessing, ExponentLattice, system_rank, is_consistent, triangulation, initial_ideal, toric_ideal
export fake_indicial_ideal, normalized_volume, simplex_indices, exponent_lattices, relative_face_module, relative_face_modules, holonomic_rank, rank_jump
export SeriesBasisElement, canonical_base, series_string, coefficient_modules, series_basis, series_coefficient, truncated_series, series_in_box, check_series, check_basis_independence
export LeadingGroup, leading_groups, actual_exponents, leading_logarithmic_profile, joint_logarithmic_profile
export standard_pairs, fake_exponents, unrealized_fake_exponents
export GKZSpectralSequence, LatticeContribution, lattice_contributions
export LinkData, Stratum, ParameterNeighborhood, parameter_neighborhood, NearbyParameter, nearby_parameter
export JumpIdeals, jump_ideals
export ColumnJumpIdeals, column_jump_ideals, rank_drop

import AbstractAlgebra
import Groebner

struct GKZInputError <: Exception
    msg::String
end

struct GKZUnsupportedError <: Exception
    msg::String
end

struct GKZResourceLimitError <: Exception
    msg::String
end

Base.showerror(io::IO, e::GKZInputError) = print(io, "GKZSeries: invalid input: ", e.msg)
Base.showerror(io::IO, e::GKZUnsupportedError) = print(io, "GKZSeries: unsupported input: ", e.msg)
Base.showerror(io::IO, e::GKZResourceLimitError) = print(io, "GKZSeries: resource limit: ", e.msg)

const QQ = Rational{BigInt}

include("linear_algebra.jl")
include("relative_face_module.jl")
include("relative_links.jl")
include("spectral_sequence.jl")
include("integer_lattice.jl")
include("gkz_system.jl")
include("degree_basis.jl")
include("series.jl")
include("leading.jl")
include("structure.jl")
include("jump_ideals.jl")
include("column_jumps.jl")
include("docstrings.jl")

end
