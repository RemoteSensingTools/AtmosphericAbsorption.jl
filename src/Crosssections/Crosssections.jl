"""
    Crosssections

The compute core, with two cross-section model types:
- `LineByLineModel` — the KernelAbstractions path: a CPU pre-pass prepares per-line
  parameters, then one kernel sums `S · profile` over lines, specialized on the profile
  and CPF singleton types for CPU/CUDA/Metal.
- `TabulatedCrossSection` — HITRAN `.xsc` panels interpolated on a CPU grid (linear in ν,
  linear in T at the nearest tabulated pressure), for molecules with no line list.
"""
module Crosssections

using KernelAbstractions
import Adapt
using Scratch: @get_scratch!
import Downloads, Serialization
using ..Architectures
using ..CachedFiles: install_file
using ..Constants
using ..LineShapes: AbstractLineProfile, Doppler, Lorentz, Voigt, SpeedDependentVoigt,
                    Rautian, SpeedDependentRautian, HartmannTran,
                    AbstractCPF, HumlicekWeideman32, evaluate
using ..PartitionFunctions: AbstractPartitionFunction, Q_ratio, pf_name
using ..LineLists: LineDatabase, molecules, molecule_symbol, resolve_molecule

export AbstractCrossSectionModel, LineByLineModel, compute_cross_section,
       compute_cross_section_profile,
       AbstractSpectralSampling, PointSampling,
       ConservativeCrossSectionSampling, ConservativeTransmissionSampling,
       spectral_cell_edges, conservative_resample,
       TabulatedCrossSection, XscBand, read_xsc, load_xsc, fetch_hitran_xsc,
       InterpolationModel, build_interpolation_model,
       save_interpolation_model, load_interpolation_model,
       AbscoLUT, read_absco, read_oco2_absco, save_absco_lut, load_absco_lut,
       AbscoCornerWeights, AbscoCornerWorkspace, weighted_absco_corners, ncorner_columns,
       absco_node_wavenumbers, absco_spectral_stencil, weighted_absco_node_sums!,
       AbstractSpectralInterpolation, LinearSpectralInterpolation, AbstractSpectralStencil, LinearSpectralStencil, stencil_node_range, stencil_query_count,
       CatmullRomSpectralInterpolation, CatmullRomSpectralStencil, spectral_stencil_reach, SpectralNodes, crosses_spectral_gap,
       spectral_interpolation, batch_stencils, batch_stencils!, StencilBatchStorage, stencil_value, interpolate_node_sums!,
       generate_absorption_cross_section

include("models.jl")
include("sampling.jl")
include("prepare.jl")
include("kernels.jl")
include("xsc.jl")
include("interpolation.jl")
include("absco.jl")
include("absco_spectrum.jl")
include("profile.jl")
include("absco_subcolumns.jl")
include("absco_layer_sums.jl")

end # module
