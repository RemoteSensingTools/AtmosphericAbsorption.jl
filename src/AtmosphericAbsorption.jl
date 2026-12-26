"""
    AtmosphericAbsorption

Clean-slate, GPU-accelerated molecular absorption cross-sections for atmospheric
radiative transfer. Pluggable line-list sources (HITRAN, ExoMol, …), advanced line
shapes (Voigt → speed-dependent Voigt → Hartmann-Tran), line mixing, and continua.

Phase 0 surface: `Architectures`, `Constants`, `LineShapes`, `PartitionFunctions`.
"""
module AtmosphericAbsorption

include("Architectures/Architectures.jl")
include("Constants/Constants.jl")
include("CachedFiles.jl")
include("LineShapes/LineShapes.jl")
include("PartitionFunctions/PartitionFunctions.jl")
include("LineLists/LineLists.jl")
include("Crosssections/Crosssections.jl")
include("Continuum/Continuum.jl")
include("solar_data.jl")
include("solar.jl")
include("solar_transmission.jl")

using .Architectures
using .CachedFiles: install_file
using .LineShapes
using .PartitionFunctions
using .LineLists
using .Crosssections
using .Continuum

# Compute backends
export AbstractArchitecture, CPU, GPU, MetalGPU, default_architecture, array_type
export ToonLineList, fetch_toon_lines, solar_transmittance
export SolarTransmission, solar_transmittance!, generate_solar_transmission, save_solar_transmission, load_solar_transmission
# Line-shape math (evaluate is an internal kernel helper — not exported)
export AbstractLineProfile, Doppler, Lorentz, Voigt, SpeedDependentVoigt,
       Rautian, SpeedDependentRautian, HartmannTran,
       AbstractCPF, HumlicekWeideman32, ErfcxCPF, w, dw, pcqsdhc
# Partition functions
export AbstractPartitionFunction, TabulatedPF, TIPS2017PF, TIPS2021PF, Q, Q_ratio, pf_name
# Line lists
export AbstractLineListPort, LineDatabase, SourceMetadata,
       load_lines, partition_function, source_metadata, HitranPort, ExoMolPort,
       fetch_hitran, load_hitran, activate_hitran!, fetch_hitran_nonvoigt, load_hitran_nonvoigt,
       molecules, molecule_number, molecule_symbol, isotopologue,
       register_molecule!, register_isotopologue!, resolve_molecule, resolve_isotopologue
# Cross-section compute core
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
# Continuum (CIA + MT_CKD water vapor)
export CIATable, parse_cia_file, load_cia, cia_cross_section, cia_cross_section!,
       MTCKDTable, MTCKDBand, load_mtckd, build_mtckd_band, h2o_continuum, h2o_continuum!

end # module
