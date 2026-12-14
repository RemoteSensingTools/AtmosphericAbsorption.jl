# API reference

```@meta
CurrentModule = AtmosphericAbsorption
```

## Line lists & data sources

```@docs
LineDatabase
SourceMetadata
load_lines
source_metadata
HitranPort
fetch_hitran
load_hitran
ExoMolPort
activate_hitran!
fetch_hitran_nonvoigt
load_hitran_nonvoigt
```

## Solar reference spectra

```@docs
ToonLineList
fetch_toon_lines
solar_transmittance
SolarTransmission
solar_transmittance!
generate_solar_transmission
save_solar_transmission
load_solar_transmission
```

## Species notation

Name molecules and isotopologues with the backend-agnostic notation (see the
[Species & isotopologues](isotopologues.md) table); the mapping is overridable.

```@docs
molecules
molecule_number
molecule_symbol
isotopologue
register_molecule!
register_isotopologue!
```

## Cross-section model

```@docs
LineByLineModel
compute_cross_section
```

### Spectral sampling

```@docs
PointSampling
ConservativeCrossSectionSampling
ConservativeTransmissionSampling
spectral_cell_edges
conservative_resample
```

## Interpolation tables (precomputed LUTs)

```@docs
InterpolationModel
build_interpolation_model
save_interpolation_model
```

## ABSCO lookup tables

AER ABSCO tabulated cross-sections on their native grid (per-pressure temperature axis + an H₂O
broadener third axis); `read_absco` needs NCDatasets (`using NCDatasets`). Runs on CPU or GPU.

```@docs
AbscoLUT
read_absco
read_oco2_absco
generate_absorption_cross_section
save_absco_lut
load_absco_lut
```

Weighted layer sums `Σₖ wₖc σ(ν; pₖ, Tₖ, qₖ)` reduce to weighted sums of table
spectra at the thermodynamic corners the layers reach. Callers can batch the
node sums of many soundings on a device and interpolate them with a spectral
stencil computed on the host in Float64: (1) reduce each sounding's layers with
`weighted_absco_corners`, (2) bracket its wavenumbers with
`absco_spectral_stencil`, (3) evaluate the corner sums over
`stencil_node_range` with `weighted_absco_node_sums!`, which runs in the
table's value type on its architecture, and (4) interpolate the node sums with
`interpolate_node_sums!`, or inside a caller's kernel with `stencil_value`.
`batch_stencils` joins the stencils of several soundings into one matrix
stencil, which `Adapt.adapt` moves to a device; `batch_stencils!` writes the
same batch into a reused `StencilBatchStorage`.

```@docs
AbscoCornerWeights
AbscoCornerWorkspace
weighted_absco_corners
ncorner_columns
absco_node_wavenumbers
SpectralNodes
crosses_spectral_gap
AbstractSpectralInterpolation
LinearSpectralInterpolation
CatmullRomSpectralInterpolation
spectral_stencil_reach
AbstractSpectralStencil
LinearSpectralStencil
CatmullRomSpectralStencil
spectral_interpolation
absco_spectral_stencil
batch_stencils
StencilBatchStorage
batch_stencils!
stencil_node_range
stencil_query_count
stencil_value
weighted_absco_node_sums!
interpolate_node_sums!
```

## Tabulated cross-sections (HITRAN `.xsc`)

```@docs
TabulatedCrossSection
XscBand
read_xsc
load_xsc
fetch_hitran_xsc
```

## Line shapes

```@docs
AtmosphericAbsorption.LineShapes.Doppler
AtmosphericAbsorption.LineShapes.Lorentz
AtmosphericAbsorption.LineShapes.Voigt
AtmosphericAbsorption.LineShapes.SpeedDependentVoigt
AtmosphericAbsorption.LineShapes.Rautian
AtmosphericAbsorption.LineShapes.SpeedDependentRautian
AtmosphericAbsorption.LineShapes.HartmannTran
AtmosphericAbsorption.LineShapes.doppler
AtmosphericAbsorption.LineShapes.lorentz
AtmosphericAbsorption.LineShapes.voigt
AtmosphericAbsorption.LineShapes.HumlicekWeideman32
AtmosphericAbsorption.LineShapes.ErfcxCPF
AtmosphericAbsorption.LineShapes.dw
```

## Partition functions (advanced)

Normally the partition function rides on the `LineDatabase` (set by the port) and the
model picks it up automatically — you only reach for these to pin a specific edition.

```@docs
partition_function
AbstractPartitionFunction
TIPS2021PF
TIPS2017PF
TabulatedPF
Q_ratio
pf_name
```

## Continuum

```@docs
load_mtckd
build_mtckd_band
h2o_continuum
h2o_continuum!
load_cia
parse_cia_file
cia_cross_section
cia_cross_section!
```

## Compute backends

```@docs
AtmosphericAbsorption.Architectures.CPU
AtmosphericAbsorption.Architectures.GPU
AtmosphericAbsorption.Architectures.MetalGPU
AtmosphericAbsorption.Architectures.default_architecture
```
