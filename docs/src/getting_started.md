# Getting started

Welcome to **AtmosphericAbsorption.jl** — a GPU-accelerated package for computing molecular absorption cross-sections directly from spectroscopic line databases (HITRAN, ExoMol) and continuum models (MT-CKD, CIA). It validates against HAPI, the HITRAN reference implementation, to better than 5×10⁻³ on real CO₂/H₂O spectra, and runs the same code on CPU or GPU at single or double precision.

This page gets you from a fresh install to your first cross-section in a few minutes.

## Installation

The package requires **Julia 1.9 or newer**. From the Julia REPL, press `]` to enter the package manager and add it:

```julia
pkg> add AtmosphericAbsorption
```

Then load it like any other package:

```julia
using AtmosphericAbsorption
```

GPU acceleration is optional and loads automatically when you bring in the relevant backend. For NVIDIA cards add `using CUDA`; on Apple silicon add `using Metal`. Until then everything runs on the CPU, which is the default. You do not need a GPU to follow this guide.

## The mental model

Computing a cross-section is a three-step pipeline:

1. **Get a line list.** A *Port* points at a data source — a HITRAN `.par` file, a download from hitran.org, or an ExoMol line list. `load_lines(port)` reads it into a `LineDatabase`, with the right partition function attached automatically (TIPS-2021 for HITRAN, the ExoMol `.pf` for ExoMol). Molecules are named with the [species notation](data_sources.md#species-notation) (`mol=:CO2`).
2. **Build a model.** `LineByLineModel(lines; …)` bundles the line list (and its partition function), a line-shape `profile` (Voigt by default), and numerical choices (wing cutoff, broadener VMR, architecture).
3. **Evaluate it.** `compute_cross_section(model, grid, pressure, temperature)` returns the cross-section sampled on your wavenumber grid.

```
data source (Port)  ──load_lines──▶  LineDatabase
                                          │
                    partition_function    │
                              └───────┐    │
                                   LineByLineModel
                                          │
                       compute_cross_section(grid, p, T)
                                          │
                                          ▼
                                σ  [cm²/molecule]
```

### Units (used everywhere)

| Quantity | Unit |
|---|---|
| Wavenumber grid, `ν0`, `numin`/`numax` | cm⁻¹ |
| Pressure | hPa |
| Temperature | K |
| Cross-section `σ` | cm²/molecule |
| `wing_cutoff` | cm⁻¹ |

The cross-section grid is wavenumber [cm⁻¹] by default. If your grid is in **wavelength
[nm]** instead, pass `wavelength_flag=true` to `compute_cross_section`; the grid is
converted to wavenumber internally (`ν = NM_PER_M / λ`, so the wing cutoff is always
applied in cm⁻¹) and the returned `σ` is aligned element-for-element with your nm grid in
its original order — a nm-ascending grid (wavenumber-descending) comes back nm-ascending.

## A first end-to-end example

Let's download CO₂ from hitran.org over 6300–6400 cm⁻¹ and compute its cross-section at a mid-troposphere state of **p = 500 hPa, T = 250 K**. The HITRAN download is public — no account or API key is needed.

```julia
using AtmosphericAbsorption

# 1. A handle to the HITRAN database (just the edition — no download yet)
port = HitranPort(; edition="HITRAN2024")

# 2. Read CO2 lines for our window — load_lines fetches (cached) and reads them
#    (the partition function rides along on the LineDatabase)
lines = load_lines(port; mol=:CO2, ν_min=6300, ν_max=6400)

# 3. Build the line-by-line model (Voigt profile by default)
model = LineByLineModel(lines; profile=Voigt(), wing_cutoff=40.0)

# 4. Evaluate on a 0.01 cm⁻¹ grid at p = 500 hPa, T = 250 K
grid = collect(6300.0:0.01:6400.0)               # cm⁻¹
σ    = compute_cross_section(model, grid, 500.0, 250.0)   # cm²/molecule
```

`σ` is a `Vector` the same length as `grid`, giving the absorption cross-section in **cm²/molecule** at each wavenumber. The line strengths are automatically scaled from their 296 K reference values to the requested temperature using the model's partition function, so you do not have to apply any temperature correction yourself. The interactive plot below shows the same band at three temperatures — drag to zoom, hover to read off values.

```@raw html
<iframe title="CO2 vs temperature" src="assets/plots/co2_temperature.html" loading="lazy" style="width:100%;height:520px;border:1px solid var(--vp-c-divider);border-radius:8px;"></iframe>
```

The forest of peaks is the CO₂ line manifold in this band; each line is broadened by pressure (Lorentz wings) and temperature (Doppler core), which the Voigt profile combines. As the temperature drops the population redistributes over the rotational states — low-energy lines strengthen, high-energy ones weaken — and the Doppler cores narrow.

## Loading from a local `.par` file

If you already have a HITRAN `.par` file on disk — for example one you downloaded earlier — point a `HitranPort` at the file instead of requesting a download. Everything downstream is identical.

```julia
using AtmosphericAbsorption

# A Port backed by a local HITRAN .par file
port = HitranPort("CO2.par"; edition="HITRAN2016")

lines = load_lines(port; mol=:CO2, ν_min=6300, ν_max=6400, min_strength=0.0)

model = LineByLineModel(lines; profile=Voigt(), wing_cutoff=40.0)
# To pin a specific partition edition (e.g. to reproduce HAPI), pass it explicitly:
#   LineByLineModel(lines, TIPS2017PF(); profile=Voigt())

grid = collect(6300.0:0.01:6400.0)
σ    = compute_cross_section(model, grid, 500.0, 250.0)
```

The `load_lines` keywords let you trim the line list as you read it: `ν_min`/`ν_max` clip the spectral range, `min_strength` drops weak lines below a chosen intensity, and `mol`/`iso` restrict to a specific molecule or isotopologue. Passing `FT=Float32` produces a Float32 line list and a fully Float32 pipeline — handy for GPU runs. Float32 agrees with Float64 to a few 1e-7 relative in Voigt line cores. Known limits: detuning rounded to 1 Float32 ulp (9.8e-4 cm⁻¹ at 13100 cm⁻¹), SDV/HT wings lose accuracy to W1−W2 cancellation (1e-4 to 1.5e-2 relative).

## What you get back

`compute_cross_section` returns a `Vector` of cross-sections in **cm²/molecule**, one value per grid point, living on the model's device. On the CPU that is an ordinary `Array`. If you build the model with `architecture=GPU()` (or `MetalGPU()` on Apple silicon), the result lives on the GPU — wrap it with `Array(σ)` to copy it back to the host for plotting or saving.

To turn a cross-section into an optical depth, multiply by the absorber number density and the path length yourself; the package deliberately returns the pure cross-section so you stay in control of the atmospheric bookkeeping.

## Sampling unresolved lines conservatively

The default `PointSampling()` evaluates the model only at the requested grid
centers and preserves the original API:

```julia
σ = compute_cross_section(model, grid, 500.0, 250.0)
# exactly equivalent to:
σ = compute_cross_section(model, grid, 500.0, 250.0, PointSampling())
```

That is efficient when the grid resolves the spectrum. For a coarse grid that
may miss narrow lines, choose one of two conservative strategies:

```julia
# Preserve the cell integral of σ. Cell edges are inferred from grid centers.
σ_bar = compute_cross_section(
    model, grid, 500.0, 250.0,
    ConservativeCrossSectionSampling(refinement=32),
)

# Preserve mean transmission at this particular column [molecules/cm²].
N = 2.0e22
σ_eff = compute_cross_section(
    model, grid, 500.0, 250.0,
    ConservativeTransmissionSampling(N; refinement=32),
)
T_bar = exp.(-N .* σ_eff)
```

Cross-section and transmission conservation are nearly identical for smooth or
optically thin absorption. They differ for unresolved narrow or saturated lines:
averaging `exp(-N*σ)` accounts for light transmitted between sub-cell line peaks,
whereas applying Beer--Lambert to mean `σ` does not. The transmission-preserving
effective cross-section therefore depends on `N`.

For a multilayer or multispecies atmosphere, first combine the resolved optical
depths, then average their total transmission:

```julia
τ_total = sum(layer_optical_depths)
T_bar = conservative_resample(
    fine_grid, exp.(-τ_total), grid; cell_edges=optional_edges,
)
```

Set `fine_step` to control the resolved-grid spacing directly, or use
`refinement` (default 32 fine intervals per smallest target cell). Pass explicit
`cell_edges` when the instrument pixel boundaries are known.

## Where to next

- Swap `profile=Voigt()` for `Doppler()`, `Lorentz()`, `SpeedDependentVoigt()`, or `HartmannTran()` to explore different line-shape physics.
- Use `ExoMolPort` to pull line lists from exomol.com for molecules and temperature ranges beyond HITRAN's coverage.
- Add the MT-CKD water-vapor continuum (`load_mtckd`) or collision-induced absorption (`load_cia`) on top of the line-by-line cross-section.
- Run on a GPU by passing `architecture=GPU()` after `using CUDA` — the same pipeline, no code changes.
