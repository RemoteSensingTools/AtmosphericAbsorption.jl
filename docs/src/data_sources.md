# Data sources

AtmosphericAbsorption.jl reads spectroscopic line lists from several providers — HITRAN and ExoMol — through a single abstraction called a **Port**. A Port knows how to locate, download, cache, and parse one kind of data source. Whatever the origin, `load_lines` returns a uniform `LineDatabase`, so the rest of the pipeline (partition functions, line shapes, cross-sections) is identical regardless of where the lines came from.

```julia
port  = HitranPort("CO2.par"; edition="HITRAN2016")
lines = load_lines(port; mol=:CO2, ν_min=6300, ν_max=6400)   # -> LineDatabase, partition attached
```

The returned `LineDatabase` already carries the right partition function (`lines.partition` — TIPS-2021 for HITRAN, the ExoMol `.pf` for ExoMol), so you build a model straight from it — no partition bookkeeping in the common path:

```julia
model = LineByLineModel(lines; profile=Voigt())     # uses lines.partition automatically
```

Downloads are written to a scratch cache and never re-fetched if already present. Alongside each cached artifact, a `.meta.toml` records its provenance — source, molecule, isotopologue, spectral window, edition/version — so a result can always be traced back to the exact data that produced it. `source_metadata(port, mol, iso)` returns this information programmatically.

## Species notation

Molecules and isotopologues are chosen with a readable, backend-agnostic notation on top of the raw HITRAN integer ids — the same names work for HITRAN and ExoMol:

```julia
load_lines(port; mol=:CO2)            # symbol  (≡ "CO2" ≡ 2)
load_lines(port; mol=:CO2, iso=:main) # principal isotopologue (≡ iso=1)
load_lines(port; mol=:ALL)            # every molecule in the file (≡ -1) — see what a band picks up
```

`:ALL` is the readable spelling of the `-1` "all" sentinel. After loading a multi-molecule band, `molecules(db)` lists what's present and `db[:CO2]` / `db[mask]` subsets it (preserving the partition function) so you can plot each species independently:

```julia
db = load_lines(HitranPort("scene.par"); mol=:ALL, ν_min=2000, ν_max=2400)
for m in molecules(db)                # e.g. [:CO2, :H2O, :N2O]
    σ = compute_cross_section(LineByLineModel(db[m]), grid, 1013.25, 296.0)
end
```

The mapping is **overridable** — adopt your own accepted codes without touching the package:

```julia
register_molecule!(:HDO, 1)                  # name an alias / a custom species
register_isotopologue!(:CO2, Symbol("636"), 2)
```

The full set of names is the [Species & isotopologues](isotopologues.md) table. `molecule_symbol(id)` and `isotopologue(mol, iso)` give the formula back for display (the model's `show` uses them).

## 1. HITRAN from a local `.par` file

If you already have a HITRAN `.par` file, wrap it in a `HitranPort` and load. The `edition` keyword records which HITRAN edition the file came from (it is provenance metadata, not a download trigger).

```julia
using AtmosphericAbsorption

port  = HitranPort("CO2.par"; edition="HITRAN2016")
lines = load_lines(port; mol=:CO2, iso=:main, ν_min=6300, ν_max=6400, min_strength=0.0)
```

`load_lines` accepts windowing and filtering keywords:

- `mol`, `iso` — select a molecule / isotopologue (a symbol `:CO2`/`:main`, a string, an integer id, or `:ALL` for all).
- `ν_min`, `ν_max` — spectral window in cm⁻¹.
- `min_strength` — drop lines weaker than this threshold (cm⁻¹/(molecule·cm⁻²)).
- `FT` — element type of the returned line list, `Float64` (default) or `Float32`.

## 2. HITRAN direct download

To fetch lines straight from hitran.org, make a remote `HitranPort(; edition)` handle and ask `load_lines` for a molecule + band — it downloads that window once into the scratch cache and reuses it thereafter (`force=true` re-downloads). The handle carries no molecule or band, so define it once and reuse it across as many species as you like. This endpoint is public and needs no API key. hitran.org serves only the **current** HITRAN edition (HITRAN2024 at the time of writing); `edition` is part of the cached file's name and is recorded as provenance, but it does not request an older edition; a download under another label gives a warning. To use an older edition, load a local `.par` file with section 1. Please [cite](citing.md) the HITRAN edition you used.

```julia
using AtmosphericAbsorption

port = HitranPort(; edition="HITRAN2024")            # a reusable handle — no download yet
co2  = load_lines(port; mol=:CO2, ν_min=6300, ν_max=6400)   # fetch (cached) + read
h2o  = load_lines(port; mol=:H2O, ν_min=7000, ν_max=7100)   # same handle, another species

lines = load_hitran(:CO2; numin=6300, numax=6400, edition="HITRAN2024")   # one-shot shortcut
```

If you only want the raw `.par` on disk, `fetch_hitran` downloads it and returns the file path:

```julia
path = fetch_hitran("CO2"; numin=6300, numax=6400, edition="HITRAN2024")
```

Each file is named after the molecule, edition and wavenumber range, such as `O2_HITRAN2024_12885-13030.par`, so requests for different ranges, also from several processes at once, never replace each other's lines. A request that a cached file covers returns that file, which may then hold lines outside the requested range. An incomplete download is an error, and a cached file that no longer matches its recorded checksum is downloaded again. Files named only after the molecule (`O2.par`, from version 0.2.2 and earlier) are no longer used and can be deleted.

The default HITRAN download provides the standard Voigt line parameters (air/self half-widths, pressure shifts, and temperature exponents). It does **not** carry first-order line-mixing coefficients — those, along with the speed-dependent and Hartmann–Tran parameters, come from the authenticated endpoint below, so a basic `.par` load applies no line mixing.

## 3. HITRAN authenticated NON-Voigt parameters

HITRAN's advanced line-shape parameters — speed-dependent broadening, Hartmann–Tran, and full line-mixing — live behind an authenticated endpoint. You need a free API key from your profile page on hitran.org.

The key is held in memory only for the duration of your session. It is never written to disk and must never be committed to a repository. Provide it one of two ways:

```julia
using AtmosphericAbsorption

# Option A: activate explicitly (key kept in memory only, never stored)
activate_hitran!("your-key")

# Option B: set the environment variable before starting Julia
#   export HITRAN_API_KEY="your-key"
```

With the key active, `load_hitran_nonvoigt` fetches the advanced parameters and fills the corresponding columns of the `LineDatabase` — the speed-dependent / Hartmann–Tran terms (`γ2_air`, `δ2_air`, `η`, `νVC`), the first-order line-mixing coefficient `Y_LM` (from HITRAN's `Y_HT_air_296`, falling back to `Y_SDV_air_296`), and the self-broadening temperature exponent `n_self` and pressure shift `δ_self` (absent from the basic `.par` format). Line mixing then folds into every collisional profile automatically for the lines that carry it (e.g. CO₂ and O₂ Q-branches); the self parameters refine the width and shift at non-zero broadener `vmr` (`n_self` defaults to `n_air`, `δ_self` to 0 where HITRAN omits them):

```julia
db = load_hitran_nonvoigt("H2O"; numin=3700, numax=3850, min_strength=0.0, FT=Float64)
```

To actually use those parameters, choose a non-Voigt profile when building the model — `SpeedDependentVoigt()` for speed-dependent broadening, or `HartmannTran()` for the full Hartmann–Tran profile:

```julia
model = LineByLineModel(db; profile=HartmannTran(), wing_cutoff=40.0)   # partition rides on db

grid  = collect(3700.0:0.01:3850.0)      # cm⁻¹
σ     = compute_cross_section(model, grid, 1013.25, 296.0)   # p[hPa], T[K]
```

These advanced profiles reproduce HAPI's reference `pcqsdhc` evaluation to ~1e-6.

## 4. ExoMol

ExoMol line lists are loaded through an `ExoMolPort`. ExoMol stores transitions with Einstein-A coefficients rather than precomputed intensities, so line strengths are computed on the fly from the Einstein-A coefficient and the ExoMol partition function. The `hitran_mol` / `hitran_iso` keywords map the ExoMol species onto the corresponding HITRAN molecule and isotopologue IDs, so the downstream pipeline is unchanged.

```julia
using AtmosphericAbsorption

port  = ExoMolPort("CO", "12C-16O", "Li2015"; hitran_mol=5, hitran_iso=1)
lines = load_lines(port; ν_min=2000, ν_max=2200)
pf    = partition_function(port, 5, 1)    # TabulatedPF from the ExoMol .pf file
```

Pair the port with its own `partition_function` — for ExoMol this returns a `TabulatedPF` built from the ExoMol `.pf` file, which is the partition function used to derive the intensities. Computed ExoMol intensities agree with HITRAN to better than 0.05% for CO.

ExoMol `.trans` files can be enormous (often gigabytes). They are streamed and windowed during loading rather than read into memory all at once, so requesting a narrow `ν_min`/`ν_max` window keeps the footprint small. As with HITRAN, the download is cached in scratch with a `.meta.toml` recording the species, line-list name (`"Li2015"` above), and spectral window for full provenance. Please [cite](citing.md#ExoMol) the ExoMol database and the paper for the line list you use; for `Li2015`, that is Li et al. (2015).

```julia
model = LineByLineModel(lines, pf; profile=Voigt(), wing_cutoff=40.0)
grid  = collect(2000.0:0.01:2200.0)                     # cm⁻¹
σ     = compute_cross_section(model, grid, 1013.25, 296.0)   # cm²/molecule
```

### ExoMol ↔ HITRAN cross-check

Because the two providers store fundamentally different quantities — ExoMol gives Einstein-A coefficients and a partition function, HITRAN gives precomputed intensities — agreement between them is a strong end-to-end test of the intensity machinery. The figure below overlays the CO cross-section from ExoMol's *Li2015* line list (intensities derived from Einstein-A on the fly) and from HITRAN over a slice of the 4.7 µm fundamental band, at the same pressure and temperature. Line positions coincide and matched-line intensities agree to **0.045 %**; the residual difference in the wings is broadening-limited (the two providers carry slightly different air-broadening parameters), not an intensity error.

```@raw html
<iframe title="ExoMol vs HITRAN CO" src="assets/plots/exomol_co_xsec.html" loading="lazy" style="width:100%;height:520px;border:1px solid var(--vp-c-divider);border-radius:8px;"></iframe>
```

The recipe that produces this comparison is in [Examples](@ref) (§2); the figure itself is regenerated by `benchmark/gen_exomol_fig.jl`.

## 5. Tabulated cross-sections (HITRAN `.xsc`)

Many heavy or strongly-mixing molecules — CFCs, HFCs, SF₆, and assorted VOCs — have no usable line list. HITRAN distributes them instead as **tabulated absorption cross-sections** (`.xsc`): laboratory-measured σ(ν) panels at fixed temperature and pressure. These are loaded through a different model type, `TabulatedCrossSection`, but expose the same `compute_cross_section` call as the line-by-line path.

```julia
using AtmosphericAbsorption

# Download a HITRAN .xsc by filename (as listed on hitran.org), or point at a local file
path  = fetch_hitran_xsc("SF6_..._N2.xsc")        # or: path = "/data/SF6.xsc"
model = load_xsc(path)                             # -> TabulatedCrossSection

grid = collect(940.0:0.1:960.0)                    # cm⁻¹
σ    = compute_cross_section(model, grid, 1013.25, 296.0)   # p[hPa], T[K]
```

A `.xsc` file holds one or more (T, p) panels; `compute_cross_section` interpolates σ onto your grid — linearly in wavenumber, and linearly in temperature at the nearest tabulated pressure, clamping to the measured range. Wavenumbers outside every panel return zero. `read_xsc(path)` returns the raw `XscBand`s if you want the panels directly.

## 6. AER ABSCO tabulated cross-sections

AER's **ABSCO** tables — the precomputed cross-sections behind OCO-2/3, MicroCarb and similar retrievals — tabulate σ on a dense grid of (wavenumber, pressure, temperature, **H₂O broadener VMR**). Their grid is awkward to interpolate directly: the temperature nodes *slide with pressure* (each pressure level carries its own set of temperatures). Rather than resample onto a regular cube (which wastes storage on the corners ABSCO never covers and blurs the values), `read_absco` keeps the native grid in an [`AbscoLUT`](@ref) and interpolates at query time — so **querying at an original node returns the stored spectrum exactly**. The `.hdf` files are HDF5, read through NCDatasets (`using NCDatasets` enables `read_absco`; the core package stays NetCDF-free).

```julia
using AtmosphericAbsorption, NCDatasets

lut  = read_oco2_absco("co2_v52.hdf", :wco2)       # -> AbscoLUT (Float32)

grid = collect(6170.0:0.01:6270.0)                  # cm⁻¹
σ    = compute_cross_section(lut, grid, 500.0, 250.0; vmr = 0.03)   # H₂O broadener VMR = 3 %
```

The H₂O broadener is a genuine third interpolation axis (`vmr`, default dry = 0). Production OCO
lookups use `interp=:linear`, giving linear interpolation in wavenumber, pressure, each pressure
level's own temperature axis, and broadener VMR. The CO₂ and H₂O source files contain disjoint
windows: `read_absco` rejects a selection that crosses an internal gap, while
`read_oco2_absco(path, :o2 | :wco2 | :sco2)` safely selects the complete continuous source slab.

Like every model here, `AbscoLUT` runs on CPU **or** GPU — pass `architecture=GPU()` when reading,
or restore a portable product with `load_absco_lut(file; architecture=GPU())`. The repeatable
six-product builder and deployment validator are `benchmark/build_oco2_absco_luts.jl` and
`benchmark/validate_oco2_absco_luts.jl`; validation covers raw-node equality, independent off-node
linear interpolation, Float32 CPU/GPU parity, temperature leave-one-out transmission, and timings.

## Solar Fraunhofer lines

`ToonLineList` reads the empirical GGG `.108` format. `solar_transmittance` synthesizes a
dimensionless, continuum-normalized solar spectrum on an increasing vacuum wavenumber
grid in cm⁻¹. The optional download pins the SHA-256 of JPL's 53,050-line 2024 edition.

```julia
using AtmosphericAbsorption
lines = ToonLineList(fetch_toon_lines())
ν = 12940.0:0.01:12970.0
integrated = solar_transmittance(lines, ν)                    # reflected sunlight
center = solar_transmittance(lines, ν; disk_fraction=0.0)     # solar disk center
```

For an instrument looking directly at part of the Sun, set the fraction of solar **diameter**
admitted by its field of view (0 for the disk-center limit, 1 for the full disk). The empirical
line parameters depend on this fraction, and solar rotation broadens the lines. To reproduce
GGG's original 90 cm⁻¹ search outside a requested window, pass `line_margin=90`. The default
also includes distant lines whose wings reach the window, as in a full spectral atlas.
Convert vacuum wavelength in nm to wavenumber as `1e7 / λ`. Absolute irradiance requires
a separate continuum model. [Toon's JPL spectra and line list](https://mark4sun.jpl.nasa.gov/toon/solar/solar_spectrum.html)

For repeated fits, prepare a [`SolarTransmission`](@ref) once over the required
rest-frame interval, including any margin for Doppler and wavelength calibration.
The prepared spectrum provides a cubic interpolant in the requested spectral
coordinate. Save its nodes and provenance for future processes or orbits.

```julia
spectrum = generate_solar_transmission(2024, 756.5, 758.5, 1.0)
save_solar_transmission("oco-a-band-solar.tsv", spectrum)

solar = load_solar_transmission("oco-a-band-solar.tsv")
solar(757.25)
solar.([757.25, 757.27, 757.30])
```

Wavelength in nm is the default. For wavenumber bounds and queries in cm⁻¹ use
`coordinate=:wavenumber_cm1`. The interpolant accepts both endpoints and rejects
queries beyond them. To work offline, pass a local file or parsed list with the
`linelist` keyword. `spacing` sets a maximum step in the chosen coordinate.

The reference harness uses the [upstream GGG calculation](https://github.com/TCCON/GGG/blob/c00c09d28e934f3702611daad0e0fff29b0e9108/src/comn/solar_pts.f) as an independent check. To repeat the comparisons,
run `test/reference/toon_reference.jl` with the inputs listed in its header. Across the
3,270,001 samples of each published 2024 spectrum (600–33,300 cm⁻¹, 0.01 cm⁻¹ spacing),
the maximum absolute differences in historical mode were 5.26 × 10⁻⁶ at disk center and
5.29 × 10⁻⁶ for the full disk. JPL tabulates five decimal places. In the OCO A band the
maximum difference from GGG was below 1.1 × 10⁻⁷ at disk fractions 0.25, 0.50 and 0.75.

## Provenance and reproducibility

Every cached artifact carries a `.meta.toml` sidecar recording its source, molecule/isotopologue, spectral window, and edition or line-list version. This lets you confirm — months later, or on another machine — exactly which spectroscopic data underlies a cross-section, and is the recommended way to track data versions in reproducible workflows. Query it at runtime with `source_metadata(port, mol, iso)`.

It also tells you which HITRAN edition to cite: please cite the edition behind your results. See [Citing](citing.md) for the references.

### Reuse an ABSCO band across orbits

Stage the continuous spectral band once from local ABSCO files, allowing
enough coverage for the instrument response and Doppler shifts. The band
keeps the native spectral nodes and all pressure, temperature, and broadener
nodes by default.

```julia
using AtmosphericAbsorption, NCDatasets

# One-time staging from the local ABSCO 5.2 distribution
co2 = generate_absorption_cross_section(:CO2, v"5.2", 1597.5, 1606.5;
                                        directory="/path/to/v5.2_final")
save_absco_lut("co2_weak_v52.absco", co2.lut)

# In later jobs, reuse the band and evaluate each sounding's own Met state.
lut = load_absco_lut("co2_weak_v52.absco")
co2 = generate_absorption_cross_section(lut, 1597.5, 1606.5)
σ = co2(850.0, 284.0; vmr=0.012)  # hPa, K, H₂O broadener mole fraction
σ([1600.03, 1600.06])             # cross sections in cm² per molecule
co2(1599.91, 750.0, 273.0; vmr=0.009)
```

### Use Float32 cross sections with the original wavenumbers

For a closely sampled band, keep the source `Float64` wavenumbers to place
queries within the original spectral intervals. The CPU calculates the index
and fraction from the absolute wavenumbers in cm⁻¹. The GPU uses `Int32`
indices and `Float32` fractions with the `Float32` cross sections.

```julia
using AtmosphericAbsorption, NCDatasets

# Stage from raw ABSCO, or convert a saved LUT with original Float64 wavenumbers.
raw = read_oco2_absco("co2_v52.hdf", :wco2; FT=Float32, exact_wavenumbers=true)
lut = load_absco_lut("co2_weak_v52.absco"; FT=Float32, exact_wavenumbers=true)
save_absco_lut("co2_weak_exact_axis.absco", lut)

# Load the saved Float32 table and retain its Float64 host axis.
using CUDA
gpu = load_absco_lut("co2_weak_exact_axis.absco"; architecture=GPU())
```

Use the original file when a saved LUT contains rounded `Float32`
wavenumbers. `exact_wavenumbers=true` requires a stored `Float64` axis.
When constructing a table from arrays, pass native `Float64` values as `ν`
and `Float32` arrays as `p`, `T`, `vmr` and `σ` to
`AbscoLUT(mol, iso, ν, p, T, vmr, σ; architecture=CPU())`. Save and load
this table with the same calls shown above.
