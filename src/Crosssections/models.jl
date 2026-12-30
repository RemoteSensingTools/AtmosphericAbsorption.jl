"""Supertype for cross-section models (line-by-line, interpolated, …)."""
abstract type AbstractCrossSectionModel end

"""
    LineByLineModel(lines, partition; profile=Voigt(), cpf=HumlicekWeideman32(),
                    wing_cutoff=40.0, vmr=0.0, subtract_pedestal=false,
                    architecture=default_architecture())

A line-by-line cross-section model: a `LineDatabase`, its partition function, the
line `profile` and complex-probability strategy `cpf`, plus the wing cutoff [cm⁻¹],
broadening `vmr`, and compute `architecture`. Singleton `profile`/`cpf` types let the
kernel specialize at compile time.

`subtract_pedestal=true` subtracts from each line, across its window, the mean of its
values at ±`wing_cutoff` (the "pedestal"), so every line falls to zero at the cutoff. With
`wing_cutoff=25` this is the local line contribution MT_CKD is defined against: add
[`h2o_continuum`](@ref) to it for H₂O, not to the default (pedestal-included) result.
"""
struct LineByLineModel{FT,L<:LineDatabase{FT},P<:AbstractLineProfile,
                       C<:AbstractCPF,PF<:AbstractPartitionFunction,
                       A<:AbstractArchitecture} <: AbstractCrossSectionModel
    lines::L
    partition::PF
    profile::P
    cpf::C
    wing_cutoff::FT
    vmr::FT
    subtract_pedestal::Bool
    architecture::A
end

function LineByLineModel(lines::LineDatabase{FT}, partition::AbstractPartitionFunction = lines.partition;
                         profile::AbstractLineProfile = Voigt(),
                         cpf::AbstractCPF = HumlicekWeideman32(),
                         wing_cutoff = 40, vmr = 0, subtract_pedestal::Bool = false,
                         architecture::AbstractArchitecture = default_architecture()) where {FT}
    return LineByLineModel(lines, partition, profile, cpf,
                           FT(wing_cutoff), FT(vmr), subtract_pedestal, architecture)
end

function Base.show(io::IO, m::LineByLineModel{FT}) where {FT}
    print(io, "LineByLineModel{", FT, "}(", length(m.lines), " lines, ",
          nameof(typeof(m.profile)), ", ", pf_name(m.partition), ")")
end

function Base.show(io::IO, ::MIME"text/plain", m::LineByLineModel{FT}) where {FT}
    print(io, "LineByLineModel{", FT, "}")
    print(io, "\n  lines:        ", length(m.lines), " transitions — ", join(molecules(m.lines), ", "))
    print(io, "\n  source:       ", m.lines.meta.source)
    print(io, "\n  partition:    ", pf_name(m.partition))
    print(io, "\n  profile:      ", nameof(typeof(m.profile)))
    print(io, "\n  cpf:          ", nameof(typeof(m.cpf)))
    print(io, "\n  wing cutoff:  ", m.wing_cutoff, " cm⁻¹", m.subtract_pedestal ? " (pedestal subtracted)" : "")
    print(io, "\n  vmr:          ", m.vmr)
    print(io, "\n  architecture: ", nameof(typeof(m.architecture)))
end
