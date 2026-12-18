"""StellarTracks.PARSEC provides access to the PARSEC V1.2S stellar tracks."""
module PARSEC

# imports from parent module
using ..StellarTracks: AbstractTrack, AbstractTrackSet, AbstractTrackLibrary,
                       uniqueidx, _generic_trackset_interp, _pchip_svector, _top_down_indices, _amr, _isochrone_masses, _coverage_flags, AMR, _flatten,
                       _supported_masses, PARSECChemistry, Mbol, logL
import ..StellarTracks: mass, post_rgb, isochrone, gridname
import ..StellarTracks: X, Y, Z, MH, FeH, alphaFe, chemistry # X_phot, Y_phot, Z_phot

import CSV
using CodecZlib: GzipDecompressorStream
using DataDeps: register, DataDep, @datadep_str, unpack
using DelimitedFiles: readdlm
import JLD2 # for saving files in binary format
using ProgressMeter: @showprogress
# import Tables # For Tables.matrix conversion, "1" compat
import Tar
using TypedTables: Table
# import p7zip_jll: p7zip

# Imports for core module code
using ArgCheck: @argcheck
using StaticArrays: SVector
# import Interpolations: interpolate, Gridded, Linear, deduplicate_knots!
using DataInterpolations: AkimaInterpolation, LinearInterpolation, CubicSpline, PCHIPInterpolation, CubicHermiteSpline

# Number of EEP points per evolutionary phase
# starting from beginning of pre-main sequence through
# to thermally-pulsating AGB.
const eep_lengths = (PMS_BEG = 200,  # beginning of PMS to beginning of MS
                     MS_BEG = 200,   # beginning of MS to logTe min on MS
                     MS_TMIN = 200,  # logTe min on MS to MSTO 
                     MS_TO = 500,    # MSTO to TRGB
                     RG_TIP = 30,    # TRGB to beginning core He fusion
                     HE_BEG = 500,   # beginning core He fusion to end core He fusion
                     END_CHEB = 100, # end of core he fusion to beginning of TP-AGB
                     TPAGB_BEG = 200)
# Indices where the different phases begin
const eep_idxs = NamedTuple{keys(eep_lengths)}((1, (cumsum(values(eep_lengths)[begin:end-1]) .+ 1)...))
# HB files can have length 600 (HE_beg to END_CHEB) or 800 (including TPAGB as well)

# Column names for the stellar evolutionary tracks;
# units are log[yr], solar masses, log[K], bolometric mag, solar surface gravity (cgs)
# logAge in HB files stars from the ZAHB. Mbol and logg are calculated from parsec output as
# Mbol = 4.77 - 2.5 * log L (converted on load to the IAU scale; see `file_mbol_sun`)
# log g = -10.616 + log mass + 4.0 * log Teff - log L
const track_header = SVector{6, String}("logAge", "mass", "logTe", "Mbol", "logg", "C_O")
const track_header_symbols = Tuple(Symbol.(i) for i in track_header)
# Which columns to actually keep after reading track file; used in Track and track_table
const select_columns = (:logAge, :logTe, :Mbol, :logg, :C_O)
# Matrix columns to keep when reading track in track_matrix
const keepcols = SVector(1,2,3,4,5,6)
const track_type = Float64 # Float type to use to represent values
"""Valid helium mass fractions (Y) for PARSECv1.2S."""
const ygrid = track_type[0.249, 0.249, 0.249, 0.25, 0.252, 0.256, 0.259, 0.263, 0.267, 0.273, 0.279, 0.284, 0.302, 0.321, 0.356]
"""Valid metal mass fractions (Z) for PARSECv1.2S."""
const zgrid = track_type[0.0001, 0.0002, 0.0005, 0.001, 0.002, 0.004, 0.006, 0.008, 0.01, 0.014, 0.017, 0.02, 0.03, 0.04, 0.06]
"""Initial mass of the track excluded from each `PARSECTrackSet(zval)`, in `zgrid` order. At each Z, this track reaches
the early main-sequence EEPs 0.1-0.3 dex later than its mass neighbors, although at fixed age its properties lie on the
curve through its neighbors; its EEP ages fold the age-mass relations and produce jumps in isochrone initial masses."""
const excluded_masses = track_type[0.25, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25]
"""Order of the SVector components returned by the `interps` of PARSEC track sets."""
const interp_names = (:logTe, :Mbol, :logg, :C_O)
"""Solar bolometric magnitude of the `Mbol` column in the PARSEC track files, which were written by padova_tracks as
`Mbol = 4.77 - 2.5 log L`. Track data are converted on load to the IAU 2015 scale of `BolometricCorrections.Mbol`
(4.74), which the bolometric correction grids assume; otherwise all magnitudes would be 0.03 mag too faint."""
const file_mbol_sun = 4.77
# Track data with `Mbol` converted from the track files' scale to the IAU 2015 scale
_iau_mbol(t::Table) = Table(t; Mbol = Mbol.(logL.(t.Mbol, file_mbol_sun)))
# Data download, organization, file parsing, etc.
include("init.jl")

"""
    PARSECTrack(zval::Number, mass::Number)
`PARSECTrack` implements the [`AbstractTrack`](@ref StellarTracks.AbstractTrack)
interface for the PARSEC stellar evolution library.

Note that due to the organization of the PARSEC data files, this method requires
constructing a [`PARSECTrackSet`](@ref) and is therefore
not efficient if your aim is to construct multiple tracks of the same metallicity `zval`. In this
case, you should construct a [`PARSECTrackSet`](@ref) and call it with the masses you want, e.g.,
`ts = PARSECTrackSet(0.0001); ts.([0.12, 0.15])`. 
```jldoctest
julia> track = StellarTracks.PARSEC.PARSECTrack(0.0001, 0.15)
PARSECTrack with M_ini=0.15, MH=-2.19172, Z=0.0001, Y=0.248678, X=0.751222.

julia> track(7.0) # interpolate track at log10(age [yr]) = 7
(logTe = 3.600922576598152, Mbol = 8.436677819135063, logg = 4.457190549383109, C_O = 0.0)
```
"""
struct PARSECTrack{A,B,C} <: AbstractTrack
    data::Table{A}
    itp::B
    properties::C
end
function PARSECTrack(filename::AbstractString) # Constructor from filename, raw parsec track files
    # Check file exists
    @argcheck isfile(filename)
    props = file_properties(filename)
    # Load data file into table
    data = _iau_mbol(CSV.read(filename, Table; skipto = 2, header = Vector(track_header), types = track_type,
                              select = SVector(select_columns)))
    # Construct interpolator as a function of proper age
    # itp = interpolate((exp10.(data.logAge),), [SVector(values(i)[2:end]) for i in data], Gridded(Linear()))
    itp = CubicSpline([SVector(values(i)[2:end]) for i in data], exp10.(data.logAge);
                      cache_parameters=true)
    return PARSECTrack(data, itp, (M = props.M, Z = props.Z, HB = props.HB))
end
# Constructor taking a subtable from one of the .jld2 reprocessed files
function PARSECTrack(data::Table, zval::Number, mass::Number)
    return PARSECTrack(data, CubicSpline([SVector(values(i)[2:end]) for i in data], exp10.(data.logAge)),
                       (M = mass, Z = zval, HB = length(data) > eep_idxs.RG_TIP))
end
# Constructor taking Z value, initial stellar mass, loads Table, calls above method
function PARSECTrack(@nospecialize(zval::Number), @nospecialize(mass::Number))
    # For PARSEC, individual tracks are not saved, so we need to load a trackset
    data = PARSECTrackSet(zval)(mass).data
    return PARSECTrack(data, zval, mass) # Method above
end
# Make Track callable with logAge to get logTe, Mbol, and logg as a NamedTuple
Base.keys(::PARSECTrack) = select_columns[2:end]
function (track::PARSECTrack)(logAge::Number)
    result = track.itp(exp10(logAge))
    return NamedTuple{keys(track)}(result)
end
gridname(::Type{<:PARSECTrack}) = "PARSEC"
Base.extrema(t::PARSECTrack) = log10.(extrema(t.itp.t))
mass(t::PARSECTrack) = t.properties.M
chemistry(::PARSECTrack) = PARSECChemistry()
Z(t::PARSECTrack) = t.properties.Z
MH(t::PARSECTrack) = MH(chemistry(t), Z(t))
FeH(t::PARSECTrack) = MH(t)
alphaFe(t::PARSECTrack) = zero(eltype(t))
post_rgb(t::PARSECTrack) = t.properties.HB #hashb()
Base.eltype(t::PARSECTrack) = typeof(t.properties.Z)
function Base.show(io::IO, mime::MIME"text/plain", t::PARSECTrack)
    print(io, "PARSECTrack with M_ini=$(mass(t)), MH=$(round(MH(t); sigdigits=6)), Z=$(round(Z(t); sigdigits=6)), Y=$(round(Y(t); sigdigits=6)), X=$(round(X(t); sigdigits=6)).")
end

##########################################################################

"""
    PARSECTrackSet(zval::Number)
`PARSECTrackSet` implements the [`AbstractTrackSet`](@ref StellarTracks.AbstractTrackSet)
interface for the PARSEC stellar evolution library.
```jldoctest
julia> ts = StellarTracks.PARSEC.PARSECTrackSet(0.0001)
TrackSet with Y=0.248678, Z=0.0001, 1930 EEPs and 103 initial stellar mass points.

julia> ts(1.01) # Interpolate track at new initial mass
PARSECTrack with M_ini=1.01, MH=-2.19172, Z=0.0001, Y=0.248678, X=0.751222.

julia> isochrone(ts, 10.0) isa NamedTuple # Interpolate isochrone at `log10(age [yr]) = 10`
true
```
"""
struct PARSECTrackSet{A <: AbstractVector{<:Integer},
                      B <: AbstractVector{<:AMR},
                      # C <: AbstractVector{<:AbstractVector{<:AbstractInterpolation}},
                      C,
                      D} <: AbstractTrackSet
    eeps::A # EEP points; vector of integers
    AMRs::B # age-mass relations; vector of interpolators, same length as eeps
    interps::C
    properties::D
end
function PARSECTrackSet(data::Table, Z::Number)
    # Now that we have an orderly data matrix, we need to construct the age-mass relations
    # age (dependent) is a monotonic function of m_ini (independent)
    eeps = sort(unique(data.eep))
    # @time amrs = [begin
    #             tmpdata = data[data.eep .== eep]
    #             # `data` is already sorted by mass, now sort by age
    #             # which will be the independent variable in the interpolation
    #             idxs = sortperm(tmpdata.logAge)
    #             tmpdata = tmpdata[idxs]
    #             # Now keep only entries that define a unique mapping between age and m_ini
    #             tmpdata = tmpdata[uniqueidx(tmpdata.logAge)]
    #             # Bergbusch2001 and VanenBerg2012 use cubic / akima interpolation
    #             # because their age-mass relations are monotonic at fixed EEP.
    #             # These relations are not precisely monotonic in PARSEC so we are getting
    #             # some overshoot and non-physical behavior. try linear interp for now
    #             # CubicSpline([SVector(values(i)[2:5]) for i in tmpdata], exp10.(tmpdata.logAge))
    #             # CubicSpline(tmpdata.m_ini, exp10.(tmpdata.logAge))
    #             # CubicSpline(tmpdata.m_ini, tmpdata.logAge)
    #             # AkimaInterpolation(tmpdata.m_ini, tmpdata.logAge)
    #             # AkimaInterpolation(tmpdata.m_ini, exp10.(tmpdata.logAge))
    #             # LinearInterpolation(tmpdata.m_ini, tmpdata.logAge)
    #             # LinearInterpolation(tmpdata.m_ini, exp10.(tmpdata.logAge))
    #             # PCHIP nice because it never overshoots the data
    #             PCHIPInterpolation(tmpdata.m_ini, tmpdata.logAge)
    #             # [[SVector(values(i)[2:4]) for i in tmpdata], exp10.(tmpdata.logAge)]
    #         end
    #         for eep in eeps]
    # Now construct interpolator for L, T, etc. as a function of mass
    # pinterps = [begin
    #                 tmpdata = data[data.eep .== eep]
    #                 # Sort by initial mass
    #                 idxs = sortperm(tmpdata.m_ini)
    #                 tmpdata = tmpdata[idxs]
    #                 CubicSpline([SVector(values(i)[[2,3,4,5,6,7]]) for i in tmpdata],
    #                             tmpdata.m_ini)
    #             end
    #             for eep in eeps]
    # Maybe best to just do an interpolator for each property eh?
    # We should wrap this into a single loop
    # Filled as Vector{Any} in the threaded loop and narrowed to a concrete eltype afterward
    amrs = Vector{Any}(undef, length(eeps))
    interps = similar(amrs)
    Threads.@threads for i in eachindex(eeps)
        eep = eeps[i]
        # tmpdata = data[data.eep .== eep]
        tmpdata = data[findall(Base.Fix1(==, eep), data.eep)] # Performance optimization
        tmpdata = tmpdata[_top_down_indices(tmpdata.m_ini, tmpdata.logAge)]

        amrs[i] = _amr(tmpdata.m_ini, tmpdata.logAge)
        # Sort by initial stellar mass for defining the other interpolations
        idxs = sortperm(tmpdata.m_ini)
        tmpdata = tmpdata[idxs]
        # Now interpolate mass against the properties in `interp_names`
        # Write out the columns of `interp_names` to avoid capturing and boxing `tmpdata`
        interps[i] = _pchip_svector(tmpdata.m_ini, tmpdata.logTe, tmpdata.Mbol, tmpdata.logg, tmpdata.C_O)
    end

    amrset, itps = _flatten(amrs, interps)
    masses = _supported_masses(itps, data.m_ini)
    return PARSECTrackSet(eeps, amrset, itps, (Z = Z, masses = masses, coverage = _coverage_flags(itps)))
end
# The PARSEC table at `path` without the tracks of initial mass `excluded`, with corrected post-RGB EEPs and IAU `Mbol`
_parsec_table(path, excluded) = (t = JLD2.load_object(path); _fix_post_rgb_eeps(_iau_mbol(t[t.m_ini .!= excluded])))
function PARSECTrackSet(@nospecialize(zval::Number))
    idx = findfirst(≈(zval), zgrid) # Validate against zgrid
    if isnothing(idx)
        throw(ArgumentError("Provided `zval` argument $zval to `PARSECTrackSet` is invalid; available metal mass fractions are $zvals. For metallicity interpolation, use `PARSECLibrary`."))
    end
    fname = "Z" * string(zgrid[idx]) * "Y" * string(ygrid[idx]) * ".jld2"
    dd = @datadep_str(joinpath("PARSECv1.2S", fname))
    return PARSECTrackSet(_parsec_table(dd, excluded_masses[idx]), zval)
end
(ts::PARSECTrackSet)(M::Number) = PARSECTrack(Table(_generic_trackset_interp(ts, M, interp_names)), Z(ts), M)
gridname(::Type{<:PARSECTrackSet}) = "PARSEC"
mass(ts::PARSECTrackSet) = ts.properties.masses
chemistry(::PARSECTrackSet) = PARSECChemistry()
Z(ts::PARSECTrackSet) = ts.properties.Z
MH(ts::PARSECTrackSet) = MH(chemistry(ts), Z(ts))
FeH(ts::PARSECTrackSet) = MH(ts)
alphaFe(ts::PARSECTrackSet) = zero(eltype(ts))
post_rgb(ts::PARSECTrackSet) = ts.eeps[end] > eep_idxs.RG_TIP
Base.eltype(ts::PARSECTrackSet) = typeof(ts.properties.Z)
function Base.show(io::IO, mime::MIME"text/plain", ts::PARSECTrackSet)
    print(io, "TrackSet with Y=$(round(Y(ts); sigdigits=6)), Z=$(round(Z(ts); sigdigits=6)), $(length(ts.AMRs)) EEPs and $(length(mass(ts))) initial stellar mass points.")
end
function isochrone(ts::PARSECTrackSet, logAge::Number) # 800 μs
    idx, interp_masses, m_ini, seg = _isochrone_masses(ts, logAge)
    eeps = Vector{Int}(ts.eeps[idx])
    logte = similar(interp_masses)
    mbol = similar(interp_masses)
    logg = similar(interp_masses)
    c_o = similar(interp_masses)
    for (k, i) in enumerate(idx)
        logte[k], mbol[k], logg[k], c_o[k] = ts.interps[i](interp_masses[k], seg[k])
    end
    return (eep = eeps, m_ini, logTe = logte, Mbol = mbol, logg = logg, C_O = c_o)
end

##########################################################################

"""
    PARSECLibrary()
`PARSECLibrary` implements the [`AbstractTrackLibrary`](@ref StellarTracks.AbstractTrackLibrary)
interface for the PARSEC stellar evolution library. If you construct an instance as
`p = PARSECLibrary()`, it is callable as `p(mh::Number, M::Number)` which returns 
an [`InterpolatedTrack`](@ref StellarTracks.InterpolatedTrack)
that interpolates between tracks to a specific metallicity ([M/H]) and initial stellar mass (`M`).

This type also supports isochrone construction
(see [isochrone](@ref StellarTracks.isochrone(::StellarTracks.PARSEC.PARSECLibrary, ::Number, ::Number))).

# Examples
```jldoctest
julia> p = PARSECLibrary()
Structure of interpolants for PARSEC v1.2S library of stellar tracks. Valid range of metal mass fraction Z is (0.0001, 0.06).

julia> isochrone(p, 10.05, -0.76) isa NamedTuple
true

julia> p(-2.05, 1.05)
InterpolatedTrack with M_ini=1.05, MH=-2.05, Z=0.000138567, Y=0.248747, X=0.751115.
```
"""
struct PARSECLibrary{A} <: AbstractTrackLibrary
    ts::A # Vector of `TrackSet`s
end
# PARSECLibrary is just constructed from set of valid PARSECTrackSet
PARSECLibrary() = PARSECLibrary(PARSECTrackSet.(zgrid))
gridname(::Type{<:PARSECLibrary}) = "PARSEC"
chemistry(::PARSECLibrary) = PARSECChemistry()
Z(::PARSECLibrary) = zgrid
MH(tl::PARSECLibrary) = MH.(Ref(chemistry(tl)), Z(tl))
FeH(tl::PARSECLibrary) = MH(tl)
alphaFe(tl::PARSECLibrary) = zero(eltype(tl))
post_rgb(t::PARSECLibrary) = true
Base.eltype(p::PARSECLibrary) = typeof(first(Z(p)))
Base.Broadcast.broadcastable(p::PARSECLibrary) = Ref(p)
function Base.show(io::IO, mime::MIME"text/plain", p::PARSECLibrary)
    print(io, "Structure of interpolants for PARSEC v1.2S library of stellar tracks. Valid range of metal mass fraction Z is $(extrema(Z(p))).")
end
"""
    isochrone(p::PARSECLibrary, logAge::Number, mh::Number)
Interpolates properties of the stellar tracks in the library at the requested logarithmic age (`logAge = log10(age [yr])`) and logarithmic metallicity `mh`. Returns a `NamedTuple` containing the properties listed below:
 - `eep`: Equivalent evolutionary points
 - `m_ini`: Initial stellar masses, in units of solar masses.
 - `logTe`: Base-10 logarithm of the effective temperature [K] of the stellar model.
 - `Mbol`: Bolometric magnitude of the stellar model on the IAU 2015 scale, `4.74 - 2.5 * log10(L / L⊙)`.
 - `logg`: Surface gravity of the stellar model calculated as `-10.616 + log10(mass) + 4 * logTe - (4.74 - Mbol) / 2.5`.
 - `C_O`: Photospheric C/O ratio (the ZAMS value is used before the TP-AGB).
"""
isochrone(p::PARSECLibrary, logAge::Number, mh::Number) # Falls back to generic method in StellarTracks.jl

#################################################################################

export PARSECTrack, PARSECTrackSet, PARSECLibrary, PARSECChemistry # Unique module exports
export mass, chemistry, X, Y, Z, MH, FeH, alphaFe, post_rgb, isochrone, gridname # Export generic API methods

#################################################################################

# padova_tracks does something to interpolate between the base track and the HB tracks
# by doing a linear interpolation between the two with a number of points equal to the
# number used for the HE_BEG stage which is 500. This feels like overkill to me ...
# in the parsec isochrones it's just a step function from the TRGB to the ZAHB
# as the helium flash is extremely short ~10,000 years.
# https://www.atnf.csiro.au/outreach/education/senior/astrophysics/stellarevolution_postmain.html#postmainheflash
# Technically the ZAHB is formed by the spread in mass-loss rates of stars transitioning
# off of the RGB, so maybe mass is the main factor there, not age?

# PARSEC webform will let you request Zini < 0.0001, but the output will always have
# MH ≈ -2.2 even when Zini is much lower. The theoretical quantities from the tracks
# e.g., logTe and logL are the same for Zini < 0.0001 and Zini=0.0001, indicating
# that the underlying stellar tracks do not change for Zini < 0.0001. However,
# the isochrone magnitudes *do* change, indicating that the webform may be applying
# the lower Zini to the bolometric corrections while using Zini=0.0001 for the stellar track.
# This would make sense if you expected little change in the stellar track as a function of
# Z for Zini < 0.0001.

end # module
