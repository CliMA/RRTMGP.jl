module Fluxes

using Adapt
using ClimaComms
import ..RRTMGPGridParams
import ..Numerics: index_size

export AbstractFlux,
    FluxLW,
    FluxSW,
    FluxBand,
    SurfaceSWTwoBand,
    FluxPresentation,
    update_presentation!,
    transpose_into!,
    transpose_sum_into!,
    set_flux_to_zero!,
    set_band_flux_to_zero!,
    accumulate_band_flux!,
    set_sfc_two_band_to_zero!,
    accumulate_sfc_two_band!,
    apply_metric_scaling!,
    compute_net_flux!

# lazy_transpose(x): lazily present the `(ncol, nlev[, n_bnd])` internal buffer
# `x` as `(nlev, ncol[, n_bnd])` without copying. Equivalent to
# `PermutedDimsArray(x, perm)`, but with the permutation in the type parameters:
# before Julia 1.12, the `PermutedDimsArray(x, perm)` constructor does not
# constant-fold `perm`, which would make every flux getter type-unstable (and
# allocating) on Julia 1.9–1.11.
lazy_transpose(x::AbstractArray{T, 2}) where {T} =
    PermutedDimsArray{T, 2, (2, 1), (2, 1), typeof(x)}(x)
lazy_transpose(x::AbstractArray{T, 3}) where {T} =
    PermutedDimsArray{T, 3, (2, 1, 3), (2, 1, 3), typeof(x)}(x)

# Unwrap a PermutedDimsArray whose permutation is the identity swap — avoids
# double-wrapping when the CPU uses transposed physical layout.
lazy_transpose(x::PermutedDimsArray{T, 2, (2, 1), (2, 1)}) where {T} = parent(x)
lazy_transpose(x::PermutedDimsArray{T, 3, (2, 1, 3), (2, 1, 3)}) where {T} =
    parent(x)

# _coalesced_2d(DA, FT, ncol, nlev_or_nlay): allocate a 2D compute buffer that
# the kernels index as `(ncol, nlev)`. The physical layout is chosen per device
# (by dispatch on the array type `DA`): on the GPU, the buffer is stored
# `(ncol, nlev)`, so the one-thread-per-column kernels access consecutive
# addresses (coalesced); on the CPU (`DA === Array`), it is stored
# `(nlev, ncol)` — stride-1 vertical sweeps, matching the per-column loop order
# — and wrapped in a `PermutedDimsArray` so the kernel indexing convention is
# the same on both devices.
_coalesced_2d(DA, ::Type{FT}, d1, d2) where {FT} = DA{FT}(undef, d1, d2)
_coalesced_2d(::Type{Array}, ::Type{FT}, d1, d2) where {FT} =
    PermutedDimsArray{FT, 2, (2, 1), (2, 1), Matrix{FT}}(
        Matrix{FT}(undef, d2, d1),
    )

# _coalesced_3d(DA, FT, ncol, nlev_or_nlay, nfld): 3D variant of `_coalesced_2d`
# for field-packed buffers: indexed `(ncol, nlev, nfld)` on both devices; stored
# `(nlev, ncol, nfld)` on the CPU.
_coalesced_3d(DA, ::Type{FT}, d1, d2, d3) where {FT} = DA{FT}(undef, d1, d2, d3)
_coalesced_3d(::Type{Array}, ::Type{FT}, d1, d2, d3) where {FT} =
    PermutedDimsArray{FT, 3, (2, 1, 3), (2, 1, 3), Array{FT, 3}}(
        Array{FT, 3}(undef, d2, d1, d3),
    )

# Zero-initialized variant of `_coalesced_3d` (the `TwoStream` optics start
# from zero). Fill the physical storage, not the wrapper: `fill!` on a
# `PermutedDimsArray` falls back to slow wrapped iteration.
function _coalesced_3d_zeros(DA, ::Type{FT}, d1, d2, d3) where {FT}
    buf = _coalesced_3d(DA, FT, d1, d2, d3)
    fill!(_physical(buf), FT(0))
    return buf
end

# The physical storage underlying a (possibly layout-wrapped) compute buffer.
_physical(x::AbstractArray) = x
_physical(x::PermutedDimsArray) = parent(x)

"""
    AbstractFlux

Abstract type for broadband radiative-flux containers: [`FluxLW`](@ref) and
[`FluxSW`](@ref).
"""
abstract type AbstractFlux{FT <: AbstractFloat, FTA2D <: AbstractArray{FT, 2}} end


"""
    FluxLW{FT, FTA2D}

Upward, downward and net longwave fluxes at each level.

# Fields
- `flux_up`: Upward flux [W/m²] `(ncol, nlev)`.
- `flux_dn`: Downward flux [W/m²] `(ncol, nlev)`.
- `flux_net`: Net flux [W/m²] `(ncol, nlev)`.
"""
struct FluxLW{FT <: AbstractFloat, FTA2D <: AbstractArray{FT, 2}} <:
       AbstractFlux{FT, FTA2D}
    flux_up::FTA2D
    flux_dn::FTA2D
    flux_net::FTA2D
end
FluxLW(flux_up, flux_dn, flux_net) =
    FluxLW{eltype(flux_up), typeof(flux_up)}(flux_up, flux_dn, flux_net)
Adapt.@adapt_structure FluxLW

function FluxLW(grid_params::RRTMGPGridParams)
    (; ncol, nlay) = grid_params
    DA = ClimaComms.array_type(grid_params)
    FT = eltype(grid_params)
    flux_up = _coalesced_2d(DA, FT, ncol, nlay + 1)
    flux_dn = _coalesced_2d(DA, FT, ncol, nlay + 1)
    flux_net = _coalesced_2d(DA, FT, ncol, nlay + 1)
    return FluxLW{FT, typeof(flux_net)}(flux_up, flux_dn, flux_net)
end

"""
    FluxSW{FT, FTA2D}

Upward, downward and net shortwave fluxes at each level.

# Fields
- `flux_up`: Upward flux [W/m²] `(ncol, nlev)`.
- `flux_dn`: Downward flux [W/m²] `(ncol, nlev)`.
- `flux_net`: Net flux [W/m²] `(ncol, nlev)`.
- `flux_dn_dir`: Direct downward flux [W/m²] `(ncol, nlev)`.
"""
struct FluxSW{FT <: AbstractFloat, FTA2D <: AbstractArray{FT, 2}} <:
       AbstractFlux{FT, FTA2D}
    flux_up::FTA2D
    flux_dn::FTA2D
    flux_net::FTA2D
    flux_dn_dir::FTA2D
end
FluxSW(flux_up, flux_dn, flux_net, flux_dn_dir) =
    FluxSW{eltype(flux_up), typeof(flux_up)}(
        flux_up,
        flux_dn,
        flux_net,
        flux_dn_dir,
    )
Adapt.@adapt_structure FluxSW

function FluxSW(grid_params::RRTMGPGridParams)
    (; nlay, ncol) = grid_params
    FT = eltype(grid_params)
    DA = ClimaComms.array_type(grid_params)
    flux_up = _coalesced_2d(DA, FT, ncol, nlay + 1)
    flux_dn = _coalesced_2d(DA, FT, ncol, nlay + 1)
    flux_net = _coalesced_2d(DA, FT, ncol, nlay + 1)
    flux_dn_dir = _coalesced_2d(DA, FT, ncol, nlay + 1)
    return FluxSW{FT, typeof(flux_net)}(flux_up, flux_dn, flux_net, flux_dn_dir)
end

"""
    FluxBand{FT, FTA3D}

Optional per-band upward, downward, and net radiative fluxes at each level,
`(nlev, ncol, n_bnd)`. Only allocated when spectrally-resolved fluxes are requested.
Summing over the band dimension recovers the broadband fluxes.

Unlike the broadband compute buffers, the band buffers keep the host-facing
vertical-first layout: they are an opt-in diagnostic that the `spectral_*`
getters expose as plain views, and keeping them `(nlev, ncol, n_bnd)` avoids
doubling their (large) memory with separate presentation copies. The
accumulation writes are uncoalesced on the GPU, a cost paid only when
per-band fluxes are requested.

# Fields
- `flux_up`: upward flux per band [W/m²], `(nlev, ncol, n_bnd)`.
- `flux_dn`: downward flux per band [W/m²], `(nlev, ncol, n_bnd)`.
- `flux_net`: net flux per band (`flux_up - flux_dn`) [W/m²], `(nlev, ncol, n_bnd)`.
"""
struct FluxBand{FT <: AbstractFloat, FTA3D <: AbstractArray{FT, 3}}
    flux_up::FTA3D
    flux_dn::FTA3D
    flux_net::FTA3D
end
Adapt.@adapt_structure FluxBand

function FluxBand(grid_params::RRTMGPGridParams, n_bnd::Int)
    (; nlay, ncol) = grid_params
    FT = eltype(grid_params)
    DA = ClimaComms.array_type(grid_params)
    flux_up = DA{FT}(undef, nlay + 1, ncol, n_bnd)
    flux_dn = DA{FT}(undef, nlay + 1, ncol, n_bnd)
    flux_net = DA{FT}(undef, nlay + 1, ncol, n_bnd)
    return FluxBand{FT, typeof(flux_up)}(flux_up, flux_dn, flux_net)
end

# Zero a per-band flux buffer before a solve (no-op when spectral fluxes are off).
set_band_flux_to_zero!(::Nothing) = nothing
function set_band_flux_to_zero!(band::FluxBand{FT}) where {FT}
    band.flux_up .= FT(0)
    band.flux_dn .= FT(0)
    band.flux_net .= FT(0)
    return nothing
end

# Add one g-point's up/down flux (column `gcol`, per-g-point scratch `flux_up`/`flux_dn`
# of shape `(ncol, nlev)`) into its band `ibnd`. No-op when spectral fluxes are off, so
# the broadband path pays nothing (the branch is specialized away on `::Nothing`).
@inline accumulate_band_flux!(::Nothing, flux_up, flux_dn, gcol, ibnd, nlev) =
    nothing
@inline function accumulate_band_flux!(
    band::FluxBand,
    flux_up,
    flux_dn,
    gcol,
    ibnd,
    nlev,
)
    bu, bd = band.flux_up, band.flux_dn
    @inbounds for ilev in one(nlev):nlev
        bu[ilev, gcol, ibnd] += flux_up[gcol, ilev]
        bd[ilev, gcol, ibnd] += flux_dn[gcol, ilev]
    end
    return nothing
end

raw"""
    SurfaceSWTwoBand{FT, FTA1D}

Optional 1D surface (`level = 1`) downwelling shortwave flux (the applied flux:
clear-sky under `ClearSkyRadiation`, all-sky otherwise) split into visible/UV
(`flux_dn_vis`) and near-infrared (`flux_dn_nir`) components of shape
`(ncol,)`. Given band-integrated surface downward fluxes ``F_b``,
`split_band` (``b_s``), and `w_vis_split` (``w``), the partition is:

```math
F_{\mathrm{vis}} = w F_{b_s} + \sum_{b > b_s} F_b, \qquad
F_{\mathrm{nir}} = (1 - w) F_{b_s} + \sum_{b < b_s} F_b,
```

so ``F_{\mathrm{vis}} + F_{\mathrm{nir}} = \sum_b F_b`` up to floating-point
roundoff. In RRTMGP's monotonically ordered 14 shortwave bands, the default
`split_band = 10` (`12850–16000 cm⁻¹`, `625–778 nm`) splits `λ <= 700 nm`
(VIS+UV: bands 11–14 plus the VIS share of band 10) from `λ > 700 nm` (NIR:
bands 1–9 plus the NIR share of band 10) via the `T = 5778 K` solar Planck
fraction `w_vis_split = 0.5258` over `[14285.71, 16000] cm⁻¹`.

Stores two coalesced 1D surface vectors without a vertical dimension or
presentation transpose, and stays compatible with g-point-grouped GPU execution
in both shortwave and longwave.

# Fields
- `flux_dn_vis`: surface downward VIS+UV shortwave flux [W/m²], `(ncol,)`.
- `flux_dn_nir`: surface downward near-infrared shortwave flux [W/m²],
  `(ncol,)`.
- `split_band`: 1-based shortwave band index straddling the VIS/NIR boundary.
- `w_vis_split`: visible-band fraction in `[0, 1]` assigned to `split_band`.
"""
struct SurfaceSWTwoBand{FT <: AbstractFloat, FTA1D <: AbstractArray{FT, 1}}
    flux_dn_vis::FTA1D
    flux_dn_nir::FTA1D
    split_band::Int
    w_vis_split::FT
end
Adapt.@adapt_structure SurfaceSWTwoBand

"""
    SurfaceSWTwoBand(
        grid_params::RRTMGPGridParams;
        split_band::Int = 10,
        w_vis_split::Real = 0.5258,
    )

Allocate a `SurfaceSWTwoBand` matching the element type, column count `ncol`,
and device array type of `grid_params`, with both `flux_dn_vis` and
`flux_dn_nir` initialized to zero and `w_vis_split` converted to
`eltype(grid_params)`.

Throws an `ErrorException` if `split_band < 1` or if `w_vis_split` is
non-finite or outside `[0, 1]`. (Upper-bound checking against `nbnd_sw` is
performed by [`RRTMGPSolver`](@ref RRTMGP.RRTMGPSolver).)
"""
function SurfaceSWTwoBand(
    grid_params::RRTMGPGridParams;
    split_band::Int = 10,
    w_vis_split::Real = 0.5258,
)
    split_band >= 1 || error("split_band must be >= 1, got $split_band.")
    (isfinite(w_vis_split) && 0 <= w_vis_split <= 1) ||
        error("w_vis_split must be finite and in [0, 1], got $w_vis_split.")
    (; ncol) = grid_params
    FT = eltype(grid_params)
    DA = ClimaComms.array_type(grid_params)
    flux_dn_vis = fill!(DA{FT}(undef, ncol), FT(0))
    flux_dn_nir = fill!(DA{FT}(undef, ncol), FT(0))
    return SurfaceSWTwoBand{FT, typeof(flux_dn_vis)}(
        flux_dn_vis,
        flux_dn_nir,
        split_band,
        FT(w_vis_split),
    )
end

@inline function _vis_weight(
    split_band::Int,
    w_vis_split::FT,
    ibnd::Integer,
) where {FT <: AbstractFloat}
    # Truncate `split_band` to `typeof(ibnd)` so GPU kernels stay in 32-bit
    # integer arithmetic.
    sb = split_band % typeof(ibnd)
    return ifelse(ibnd > sb, one(FT), ifelse(ibnd == sb, w_vis_split, zero(FT)))
end

# Zero a single column of a surface two-band buffer (no-op when off).
@inline set_sfc_two_band_to_zero!(::Nothing, col) = nothing
@inline function set_sfc_two_band_to_zero!(
    sfc::SurfaceSWTwoBand{FT},
    col,
) where {FT}
    @inbounds begin
        sfc.flux_dn_vis[col] = FT(0)
        sfc.flux_dn_nir[col] = FT(0)
    end
    return nothing
end

# Accumulate a surface (`level = 1`) downward shortwave flux contribution from
# band `ibnd` into column `col` of `sfc`. Overwrites when `first` is true and
# adds thereafter so sunlit columns need no separate zeroing pass (night columns
# are zeroed via `set_sfc_two_band_to_zero!`). Specialized to a no-op on
# `::Nothing`.
@inline accumulate_sfc_two_band!(::Nothing, dn_sfc, col, ibnd, first::Bool) =
    nothing
@inline function accumulate_sfc_two_band!(
    sfc::SurfaceSWTwoBand{FT},
    dn_sfc::FT,
    col,
    ibnd,
    first::Bool,
) where {FT}
    w_vis = _vis_weight(sfc.split_band, sfc.w_vis_split, ibnd)
    w_nir = one(FT) - w_vis
    dn_vis = w_vis * dn_sfc
    dn_nir = w_nir * dn_sfc
    @inbounds if first
        sfc.flux_dn_vis[col] = dn_vis
        sfc.flux_dn_nir[col] = dn_nir
    else
        sfc.flux_dn_vis[col] += dn_vis
        sfc.flux_dn_nir[col] += dn_nir
    end
    return nothing
end
@inline function accumulate_sfc_two_band!(
    sfc::SurfaceSWTwoBand,
    flux_dn::AbstractMatrix,
    col,
    ibnd,
    first::Bool,
)
    @inbounds dn_sfc = flux_dn[col, one(col)]
    return accumulate_sfc_two_band!(sfc, dn_sfc, col, ibnd, first)
end

"""
    compute_net_flux!(flux::AbstractFlux, gcol, nlev)
    compute_net_flux!(flux::AbstractFlux, gcol)

Compute the net flux for column `gcol` across `nlev` levels:

`flux.flux_net` = `flux.flux_up` - `flux.flux_dn`
"""
@inline function compute_net_flux!(flux::AbstractFlux, gcol, nlev)
    (; flux_up, flux_dn, flux_net) = flux
    @inbounds begin
        for ilev in one(nlev):nlev
            flux_net[gcol, ilev] = flux_up[gcol, ilev] - flux_dn[gcol, ilev]
        end
    end
    return nothing
end

@inline compute_net_flux!(flux::AbstractFlux, gcol) =
    compute_net_flux!(flux, gcol, index_size(flux.flux_up, 2))

"""
    set_flux_to_zero!(flux::FluxLW{FT}, gcol::Integer, nlev::Integer) where {FT<:AbstractFloat}
    set_flux_to_zero!(flux::FluxLW{FT}, gcol::Integer) where {FT<:AbstractFloat}

Set longwave flux for column `gcol` to zero across `nlev` levels.
"""
@inline function set_flux_to_zero!(
    flux::FluxLW{FT},
    gcol::Integer,
    nlev::Integer,
) where {FT <: AbstractFloat}
    (; flux_up, flux_dn, flux_net) = flux
    @inbounds for ilev in one(nlev):nlev
        flux_up[gcol, ilev] = FT(0)
        flux_dn[gcol, ilev] = FT(0)
        flux_net[gcol, ilev] = FT(0)
    end
    return nothing
end

@inline set_flux_to_zero!(flux::FluxLW, gcol::Integer) =
    set_flux_to_zero!(flux, gcol, index_size(flux.flux_up, 2))

"""
    set_flux_to_zero!(flux::FluxSW{FT}, gcol::Integer, nlev::Integer) where {FT<:AbstractFloat}
    set_flux_to_zero!(flux::FluxSW{FT}, gcol::Integer) where {FT<:AbstractFloat}

Set shortwave flux for column `gcol` to zero across `nlev` levels.
"""
@inline function set_flux_to_zero!(
    flux::FluxSW{FT},
    gcol::Integer,
    nlev::Integer,
) where {FT <: AbstractFloat}
    (; flux_up, flux_dn, flux_net, flux_dn_dir) = flux
    @inbounds for ilev in one(nlev):nlev
        flux_up[gcol, ilev] = FT(0)
        flux_dn[gcol, ilev] = FT(0)
        flux_net[gcol, ilev] = FT(0)
        flux_dn_dir[gcol, ilev] = FT(0)
    end
    return nothing
end

@inline set_flux_to_zero!(flux::FluxSW, gcol::Integer) =
    set_flux_to_zero!(flux, gcol, index_size(flux.flux_up, 2))

"""
    apply_metric_scaling!(flux::Union{FluxLW, FluxSW}, metric_scaling)

Apply the metric scaling factor to radiative fluxes (longwave or shortwave; for a `FluxSW` the
direct beam `flux_dn_dir` is scaled too). This accounts for geometric expansion of
grid columns with increasing altitude when deep-atmosphere metric terms are used. Requires
`flux_up`, `flux_dn` and `flux_net` to be available in `flux`. The metric scaling factor is
an optional argument that has a value `nothing` when shallow atmosphere approximations
are used (in which case this function returns nothing).
"""
function apply_metric_scaling!(
    flux::AbstractFlux,
    metric_scaling::AbstractArray,
)
    _scale_by_transpose!(flux.flux_up, metric_scaling)
    _scale_by_transpose!(flux.flux_dn, metric_scaling)
    _scale_by_transpose!(flux.flux_net, metric_scaling)
    flux isa FluxSW && _scale_by_transpose!(flux.flux_dn_dir, metric_scaling)
    return nothing
end

# Multiply the `(ncol, nlev)`-indexed compute buffer `a` by the vertical-first
# `(nlev, ncol)` scaling `sc`. Device arrays broadcast through the lazy
# transpose (a single kernel); host arrays use explicit loops, since broadcasts
# with a permuted-wrapper operand allocate a few bytes on Julia ≤ 1.11,
# tripping the zero-allocation tests.
_scale_by_transpose!(a::AbstractArray, sc) =
    (a .= a .* lazy_transpose(sc); nothing)
# CPU dual-layout buffers: the wrapper's parent and `sc` share the
# (nlev, ncol) layout, so scale the parent directly, stride-1.
function _scale_by_transpose!(
    a::PermutedDimsArray{FT, 2, (2, 1), (2, 1), Matrix{FT}},
    sc::Array{FT, 2},
) where {FT}
    pa = parent(a)
    nlev, ncol = size(pa)
    @inbounds for gcol in 1:ncol, ilev in 1:nlev
        pa[ilev, gcol] *= sc[ilev, gcol]
    end
    return nothing
end
# Defensive fallback for hand-constructed Layer-1 flux buffers that store a
# plain (ncol, nlev) host array (the internal CPU constructors always wrap).
function _scale_by_transpose!(a::Array{FT, 2}, sc::Array{FT, 2}) where {FT}
    ncol, nlev = size(a)
    @inbounds for ilev in 1:nlev, gcol in 1:ncol
        a[gcol, ilev] *= sc[ilev, gcol]
    end
    return nothing
end

"""
    FluxPresentation{FTA2D, FD}

Host-facing `(nlev, ncol)` copies of a broadband flux set, filled by
[`update_presentation!`](@ref) from the column-first `(ncol, nlev)` compute
buffers at the end of every `update_lw_fluxes!`/`update_sw_fluxes!` (and hence
of [`update_fluxes!`](@ref RRTMGP.update_fluxes!)). The Layer-2 flux getters
return plain domain-masked views of these arrays, so the getter contract
(materializable with `Array`, broadcastable, reducible — also on the GPU, where
lazily transposed views of the compute buffers would fall outside the
wrapper types CUDA.jl dispatches on) holds without per-getter laziness.

# Fields
- `flux_up`: upward flux [W/m²] `(nlev, ncol)`.
- `flux_dn`: downward flux [W/m²] `(nlev, ncol)`.
- `flux_net`: net flux [W/m²] `(nlev, ncol)`.
- `flux_dn_dir`: direct downward flux [W/m²] `(nlev, ncol)`, or `nothing`
  (longwave).
"""
struct FluxPresentation{FTA2D <: AbstractArray, FD}
    flux_up::FTA2D
    flux_dn::FTA2D
    flux_net::FTA2D
    flux_dn_dir::FD
end
Adapt.@adapt_structure FluxPresentation

function FluxPresentation(grid_params::RRTMGPGridParams; direct::Bool)
    (; nlay, ncol) = grid_params
    FT = eltype(grid_params)
    DA = ClimaComms.array_type(grid_params)
    alloc() = DA{FT}(undef, nlay + 1, ncol)
    return FluxPresentation(
        alloc(),
        alloc(),
        alloc(),
        direct ? alloc() : nothing,
    )
end

"""
    update_presentation!(pres::FluxPresentation, flux::AbstractFlux)

Fill the `(nlev, ncol)` presentation arrays from the `(ncol, nlev)`-indexed
compute buffers of `flux` (the direct beam only when present). On the GPU this
is a transposing copy; on the CPU, the compute buffers' physical parents
already have the presentation layout, so it is a plain `copyto!`.
"""
function update_presentation!(pres::FluxPresentation, flux::AbstractFlux)
    _copy_transposed!(pres.flux_up, flux.flux_up)
    _copy_transposed!(pres.flux_dn, flux.flux_dn)
    _copy_transposed!(pres.flux_net, flux.flux_net)
    isnothing(pres.flux_dn_dir) ||
        _copy_transposed!(pres.flux_dn_dir, flux.flux_dn_dir)
    return nothing
end

# GPU / generic path: transpose from (ncol, nlev) to (nlev, ncol).
_copy_transposed!(dest, src) = transpose_into!(dest, src)
# CPU dual-layout path: the PermutedDimsArray's parent is already (nlev, ncol).
_copy_transposed!(
    dest::Array{FT, 2},
    src::PermutedDimsArray{FT, 2, (2, 1), (2, 1), Matrix{FT}},
) where {FT} = (copyto!(dest, parent(src)); nothing)

"""
    transpose_into!(dest, src)

Copy the 2D array `src` into `dest` with the two dimensions swapped
(`dest[i, j] = src[j, i]`). Device arrays use a single broadcast kernel; host
arrays use explicit loops, since broadcasts with a permuted-wrapper operand
allocate a few bytes on Julia ≤ 1.11, tripping the zero-allocation tests.
"""
transpose_into!(dest::AbstractArray, src) =
    (dest .= lazy_transpose(src); nothing)
function transpose_into!(dest::Array{FT, 2}, src::Array{FT, 2}) where {FT}
    n1, n2 = size(dest)
    @inbounds for j in 1:n2, i in 1:n1
        dest[i, j] = src[j, i]
    end
    return nothing
end

"""
    transpose_sum_into!(dest, a, b)

Set `dest[i, j] = a[j, i] + b[j, i]` (transposing sum of two 2D arrays); the
device/host split follows [`transpose_into!`](@ref).
"""
transpose_sum_into!(dest::AbstractArray, a, b) =
    (dest .= lazy_transpose(a) .+ lazy_transpose(b); nothing)
function transpose_sum_into!(
    dest::Array{FT, 2},
    a::Array{FT, 2},
    b::Array{FT, 2},
) where {FT}
    n1, n2 = size(dest)
    @inbounds for j in 1:n2, i in 1:n1
        dest[i, j] = a[j, i] + b[j, i]
    end
    return nothing
end
function apply_metric_scaling!(
    flux::Union{FluxLW, FluxSW},
    metric_scaling::Nothing,
)
    nothing
end

# Deep-atmosphere scaling of the optional per-band fluxes. `metric_scaling` `(nlev, ncol)`
# broadcasts across the band dimension, mirroring the broadband scaling so that summing
# the bands still recovers the (scaled) broadband fluxes. No-op when either is absent.
apply_metric_scaling!(::Nothing, metric_scaling) = nothing
apply_metric_scaling!(band::FluxBand, metric_scaling::Nothing) = nothing
function apply_metric_scaling!(band::FluxBand, metric_scaling::AbstractArray)
    # The band buffers share `metric_scaling`'s vertical-first layout, so the
    # `(nlev, ncol)` scaling broadcasts across the band dimension directly.
    band.flux_up .= band.flux_up .* metric_scaling
    band.flux_dn .= band.flux_dn .* metric_scaling
    return nothing
end

# Deep-atmosphere scaling of the optional 1D surface two-band shortwave fluxes.
# `metric_scaling` uses the vertical-first `(nlev, ncol)` layout, so row 1 is
# the surface factor. Device arrays broadcast through a row view; host arrays
# use an explicit loop to stay allocation-free across Julia versions.
apply_metric_scaling!(::SurfaceSWTwoBand, ::Nothing) = nothing
function apply_metric_scaling!(
    sfc::SurfaceSWTwoBand,
    metric_scaling::AbstractArray,
)
    sc_sfc = view(metric_scaling, 1, :)
    sfc.flux_dn_vis .*= sc_sfc
    sfc.flux_dn_nir .*= sc_sfc
    return nothing
end
function apply_metric_scaling!(
    sfc::SurfaceSWTwoBand{FT, Vector{FT}},
    metric_scaling::Matrix{FT},
) where {FT}
    vis = sfc.flux_dn_vis
    nir = sfc.flux_dn_nir
    (
        length(vis) == length(nir) == size(metric_scaling, 2) &&
        size(metric_scaling, 1) >= 1
    ) || throw(
        DimensionMismatch(
            "surface two-band lengths ($(length(vis)), $(length(nir))) do not \
             match metric_scaling size $(size(metric_scaling))",
        ),
    )
    @inbounds for gcol in eachindex(vis)
        sc = metric_scaling[1, gcol]
        vis[gcol] *= sc
        nir[gcol] *= sc
    end
    return nothing
end

end
