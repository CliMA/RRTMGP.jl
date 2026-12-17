# How to get per-band (spectral) fluxes

By default, RRTMGP retains only broadband fluxes. For applications that need the
spectral decomposition, the solver can retain per-band fluxes. Examples include
atmospheric chemistry, where photolysis rates depend on the ultraviolet and
visible fluxes; land models, where the radiation a canopy absorbs divides into
photosynthetically active (visible) and near-infrared bands with very different
vegetation albedos; band-by-band forcing diagnostics; and satellite-channel
proxies.

## Request per-band fluxes at construction

```julia
solver = RRTMGP.RRTMGPSolver(
    grid_params, method, params, bcs_lw, bcs_sw, as;
    lookups,
    spectral_fluxes = true,
)
RRTMGP.update_fluxes!(solver)
```

This is supported for the spectral (non-gray) methods with two-stream optics in
both the longwave and the shortwave; other configurations raise an error at
construction. The per-band buffers add `(nlev, ncol, n_bnd)` arrays per band
set, so they are opt-in.

## Read them

```julia
F_lw = RRTMGP.spectral_lw_flux_up(solver)   # (nlev, ncol, nbnd_lw) view
F_sw = RRTMGP.spectral_sw_flux_dn(solver)   # (nlev, ncol, nbnd_sw) view
```

Band `b`'s slice `F_lw[:, :, b]` has the same layout as the broadband getters,
and the bands sum to the broadband flux:

```julia
sum(RRTMGP.spectral_lw_flux_up(solver); dims = 3) ≈ RRTMGP.lw_flux_up(solver)
```

The `spectral_*_flux_net` getters are views into a retained per-band net-flux
buffer, updated on every solve like the `up`/`dn` buffers.

## Identify the bands

[`lw_band_bounds`](@ref RRTMGP.lw_band_bounds) and [`sw_band_bounds`](@ref
RRTMGP.sw_band_bounds) return the `(2, n_bnd)` wavenumber edges (cm⁻¹) of each
band:

```julia
wn = RRTMGP.lw_band_bounds(solver)
wn[:, 1]   # lower/upper wavenumber of longwave band 1
```

The RRTMGP longwave tables have 16 bands and the shortwave tables 14, following
[pincus2019](@citet).

## Surface two-band (VIS/NIR) shortwave fluxes

When a host (such as a land or canopy model) needs only the 1D surface
(`level = 1`) downward shortwave flux partitioned into visible/UV and
near-infrared components, pass `surface_sw_two_band = true` instead of
`spectral_fluxes = true`. This allocates only two `(ncol,)` buffers via
[`SurfaceSWTwoBand`](@ref RRTMGP.Fluxes.SurfaceSWTwoBand), leaves the 3D
`(nlev, ncol, nbnd)` per-band buffers unallocated, and preserves GPU g-point
grouping (`ngpt_groups > 1`) in both shortwave and longwave with zero extra
`SWGptGroups` workspace.

### Partitioning and band-10 default

Given the band-integrated surface downward shortwave fluxes ``F_b``,
`sw_split_band` (``b_s``), and `sw_split_vis_weight` (``w \in [0, 1]``):

```math
F_{\mathrm{vis}} = w F_{b_s} + \sum_{b > b_s} F_b, \qquad
F_{\mathrm{nir}} = (1 - w) F_{b_s} + \sum_{b < b_s} F_b.
```

The two components conserve the surface broadband downward shortwave flux up to
floating-point roundoff (``F_{\mathrm{vis}} + F_{\mathrm{nir}} = \sum_b F_b``,
matching `sw_flux_dn(solver)[1, :]`), including row-1
`deep_atmosphere_inverse_scaling` when supplied, and are zeroed in night and
horizon columns (`cos_zenith <= 0`).

In RRTMGP's monotonically ordered 14 shortwave bands, the default
`sw_split_band = 10` (`12850–16000 cm⁻¹`, `625–778 nm`) straddles `λ = 700 nm`
(`14285.71 cm⁻¹`): bands 11–14 plus the visible fraction of band 10 form
`λ <= 700 nm` (VIS+UV), and bands 1–9 plus the remaining fraction of band 10
form `λ > 700 nm` (NIR). The default `sw_split_vis_weight = 0.5258` is the
`T = 5778 K` solar Planck fraction of band 10 over `[14285.71, 16000] cm⁻¹`.

### Supported configurations

`surface_sw_two_band = true` is supported for all non-gray radiation methods
(`ClearSkyRadiation`, `AllSkyRadiation`, and
`AllSkyRadiationWithClearSkyDiagnostics`) with two-stream shortwave optics
(`TwoStream`). It always accumulates the shortwave flux that is applied: the
clear-sky flux under `ClearSkyRadiation` and the all-sky flux under
`AllSkyRadiation` and `AllSkyRadiationWithClearSkyDiagnostics`. Longwave optics may be
either `TwoStream` or `OneScalar`, and `surface_sw_two_band = true` may also be
combined with `spectral_fluxes = true`. `GrayRadiation`, `OneScalar` shortwave
optics, `sw_split_band` outside `1:nbnd_sw`, and non-finite or out-of-`[0, 1]`
`sw_split_vis_weight` raise an error at construction.

### Example

```julia
solver = RRTMGP.RRTMGPSolver(
    grid_params, method, params, bcs_lw, bcs_sw, as;
    lookups,
    surface_sw_two_band = true,
    sw_split_band = 10,          # default
    sw_split_vis_weight = 0.5258, # default
)
RRTMGP.update_fluxes!(solver)

F_vis = RRTMGP.surface_sw_flux_dn_vis(solver)  # (ncol,) direct device buffer
F_nir = RRTMGP.surface_sw_flux_dn_nir(solver)  # (ncol,) direct device buffer
F_vis .+ F_nir ≈ RRTMGP.sw_flux_dn(solver)[1, :]
```
