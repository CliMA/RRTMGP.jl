using ..Fluxes
using ..Sources
using ..AtmosphericStates:
    AtmosphericState, AbstractAtmosphericState, TransposedStateCache
using ..RTE
using ..RTESolver
using ..BCs
using ..Optics
using ClimaComms
import Adapt

"""
    lookup_tables(grid_params::RRTMGPGridParams, radiation_method::AbstractRRTMGPMethod)

Build the lookup tables for `radiation_method`, returning a [`LookupBundle`](@ref) containing
the gas/cloud/aerosol lookup tables, the name→index maps, and the band/gas counts. Build it
once and pass it back to the `RRTMGPSolver` constructor via `lookups = ...` to reuse the tables,
or cache it on disk with [`save_lookup_tables`](@ref).

The spectral methods are provided by an extension: load NCDatasets (`using NCDatasets`) first
(or use [`load_lookup_tables`](@ref) from a cache).
"""
function lookup_tables end

# Gray radiation uses no lookup tables, so this method needs no NCDatasets (the
# spectral methods are provided by the NCDatasets extension).
lookup_tables(::RRTMGPGridParams, ::GrayRadiation) =
    LookupBundle(; nbnd_lw = 1, nbnd_sw = 1)

# Non-gray radiation needs lookup tables loaded from NetCDF; surface a clear,
# actionable error if the NCDatasets extension has not been loaded.
_check_lookup_support(::GrayRadiation) = nothing
function _check_lookup_support(radiation_method::AbstractRRTMGPMethod)
    if isnothing(Base.get_extension(@__MODULE__, :RRTMGPNCDatasetsExt))
        error(
            "RRTMGP's $(nameof(typeof(radiation_method))) mode requires lookup \
             tables; run `using NCDatasets` before constructing the solver.",
        )
    end
    return nothing
end

"""
    RRTMGPSolver

Aggregate bundling everything needed to run an RRTMGP radiation calculation. It
holds the radiation configuration, the atmospheric state, the longwave and
shortwave solvers, the lookup tables, and the output flux buffers, and exposes
getter methods (e.g., `layer_temperature`, `net_flux`) to read and write its data.
Construct it with the `RRTMGPSolver` constructor and drive it with
`update_fluxes!`.

# Fields
- `grid_params`: grid and device configuration (`RRTMGPGridParams`).
- `radiation_method`: the radiation method (gray, clear-sky, or all-sky).
- `interpolation`: scheme for filling level values from layer values.
- `bottom_extrapolation`: scheme for the bottom-level value.
- `params`: RRTMGP physical parameters.
- `sws`: shortwave RTE solver and its flux/scratch buffers.
- `lws`: longwave RTE solver and its flux/scratch buffers.
- `as`: the atmospheric state (solver inputs).
- `lookups`: the [`LookupBundle`](@ref) from `lookup_tables` (for gray radiation only the band counts are carried).
- `presented_flux_lw`, `presented_flux_sw`: host-facing `(nlev, ncol)`
  [`FluxPresentation`](@ref RRTMGP.Fluxes.FluxPresentation) copies of the
  longwave/shortwave fluxes, refreshed at the end of `update_fluxes!`; the flux
  getters return views of these.
- `clear_flux_lw`: clear-sky longwave fluxes (`(nlev, ncol)` presentation layout), or `nothing`.
- `clear_flux_sw`: clear-sky shortwave fluxes (`(nlev, ncol)` presentation layout), or `nothing`.
- `center_z`: layer-center altitudes [m], or `nothing`.
- `face_z`: level (face) altitudes [m], or `nothing`.
- `deep_atmosphere_inverse_scaling`: `(nlev, ncol)` factor multiplied into the fluxes for deep-atmosphere geometric scaling (the host supplies the multiplicative inverse of its metric scaling), or `nothing` (default) for the shallow-atmosphere approximation.
- `net_flux_buffer`: combined longwave + shortwave net flux at each level [W/m²], the full
  boundary-extended `(nlev, ncol)` buffer (read the domain-masked view via `net_flux(s)`).
- `clear_net_flux_buffer`: combined clear-sky net-flux buffer, or `nothing`.
- `clear_flux_acc_lw`: what the fused longwave solve accumulates the clear sky
  into, in the `(ncol, nlev)` compute layout, or `nothing`.
- `clear_flux_acc_sw`: the shortwave counterpart, or `nothing`.

# Constructor
    RRTMGPSolver(grid_params, radiation_method, params, bcs_lw, bcs_sw, as; <keyword arguments>)

Build a solver from the grid parameters, radiation method, physical `params`, the longwave
and shortwave boundary conditions, and the atmospheric state. Keyword arguments:
- `op_lw`, `op_sw`: longwave/shortwave optics (`OneScalar` or `TwoStream`); default `TwoStream`.
- `center_z`, `face_z`: layer-center and level altitudes [m], needed only for z-based
  interpolation; default `nothing`.
- `interpolation`: scheme for filling level values from layer values; default `NoInterpolation`.
- `bottom_extrapolation`: scheme for the bottom-level value; default `SameAsInterpolation`.
- `deep_atmosphere_inverse_scaling`: a `(nlev, ncol)` array multiplied into the fluxes for deep-atmosphere geometric scaling (the host supplies the multiplicative inverse of its metric scaling), or `nothing` (default) for the shallow-atmosphere approximation.
- `lookups`: prebuilt lookup tables to reuse, or `nothing` (default) to build them internally.
- `spectral_fluxes`: if `true`, also retain per-band fluxes (two-stream, non-gray only); default `false`.
- `surface_sw_two_band`: if `true`, retain 1D `(ncol,)` surface downward
  VIS/NIR shortwave fluxes ([`surface_sw_flux_dn_vis`](@ref),
  [`surface_sw_flux_dn_nir`](@ref)) of the applied flux (clear-sky under
  `ClearSkyRadiation`, all-sky otherwise), partitioned as
  `F_vis = w_vis_split * F_{split_band} + ∑_{b > split_band} F_b` and
  `F_nir = (1 - w_vis_split) * F_{split_band} + ∑_{b < split_band} F_b`, while
  leaving 3D per-band buffers unallocated and preserving GPU g-point grouping
  (two-stream shortwave, non-gray only); default `false`.
- `sw_split_band`: 1-based shortwave band index (`1:nbnd_sw`) straddling the
  VIS/NIR boundary when `surface_sw_two_band = true`; default `10`
  (`12850–16000 cm⁻¹`, `625–778 nm` in RRTMGP's monotonically ordered 14 SW
  bands, splitting `λ <= 700 nm` VIS+UV in bands 11–14 plus the VIS share of
  band 10 from `λ > 700 nm` NIR in bands 1–9 plus the NIR share of band 10).
- `sw_split_vis_weight`: finite visible-band fraction in `[0, 1]` assigned to
  `sw_split_band` when `surface_sw_two_band = true`; default `0.5258` (the
  `T = 5778 K` solar Planck fraction over `[14285.71, 16000] cm⁻¹`).
- `n_gauss_angles`: number of Gauss-Jacobi-5 quadrature angles (1-4) for the
  spectral non-scattering longwave hemispheric integral; default `1` (the
  diffusivity approximation). Not applicable to the two-stream longwave solver
  or to gray radiation, which reject anything but `1`.
"""
struct RRTMGPSolver{
    S,
    RM,
    IN,
    BE,
    P,
    SWS,
    LWS,
    AS <: AbstractAtmosphericState,
    LU,
    PFL <: Fluxes.FluxPresentation,
    PFS <: Fluxes.FluxPresentation,
    CFLW,
    CFSW,
    ZC <: Union{AbstractArray, Nothing},
    ZF <: Union{AbstractArray, Nothing},
    MS <: Union{AbstractArray, Nothing},
    NF,
    CNF,
    CALW,
    CASW,
}
    grid_params::S
    radiation_method::RM
    interpolation::IN
    bottom_extrapolation::BE
    params::P
    sws::SWS
    lws::LWS
    as::AS
    lookups::LU
    presented_flux_lw::PFL
    presented_flux_sw::PFS
    clear_flux_lw::CFLW
    clear_flux_sw::CFSW
    center_z::ZC
    face_z::ZF
    deep_atmosphere_inverse_scaling::MS
    net_flux_buffer::NF
    clear_net_flux_buffer::CNF
    # Compute layout (ncol, nlev): what the kernel accumulates the clear sky
    # into, transposed into the (nlev, ncol) clear_flux_* fields above at the
    # end of the solve.
    clear_flux_acc_lw::CALW
    clear_flux_acc_sw::CASW
end
Adapt.@adapt_structure RRTMGPSolver

function RRTMGPSolver(
    grid_params::RRTMGPGridParams,
    radiation_method::AbstractRRTMGPMethod,
    params::RP.ARP,
    bcs_lw::BCs.LwBCs,
    bcs_sw::SwBCs,
    as::AbstractAtmosphericState;
    op_lw::Optics.AbstractOpticalProps = Optics.TwoStream(grid_params),
    op_sw::Optics.AbstractOpticalProps = Optics.TwoStream(grid_params),
    center_z = nothing,
    face_z = nothing,
    interpolation::AbstractInterpolation = NoInterpolation(),
    bottom_extrapolation::AbstractBottomExtrapolation = SameAsInterpolation(),
    deep_atmosphere_inverse_scaling = nothing,
    lookups = nothing,
    spectral_fluxes = false,
    surface_sw_two_band::Bool = false,
    sw_split_band::Int = 10,
    sw_split_vis_weight::Real = 0.5258,
    n_gauss_angles::Int = 1,
    ngpt_groups::Int = RTE.default_ngpt_groups(grid_params),
)
    (; context) = grid_params

    # `n_gauss_angles` applies only to the spectral non-scattering longwave
    # solver; reject it everywhere else rather than ignore it. Gray radiation is
    # single-band and single-angle by construction (see the gray `solve_lw!`).
    if n_gauss_angles != 1
        radiation_method isa GrayRadiation && error(
            "`n_gauss_angles = $n_gauss_angles` applies only to spectral \
             radiation; gray radiation uses the single diffusivity angle.",
        )
        op_lw isa Optics.OneScalar || error(
            "`n_gauss_angles = $n_gauss_angles` applies only to the \
             non-scattering longwave solver; pass \
             `op_lw = OneScalar(grid_params)`, or keep `n_gauss_angles = 1` \
             for the two-stream longwave solver.",
        )
    end

    # Non-scattering shortwave optics are only meaningful for gray radiation;
    # spectral shortwave radiation requires scattering (the spectral `NoScatSWRTE`
    # solve is gas-only and cannot be driven by `update_sw_fluxes!`).
    if op_sw isa OneScalar && !(radiation_method isa GrayRadiation)
        error(
            "non-scattering shortwave optics (`op_sw::OneScalar`) are only supported \
             with `GrayRadiation`; spectral shortwave radiation requires scattering, \
             so pass `op_sw = TwoStream(grid_params)`.",
        )
    end

    # z-based interpolation/extrapolation reads `center_z`/`face_z` at solve time;
    # fail here with an actionable message rather than a `MethodError` mid-solve.
    if (requires_z(interpolation) || requires_z(bottom_extrapolation)) &&
       (isnothing(center_z) || isnothing(face_z))
        error(
            "`$(nameof(typeof(interpolation)))` interpolation / \
             `$(nameof(typeof(bottom_extrapolation)))` extrapolation requires \
             altitudes; pass `center_z` and `face_z` to the `RRTMGPSolver` \
             constructor.",
        )
    end

    # The isothermal boundary layer is an internal pad: callers seed only the
    # physical domain, so the boundary-layer rows of the geometry inputs
    # arrive uninitialized (the extra layer has no z-coordinate of its own).
    # Define them here by reusing the top domain values, so no undef memory
    # can reach `apply_metric_scaling!`. The boundary-layer fluxes are masked
    # from all getters, so any finite, deterministic value is equivalent.
    if grid_params.isothermal_boundary_layer
        for arr in (deep_atmosphere_inverse_scaling, center_z, face_z)
            isnothing(arr) && continue
            @views arr[end, :] .= arr[end - 1, :]
        end
    end

    # Build (or reuse) the lookup tables first: the band counts are needed for the
    # optional spectral buffers below, and a host that already built them can pass them
    # in (`lookups = ...`) to avoid a second, expensive NetCDF read.
    if isnothing(lookups)
        _check_lookup_support(radiation_method)
        lookups = lookup_tables(grid_params, radiation_method)
    end

    src_lw =
        op_lw isa OneScalar ? SourceLWNoScat(grid_params; params) :
        SourceLW2Str(grid_params; params)
    src_sw = op_sw isa OneScalar ? nothing : SourceSW2Str(grid_params)

    fluxb_lw =
        radiation_method isa GrayRadiation ? nothing :
        Fluxes.FluxLW(grid_params)
    fluxb_sw =
        radiation_method isa GrayRadiation ? nothing :
        Fluxes.FluxSW(grid_params)

    flux_lw = Fluxes.FluxLW(grid_params)
    flux_sw = Fluxes.FluxSW(grid_params)
    # Host-facing (nlev, ncol) presentation of the fluxes (see
    # `Fluxes.FluxPresentation`): the flux getters return plain views of these
    # arrays, filled by transposing copies at the end of `update_fluxes!`.
    presented_flux_lw = Fluxes.FluxPresentation(grid_params; direct = false)
    presented_flux_sw = Fluxes.FluxPresentation(grid_params; direct = true)
    net_flux_buffer = similar(presented_flux_lw.flux_net)
    if radiation_method isa AllSkyRadiationWithClearSkyDiagnostics
        # The clear-sky snapshots are read only through the getters, so they
        # are stored directly in the (nlev, ncol) presentation layout (the
        # snapshot copy between the clear and all-sky solves transposes).
        clear_flux_lw = Fluxes.FluxPresentation(grid_params; direct = false)
        clear_flux_sw = Fluxes.FluxPresentation(grid_params; direct = true)
        clear_net_flux_buffer = similar(presented_flux_lw.flux_net)
        # The clear half of a fused solve needs its own accumulator
        clear_flux_acc_lw = Fluxes.FluxLW(grid_params)
        clear_flux_acc_sw = Fluxes.FluxSW(grid_params)
    else
        clear_flux_lw = nothing
        clear_flux_sw = nothing
        clear_net_flux_buffer = nothing
        clear_flux_acc_lw = nothing
        clear_flux_acc_sw = nothing
    end

    # Optional per-band (spectrally-resolved) flux buffers, allocated only on request.
    # Only meaningful for spectral radiation with two-stream optics (gray radiation is a
    # single band, and the non-scattering solvers are not wired for per-band retention).
    if spectral_fluxes
        radiation_method isa GrayRadiation && error(
            "spectral_fluxes = true is not supported for GrayRadiation (a single band).",
        )
        (op_lw isa OneScalar || op_sw isa OneScalar) && error(
            "spectral_fluxes = true requires two-stream optics for both bands.",
        )
        band_flux_lw = Fluxes.FluxBand(grid_params, lookups.nbnd_lw)
        band_flux_sw = Fluxes.FluxBand(grid_params, lookups.nbnd_sw)
    else
        band_flux_lw = nothing
        band_flux_sw = nothing
    end

    # Optional 1D surface two-band (VIS/NIR) downward shortwave flux buffers.
    # Keeps 3D `band_flux_*` unallocated and preserves g-point grouping for both
    # shortwave and longwave.
    if surface_sw_two_band
        radiation_method isa GrayRadiation && error(
            "surface_sw_two_band = true is not supported for GrayRadiation \
             (a single band).",
        )
        op_sw isa OneScalar && error(
            "surface_sw_two_band = true requires two-stream shortwave optics.",
        )
        (1 <= sw_split_band <= lookups.nbnd_sw) ||
            error("sw_split_band must be in 1:$(lookups.nbnd_sw), \
                   got $sw_split_band.")
        (isfinite(sw_split_vis_weight) && 0 <= sw_split_vis_weight <= 1) ||
            error("sw_split_vis_weight must be finite and in [0, 1], \
                   got $sw_split_vis_weight.")
        sfc_sw_two_band = Fluxes.SurfaceSWTwoBand(
            grid_params;
            split_band = sw_split_band,
            w_vis_split = sw_split_vis_weight,
        )
    else
        sfc_sw_two_band = nothing
    end

    # Column-first copies of the hot state arrays for coalesced gas-optics
    # reads; one cache shared by the longwave and shortwave workspaces
    # (refreshed at each spectral solve). Gray radiation reads its analytic
    # state directly and needs none.
    state_cache =
        radiation_method isa GrayRadiation ? nothing :
        RTE._default_state_cache(grid_params)
    # The gates below reach the workspaces only above one group, so this is
    # where any other count that is not a power of two up to 32 is caught.
    RTE._check_ngpt_groups(ngpt_groups)
    # Workspaces for the g-point-grouped fused shortwave solve, allocated on the
    # same terms as the longwave ones below.
    gpt_groups_sw =
        (
            radiation_method isa AllSkyRadiationWithClearSkyDiagnostics &&
            !(op_sw isa OneScalar) &&
            isnothing(band_flux_sw) &&
            ngpt_groups > 1
        ) ? RTE.SWGptGroups(grid_params, ngpt_groups) : nothing
    isnothing(gpt_groups_sw) || RTE.check_band_layout(lookups.lookup_sw)
    sws =
        op_sw isa OneScalar ?
        RTE.NoScatSWRTE(
            context,
            op_sw,
            bcs_sw,
            fluxb_sw,
            flux_sw,
            state_cache,
        ) :
        RTE.TwoStreamSWRTE(
            context,
            op_sw,
            src_sw, # inferrable
            bcs_sw, # has data
            fluxb_sw, # inferable, need radiation_method
            flux_sw, # views attached
            band_flux_sw, # optional per-band fluxes (or `nothing`)
            state_cache,
            gpt_groups_sw, # per-group workspaces, or `nothing` for one group
            sfc_sw_two_band, # optional 1D surface VIS/NIR fluxes (or `nothing`)
        )
    # Workspaces for the g-point-grouped fused longwave solve. The radiation
    # method is part of the gate because only its `update_lw_fluxes!` reaches
    # that solve, and these workspaces run to gigabytes at AMIP column counts.
    # The rest of the gate is what the solve needs: two-stream spectral
    # longwave with no per-band fluxes to accumulate per g-point.
    gpt_groups_lw =
        (
            radiation_method isa AllSkyRadiationWithClearSkyDiagnostics &&
            !(op_lw isa OneScalar) &&
            isnothing(band_flux_lw) &&
            ngpt_groups > 1
        ) ? RTE.LWGptGroups(grid_params, ngpt_groups; params) : nothing
    isnothing(gpt_groups_lw) || RTE.check_band_layout(lookups.lookup_lw)
    lws =
        op_lw isa OneScalar ?
        RTE.NoScatLWRTE(
            context,
            op_lw,
            src_lw, # inferrable
            bcs_lw, # has data
            fluxb_lw, # inferable, need radiation_method
            flux_lw, # views attached
            AngularDiscretizations.AngularDiscretization(
                grid_params,
                n_gauss_angles,
            ),
            state_cache,
        ) :
        RTE.TwoStreamLWRTE(
            context,
            op_lw,
            src_lw, # inferrable
            bcs_lw, # has data
            fluxb_lw, # inferable, need radiation_method
            flux_lw, # views attached
            band_flux_lw, # optional per-band fluxes (or `nothing`)
            state_cache,
            gpt_groups_lw, # per-group workspaces, or `nothing` for one group
        )
    return RRTMGPSolver(
        grid_params,
        radiation_method,
        interpolation,
        bottom_extrapolation,
        params,
        sws,
        lws,
        as,
        lookups,
        presented_flux_lw,
        presented_flux_sw,
        clear_flux_lw,
        clear_flux_sw,
        center_z,
        face_z,
        deep_atmosphere_inverse_scaling,
        net_flux_buffer,
        clear_net_flux_buffer,
        clear_flux_acc_lw,
        clear_flux_acc_sw,
    )
end
