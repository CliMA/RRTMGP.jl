function rte_sw_2stream_solve!(
    device::ClimaComms.AbstractCPUDevice,
    flux_sw::FluxSW,
    op::TwoStream,
    bcs_sw::SwBCs,
    src_sw::SourceSW2Str,
    as::GrayAtmosphericState,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    nlev = nlay + 1
    n_gpt, igpt, ibnd = 1, 1, 1
    cos_zenith = bcs_sw.cos_zenith
    FT = eltype(cos_zenith)
    solar_frac = FT(1)
    @inbounds begin
        ClimaComms.@threaded device for gcol in 1:ncol
            compute_optical_props!(op, as, gcol)
            if cos_zenith[gcol] > 0
                # call shortwave rte solver
                rte_sw_2stream!(
                    op,
                    src_sw,
                    bcs_sw,
                    flux_sw,
                    solar_frac,
                    igpt,
                    n_gpt,
                    ibnd,
                    nlev,
                    gcol,
                )
                compute_net_flux!(flux_sw, gcol, nlev)
            else # zero out columns with zenith angle ≥ π/2
                set_flux_to_zero!(flux_sw, gcol, nlev)
            end
        end
    end
    return nothing
end

# Device-agnostic per-(g-point, column) body, shared by the CPU driver below
# and the CUDA kernel in ext/cuda. The cloud mask and optical properties are
# computed for every column (the cloud-cover diagnostic counts night columns
# too); the solve and flux accumulation run only for day columns — night
# columns are zeroed once, after the g-point loop. Returns whether this
# g-point had any cloudy layer.
@inline function sw_2stream_gpt_col!(
    igpt,
    gcol,
    flux,
    flux_sw,
    band_flux,
    op,
    bcs_sw,
    src_sw,
    as,
    state_cache,
    lookup_sw,
    lookup_sw_cld,
    lookup_sw_aero,
    lookup_sw_precip,
    μ₀,
    ibnd,
    n_gpt,
    nlev,
)
    cloudy = _build_cloud_mask!(as.cloud_state, Val(:mask_sw), gcol, igpt)
    compute_optical_props!(
        op,
        as,
        state_cache,
        gcol,
        igpt,
        lookup_sw,
        lookup_sw_cld,
        lookup_sw_aero,
        lookup_sw_precip,
    )
    if μ₀ > 0
        @inbounds solar_frac = lookup_sw.solar_src_scaled[igpt]
        rte_sw_2stream!(
            op,
            src_sw,
            bcs_sw,
            flux,
            solar_frac,
            igpt,
            n_gpt,
            ibnd,
            nlev,
            gcol,
        )
        _accumulate_fluxes!(flux_sw, flux, gcol, nlev, igpt)
        # retain this g-point's contribution in its band (no-op when off)
        accumulate_band_flux!(
            band_flux,
            flux.flux_up,
            flux.flux_dn,
            gcol,
            ibnd,
            nlev,
        )
    end
    return cloudy
end

function rte_sw_2stream_solve!(
    device::ClimaComms.AbstractCPUDevice,
    flux::FluxSW,
    flux_sw::FluxSW,
    band_flux,
    op::TwoStream,
    bcs_sw::SwBCs,
    src_sw::SourceSW2Str,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    lookup_sw::LookUpSW,
    lookup_sw_cld::Union{LookUpCld, Nothing} = nothing,
    lookup_sw_aero::Union{LookUpAerosolMerra, Nothing} = nothing,
    lookup_sw_precip::Union{LookUpPrecip, Nothing} = nothing,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    nlev = nlay + 1
    n_gpt = length(lookup_sw.solar_src_scaled)
    # zero the optional per-band accumulator (no-op when spectral fluxes are off)
    set_band_flux_to_zero!(band_flux)
    @inbounds begin
        (; cloud_state, aerosol_state) = as
        cos_zenith = bcs_sw.cos_zenith
        track_cld_cover =
            cloud_state isa CloudState && !isnothing(cloud_state.cld_cover_sw)
        FT = eltype(flux_sw.flux_up)
        track_cld_cover && (cloud_state.cld_cover_sw .= FT(0))
        if aerosol_state isa AerosolState
            ClimaComms.@threaded device for gcol in 1:ncol
                _compute_aero_mask!(aerosol_state, gcol)
            end
        end
        for igpt in 1:n_gpt
            ibnd = lookup_sw.band_data.major_gpt2bnd[igpt]
            ClimaComms.@threaded device for gcol in 1:ncol
                cloudy = sw_2stream_gpt_col!(
                    igpt,
                    gcol,
                    flux,
                    flux_sw,
                    band_flux,
                    op,
                    bcs_sw,
                    src_sw,
                    as,
                    state_cache,
                    lookup_sw,
                    lookup_sw_cld,
                    lookup_sw_aero,
                    lookup_sw_precip,
                    cos_zenith[gcol],
                    ibnd,
                    n_gpt,
                    nlev,
                )
                track_cld_cover &&
                    (cloud_state.cld_cover_sw[gcol] += FT(cloudy))
            end
        end

        # normalize cloud cover by number of g-points
        if track_cld_cover
            ClimaComms.@threaded device for gcol in 1:ncol
                cloud_state.cld_cover_sw[gcol] /= n_gpt
            end
        end
        ClimaComms.@threaded device for gcol in 1:ncol
            if cos_zenith[gcol] > 0
                compute_net_flux!(flux_sw, gcol, nlev)
            else # zero out columns with zenith angle ≥ π/2
                set_flux_to_zero!(flux_sw, gcol, nlev)
            end
        end
    end
    return nothing
end

"""
    sw_2stream_coeffs(τ::FT, ssa::FT, g::FT, μ₀::FT) where {FT}
Compute cell properties (transmittance and reflectance) for direct and diffuse radiation
Two-stream solutions to direct and diffuse reflectance and transmittance for a layer
with optical depth tau, single scattering albedo w0, and asymmetry parameter g.

Equations are developed in Meador and Weaver, 1980,
doi:10.1175/1520-0469(1980)037<0630:TSATRT>2.0.CO;2
"""
@inline function sw_2stream_coeffs(τ::FT, ssa::FT, g::FT, μ₀::FT) where {FT}
    k_min = Numerics.k_min(FT)
    # Zdunkowski Practical Improved Flux Method "PIFM"
    #  (Zdunkowski et al., 1980;  Contributions to Atmospheric Physics 53, 147-66)
    γ1 = (FT(8) - ssa * (FT(5) + FT(3) * g)) * FT(0.25)
    γ2 = FT(3) * (ssa * (FT(1) - g)) * FT(0.25)
    γ3 = (FT(2) - (FT(3) * μ₀) * g) * FT(0.25)
    γ4 = FT(1) - γ3
    α1 = γ1 * γ4 + γ2 * γ3                          # Eq. 16
    α2 = γ1 * γ3 + γ2 * γ4                          # Eq. 17
    # For PIFM, γ1 − γ2 ≡ 2(1 − ssa) exactly; use the identity rather than the
    # difference of two rounded O(1) numbers, which loses ~eps absolute and
    # gives O(1%) errors in k for bright scattering (ssa → 1) at Float32.
    k = sqrt(max(FT(2) * (FT(1) - ssa) * (γ1 + γ2), k_min))

    exp_minusktau = exp(-τ * k)
    exp_minus2ktau = exp_minusktau * exp_minusktau
    # 1 − e^{−kτ} via expm1 (accurate for small kτ), and 1 − e^{−2kτ} from it
    # by the exact factorization (1 − e)(1 + e) — the naive 1 − e² loses
    # ~eps/(2kτ) relative accuracy for optically thin layers.
    om1 = -expm1(-τ * k)
    one_minus_e2kt = om1 * (FT(1) + exp_minusktau)

    # Formulated to avoid rounding errors when k, gamma1 are of very different magnitudes
    RT_term = FT(1) / (k * (FT(1) + exp_minus2ktau) + γ1 * one_minus_e2kt)

    Rdif = RT_term * γ2 * one_minus_e2kt       # Eqn. 25
    Tdif = RT_term * FT(2) * k * exp_minusktau # Eqn. 26

    # Transmittance of direct, unscattered beam. Also used below
    T₀ = Tnoscat = exp(-τ / max(μ₀, Numerics.μ₀_min(FT)))

    # Direct reflect and transmission
    k_μ = k * μ₀
    k_μ2 = k_μ * k_μ
    # Equations 14-15 have a removable singularity at k·μ₀ = 1. Nudge k·μ₀
    # off resonance so numerator and denominator stay mutually consistent.
    # See Numerics.resonance_window for the sqrt(eps) choice.
    diff = FT(1) - k_μ2
    if abs(diff) < Numerics.resonance_window(FT)
        k_μ2 =
            diff ≥ 0 ? FT(1) - Numerics.resonance_window(FT) :
            FT(1) + Numerics.resonance_window(FT)
        k_μ = sqrt(k_μ2)
    end
    k_γ3 = k * γ3
    k_γ4 = k * γ4

    # Equation 14, multiplying top and bottom by exp(-k*tau)
    #   and rearranging to avoid div by 0.
    RT_term = ssa * RT_term / (FT(1) - k_μ2)

    Rdir_unconstrained =
        RT_term * (
            (FT(1) - k_μ) * (α2 + k_γ3) -
            (FT(1) + k_μ) * (α2 - k_γ3) * exp_minus2ktau -
            FT(2) * (k_γ3 - α2 * k_μ) * exp_minusktau * T₀
        )
    #
    # Equation 15, multiplying top and bottom by exp(-k*tau),
    #   multiplying through by exp(-tau/mu0) to
    #   prefer underflow to overflow
    # Omitting direct transmittance
    #
    Tdir_unconstrained =
        -RT_term * (
            (FT(1) + k_μ) * (α1 + k_γ4) * T₀ -
            (FT(1) - k_μ) * (α1 - k_γ4) * exp_minus2ktau * T₀ -
            FT(2) * (k_γ4 + α1 * k_μ) * exp_minusktau
        )
    # Final check that energy is not spuriously created, by recognizing that
    # the beam can either be reflected, penetrate unscattered to the base of a layer,
    # or penetrate through but be scattered on the way - the rest is absorbed
    # Makes the equations safer in single precision. Credit: Robin Hogan, Peter Ukkonen
    # Note: Unlike Eqs. 9 and 10 in Ukkonen & Hogan (2024), "Twelve times faster yet
    # accurate ..." (doi:10.1029/2023MS003932), where the upper bounds are
    # scaled by μ₀ (the cosine of the solar zenith angle), here they are not scaled.
    # This is because in RRTMGP, Rdir and Tdir are defined as fractional quantities
    # relative to the horizontal incident direct flux (which already includes the μ₀
    # factor), whereas in ecRad (the model in the paper), they are normalized relative
    # to the perpendicular incident intensity. Thus, the maximum fractional reflectance
    # Rdir is bounded by 1 - T₀, and must not be scaled by μ₀.
    Rdir = max(FT(0), Rdir_unconstrained)
    Tdir = max(FT(0), Tdir_unconstrained)
    av_energy = max(FT(0), FT(1) - T₀)
    tot_dir = Rdir + Tdir
    if tot_dir > av_energy
        scale = av_energy / max(eps(FT), tot_dir)
        Rdir *= scale
        Tdir *= scale
    end
    return (Rdir, Tdir, Tnoscat, Rdif, Tdif)
end

"""
    rte_sw_2stream!(
        (; τ, ssa, g)::TwoStream,
        (; albedo, src)::SourceSW2Str,
        bcs_sw::SwBCs,
        (; flux_up, flux_dn, flux_dn_dir)::FluxSW,
        solar_frac::FT,
        igpt::Integer,
        n_gpt::Integer,
        ibnd::Integer,
        nlev::Integer,
        gcol::Integer,
    ) where {FT}

Two stream solver for the shortwave problem.

Transport of diffuse radiation through a vertically layered atmosphere.
Equations are after Shonk and Hogan 2008, doi:10.1175/2007JCLI1940.1 (SH08)
"""
@inline function rte_sw_2stream!(
    (; τ, ssa, g)::TwoStream,
    (; albedo, src)::SourceSW2Str,
    bcs_sw::SwBCs,
    (; flux_up, flux_dn, flux_dn_dir)::FluxSW,
    solar_frac::FT,
    igpt::Integer,
    n_gpt::Integer,
    ibnd::Integer,
    nlev::Integer,
    gcol::Integer,
    wcol::Integer = gcol,
) where {FT}
    nlay = nlev - one(nlev)
    @inbounds begin
        toa_flux = bcs_sw.toa_flux[gcol]
        sfc_alb_direct = bcs_sw.sfc_alb_direct[ibnd, gcol]
        μ₀ = bcs_sw.cos_zenith[gcol]
    end
    # Direct-beam profile, computed top-down with an addition-built
    # cumulative optical depth and stored for the two passes below.
    flux_dn_dir_top = toa_flux * solar_frac * μ₀
    inv_μ₀ = FT(1) / max(μ₀, Numerics.μ₀_min(FT))
    @inbounds flux_dn_dir[wcol, nlev] = flux_dn_dir_top
    τ_cum = FT(0)
    @inbounds for ilev in nlay:(-one(nlay)):one(nlay)
        τ_cum += τ[wcol, ilev]
        flux_dn_dir[wcol, ilev] = flux_dn_dir_top * exp(-τ_cum * inv_μ₀)
    end
    flux_dn_dir_bot = @inbounds flux_dn_dir[wcol, 1] # surface value
    sfc_source = flux_dn_dir_bot * sfc_alb_direct

    @inbounds flux_dn[wcol, nlev] = FT(0) # set to incoming flux when provided?
    # Albedo of lowest level is the surface albedo...
    @inbounds surface_albedo =
        albedo[wcol, 1] = bcs_sw.sfc_alb_diffuse[ibnd, gcol]
    # ... and source of diffuse radiation is surface emission
    @inbounds src[wcol, 1] = sfc_source
    # From bottom to top of atmosphere --
    #   compute albedo and source of upward radiation
    albedo_ilev, src_ilev = surface_albedo, sfc_source
    @inbounds for ilev in one(nlay):nlay
        τ_ilev, ssa_ilev, g_ilev = τ[wcol, ilev], ssa[wcol, ilev], g[wcol, ilev]
        (Rdir, Tdir, _, Rdif, Tdif) =
            sw_2stream_coeffs(τ_ilev, ssa_ilev, g_ilev, μ₀)
        denom = FT(1) / (FT(1) - Rdif * albedo_ilev)  # Eq 10
        albedo_ilevplus1 = Rdif + Tdif * Tdif * albedo_ilev * denom # Equation 9
        #
        # Equation 11 -- source is emitted upward radiation at top of layer plus
        # radiation emitted at bottom of layer,
        # transmitted through the layer and reflected from layers below (Tdiff*src*albedo)
        flux_dn_dir_ilevplus1 = flux_dn_dir[wcol, ilev + one(ilev)]
        src_up_ilev = Rdir * flux_dn_dir_ilevplus1
        src_dn_ilev = Tdir * flux_dn_dir_ilevplus1
        src_ilevplus1 =
            src_up_ilev + Tdif * denom * (src_ilev + albedo_ilev * src_dn_ilev)
        albedo[wcol, ilev + one(ilev)], src[wcol, ilev + one(ilev)] =
            albedo_ilevplus1, src_ilevplus1
        albedo_ilev = albedo_ilevplus1
        src_ilev = src_ilevplus1
    end
    # Eq 12, at the top of the domain upwelling diffuse is due to ...
    @inbounds flux_up[wcol, nlev] =
        flux_dn[wcol, nlev] * albedo[wcol, nlev] + # ... reflection of incident diffuse and
        src[wcol, nlev]                          # scattering by the direct beam below

    # From the top of the atmosphere downward -- compute fluxes
    @inbounds flux_dn_ilevplus1 = flux_dn[wcol, nlev]
    @inbounds flux_dn[wcol, nlev] += flux_dn_dir_top

    ilev = nlay
    @inbounds while ilev ≥ one(ilev)
        τ_ilev, ssa_ilev, g_ilev = τ[wcol, ilev], ssa[wcol, ilev], g[wcol, ilev]
        albedo_ilev, src_ilev = albedo[wcol, ilev], src[wcol, ilev]
        (_, Tdir, _, Rdif, Tdif) =
            sw_2stream_coeffs(τ_ilev, ssa_ilev, g_ilev, μ₀)
        denom = FT(1) / (FT(1) - Rdif * albedo_ilev)  # Eq 10
        src_dn_ilev = Tdir * flux_dn_dir[wcol, ilev + one(ilev)]
        flux_dn_ilev =
            (Tdif * flux_dn_ilevplus1 + # Equation 13
             Rdif * src_ilev +
             src_dn_ilev) * denom
        flux_up[wcol, ilev] =
            flux_dn_ilev * albedo_ilev + # Equation 12
            src_ilev
        flux_dn[wcol, ilev] = flux_dn_ilev + flux_dn_dir[wcol, ilev]
        flux_dn_ilevplus1 = flux_dn_ilev
        ilev -= one(ilev)
    end
    return nothing
end

# --- fused all-sky + clear-sky solve ---------------------------------------
#
# See solve_lw_both_skies! in longwave_2stream.jl. The shortwave differs in three
# ways: the cloud increment is delta-scaled, the sweeps happen only where the
# sun is up, and night columns are zeroed in both skies after the g-point loop.

function rte_sw_2stream_solve_both_skies! end

@inline function sw_2stream_gpt_col_both_skies!(
    igpt,
    gcol,
    flux,
    flux_sw,
    flux_sw_clear,
    band_flux,
    op,
    bcs_sw,
    src_sw,
    as,
    state_cache,
    lookup_sw,
    lookup_sw_cld,
    lookup_sw_aero,
    lookup_sw_precip,
    μ₀,
    ibnd,
    n_gpt,
    nlev,
)
    # One column per thread, so the column's own index is the wide one, the
    # g-point loop runs from the first and this thread collects the aerosol
    # optical depth. `sw_2stream_gpt_col_sweeps!` is where those come apart.
    mask_store =
        as.cloud_state isa CloudState ? as.cloud_state.mask_sw : nothing
    cloudy = _build_cloud_mask!(
        as.cloud_state,
        Val(:mask_sw),
        gcol,
        igpt,
        mask_store,
        gcol,
    )
    # Gas and aerosol only: the clear sky, and the half both skies share
    compute_optical_props!(
        op,
        as,
        state_cache,
        gcol,
        igpt,
        lookup_sw,
        nothing,
        lookup_sw_aero,
        nothing,
        gcol,
        true,
    )
    sw_2stream_gpt_col_sweeps!(
        igpt,
        gcol,
        flux,
        flux_sw,
        flux_sw_clear,
        band_flux,
        op,
        bcs_sw,
        src_sw,
        as,
        lookup_sw,
        lookup_sw_cld,
        lookup_sw_precip,
        μ₀,
        ibnd,
        n_gpt,
        nlev,
        mask_store,
        one(igpt),
        gcol,
    )
    return cloudy
end

# Everything the body above does once the gas and aerosol optics are in `op`.
# See `lw_2stream_gpt_col_sweeps!`; `_grouped_rounds!` in ext/cuda builds a
# kernel from this half alone.
@inline function sw_2stream_gpt_col_sweeps!(
    igpt,
    gcol,
    flux,
    flux_sw,
    flux_sw_clear,
    band_flux,
    op,
    bcs_sw,
    src_sw,
    as,
    lookup_sw,
    lookup_sw_cld,
    lookup_sw_precip,
    μ₀,
    ibnd,
    n_gpt,
    nlev,
    mask_store,
    first_igpt,
    wcol,
)
    if μ₀ > 0
        @inbounds solar_frac = lookup_sw.solar_src_scaled[igpt]
        rte_sw_2stream!(
            op,
            src_sw,
            bcs_sw,
            flux,
            solar_frac,
            igpt,
            n_gpt,
            ibnd,
            nlev,
            gcol,
            wcol,
        )
        _accumulate_fluxes!(flux_sw_clear, flux, wcol, nlev, igpt, first_igpt)
    end
    # Add the cloud increment to the same optics and sweep again. A dark column
    # skips it: every reader of `op` is behind the same test, and in the grouped
    # solve the optics kernel leaves `op` unfilled for such a thread.
    if μ₀ > 0 && !isnothing(lookup_sw_cld)
        add_cloud_optics_sw!(
            op,
            as,
            gcol,
            lookup_sw_cld,
            ibnd,
            lookup_sw_precip,
            wcol,
            mask_store,
        )
    end
    if μ₀ > 0
        @inbounds solar_frac = lookup_sw.solar_src_scaled[igpt]
        rte_sw_2stream!(
            op,
            src_sw,
            bcs_sw,
            flux,
            solar_frac,
            igpt,
            n_gpt,
            ibnd,
            nlev,
            gcol,
            wcol,
        )
        _accumulate_fluxes!(flux_sw, flux, wcol, nlev, igpt, first_igpt)
        accumulate_band_flux!(
            band_flux,
            flux.flux_up,
            flux.flux_dn,
            gcol,
            ibnd,
            nlev,
        )
    end
    return nothing
end

"""
    solve_sw_both_skies!(sw, flux_sw_clear, as, lookup_sw, lookup_sw_cld, lookup_sw_aero, metric_scaling, lookup_sw_precip)

Solve the shortwave problem for both skies in one pass over the g-points.
See [`solve_lw_both_skies!`](@ref).
"""
function solve_sw_both_skies!(
    (;
        context,
        fluxb,
        flux,
        band_flux,
        src,
        bcs,
        op,
        state_cache,
        gpt_groups,
    )::TwoStreamSWRTE,
    flux_sw_clear::FluxSW,
    as::AtmosphericState,
    lookup_sw::LookUpSW,
    lookup_sw_cld::Union{LookUpCld, Nothing} = nothing,
    lookup_sw_aero::Union{LookUpAerosolMerra, Nothing} = nothing,
    metric_scaling::M = nothing,
    lookup_sw_precip::Union{LookUpPrecip, Nothing} = nothing,
) where {M}
    _check_precip_lookup(as, lookup_sw_cld, lookup_sw_precip)
    AtmosphericStates.refresh_transposed_state!(state_cache, as)
    rte_sw_2stream_solve_both_skies!(
        context.device,
        fluxb,
        flux,
        flux_sw_clear,
        band_flux,
        op,
        bcs,
        src,
        as,
        state_cache,
        lookup_sw,
        lookup_sw_cld,
        lookup_sw_aero,
        lookup_sw_precip,
        gpt_groups,
    )
    apply_metric_scaling!(flux, metric_scaling)
    apply_metric_scaling!(flux_sw_clear, metric_scaling)
    apply_metric_scaling!(band_flux, metric_scaling)
    return nothing
end

# CPU counterpart of the fused shortwave solve; see the longwave one.
# Duplicated for the GPU in ext/cuda/rte_shortwave_2stream.jl: the cloud-cover
# tally, net-flux finalize and night-column zeroing are in both. Change both.
function rte_sw_2stream_solve_both_skies!(
    device::ClimaComms.AbstractCPUDevice,
    flux::FluxSW,
    flux_sw::FluxSW,
    flux_sw_clear::FluxSW,
    band_flux,
    op::TwoStream,
    bcs_sw::SwBCs,
    src_sw::SourceSW2Str,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    lookup_sw::LookUpSW,
    lookup_sw_cld::Union{LookUpCld, Nothing},
    lookup_sw_aero::Union{LookUpAerosolMerra, Nothing},
    lookup_sw_precip::Union{LookUpPrecip, Nothing} = nothing,
    gpt_groups = nothing,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    nlev = nlay + 1
    n_gpt = length(lookup_sw.solar_src_scaled)
    set_band_flux_to_zero!(band_flux)
    @inbounds begin
        (; cloud_state, aerosol_state) = as
        cos_zenith = bcs_sw.cos_zenith
        track_cld_cover =
            cloud_state isa CloudState && !isnothing(cloud_state.cld_cover_sw)
        FT = eltype(flux_sw.flux_up)
        track_cld_cover && (cloud_state.cld_cover_sw .= FT(0))
        if aerosol_state isa AerosolState
            ClimaComms.@threaded device for gcol in 1:ncol
                _compute_aero_mask!(aerosol_state, gcol)
            end
        end
        for igpt in 1:n_gpt
            ibnd = lookup_sw.band_data.major_gpt2bnd[igpt]
            ClimaComms.@threaded device for gcol in 1:ncol
                cloudy = sw_2stream_gpt_col_both_skies!(
                    igpt,
                    gcol,
                    flux,
                    flux_sw,
                    flux_sw_clear,
                    band_flux,
                    op,
                    bcs_sw,
                    src_sw,
                    as,
                    state_cache,
                    lookup_sw,
                    lookup_sw_cld,
                    lookup_sw_aero,
                    lookup_sw_precip,
                    cos_zenith[gcol],
                    ibnd,
                    n_gpt,
                    nlev,
                )
                track_cld_cover &&
                    (cloud_state.cld_cover_sw[gcol] += FT(cloudy))
            end
        end
        if track_cld_cover
            ClimaComms.@threaded device for gcol in 1:ncol
                cloud_state.cld_cover_sw[gcol] /= n_gpt
            end
        end
        ClimaComms.@threaded device for gcol in 1:ncol
            if cos_zenith[gcol] > 0
                compute_net_flux!(flux_sw, gcol, nlev)
                compute_net_flux!(flux_sw_clear, gcol, nlev)
            else # zero out columns with zenith angle ≥ π/2, in both skies
                set_flux_to_zero!(flux_sw, gcol, nlev)
                set_flux_to_zero!(flux_sw_clear, gcol, nlev)
            end
        end
    end
    return nothing
end
