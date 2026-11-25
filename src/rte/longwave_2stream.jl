
function rte_lw_2stream_solve!(
    device::ClimaComms.AbstractCPUDevice,
    flux_lw::FluxLW,
    src_lw::SourceLW2Str,
    bcs_lw::LwBCs,
    op::TwoStream,
    as::GrayAtmosphericState,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    nlev = nlay + 1
    igpt, ibnd = 1, 1
    @inbounds begin
        ClimaComms.@threaded device for gcol in 1:ncol
            compute_optical_props!(op, as, src_lw, gcol)
            rte_lw_2stream!(
                op,
                flux_lw,
                src_lw,
                bcs_lw,
                gcol,
                igpt,
                ibnd,
                nlev,
                ncol,
            )
            compute_net_flux!(flux_lw, gcol, nlev)
        end
    end
    return nothing
end

# Device-agnostic per-(g-point, column) body, shared by the CPU driver below
# and the CUDA kernel in ext/cuda. Returns whether this g-point had any cloudy
# layer (for the cloud-cover diagnostic).
@inline function lw_2stream_gpt_col!(
    igpt,
    gcol,
    flux,
    flux_lw,
    band_flux,
    src_lw,
    bcs_lw,
    op,
    as,
    state_cache,
    lookup_lw,
    lookup_lw_cld,
    lookup_lw_aero,
    lookup_lw_precip,
    ibnd,
    nlev,
    ncol,
)
    cloudy = _build_cloud_mask!(as.cloud_state, Val(:mask_lw), gcol, igpt)
    compute_optical_props!(
        op,
        as,
        state_cache,
        src_lw,
        gcol,
        igpt,
        lookup_lw,
        lookup_lw_cld,
        lookup_lw_aero,
        lookup_lw_precip,
    )
    rte_lw_2stream!(op, flux, src_lw, bcs_lw, gcol, igpt, ibnd, nlev, ncol)
    _accumulate_fluxes!(flux_lw, flux, gcol, nlev, igpt)
    # retain this g-point's contribution in its band (no-op when off)
    accumulate_band_flux!(
        band_flux,
        flux.flux_up,
        flux.flux_dn,
        gcol,
        ibnd,
        nlev,
    )
    return cloudy
end

function rte_lw_2stream_solve!(
    device::ClimaComms.AbstractCPUDevice,
    flux::FluxLW,
    flux_lw::FluxLW,
    band_flux,
    src_lw::SourceLW2Str,
    bcs_lw::LwBCs,
    op::TwoStream,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    lookup_lw::LookUpLW,
    lookup_lw_cld::Union{LookUpCld, Nothing} = nothing,
    lookup_lw_aero::Union{LookUpAerosolMerra, Nothing} = nothing,
    lookup_lw_precip::Union{LookUpPrecip, Nothing} = nothing,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    nlev = nlay + 1
    (; major_gpt2bnd) = lookup_lw.band_data
    n_gpt = length(major_gpt2bnd)
    (; cloud_state, aerosol_state) = as
    track_cld_cover =
        cloud_state isa CloudState && !isnothing(cloud_state.cld_cover_lw)
    FT = eltype(flux_lw.flux_up)
    # zero the optional per-band accumulator (no-op when spectral fluxes are off)
    set_band_flux_to_zero!(band_flux)
    @inbounds begin
        track_cld_cover && (cloud_state.cld_cover_lw .= FT(0))
        if aerosol_state isa AerosolState
            ClimaComms.@threaded device for gcol in 1:ncol
                _compute_aero_mask!(aerosol_state, gcol)
            end
        end
        for igpt in 1:n_gpt
            ibnd = major_gpt2bnd[igpt]
            ClimaComms.@threaded device for gcol in 1:ncol
                cloudy = lw_2stream_gpt_col!(
                    igpt,
                    gcol,
                    flux,
                    flux_lw,
                    band_flux,
                    src_lw,
                    bcs_lw,
                    op,
                    as,
                    state_cache,
                    lookup_lw,
                    lookup_lw_cld,
                    lookup_lw_aero,
                    lookup_lw_precip,
                    ibnd,
                    nlev,
                    ncol,
                )
                track_cld_cover &&
                    (cloud_state.cld_cover_lw[gcol] += FT(cloudy))
            end
        end
        # normalize LW cloud cover by number of g-points
        if track_cld_cover
            ClimaComms.@threaded device for gcol in 1:ncol
                cloud_state.cld_cover_lw[gcol] /= n_gpt
            end
        end
        ClimaComms.@threaded device for gcol in 1:ncol
            compute_net_flux!(flux_lw, gcol, nlev)
        end
    end
    return nothing
end

"""
    lw_2stream_coeffs(τ::FT, ssa::FT, g::FT, lev_src_bot::FT, lev_src_top::FT) where {FT}

Combine RRTMGP-specific sources at levels and compute the layer reflectance,
transmittance, and total source function at levels, using the linear-in-tau
approximation.
"""
@inline function lw_2stream_coeffs(τ, ssa, g, lev_src_bot, lev_src_top)
    FT = eltype(τ)
    # Cell properties: reflection, transmission for diffuse radiation
    # Coupling coefficients needed for source function
    # -------------------------------------------------------------------------------------------------
    #
    # Longwave two-stream solutions to diffuse reflectance and transmittance for a layer
    #    with optical depth tau, single scattering albedo w0, and asymmetry parameter g.
    #
    # Equations are developed in Meador and Weaver, 1980,
    #    doi:10.1175/1520-0469(1980)037<0630:TSATRT>2.0.CO;2
    #
    # -------------------------------------------------------------------------------------------------
    # setting references
    k_min = Numerics.k_min(FT)
    lw_diff_sec = FT(1.66) # Fu et al. 1997 diffusivity secant

    γ1 = lw_diff_sec * (1 - FT(0.5) * ssa * (1 + g))
    γ2 = lw_diff_sec * FT(0.5) * ssa * (1 - g)
    # γ1 − γ2 ≡ lw_diff_sec·(1 − ssa) exactly (Fu et al. Eqs 2.9–2.10); the
    # identity avoids the near-1 cancellation at ssa → 1 (see the shortwave
    # counterpart in sw_2stream_coeffs).
    k = sqrt(max(lw_diff_sec * (FT(1) - ssa) * (γ1 + γ2), k_min))

    e1 = exp(-τ * k)
    om1 = -expm1(-τ * k) # = 1 − e1, accurate for small kτ
    coeff = e1 * e1 # = exp(-2τk)
    # 1 − e^{−2kτ} via the exact factorization (1 − e)(1 + e); the naive
    # 1 − e² loses ~eps/(2kτ) relative accuracy for thin layers.
    one_minus_e2kt = om1 * (1 + e1)
    # Formulated to avoid rounding errors when k, gamma1 are of very different magnitudes
    RT_term = 1 / (k * (1 + coeff) + γ1 * one_minus_e2kt)

    Rdif = RT_term * γ2 * one_minus_e2kt # Equation 25
    Tdif = RT_term * 2 * k * e1 # Equation 26

    # Source function for diffuse radiation: linear-in-τ (Toon et al. 1989,
    # JGR, Eqs 26-27, as in ecRad's lw_source_2str), formulated so nothing
    # divides by τ alone. Sources are W/m²-str; π converts to flux units.
    #
    # With B_t/B_b the level sources and Z = (B_b − B_t)/(τ(γ1+γ2)), the
    # Toon sources are algebraically
    #   src_up/π = B_t·(1 − Rdif − Tdif) + Tdif·(B_t − B_b) + Z·(1 + Rdif − Tdif)
    #   src_dn/π = B_b·(1 − Rdif − Tdif) + Tdif·(B_b − B_t) − Z·(1 + Rdif − Tdif)
    # and the coefficient combinations factor exactly (om2 = om1(1 + e1)):
    #   1 ∓ Rdif − Tdif = om1·(k·om1 + (γ1 ∓ γ2)(1 + e1))·RT_term
    # so, with γ1 − γ2 ≡ lw_diff_sec(1 − ssa),
    #   Z·(1 + Rdif − Tdif) = ΔB·(om1/τ)·(k·om1 + (γ1+γ2)(1+e1))·RT_term/(γ1+γ2)
    # where om1/τ → k as τ → 0 and stays accurate via expm1. Every factor is
    # a product/sum of non-cancelling terms, bounding the absolute source
    # error by ~eps·ΔB for ALL τ, preserving the real O(τ) emission of thin
    # layers. Only a genuinely empty layer (τ = 0: Rdif = 0, Tdif = 1, no
    # emission) short-circuits here.
    if τ > FT(0)
        ΔB = lev_src_bot - lev_src_top
        γ_sum = γ1 + γ2
        one_p_e1 = 1 + e1
        # layer emissivity factor, 1 − Rdif − Tdif
        emis_fac =
            om1 * (k * om1 + lw_diff_sec * (FT(1) - ssa) * one_p_e1) * RT_term
        # Z·(1 + Rdif − Tdif), as ΔB times a well-conditioned factor
        ΔBz =
            ΔB * (om1 / τ) * (k * om1 + γ_sum * one_p_e1) * RT_term /
            max(γ_sum, eps(FT))
        src_up = FT(π) * (lev_src_top * emis_fac - Tdif * ΔB + ΔBz)
        src_dn = FT(π) * (lev_src_bot * emis_fac + Tdif * ΔB - ΔBz)
    else
        src_up = FT(0)
        src_dn = FT(0)
    end
    return (Rdif, Tdif, src_up, src_dn)
end


"""
    rte_lw_2stream!(
        op::TwoStream,
        flux::FluxLW,
        src_lw::SL,
        bcs_lw::BCL,
        gcol::Integer,
        igpt::Integer,
        ibnd::Integer,
        nlev::Integer,
        ncol::Integer,
    ) where {SL, BCL}

Two stream solver for the longwave problem.

Transport of diffuse radiation through a vertically layered atmosphere, for the longwave problem.
Equations are after Shonk and Hogan 2008, doi:10.1175/2007JCLI1940.1 (SH08)
"""
@inline function rte_lw_2stream!(
    op::TwoStream,
    flux::FluxLW,
    src_lw::SL,
    bcs_lw::BCL,
    gcol::Integer,
    igpt::Integer,
    ibnd::Integer,
    nlev::Integer,
    ncol::Integer,
    wcol::Integer = gcol,
) where {SL, BCL}
    nlay = nlev - one(nlev)
    # setting references
    (; τ, ssa, g) = op
    (; flux_up, flux_dn) = flux

    (; albedo, lev_source, sfc_source, src) = src_lw
    (; inc_flux, sfc_emis) = bcs_lw
    FT = eltype(τ)
    @inbounds flux_dn_ilevplus1 =
        isnothing(inc_flux) ? FT(0) : inc_flux[gcol, igpt]
    @inbounds flux_dn[wcol, nlev] = flux_dn_ilevplus1
    # Albedo of lowest level is the surface albedo...
    @inbounds albedo_ilev = FT(1) - sfc_emis[ibnd, gcol]
    @inbounds albedo[wcol, 1] = albedo_ilev
    # ... and source of diffuse radiation is surface emission
    @inbounds src_ilev = FT(π) * sfc_emis[ibnd, gcol] * sfc_source[wcol]
    @inbounds src[wcol, 1] = src_ilev#FT(π) * sfc_emis[ibnd, gcol] * sfc_source[wcol]

    # From bottom to top of atmosphere --
    #   compute albedo and source of upward radiation
    @inbounds lev_src_bot = lev_source[wcol, 1]
    @inbounds for ilev in one(nlay):nlay
        lev_src_top = lev_source[wcol, ilev + one(ilev)]
        τ_lay, ssa_lay, g_lay = τ[wcol, ilev], ssa[wcol, ilev], g[wcol, ilev]
        Rdif, Tdif, src_up, src_dn =
            lw_2stream_coeffs(τ_lay, ssa_lay, g_lay, lev_src_bot, lev_src_top)
        denom = FT(1) / (FT(1) - Rdif * albedo_ilev)  # Eq 10
        albedo_ilevplus1 = Rdif + Tdif * Tdif * albedo_ilev * denom # Equation 9
        #
        # Equation 11 -- source is emitted upward radiation at top of layer plus
        # radiation emitted at bottom of layer,
        # transmitted through the layer and reflected from layers below (Tdiff*src*albedo)
        src_ilevplus1 =
            src_up + Tdif * denom * (src_ilev + albedo_ilev * src_dn)
        albedo[wcol, ilev + one(ilev)], src[wcol, ilev + one(ilev)] =
            albedo_ilevplus1, src_ilevplus1
        lev_src_bot = lev_src_top
        albedo_ilev, src_ilev = albedo_ilevplus1, src_ilevplus1
    end

    # Eq 12, at the top of the domain upwelling diffuse is due to ...
    @inbounds flux_up[wcol, nlev] =
        flux_dn_ilevplus1 * albedo[wcol, nlev] + # ... reflection of incident diffuse and
        src[wcol, nlev]                          # scattering by the direct beam below

    # From the top of the atmosphere downward -- compute fluxes
    @inbounds lev_src_top = lev_source[wcol, nlev]
    ilev = nlay
    @inbounds while ilev ≥ one(ilev)
        lev_src_bot, albedo_ilev, src_ilev =
            lev_source[wcol, ilev], albedo[wcol, ilev], src[wcol, ilev]
        τ_lay, ssa_lay, g_lay = τ[wcol, ilev], ssa[wcol, ilev], g[wcol, ilev]
        Rdif, Tdif, _, src_dn =
            lw_2stream_coeffs(τ_lay, ssa_lay, g_lay, lev_src_bot, lev_src_top)

        denom = FT(1) / (FT(1) - Rdif * albedo_ilev)  # Eq 10
        flux_dn_ilev =
            (Tdif * flux_dn_ilevplus1 + # Equation 13
             Rdif * src_ilev +
             src_dn) * denom
        flux_up[wcol, ilev] =
            flux_dn_ilev * albedo_ilev + # Equation 12
            src_ilev
        flux_dn[wcol, ilev] = flux_dn_ilev
        flux_dn_ilevplus1 = flux_dn_ilev
        lev_src_top = lev_src_bot
        ilev -= one(ilev)
    end
end

# --- fused all-sky + clear-sky solve ---------------------------------------
#
# Under `rad: allskywithclear` the two passes differ only by the cloud
# increment, so the optics they share is computed once and swept twice.
#
# Sweeping twice against one optics computation is safe because rte_lw_2stream!
# writes only `albedo` and `src` as scratch, both recomputed from `lev_source`
# and `sfc_source`, which only the optics pass writes.
#
# The increments are weighted sums applied per component, so applying aerosol
# before cloud rather than after changes summation order.

function rte_lw_2stream_solve_both_skies! end

@inline function lw_2stream_gpt_col_both_skies!(
    igpt,
    gcol,
    flux,
    flux_lw,
    flux_lw_clear,
    band_flux,
    src_lw,
    bcs_lw,
    op,
    as,
    state_cache,
    lookup_lw,
    lookup_lw_cld,
    lookup_lw_aero,
    lookup_lw_precip,
    ibnd,
    nlev,
    ncol,
)
    # One column per thread, so the column's own index is the wide one and the
    # g-point loop runs from the first. `lw_2stream_gpt_col_sweeps!` is where
    # those come apart.
    mask_store =
        as.cloud_state isa CloudState ? as.cloud_state.mask_lw : nothing
    cloudy = _build_cloud_mask!(
        as.cloud_state,
        Val(:mask_lw),
        gcol,
        igpt,
        mask_store,
        gcol,
    )
    # Gas and aerosol only: this is the clear sky, and the shared half
    compute_optical_props!(
        op,
        as,
        state_cache,
        src_lw,
        gcol,
        igpt,
        lookup_lw,
        nothing,
        lookup_lw_aero,
        nothing,
        gcol,
    )
    lw_2stream_gpt_col_sweeps!(
        igpt,
        gcol,
        flux,
        flux_lw,
        flux_lw_clear,
        band_flux,
        src_lw,
        bcs_lw,
        op,
        as,
        lookup_lw_cld,
        lookup_lw_precip,
        ibnd,
        nlev,
        ncol,
        mask_store,
        one(igpt),
        gcol,
    )
    return cloudy
end

# Everything the body above does once the gas and aerosol optics are in `op`:
# the clear-sky sweep, the cloud increment on those same optics, the all-sky
# sweep, and both accumulations. It reads `op` and writes fluxes, so it needs
# nothing the optics half left in a register and can be a kernel of its own --
# which is what `_grouped_rounds!` in ext/cuda builds from it.
@inline function lw_2stream_gpt_col_sweeps!(
    igpt,
    gcol,
    flux,
    flux_lw,
    flux_lw_clear,
    band_flux,
    src_lw,
    bcs_lw,
    op,
    as,
    lookup_lw_cld,
    lookup_lw_precip,
    ibnd,
    nlev,
    ncol,
    mask_store,
    first_igpt,
    wcol,
)
    rte_lw_2stream!(
        op,
        flux,
        src_lw,
        bcs_lw,
        gcol,
        igpt,
        ibnd,
        nlev,
        ncol,
        wcol,
    )
    _accumulate_fluxes!(flux_lw_clear, flux, wcol, nlev, igpt, first_igpt)
    # Add the cloud increment on top of the same optics and sweep again
    if !isnothing(lookup_lw_cld)
        add_cloud_optics_lw!(
            op,
            as,
            gcol,
            lookup_lw_cld,
            ibnd,
            lookup_lw_precip,
            wcol,
            mask_store,
        )
    end
    rte_lw_2stream!(
        op,
        flux,
        src_lw,
        bcs_lw,
        gcol,
        igpt,
        ibnd,
        nlev,
        ncol,
        wcol,
    )
    _accumulate_fluxes!(flux_lw, flux, wcol, nlev, igpt, first_igpt)
    # `band_flux` has no group axis, so a grouped caller must pass none; its
    # driver solves the ungrouped path whenever one is being kept.
    accumulate_band_flux!(
        band_flux,
        flux.flux_up,
        flux.flux_dn,
        gcol,
        ibnd,
        nlev,
    )
    return nothing
end

"""
    solve_lw_both_skies!(lw, flux_lw_clear, as, lookup_lw, lookup_lw_cld, lookup_lw_aero, metric_scaling, lookup_lw_precip)

Solve the longwave problem for both skies in one pass over the g-points,
accumulating the clear sky into `flux_lw_clear` and the all-sky into the
solver's own flux.

The clear-sky result is bit-for-bit what a `solve_lw!` with no cloud lookup
produces. For a given key the all-sky result uses the same cloud mask as two
separate solves would, and agrees with them to the roundoff of reusing the
already-swept gas and aerosol optics rather than recomputing them. Both paths
apply the increments in the order gas, aerosol, cloud: combining optical
properties normalizes with `max(eps(FT), ...)` and so is not associative, which
is why `compute_optical_props!` had to adopt this order instead of the fused
path adopting its gas, cloud, aerosol one -- applying the aerosol increment
after the cloud one would mean recomputing it, which is the saving this
exists for.
"""
function solve_lw_both_skies!(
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
    )::TwoStreamLWRTE,
    flux_lw_clear::FluxLW,
    as::AtmosphericState,
    lookup_lw::LookUpLW,
    lookup_lw_cld::Union{LookUpCld, Nothing} = nothing,
    lookup_lw_aero::Union{LookUpAerosolMerra, Nothing} = nothing,
    metric_scaling::M = nothing,
    lookup_lw_precip::Union{LookUpPrecip, Nothing} = nothing,
) where {M}
    _check_precip_lookup(as, lookup_lw_cld, lookup_lw_precip)
    AtmosphericStates.refresh_transposed_state!(state_cache, as)
    rte_lw_2stream_solve_both_skies!(
        context.device,
        fluxb,
        flux,
        flux_lw_clear,
        band_flux,
        src,
        bcs,
        op,
        as,
        state_cache,
        lookup_lw,
        lookup_lw_cld,
        lookup_lw_aero,
        lookup_lw_precip,
        gpt_groups,
    )
    apply_metric_scaling!(flux, metric_scaling)
    apply_metric_scaling!(flux_lw_clear, metric_scaling)
    apply_metric_scaling!(band_flux, metric_scaling)
    return nothing
end

# CPU counterpart of the fused solve. Same structure as the GPU kernel: one
# pass over the g-points, both skies accumulated per column.
# Duplicated for the GPU in ext/cuda/rte_longwave_2stream.jl: the cloud-cover
# tally, net-flux finalize are in both. Change both.
function rte_lw_2stream_solve_both_skies!(
    device::ClimaComms.AbstractCPUDevice,
    flux::FluxLW,
    flux_lw::FluxLW,
    flux_lw_clear::FluxLW,
    band_flux,
    src_lw::SourceLW2Str,
    bcs_lw::LwBCs,
    op::TwoStream,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    lookup_lw::LookUpLW,
    lookup_lw_cld::Union{LookUpCld, Nothing},
    lookup_lw_aero::Union{LookUpAerosolMerra, Nothing},
    lookup_lw_precip::Union{LookUpPrecip, Nothing} = nothing,
    gpt_groups = nothing,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    nlev = nlay + 1
    (; major_gpt2bnd) = lookup_lw.band_data
    n_gpt = length(major_gpt2bnd)
    (; cloud_state, aerosol_state) = as
    track_cld_cover =
        cloud_state isa CloudState && !isnothing(cloud_state.cld_cover_lw)
    FT = eltype(flux_lw.flux_up)
    set_band_flux_to_zero!(band_flux)
    @inbounds begin
        track_cld_cover && (cloud_state.cld_cover_lw .= FT(0))
        if aerosol_state isa AerosolState
            ClimaComms.@threaded device for gcol in 1:ncol
                _compute_aero_mask!(aerosol_state, gcol)
            end
        end
        for igpt in 1:n_gpt
            ibnd = major_gpt2bnd[igpt]
            ClimaComms.@threaded device for gcol in 1:ncol
                cloudy = lw_2stream_gpt_col_both_skies!(
                    igpt,
                    gcol,
                    flux,
                    flux_lw,
                    flux_lw_clear,
                    band_flux,
                    src_lw,
                    bcs_lw,
                    op,
                    as,
                    state_cache,
                    lookup_lw,
                    lookup_lw_cld,
                    lookup_lw_aero,
                    lookup_lw_precip,
                    ibnd,
                    nlev,
                    ncol,
                )
                track_cld_cover &&
                    (cloud_state.cld_cover_lw[gcol] += FT(cloudy))
            end
        end
        if track_cld_cover
            ClimaComms.@threaded device for gcol in 1:ncol
                cloud_state.cld_cover_lw[gcol] /= n_gpt
            end
        end
        ClimaComms.@threaded device for gcol in 1:ncol
            compute_net_flux!(flux_lw, gcol, nlev)
            compute_net_flux!(flux_lw_clear, gcol, nlev)
        end
    end
    return nothing
end
