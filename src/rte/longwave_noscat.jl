# Gray radiation is a single-band idealization in which the diffusivity angle is
# part of the approximation, so this driver is single-angle by construction; the
# constructors reject `n_gauss_angles > 1` for a gray state. Keeping it that way
# is what lets the Layer-2 solver skip allocating a longwave band buffer
# (`fluxb`) for gray radiation.
function rte_lw_noscat_solve!(
    device::ClimaComms.AbstractCPUDevice,
    flux_lw::FluxLW,
    src_lw::SourceLWNoScat,
    bcs_lw::LwBCs,
    op::OneScalar,
    angle_disc::AngularDiscretization,
    as::GrayAtmosphericState,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    nlev = nlay + 1
    igpt, ibnd = 1, 1
    Ds = angle_disc.gauss_Ds[1]
    w_μ = angle_disc.gauss_wts[1]
    @inbounds begin
        ClimaComms.@threaded device for gcol in 1:ncol
            compute_optical_props!(op, as, src_lw, gcol)
            rte_lw_noscat_one_angle!(
                src_lw,
                bcs_lw,
                op,
                Ds,
                w_μ,
                gcol,
                flux_lw,
                igpt,
                ibnd,
                nlay,
                nlev,
            )
            compute_net_flux!(flux_lw, gcol, nlev)
        end
    end
    return nothing
end

# Device-agnostic per-(g-point, column) body, shared by the CPU driver below
# and the CUDA kernel in ext/cuda. Returns whether this g-point had any cloudy
# layer (for the cloud-cover diagnostic).
@inline function lw_noscat_gpt_col!(
    igpt,
    gcol,
    flux,
    flux_lw,
    src_lw,
    bcs_lw,
    op,
    angle_disc,
    as,
    state_cache,
    lookup_lw,
    lookup_lw_cld,
    lookup_lw_aero,
    lookup_lw_precip,
    ibnd,
    nlay,
    nlev,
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
    # The optical depth is angle-independent, so each quadrature angle reuses it
    # and only rescales the path. Flattening (igpt, imu) into one counter makes
    # the first transport assign and every later one accumulate.
    n_μ = angle_disc.n_gauss_angles % typeof(igpt)
    @inbounds for imu in one(n_μ):n_μ
        rte_lw_noscat_one_angle!(
            src_lw,
            bcs_lw,
            op,
            angle_disc.gauss_Ds[imu],
            angle_disc.gauss_wts[imu],
            gcol,
            flux,
            igpt,
            ibnd,
            nlay,
            nlev,
        )
        _accumulate_fluxes!(
            flux_lw,
            flux,
            gcol,
            nlev,
            (igpt - one(igpt)) * n_μ + imu,
        )
    end
    return cloudy
end

function rte_lw_noscat_solve!(
    device::ClimaComms.AbstractCPUDevice,
    flux::FluxLW,
    flux_lw::FluxLW,
    src_lw::SourceLWNoScat,
    bcs_lw::LwBCs,
    op::OneScalar,
    angle_disc::AngularDiscretization,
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
                cloudy = lw_noscat_gpt_col!(
                    igpt,
                    gcol,
                    flux,
                    flux_lw,
                    src_lw,
                    bcs_lw,
                    op,
                    angle_disc,
                    as,
                    state_cache,
                    lookup_lw,
                    lookup_lw_cld,
                    lookup_lw_aero,
                    lookup_lw_precip,
                    ibnd,
                    nlay,
                    nlev,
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
    lw_noscat_source_up(lev_source_inc::FT, lay_source::FT, τ_loc::FT, trans::FT, τ_thresh) where {FT}

Compute LW source function for upward emission at levels using linear-in-tau assumption
See Clough et al., 1992, doi: 10.1029/92JD01419, Eq 13
"""
@inline function lw_noscat_source_up(
    lev_source_inc::FT,
    lay_source::FT,
    τ_loc::FT,
    trans::FT,
    τ_thresh,
) where {FT}
    fact =
        (τ_loc > τ_thresh) ? ((FT(1) - trans) / τ_loc - trans) :
        τ_loc * (FT(1 / 2) + τ_loc * (-FT(1 / 3) + τ_loc * FT(1 / 8)))
    # Equations below are developed in Clough et al., 1992, doi:10.1029/92JD01419, Eq 13
    return (FT(1) - trans) * lev_source_inc +
           FT(2) * fact * (lay_source - lev_source_inc)
end

"""
    lw_noscat_source_dn(lev_source_dec::FT, lay_source::FT, τ_loc::FT, trans::FT, τ_thresh) where {FT}

Compute LW source function for downward emission at levels using linear-in-tau assumption
See Clough et al., 1992, doi: 10.1029/92JD01419, Eq 13
"""
@inline function lw_noscat_source_dn(
    lev_source_dec::FT,
    lay_source::FT,
    τ_loc::FT,
    trans::FT,
    τ_thresh,
) where {FT}
    fact =
        (τ_loc > τ_thresh) ? ((FT(1) - trans) / τ_loc - trans) :
        τ_loc * (FT(1 / 2) + τ_loc * (-FT(1 / 3) + τ_loc * FT(1 / 8)))
    # Equations below are developed in Clough et al., 1992, doi:10.1029/92JD01419, Eq 13
    return (FT(1) - trans) * lev_source_dec +
           FT(2) * fact * (lay_source - lev_source_dec)
end

"""
    rte_lw_noscat_one_angle!(
        src_lw::SourceLWNoScat,
        bcs_lw::LwBCs,
        op::OneScalar,
        Ds::FT,
        w_μ::FT,
        gcol::Integer,
        flux::FluxLW,
        igpt::Integer,
        ibnd::Integer,
        nlay::Integer,
        nlev::Integer,
    ) where {FT}

Transport for no-scattering longwave problem.
"""
@inline function rte_lw_noscat_one_angle!(
    src_lw::SourceLWNoScat,
    bcs_lw::LwBCs,
    op::OneScalar,
    Ds::FT,
    w_μ::FT,
    gcol::Integer,
    flux::FluxLW,
    igpt::Integer,
    ibnd::Integer,
    nlay::Integer,
    nlev::Integer,
) where {FT}
    # setting references
    (; sfc_source) = src_lw
    (; lay_source, lev_source) = src_lw
    (; sfc_emis, inc_flux) = bcs_lw
    (; flux_up, flux_dn) = flux

    τ = op.τ
    τ_thresh = Numerics.τ_thresh(FT) # see Numerics for the eps^(1/4) derivation

    intensity_to_flux = FT(π) * w_μ

    # Transport is for intensity. The prescribed incident flux is hemispheric;
    # under azimuthal and zenith isotropy it is the same intensity F/π at every
    # quadrature angle, so summing π·wᵢ·I over the angles returns F exactly
    # (the weights sum to one). For a single angle w = 1, so this reduces to
    # the rte-rrtmgp expression F/(π·w).
    intensity_dn_ilevplus1 =
        isnothing(inc_flux) ? FT(0) : inc_flux[gcol, igpt] / FT(π)
    @inbounds flux_dn[gcol, nlev] = intensity_dn_ilevplus1 * intensity_to_flux

    # Top of domain is index nlev
    # Downward propagation
    ilev = nlay
    @inbounds while ilev ≥ one(ilev)
        τ_loc = τ[gcol, ilev] * Ds
        trans = exp(-τ_loc)
        lay_src = lay_source[gcol, ilev]
        intensity_dn_ilev =
            trans * intensity_dn_ilevplus1 + lw_noscat_source_dn(
                lev_source[gcol, ilev],
                lay_src,
                τ_loc,
                trans,
                τ_thresh,
            )
        intensity_dn_ilevplus1 = intensity_dn_ilev
        flux_dn[gcol, ilev] = intensity_dn_ilev * intensity_to_flux
        ilev -= one(ilev)
    end

    # Surface reflection and emission
    @inbounds intensity_up_ilevminus1 =
        intensity_dn_ilevplus1 * (FT(1) - sfc_emis[ibnd, gcol]) +
        sfc_emis[ibnd, gcol] * sfc_source[gcol]
    @inbounds flux_up[gcol, 1] = intensity_up_ilevminus1 * intensity_to_flux

    # Upward propagation
    @inbounds for ilev in oftype(nlev, 2):nlev
        τ_loc = τ[gcol, ilev - one(ilev)] * Ds
        trans = exp(-τ_loc)
        lay_src = lay_source[gcol, ilev - one(ilev)]
        intensity_up_ilev =
            trans * intensity_up_ilevminus1 + lw_noscat_source_up(
                lev_source[gcol, ilev],
                lay_src,
                τ_loc,
                trans,
                τ_thresh,
            )
        intensity_up_ilevminus1 = intensity_up_ilev
        flux_up[gcol, ilev] = intensity_up_ilev * intensity_to_flux
    end
    return nothing
end
