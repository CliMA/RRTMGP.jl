@inline _view_or_nothing(x, gcol) = isnothing(x) ? nothing : view(x, :, gcol)

"""
    compute_optical_props!(
        op::AbstractOpticalProps,
        as::AtmosphericState{FT},
        state_cache::Union{TransposedStateCache, Nothing},
        sf::AbstractSourceLW{FT},
        gcol::Integer,
        igpt::Integer,
        lkp::LookUpLW{FT},
        lkp_cld::Union{LookUpCld,Nothing} = nothing,
        lkp_aero::Union{LookUpAerosolMerra, Nothing} = nothing,
        lkp_precip::Union{LookUpPrecip, Nothing} = nothing,
    ) where {FT<:AbstractFloat}

Compute optical properties for the longwave problem. The layer data and level
temperatures are read through `state_cache` (column-first copies for coalesced
GPU access) when one is provided, and from `as` directly otherwise.
"""
@inline function compute_optical_props!(
    op::OneScalar,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    sf::SourceLWNoScat,
    gcol::Integer,
    igpt::Integer,
    lkp::LookUpLW,
    lkp_cld::Union{LookUpCld, Nothing} = nothing,
    lkp_aero::Union{LookUpAerosolMerra, Nothing} = nothing,
    lkp_precip::Union{LookUpPrecip, Nothing} = nothing,
)
    nlay = AtmosphericStates.get_nlay(as)
    (; vmr) = as
    (; t_planck) = lkp.planck
    (; lay_source, lev_source, sfc_source) = sf
    @inbounds begin
        t_sfc = as.t_sfc[gcol]
        ibnd = lkp.band_data.major_gpt2bnd[igpt] % typeof(igpt)
        totplnk = view(lkp.planck.tot_planck, :, ibnd)
        col_dry_col = AtmosphericStates.col_dry_view(state_cache, as, gcol)
        p_lay_col = AtmosphericStates.p_lay_view(state_cache, as, gcol)
        t_lay_col = AtmosphericStates.t_lay_view(state_cache, as, gcol)
        t_lev_col = AtmosphericStates.t_lev_view(state_cache, as, gcol)
        τ = view(op.τ, gcol, :)

        lev_src_inc_prev = zero(t_sfc)
        lev_src_dec_prev = zero(t_sfc)
        t_lev_dec = t_lev_col[1]

        for glay in one(nlay):nlay
            col_dry, p_lay, t_lay =
                col_dry_col[glay], p_lay_col[glay], t_lay_col[glay]
            # compute gas optics
            τ[glay], _, _, planckfrac = compute_gas_optics(
                lkp,
                vmr,
                col_dry,
                igpt,
                ibnd,
                p_lay,
                t_lay,
                glay,
                gcol,
            )
            # compute longwave source terms
            t_lev_inc = t_lev_col[glay + one(glay)]

            lay_source[gcol, glay] =
                interp1d_equispaced(t_lay, t_planck, totplnk) * planckfrac
            lev_src_inc =
                interp1d_equispaced(t_lev_inc, t_planck, totplnk) * planckfrac
            lev_src_dec =
                interp1d_equispaced(t_lev_dec, t_planck, totplnk) * planckfrac
            if glay == one(glay)
                sfc_source[gcol] =
                    interp1d_equispaced(t_sfc, t_planck, totplnk) * planckfrac
                lev_source[gcol, glay] = lev_src_dec
            else
                lev_source[gcol, glay] = sqrt(lev_src_inc_prev * lev_src_dec)
            end
            lev_src_dec_prev = lev_src_dec
            lev_src_inc_prev = lev_src_inc
            t_lev_dec = t_lev_inc
        end
        lev_source[gcol, nlay + one(nlay)] = lev_src_inc_prev
        # Aerosol before cloud, matching solve_lw_both_skies! and
        # solve_sw_both_skies!, so both all-sky methods return the same
        # fluxes. Combining optical properties is not associative, so the
        # order is observable at roundoff.
        if !isnothing(lkp_aero)
            aod_sw_ext = nothing
            aod_sw_sca = nothing
            iband_550nm = nothing
            aero_mask = view(as.aerosol_state.aero_mask, :, gcol)
            aero_size = view(as.aerosol_state.aero_size, :, :, gcol)
            aero_mass = view(as.aerosol_state.aero_mass, :, :, gcol)
            rel_hum = AtmosphericStates.rel_hum_view(state_cache, as, gcol)

            add_aerosol_optics_1scalar!(
                τ,
                aod_sw_ext,
                aod_sw_sca,
                aero_mask,
                aero_size,
                aero_mass,
                rel_hum,
                lkp_aero,
                ibnd,
                iband_550nm,
            )
        end
        if !isnothing(lkp_cld)
            cloud_state = as.cloud_state
            cld_r_eff_liq = view(cloud_state.cld_r_eff_liq, :, gcol)
            cld_r_eff_ice = view(cloud_state.cld_r_eff_ice, :, gcol)
            cld_path_liq = view(cloud_state.cld_path_liq, :, gcol)
            cld_path_ice = view(cloud_state.cld_path_ice, :, gcol)
            cld_mask = view(cloud_state.mask_lw, :, gcol)

            add_cloud_optics_1scalar!(
                τ,
                cld_mask,
                cld_r_eff_liq,
                cld_r_eff_ice,
                cld_path_liq,
                cld_path_ice,
                cloud_state.ice_rgh,
                lkp_cld,
                ibnd;
                lkp_precip,
                cld_r_eff_sno = _view_or_nothing(
                    cloud_state.cld_r_eff_sno,
                    gcol,
                ),
                cld_path_sno = _view_or_nothing(cloud_state.cld_path_sno, gcol),
            )
        end
    end
    return nothing
end

@inline function compute_optical_props!(
    op::TwoStream,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    sf::SourceLW2Str,
    gcol::Integer,
    igpt::Integer,
    lkp::LookUpLW,
    lkp_cld::Union{LookUpCld, Nothing} = nothing,
    lkp_aero::Union{LookUpAerosolMerra, Nothing} = nothing,
    lkp_precip::Union{LookUpPrecip, Nothing} = nothing,
    wcol::Integer = gcol,
)
    nlay = AtmosphericStates.get_nlay(as)
    (; vmr) = as
    (; t_planck) = lkp.planck
    (; lev_source, sfc_source) = sf
    @inbounds begin
        t_sfc = as.t_sfc[gcol]
        ibnd = lkp.band_data.major_gpt2bnd[igpt] % typeof(igpt)
        totplnk = view(lkp.planck.tot_planck, :, ibnd)
        col_dry_col = AtmosphericStates.col_dry_view(state_cache, as, gcol)
        p_lay_col = AtmosphericStates.p_lay_view(state_cache, as, gcol)
        t_lay_col = AtmosphericStates.t_lay_view(state_cache, as, gcol)
        t_lev_col = AtmosphericStates.t_lev_view(state_cache, as, gcol)
        τ = view(op.τ, wcol, :)
        ssa = view(op.ssa, wcol, :)
        g = view(op.g, wcol, :)
    end

    lev_src_inc_prev = zero(t_sfc)
    lev_src_dec_prev = zero(t_sfc)

    @inbounds begin
        t_lev_dec = t_lev_col[1]
        for glay in one(nlay):nlay
            col_dry, p_lay, t_lay =
                col_dry_col[glay], p_lay_col[glay], t_lay_col[glay]
            # compute gas optics
            τ[glay], ssa[glay], g[glay], planckfrac = compute_gas_optics(
                lkp,
                vmr,
                col_dry,
                igpt,
                ibnd,
                p_lay,
                t_lay,
                glay,
                gcol,
            )
            # compute longwave source terms
            t_lev_inc = t_lev_col[glay + one(glay)]

            lev_src_inc =
                interp1d_equispaced(t_lev_inc, t_planck, totplnk) * planckfrac
            lev_src_dec =
                interp1d_equispaced(t_lev_dec, t_planck, totplnk) * planckfrac
            if glay == one(glay)
                sfc_source[wcol] =
                    interp1d_equispaced(t_sfc, t_planck, totplnk) * planckfrac
                lev_source[wcol, glay] = lev_src_dec
            else
                lev_source[wcol, glay] = sqrt(lev_src_inc_prev * lev_src_dec)
            end
            lev_src_dec_prev = lev_src_dec
            lev_src_inc_prev = lev_src_inc
            t_lev_dec = t_lev_inc
        end
        lev_source[wcol, nlay + one(nlay)] = lev_src_inc_prev
    end
    # Aerosol before cloud, matching solve_lw_both_skies! and
    # solve_sw_both_skies!, so both all-sky methods return the same
    # fluxes. Combining optical properties is not associative, so the
    # order is observable at roundoff.
    if !isnothing(lkp_aero)
        aod_sw_ext = nothing
        aod_sw_sca = nothing
        iband_550nm = nothing
        aero_mask = view(as.aerosol_state.aero_mask, :, gcol)
        aero_size = view(as.aerosol_state.aero_size, :, :, gcol)
        aero_mass = view(as.aerosol_state.aero_mass, :, :, gcol)
        rel_hum = AtmosphericStates.rel_hum_view(state_cache, as, gcol)

        add_aerosol_optics_2stream!(
            τ,
            ssa,
            g,
            aod_sw_ext,
            aod_sw_sca,
            aero_mask,
            aero_size,
            aero_mass,
            rel_hum,
            lkp_aero,
            ibnd,
            iband_550nm,
        )
    end
    if !isnothing(lkp_cld) # clouds need TwoStream optics
        # The narrow method, indexed by the column alone, because the mask store
        # it reads is the one sized for `gcol` and a wide `wcol` beside it would
        # read that mask past its end. The grouped optics kernel passes no cloud
        # lookup; the grouped sweeps add the increment with the wide mask.
        add_cloud_optics_lw!(op, as, gcol, lkp_cld, ibnd, lkp_precip)
    end
    return nothing
end

"""
    compute_optical_props!(
        op::AbstractOpticalProps,
        as::AtmosphericState,
        state_cache::Union{TransposedStateCache, Nothing},
        gcol::Integer,
        igpt::Integer,
        lkp::LookUpSW,
        lkp_cld::Union{LookUpCld, Nothing} = nothing,
        lkp_aero::Union{LookUpAerosolMerra, Nothing} = nothing,
        lkp_precip::Union{LookUpPrecip, Nothing} = nothing,
    )

Compute optical properties for the shortwave problem. The layer data are read
through `state_cache` (column-first copies for coalesced GPU access) when one
is provided, and from `as` directly otherwise.
"""
@inline function compute_optical_props!(
    op::OneScalar,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    gcol::Integer,
    igpt::Integer,
    lkp::LookUpSW,
    ::Nothing,
)
    nlay = AtmosphericStates.get_nlay(as)
    (; vmr) = as
    @inbounds begin
        ibnd = lkp.band_data.major_gpt2bnd[igpt] % typeof(igpt)
        t_sfc = as.t_sfc[gcol]
        col_dry_col = AtmosphericStates.col_dry_view(state_cache, as, gcol)
        p_lay_col = AtmosphericStates.p_lay_view(state_cache, as, gcol)
        t_lay_col = AtmosphericStates.t_lay_view(state_cache, as, gcol)
        τ = view(op.τ, gcol, :)
    end
    @inbounds for glay in one(nlay):nlay
        col_dry, p_lay, t_lay =
            col_dry_col[glay], p_lay_col[glay], t_lay_col[glay]
        # compute gas optics
        τ[glay], _, _ = compute_gas_optics(
            lkp,
            vmr,
            col_dry,
            igpt,
            ibnd,
            p_lay,
            t_lay,
            glay,
            gcol,
        )
    end
    return nothing
end

@inline function compute_optical_props!(
    op::TwoStream,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    gcol::Integer,
    igpt::Integer,
    lkp::LookUpSW,
    lkp_cld::Union{LookUpCld, Nothing} = nothing,
    lkp_aero::Union{LookUpAerosolMerra, Nothing} = nothing,
    lkp_precip::Union{LookUpPrecip, Nothing} = nothing,
    wcol::Integer = gcol,
    collect_aod::Bool = true,
)
    nlay = AtmosphericStates.get_nlay(as)
    (; vmr) = as
    @inbounds begin
        ibnd = lkp.band_data.major_gpt2bnd[igpt] % typeof(igpt)
        t_sfc = as.t_sfc[gcol]
        col_dry_col = AtmosphericStates.col_dry_view(state_cache, as, gcol)
        p_lay_col = AtmosphericStates.p_lay_view(state_cache, as, gcol)
        t_lay_col = AtmosphericStates.t_lay_view(state_cache, as, gcol)
        τ = view(op.τ, wcol, :)
        ssa = view(op.ssa, wcol, :)
        g = view(op.g, wcol, :)
    end
    @inbounds for glay in one(nlay):nlay
        col_dry, p_lay, t_lay =
            col_dry_col[glay], p_lay_col[glay], t_lay_col[glay]
        # compute gas optics
        τ[glay], ssa[glay], g[glay] = compute_gas_optics(
            lkp,
            vmr,
            col_dry,
            igpt,
            ibnd,
            p_lay,
            t_lay,
            glay,
            gcol,
        )
    end
    # Aerosol before cloud, matching solve_lw_both_skies! and
    # solve_sw_both_skies!, so both all-sky methods return the same
    # fluxes. Combining optical properties is not associative, so the
    # order is observable at roundoff.
    if !isnothing(lkp_aero)
        iband_550nm = lkp_aero.iband_550nm % typeof(ibnd)
        # Zeroed and re-accumulated per g-point, so it is a read-modify-write
        # on one per-column address: concurrent groups would interleave their
        # partial sums. `collect_aod` nominates a single writer.
        aod_sw_ext =
            collect_aod ? view(as.aerosol_state.aod_sw_ext, gcol) : nothing
        aod_sw_sca =
            collect_aod ? view(as.aerosol_state.aod_sw_sca, gcol) : nothing
        aero_mask = view(as.aerosol_state.aero_mask, :, gcol)
        aero_size = view(as.aerosol_state.aero_size, :, :, gcol)
        aero_mass = view(as.aerosol_state.aero_mass, :, :, gcol)
        rel_hum = AtmosphericStates.rel_hum_view(state_cache, as, gcol)

        add_aerosol_optics_2stream!(
            τ,
            ssa,
            g,
            aod_sw_ext,
            aod_sw_sca,
            aero_mask,
            aero_size,
            aero_mass,
            rel_hum,
            lkp_aero,
            ibnd,
            iband_550nm,
            delta_scaling = true,
        )
    end
    if !isnothing(lkp_cld) # clouds need TwoStream optics
        # The narrow method, indexed by the column alone, because the mask store
        # it reads is the one sized for `gcol` and a wide `wcol` beside it would
        # read that mask past its end. The grouped optics kernel passes no cloud
        # lookup; the grouped sweeps add the increment with the wide mask.
        add_cloud_optics_sw!(op, as, gcol, lkp_cld, ibnd, lkp_precip)
    end
    return nothing
end

"""
    add_cloud_optics_lw!(op, as, gcol, lkp_cld, ibnd, lkp_precip = nothing)

Add the longwave cloud and snow increment to optical properties that already
hold the gas and aerosol contributions for column `gcol`.

The only implementation of the longwave cloud increment: `compute_optical_props!`
calls it too, rather than keeping a copy. That matters because a fused
all-sky/clear-sky solve applies the increment separately -- shared optics once,
sweep for the clear sky, add clouds, sweep again -- and two copies of this block
could drift apart without anything noticing.
"""
@inline function add_cloud_optics_lw!(
    op::TwoStream,
    as::AtmosphericState,
    gcol::Integer,
    lkp_cld::LookUpCld,
    ibnd::Integer,
    lkp_precip::Union{LookUpPrecip, Nothing} = nothing,
)
    # The narrow column space: `op` is indexed by the column itself, and the
    # mask store is the one sized for it.
    return add_cloud_optics_lw!(
        op,
        as,
        gcol,
        lkp_cld,
        ibnd,
        lkp_precip,
        gcol,
        as.cloud_state.mask_lw,
    )
end

# Solving over wide columns writes `op` at `wcol`, which only means anything
# beside a mask store sized the same way (`LWGptGroups.mask`). Both are
# positional and neither has a default, so a caller holding only the narrow mask
# takes the method above instead of pairing it with a wide index.
@inline function add_cloud_optics_lw!(
    op::TwoStream,
    as::AtmosphericState,
    gcol::Integer,
    lkp_cld::LookUpCld,
    ibnd::Integer,
    lkp_precip::Union{LookUpPrecip, Nothing},
    wcol::Integer,
    mask_store,
)
    cloud_state = as.cloud_state
    @inbounds begin
        add_cloud_optics_2stream!(
            view(op.τ, wcol, :),
            view(op.ssa, wcol, :),
            view(op.g, wcol, :),
            view(mask_store, :, wcol),
            view(cloud_state.cld_r_eff_liq, :, gcol),
            view(cloud_state.cld_r_eff_ice, :, gcol),
            view(cloud_state.cld_path_liq, :, gcol),
            view(cloud_state.cld_path_ice, :, gcol),
            cloud_state.ice_rgh,
            lkp_cld,
            ibnd;
            lkp_precip,
            cld_r_eff_sno = _view_or_nothing(cloud_state.cld_r_eff_sno, gcol),
            cld_path_sno = _view_or_nothing(cloud_state.cld_path_sno, gcol),
            delta_scaling = false,
        )
    end
    return nothing
end

"""
    add_cloud_optics_sw!(op, as, gcol, lkp_cld, ibnd, lkp_precip = nothing)

Shortwave counterpart of [`add_cloud_optics_lw!`](@ref), and likewise the only
implementation. Note `delta_scaling`, which the shortwave cloud increment applies
and the longwave one does not.
"""
@inline function add_cloud_optics_sw!(
    op::TwoStream,
    as::AtmosphericState,
    gcol::Integer,
    lkp_cld::LookUpCld,
    ibnd::Integer,
    lkp_precip::Union{LookUpPrecip, Nothing} = nothing,
)
    # The narrow column space: `op` is indexed by the column itself, and the
    # mask store is the one sized for it.
    return add_cloud_optics_sw!(
        op,
        as,
        gcol,
        lkp_cld,
        ibnd,
        lkp_precip,
        gcol,
        as.cloud_state.mask_sw,
    )
end

# Solving over wide columns writes `op` at `wcol`, which only means anything
# beside a mask store sized the same way (`SWGptGroups.mask`). Both are
# positional and neither has a default, so a caller holding only the narrow mask
# takes the method above instead of pairing it with a wide index.
@inline function add_cloud_optics_sw!(
    op::TwoStream,
    as::AtmosphericState,
    gcol::Integer,
    lkp_cld::LookUpCld,
    ibnd::Integer,
    lkp_precip::Union{LookUpPrecip, Nothing},
    wcol::Integer,
    mask_store,
)
    cloud_state = as.cloud_state
    @inbounds begin
        add_cloud_optics_2stream!(
            view(op.τ, wcol, :),
            view(op.ssa, wcol, :),
            view(op.g, wcol, :),
            view(mask_store, :, wcol),
            view(cloud_state.cld_r_eff_liq, :, gcol),
            view(cloud_state.cld_r_eff_ice, :, gcol),
            view(cloud_state.cld_path_liq, :, gcol),
            view(cloud_state.cld_path_ice, :, gcol),
            cloud_state.ice_rgh,
            lkp_cld,
            ibnd;
            lkp_precip,
            cld_r_eff_sno = _view_or_nothing(cloud_state.cld_r_eff_sno, gcol),
            cld_path_sno = _view_or_nothing(cloud_state.cld_path_sno, gcol),
            delta_scaling = true,
        )
    end
    return nothing
end
