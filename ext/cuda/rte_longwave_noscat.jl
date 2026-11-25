function rte_lw_noscat_solve!(
    device::ClimaComms.CUDADevice,
    flux_lw::FluxLW,
    src_lw::SourceLWNoScat,
    bcs_lw::LwBCs,
    op::OneScalar,
    angle_disc::AngularDiscretization,
    as::GrayAtmosphericState,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    tx, bx = _configure_threadblock(ncol)
    args =
        (flux_lw, src_lw, bcs_lw, op, angle_disc, Int32(nlay), Int32(ncol), as)
    @cuda always_inline = true threads = (tx) blocks = (bx) rte_lw_noscat_solve_CUDA!(
        int32_arrays(args)...,
    )
    return nothing
end

function rte_lw_noscat_solve_CUDA!(
    flux_lw::FluxLW,
    src_lw::SourceLWNoScat,
    bcs_lw::LwBCs,
    op::OneScalar,
    angle_disc::AngularDiscretization,
    nlay,
    ncol,
    as::GrayAtmosphericState,
)
    gcol = threadIdx().x + (blockIdx().x - 1i32) * blockDim().x # global id
    nlev = nlay + 1i32
    igpt, ibnd = 1i32, 1i32
    Ds = angle_disc.gauss_Ds[1]
    w_μ = angle_disc.gauss_wts[1]
    if gcol ≤ ncol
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
    return nothing
end

function rte_lw_noscat_solve!(
    device::ClimaComms.CUDADevice,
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
    tx, bx = _configure_threadblock(ncol)
    args = (
        flux,
        flux_lw,
        src_lw,
        bcs_lw,
        op,
        angle_disc,
        Int32(nlay),
        Int32(ncol),
        as,
        state_cache,
        lookup_lw,
        lookup_lw_cld,
        lookup_lw_aero,
        lookup_lw_precip,
    )
    @cuda always_inline = true threads = (tx) blocks = (bx) rte_lw_noscat_solve_CUDA!(
        int32_arrays(args)...,
    )
    return nothing
end

function rte_lw_noscat_solve_CUDA!(
    flux::FluxLW,
    flux_lw::FluxLW,
    src_lw::SourceLWNoScat,
    bcs_lw::LwBCs,
    op::OneScalar,
    angle_disc::AngularDiscretization,
    nlay,
    ncol,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    lookup_lw::LookUpLW,
    lookup_lw_cld::Union{LookUpCld, Nothing},
    lookup_lw_aero::Union{LookUpAerosolMerra, Nothing},
    lookup_lw_precip::Union{LookUpPrecip, Nothing} = nothing,
)
    gcol = threadIdx().x + (blockIdx().x - 1i32) * blockDim().x # global id
    nlev = nlay + 1i32
    (; major_gpt2bnd) = lookup_lw.band_data
    n_gpt = length(major_gpt2bnd) % Int32
    if gcol ≤ ncol
        (; cloud_state, aerosol_state) = as
        FT = eltype(flux_lw.flux_up)
        _compute_aero_mask!(aerosol_state, gcol)
        n_cloudy_gpts = 0i32  # thread-local counter for LW cloud cover
        @inbounds for igpt in 1i32:n_gpt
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
                major_gpt2bnd[igpt] % Int32,
                nlay,
                nlev,
            )
            n_cloudy_gpts += Int32(cloudy)
        end
        @inbounds begin
            compute_net_flux!(flux_lw, gcol, nlev)
            # write out LW cloud cover
            if cloud_state isa CloudState &&
               !isnothing(cloud_state.cld_cover_lw)
                cloud_state.cld_cover_lw[gcol] = FT(n_cloudy_gpts) / n_gpt
            end
        end
    end
    return nothing
end
