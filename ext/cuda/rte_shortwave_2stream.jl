function rte_sw_2stream_solve!(
    device::ClimaComms.CUDADevice,
    flux_sw::FluxSW,
    op::TwoStream,
    bcs_sw::SwBCs,
    src_sw::SourceSW2Str,
    as::GrayAtmosphericState,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    tx, bx = _configure_threadblock(ncol)
    args = (flux_sw, op, bcs_sw, src_sw, Int32(nlay), Int32(ncol), as)
    @cuda always_inline = true threads = (tx) blocks = (bx) rte_sw_2stream_solve_CUDA!(
        int32_arrays(args)...,
    )
    return nothing
end

function rte_sw_2stream_solve_CUDA!(
    flux_sw::FluxSW,
    op::TwoStream,
    bcs_sw::SwBCs,
    src_sw::SourceSW2Str,
    nlay,
    ncol,
    as::GrayAtmosphericState,
)
    gcol = threadIdx().x + (blockIdx().x - 1i32) * blockDim().x # global id
    nlev = nlay + 1i32
    n_gpt, igpt, ibnd = 1i32, 1i32, 1i32
    FT = eltype(bcs_sw.cos_zenith)
    solar_frac = FT(1)
    if gcol ≤ ncol
        μ₀ = bcs_sw.cos_zenith[gcol]
        @inbounds begin
            compute_optical_props!(op, as, gcol)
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
        end
        if μ₀ ≤ 0 # zero out columns with zenith angle ≥ π/2
            set_flux_to_zero!(flux_sw, gcol, nlev)
        end
    end
    return nothing
end

function rte_sw_2stream_solve!(
    device::ClimaComms.CUDADevice,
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
    sfc_sw_two_band = nothing,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    set_band_flux_to_zero!(band_flux)
    tx, bx = _configure_threadblock(ncol)
    args = (
        flux,
        flux_sw,
        band_flux,
        op,
        bcs_sw,
        src_sw,
        Int32(nlay),
        Int32(ncol),
        as,
        state_cache,
        lookup_sw,
        lookup_sw_cld,
        lookup_sw_aero,
        lookup_sw_precip,
        sfc_sw_two_band,
    )
    @cuda always_inline = true threads = (tx) blocks = (bx) rte_sw_2stream_solve_CUDA!(
        int32_arrays(args)...,
    )
    return nothing
end

function rte_sw_2stream_solve_CUDA!(
    flux::FluxSW,
    flux_sw::FluxSW,
    band_flux,
    op::TwoStream,
    bcs_sw::SwBCs,
    src_sw::SourceSW2Str,
    nlay,
    ncol,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    lookup_sw::LookUpSW,
    lookup_sw_cld::Union{LookUpCld, Nothing} = nothing,
    lookup_sw_aero::Union{LookUpAerosolMerra, Nothing} = nothing,
    lookup_sw_precip::Union{LookUpPrecip, Nothing} = nothing,
    sfc_sw_two_band = nothing,
)
    gcol = threadIdx().x + (blockIdx().x - 1i32) * blockDim().x # global id
    nlev = nlay + 1i32
    n_gpt = length(lookup_sw.band_data.major_gpt2bnd) % Int32
    if gcol ≤ ncol
        FT = eltype(flux_sw.flux_up)
        (; cloud_state, aerosol_state) = as
        μ₀ = @inbounds bcs_sw.cos_zenith[gcol]
        n_cloudy_gpts = 0i32  # thread-local counter for cloud cover
        @inbounds begin
            _compute_aero_mask!(aerosol_state, gcol)
            for igpt in 1i32:n_gpt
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
                    μ₀,
                    lookup_sw.band_data.major_gpt2bnd[igpt] % Int32,
                    n_gpt,
                    nlev,
                    sfc_sw_two_band,
                )
                n_cloudy_gpts += Int32(cloudy)
            end
            if μ₀ ≤ 0 # zero out columns with zenith angle ≥ π/2
                set_flux_to_zero!(flux_sw, gcol, nlev)
                set_sfc_two_band_to_zero!(sfc_sw_two_band, gcol)
            else
                compute_net_flux!(flux_sw, gcol, nlev)

            end
            # write out SW cloud cover
            if cloud_state isa CloudState &&
               !isnothing(cloud_state.cld_cover_sw)
                cloud_state.cld_cover_sw[gcol] = FT(n_cloudy_gpts) / n_gpt
            end
        end
    end
    return nothing
end

"""
    rte_sw_2stream_solve_both_skies!(device::CUDADevice, ...)

Host side of the fused shortwave solve: one thread per column, launching
`rte_sw_2stream_solve_both_skies_CUDA!`. Spectral only -- the identically
named gray methods above take a `GrayAtmosphericState` and have no clouds.
"""
function rte_sw_2stream_solve_both_skies!(
    device::ClimaComms.CUDADevice,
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
    sfc_sw_two_band = nothing,
)
    nlay, ncol = AtmosphericStates.get_dims(as)
    tx, bx = _configure_threadblock(ncol)
    set_band_flux_to_zero!(band_flux)
    # Per-band fluxes accumulate per g-point, so only the serial loop keeps them.
    if !isnothing(gpt_groups) && isnothing(band_flux)
        return _solve_both_skies_grouped!(
            gpt_groups,
            flux_sw,
            flux_sw_clear,
            bcs_sw,
            as,
            state_cache,
            lookup_sw,
            lookup_sw_cld,
            lookup_sw_aero,
            lookup_sw_precip,
            sfc_sw_two_band,
        )
    end
    args = (
        flux,
        flux_sw,
        flux_sw_clear,
        band_flux,
        op,
        bcs_sw,
        src_sw,
        Int32(nlay),
        Int32(ncol),
        as,
        state_cache,
        lookup_sw,
        lookup_sw_cld,
        lookup_sw_aero,
        lookup_sw_precip,
        sfc_sw_two_band,
    )
    @cuda always_inline = true threads = (tx) blocks = (bx) rte_sw_2stream_solve_both_skies_CUDA!(
        int32_arrays(args)...,
    )
    return nothing
end

"""
    rte_sw_2stream_solve_both_skies_CUDA!(...)

The fused shortwave kernel: one thread per column, looping g-points. Per g-point
it computes the optics once, sweeps and accumulates the clear sky, then adds the
cloud increment to the same optics and sweeps again. Per-column body is
`sw_2stream_gpt_col_both_skies!` in `src/rte/shortwave_2stream.jl`, shared with the
CPU driver, which duplicates the cloud-cover tally, net-flux finalize and
night-column zeroing (change both).
"""
function rte_sw_2stream_solve_both_skies_CUDA!(
    flux::FluxSW,
    flux_sw::FluxSW,
    flux_sw_clear::FluxSW,
    band_flux,
    op::TwoStream,
    bcs_sw::SwBCs,
    src_sw::SourceSW2Str,
    nlay,
    ncol,
    as::AtmosphericState,
    state_cache::Union{TransposedStateCache, Nothing},
    lookup_sw::LookUpSW,
    lookup_sw_cld::Union{LookUpCld, Nothing},
    lookup_sw_aero::Union{LookUpAerosolMerra, Nothing},
    lookup_sw_precip::Union{LookUpPrecip, Nothing} = nothing,
    sfc_sw_two_band = nothing,
)
    gcol = threadIdx().x + (blockIdx().x - 1i32) * blockDim().x # global id
    nlev = nlay + 1i32
    n_gpt = length(lookup_sw.band_data.major_gpt2bnd) % Int32
    if gcol ≤ ncol
        FT = eltype(flux_sw.flux_up)
        (; cloud_state, aerosol_state) = as
        μ₀ = @inbounds bcs_sw.cos_zenith[gcol]
        n_cloudy_gpts = 0i32  # thread-local counter for cloud cover
        @inbounds begin
            _compute_aero_mask!(aerosol_state, gcol)
            for igpt in 1i32:n_gpt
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
                    μ₀,
                    lookup_sw.band_data.major_gpt2bnd[igpt] % Int32,
                    n_gpt,
                    nlev,
                    sfc_sw_two_band,
                )
                n_cloudy_gpts += Int32(cloudy)
            end
            # Night columns never swept, so zero both skies rather than leaving
            # whatever the accumulators last held
            if μ₀ ≤ 0
                set_flux_to_zero!(flux_sw, gcol, nlev)
                set_flux_to_zero!(flux_sw_clear, gcol, nlev)
                set_sfc_two_band_to_zero!(sfc_sw_two_band, gcol)
            else
                compute_net_flux!(flux_sw, gcol, nlev)
                compute_net_flux!(flux_sw_clear, gcol, nlev)
            end
            if cloud_state isa CloudState &&
               !isnothing(cloud_state.cld_cover_sw)
                cloud_state.cld_cover_sw[gcol] = FT(n_cloudy_gpts) / n_gpt
            end
        end
    end
    return nothing
end
