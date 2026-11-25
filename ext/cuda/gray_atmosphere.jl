
function update_profile_lw!(
    device::ClimaComms.CUDADevice,
    sbc,
    t_lay,
    t_lev,
    flux_dn,
    flux_net,
    hr_lay,
    flux_grad,
    T_ex_lev,
    Δt,
    nlay,
    nlev,
    ncol,
)
    tx, bx = _configure_threadblock(ncol)
    @cuda always_inline = true threads = (tx) blocks = (bx) _update_profile_lw_kernel!(
        int32_arrays((
            sbc,
            Int32(ncol),
            t_lay,
            t_lev,
            hr_lay,
            flux_dn,
            flux_net,
            flux_grad,
            T_ex_lev,
            Δt,
            Int32(nlay),
            Int32(nlev),
        ))...,
    )
end

function _update_profile_lw_kernel!(sbc, ncol, args...)
    gcol = threadIdx().x + (blockIdx().x - 1i32) * blockDim().x # global id
    if gcol ≤ ncol
        update_profile_lw_kernel!(sbc, args..., gcol)
    end
    return nothing
end

function compute_gray_heating_rate!(
    device::ClimaComms.CUDADevice,
    hr_lay,
    p_lev,
    ncol,
    nlay,
    flux_net,
    cp_d_,
    grav_,
)
    args = (hr_lay, flux_net, p_lev, grav_, cp_d_, Int32(nlay))
    tx, bx = _configure_threadblock(ncol)
    @cuda always_inline = true threads = (tx) blocks = (bx) compute_gray_heating_rate_CUDA!(
        int32_arrays((Int32(ncol), args...))...,
    )
    return nothing
end

function compute_gray_heating_rate_CUDA!(ncol, args...)
    gcol = threadIdx().x + (blockIdx().x - 1i32) * blockDim().x # global id
    if gcol ≤ ncol
        compute_gray_heating_rate_kernel!(args..., gcol)
    end
    return nothing
end
