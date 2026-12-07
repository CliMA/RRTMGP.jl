#####
##### The call a coupled model actually makes, at the shape it makes it.
#####
##### The other high-resolution benchmarks here time `solve_lw!` and `solve_sw!`
##### directly, on a column count that already fills the device. ClimaAtmos does
##### not call them that way: it builds one `RRTMGPSolver` and drives it through
##### the Layer-2 API, and the solver's own keyword defaults are reached only
##### through that constructor, so a benchmark that bypasses it cannot see them.
##### This times the sequence ClimaAtmos's `solve_fluxes!` runs, on a solver
##### built with the grid and flags of ClimaAtmos's AMIP benchmark configuration.
#####

# `_resample_benchmark_as`, the lookup readers and the state setup, with the
# `using` block they need. The sweep loops in these files are guarded behind
# `PROGRAM_FILE == @__FILE__`, so including one only defines functions.
if !@isdefined(_resample_benchmark_as)
    include(
        joinpath(@__DIR__, "all_sky_with_aerosols_highres_gpu_benchmark.jl"),
    )
end

# The AMIP benchmark grid: `h_elem: 16` on a cubed sphere at fourth order, which
# is 16^2 elements over 6 panels at 4^2 quadrature points, and `z_elem: 79`.
amip_ncol(; helems = 16, nq = 4) = Int(helems * helems * 6 * nq * nq)
const amip_domain_nlay = 79

# ClimaParams' `planet_radius`, which ClimaAtmos reads off the sphere.
const amip_planet_radius = 6.371e6

# ClimaAtmos's `cloud_optical_depth_factor` for an overcast grid-mean cloud:
# relative variance (1 + 0.072)(1 + 0.25) - 1 = 0.34 (the truncated-Gaussian
# value at cf -> 1 and the default `cloud_condensate_relative_variance_floor`),
# so ν = 1 / 0.34 and χ = exp(ψ(ν) - ln ν) ≈ 0.836.
const amip_sw_cloud_optical_depth_factor = 0.84

"""
    amip_heights(as, domain_nlay, param_set)

Return host `(center_z, face_z)` [m] for the first column of `as`, integrated
hypsometrically from its layer pressures and temperatures with the surface at
zero. Layers duplicated by upsampling are spread by one meter, so the heights
increase strictly and `BestFit` never divides by a zero thickness.
"""
function amip_heights(as, domain_nlay, param_set)
    layerdata = Array(as.layerdata) # (col_dry, p_lay, t_lay, rel_hum)
    p_lay = Float64.(layerdata[2, :, 1])
    t_lay = Float64.(layerdata[3, :, 1])
    p_sfc = Float64(Array(as.p_lev)[1, 1])
    H = Float64(
        RRTMGP.Parameters.R_d(param_set) / RRTMGP.Parameters.grav(param_set),
    )
    z_lay = zeros(domain_nlay)
    z_lay[1] = max(H * t_lay[1] * log(p_sfc / p_lay[1]), 1.0)
    for k in 2:domain_nlay
        T̄ = (t_lay[k - 1] + t_lay[k]) / 2
        z_lay[k] = z_lay[k - 1] + max(H * T̄ * log(p_lay[k - 1] / p_lay[k]), 1.0)
    end
    z_lev = zeros(domain_nlay + 1)
    z_lev[2:domain_nlay] .= (z_lay[1:(end - 1)] .+ z_lay[2:end]) ./ 2
    z_lev[end] = 2 * z_lay[end] - z_lev[end - 1]
    return z_lay, z_lev
end

"""
    amip_solve_fluxes!(solver, key, χ)

Run the sequence ClimaAtmos's `solve_fluxes!` runs when the shortwave sees
inhomogeneity-scaled clouds: prepare the atmosphere, solve the longwave, scale
the in-cloud water paths by `χ` in place, solve the shortwave with the same
McICA key, and combine the net fluxes.
"""
function amip_solve_fluxes!(solver, key, χ)
    RRTMGP.check_values[] && RRTMGP.validate_inputs(solver)
    RRTMGP.prepare_atmosphere!(solver)
    RRTMGP.update_lw_fluxes!(solver, key)
    lwp = RRTMGP.cloud_liquid_water_path(solver)
    iwp = RRTMGP.cloud_ice_water_path(solver)
    lwp .*= χ
    iwp .*= χ
    RRTMGP.update_sw_fluxes!(solver)
    RRTMGP.update_net_fluxes!(solver)
    return nothing
end

# The χ scaling mutates the solver's paths, so each sample starts from these.
function restore_cloud_paths!(solver, lwp0, iwp0)
    RRTMGP.cloud_liquid_water_path(solver) .= lwp0
    RRTMGP.cloud_ice_water_path(solver) .= iwp0
    return nothing
end

"""
    benchmark_amip_solver(context, FT; ncol, domain_nlay, cldfrac)

Time one `amip_solve_fluxes!` on an `RRTMGPSolver` built the way ClimaAtmos
builds it for AMIP, returning the `BenchmarkTools` trial.

These match ClimaAtmos: `rad: "allskywithclear"` is
`AllSkyRadiationWithClearSkyDiagnostics` with `aerosol_radiation: true`,
two-stream optics in both bands, the isothermal layer that makes `z_elem: 79`
into 80 layers, `BestFit` level interpolation from `center_z`/`face_z`, the
deep-atmosphere inverse scaling, and the split solve that
`cloud_inhomogeneity_in_sw_radiation: true` (the default) selects under
`cloud_model: quadrature`. Half the columns are dark, as at any instant on a
sphere, so the shortwave skips them.

What differs from AMIP:
  - The state is the all-sky-with-aerosols test profile, resampled to 80 layers
    and repeated across columns, so it is this grid's shape and not its weather.
    Upsampling duplicates some layers, and the heights are hypsometric from that
    profile rather than ClimaAtmos's stretched 60 km grid over topography.
  - Clouds are synthetic: cloud fraction one between 100 and 900 hPa in two
    thirds of the columns, so every cloudy layer is cloudy at every g-point.
    The McICA draws are still computed but the mask does not depend on them.
  - χ is one constant (`amip_sw_cloud_optical_depth_factor`) rather than a
    per-cell field from the cloud closure; only its cost matters here.
  - Night is one contiguous block of columns, with a single day/night boundary.
  - Restoring the unscaled paths between samples is not timed; ClimaAtmos
    rewrites them every call in `update_cloud_properties!`, outside RRTMGP.
"""
function benchmark_amip_solver(
    context,
    ::Type{FT};
    ncol = amip_ncol(),
    domain_nlay = amip_domain_nlay,
    cldfrac = FT(1),
) where {FT <: AbstractFloat}
    overrides =
        (; grav = 9.80665, molmass_dryair = 0.028964, molmass_water = 0.018016)
    param_set = RRTMGPParameters(FT, overrides)
    device = ClimaComms.device(context)
    DA = ClimaComms.array_type(device)

    radiation_method = RRTMGP.AllSkyRadiationWithClearSkyDiagnostics(
        true, # aerosol_radiation
        true, # reset_rng_seed
    )
    grid_params = RRTMGPGridParams(
        FT;
        context,
        domain_nlay,
        ncol,
        isothermal_boundary_layer = true,
    )
    # The public loader, which is how a coupled model gets its tables. It also
    # carries the name-to-index maps the state setup below asks for, so the
    # eight lookup files are read once and by one call.
    lookups = RRTMGP.lookup_tables(grid_params, radiation_method)

    ds_in = Dataset(get_input_filename(:gas_clouds_aerosols, :lw), "r")
    as, sfc_emis, sfc_alb_direct, sfc_alb_diffuse, cos_zenith, toa_flux, _ =
        setup_allsky_with_aerosols_as(
            context,
            ds_in,
            lookups.idx_gases_lw,
            lookups.idx_aerosol_lw,
            lookups.idx_aerosize_lw,
            lookups.lookup_lw,
            lookups.lookup_sw,
            lookups.lookup_lw_cld,
            lookups.lookup_sw_cld,
            cldfrac,
            ncol,
            FT,
            param_set,
        )
    close(ds_in)
    as = _resample_benchmark_as(context, as, grid_params.nlay, FT)

    # Dark half, contiguous: neighboring columns share a warp in the shortwave
    # kernel, and ClimaAtmos orders columns by element.
    @views cos_zenith[1:(ncol ÷ 2)] .= FT(0)

    # Only the physical rows are seeded, as in ClimaAtmos; the constructor
    # fills the isothermal layer's row from the one below.
    z_lay, z_lev = amip_heights(as, domain_nlay, param_set)
    center_z = DA{FT}(undef, grid_params.nlay, ncol)
    face_z = DA{FT}(undef, grid_params.nlay + 1, ncol)
    deep_atmosphere_inverse_scaling = similar(face_z)
    @views center_z[1:domain_nlay, :] .= DA{FT}(z_lay)
    @views face_z[1:(domain_nlay + 1), :] .= DA{FT}(z_lev)
    R = FT(amip_planet_radius)
    @views deep_atmosphere_inverse_scaling[1:(domain_nlay + 1), :] .=
        inv.(((face_z[1:(domain_nlay + 1), :] .+ R) ./ R) .^ 2)

    inc_flux = nothing
    inc_flux_diffuse = nothing
    bcs_lw = BCs.LwBCs(sfc_emis, inc_flux)
    bcs_sw = BCs.SwBCs(
        cos_zenith,
        toa_flux,
        sfc_alb_direct,
        inc_flux_diffuse,
        sfc_alb_diffuse,
    )
    solver = RRTMGP.RRTMGPSolver(
        grid_params,
        radiation_method,
        param_set,
        bcs_lw,
        bcs_sw,
        as;
        op_lw = Optics.TwoStream(grid_params),
        op_sw = Optics.TwoStream(grid_params),
        center_z,
        face_z,
        interpolation = RRTMGP.BestFit(),
        bottom_extrapolation = RRTMGP.SameAsInterpolation(),
        deep_atmosphere_inverse_scaling,
        lookups,
    )

    lwp0 = similar(RRTMGP.cloud_liquid_water_path(solver))
    iwp0 = similar(RRTMGP.cloud_ice_water_path(solver))
    lwp0 .= RRTMGP.cloud_liquid_water_path(solver)
    iwp0 .= RRTMGP.cloud_ice_water_path(solver)
    # Per cell, as in ClimaAtmos, so the scaling reads a field.
    χ = similar(lwp0)
    fill!(χ, FT(amip_sw_cloud_optical_depth_factor))

    # One key for every sample, so the McICA draw is fixed and what varies
    # between samples is the machine rather than the cloud field.
    key = UInt32(42)
    amip_solve_fluxes!(solver, key, χ) # warm up / compile
    restore_cloud_paths!(solver, lwp0, iwp0)
    # `evals = 1` so the untimed restore in `setup` precedes every solve.
    return if device isa ClimaComms.CUDADevice
        @benchmark(
            CUDA.@sync(amip_solve_fluxes!($solver, $key, $χ)),
            setup = (
                restore_cloud_paths!($solver, $lwp0, $iwp0);
                CUDA.synchronize()
            ),
            evals = 1,
        )
    else
        @benchmark(
            amip_solve_fluxes!($solver, $key, $χ),
            setup = restore_cloud_paths!($solver, $lwp0, $iwp0),
            evals = 1,
        )
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    context = ClimaComms.context()
    ClimaComms.init(context)
    for FT in (Float32, Float64)
        trial = benchmark_amip_solver(context, FT)
        println("amip solve_fluxes ($FT): ", minimum(trial))
    end
end
