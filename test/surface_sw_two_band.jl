using Test
import ClimaComms
@static pkgversion(ClimaComms) >= v"0.6" && ClimaComms.@import_required_backends
import JET
import RRTMGP
using NCDatasets

# Unit and integration tests for 1D surface two-band (VIS/NIR) shortwave flux
# accumulation (`surface_sw_two_band = true`), covering both CPU and CUDA via
# `ClimaComms.context()`.

function _band10_albedo_matrix(
    α_vis::Vector{FT},
    α_nir::Vector{FT},
    w_vis_split::FT,
) where {FT}
    ncol = length(α_vis)
    alb = Matrix{FT}(undef, 14, ncol)
    w_nir = one(FT) - w_vis_split
    alb[1:9, :] .= α_nir'
    alb[10, :] .= w_vis_split .* α_vis .+ w_nir .* α_nir
    alb[11:14, :] .= α_vis'
    return alb
end

function _ref_split(
    band_dn_host::Array{FT, 3},
    split_band::Int,
    w_vis_split::FT,
) where {FT}
    nbnd = size(band_dn_host, 3)
    w_nir = one(FT) - w_vis_split
    vis = w_vis_split .* band_dn_host[1, :, split_band]
    for b in (split_band + 1):nbnd
        vis .+= band_dn_host[1, :, b]
    end
    nir = w_nir .* band_dn_host[1, :, split_band]
    for b in 1:(split_band - 1)
        nir .+= band_dn_host[1, :, b]
    end
    return vis, nir
end

function _make_two_band_inputs(
    ::Type{FT},
    context,
    gp::RRTMGP.RRTMGPGridParams,
    lookups::RRTMGP.LookupBundle,
    alb_host::Matrix{FT},
    cos_zen_host::Vector{FT};
    with_clouds::Bool,
    with_cloud_cover::Bool = true,
) where {FT}
    DA = ClimaComms.array_type(ClimaComms.device(context))
    (; nlay, ncol) = gp
    domain_nlay = nlay - Int(gp.isothermal_boundary_layer)
    nlev = nlay + 1

    prof = RRTMGP.standard_atmosphere(
        FT;
        kind = :midlatitude_summer,
        nlay = domain_nlay,
    )
    layerdata = zeros(FT, 4, nlay, ncol)
    layerdata[2, 1:domain_nlay, :] .= repeat(prof.p_lay, 1, ncol)
    layerdata[3, 1:domain_nlay, :] .= repeat(prof.t_lay, 1, ncol)
    if gp.isothermal_boundary_layer
        layerdata[2, nlay, :] .= layerdata[2, domain_nlay, :]
        layerdata[3, nlay, :] .= layerdata[3, domain_nlay, :]
    end
    p_lev = zeros(FT, nlev, ncol)
    t_lev = zeros(FT, nlev, ncol)
    p_lev[1:(domain_nlay + 1), :] .= repeat(prof.p_lev, 1, ncol)
    t_lev[1:(domain_nlay + 1), :] .= repeat(prof.t_lev, 1, ncol)
    if gp.isothermal_boundary_layer
        p_lev[nlev, :] .= p_lev[domain_nlay + 1, :]
        t_lev[nlev, :] .= t_lev[domain_nlay + 1, :]
    end
    t_sfc = fill(FT(prof.t_sfc[1]), ncol)

    h2o = zeros(FT, nlay, ncol)
    o3 = zeros(FT, nlay, ncol)
    h2o[1:domain_nlay, :] .= repeat(prof.vmr_h2o, 1, ncol)
    o3[1:domain_nlay, :] .= repeat(prof.vmr_o3, 1, ncol)
    vmr_wm = zeros(FT, lookups.ngas_lw)
    for (gas, val) in prof.well_mixed_vmr
        vmr_wm[lookups.idx_gases_lw[gas]] = FT(val)
    end
    vmr =
        RRTMGP.VolumeMixingRatios.VmrGM(DA{FT}(h2o), DA{FT}(o3), DA{FT}(vmr_wm))

    cloud_state = if with_clouds
        r_liq = fill(FT(12), nlay, ncol)
        r_ice = fill(FT(25), nlay, ncol)
        lwp = zeros(FT, nlay, ncol)
        iwp = zeros(FT, nlay, ncol)
        cf = zeros(FT, nlay, ncol)
        # Partial liquid/ice clouds across columns to exercise McICA sampling.
        lwp[3:4, :] .= FT(60)
        cf[3:4, :] .= FT(0.6)
        iwp[8, :] .= FT(20)
        cf[8, :] .= FT(0.4)
        cov_sw =
            with_cloud_cover ? fill!(DA{FT}(undef, ncol), FT(0)) : nothing
        cov_lw =
            with_cloud_cover ? fill!(DA{FT}(undef, ncol), FT(0)) : nothing
        RRTMGP.AtmosphericStates.CloudState(
            DA{FT}(r_liq),
            DA{FT}(r_ice),
            DA{FT}(lwp),
            DA{FT}(iwp),
            DA{FT}(cf),
            cov_sw,
            cov_lw,
            DA{Bool}(undef, nlay, ncol),
            DA{Bool}(undef, nlay, ncol),
            RRTMGP.AtmosphericStates.MaxRandomOverlap(),
            2,
        )
    else
        nothing
    end

    as = RRTMGP.AtmosphericStates.AtmosphericState(
        fill!(DA{FT}(undef, ncol), FT(0)),
        DA{FT}(range(FT(-30), FT(60); length = ncol)),
        DA{FT}(layerdata),
        DA{FT}(p_lev),
        DA{FT}(t_lev),
        DA{FT}(t_sfc),
        vmr,
        cloud_state,
        nothing,
    )
    bcs_lw = RRTMGP.BCs.LwBCs(
        fill!(DA{FT}(undef, lookups.nbnd_lw, ncol), FT(0.98)),
        nothing,
    )
    bcs_sw = RRTMGP.BCs.SwBCs(
        DA{FT}(cos_zen_host),
        fill!(DA{FT}(undef, ncol), FT(1361)),
        DA{FT}(alb_host),
        nothing,
        DA{FT}(alb_host),
    )
    return as, bcs_lw, bcs_sw
end

# Function barriers for zero-allocation CPU sentinels.
@noinline function _alloc_update_sw_fluxes(solver)
    RRTMGP.update_sw_fluxes!(solver, 42)
    # `@allocated`'s first measurement includes one-time setup; discard it.
    @allocated RRTMGP.update_sw_fluxes!(solver, 43)
    return @allocated RRTMGP.update_sw_fluxes!(solver, 44)
end

@noinline function _alloc_apply_scaling(sfc, sc)
    RRTMGP.Fluxes.apply_metric_scaling!(sfc, sc)
    return @allocated RRTMGP.Fluxes.apply_metric_scaling!(sfc, sc)
end

@testset "SurfaceSWTwoBand helpers and metric scaling" begin
    cpu_ctx = ClimaComms.context(ClimaComms.CPUSingleThreaded())
    for FT in (Float32, Float64)
        gp = RRTMGP.RRTMGPGridParams(
            FT;
            context = cpu_ctx,
            domain_nlay = 4,
            ncol = 3,
        )
        @test_throws ErrorException RRTMGP.Fluxes.SurfaceSWTwoBand(
            gp;
            split_band = 0,
        )
        for bad_w in (-0.1, 1.1, NaN, Inf)
            @test_throws ErrorException RRTMGP.Fluxes.SurfaceSWTwoBand(
                gp;
                w_vis_split = bad_w,
            )
        end

        sfc = RRTMGP.Fluxes.SurfaceSWTwoBand(
            gp;
            split_band = 10,
            w_vis_split = 0.5258,
        )
        @test all(iszero, sfc.flux_dn_vis) && all(iszero, sfc.flux_dn_nir)
        for ibnd in (5, 10, 12, Int32(5), Int32(10), Int32(12))
            @test @inferred(RRTMGP.Fluxes._vis_weight(10, FT(0.5258), ibnd)) isa
                  FT
        end
        @test RRTMGP.Fluxes.apply_metric_scaling!(sfc, nothing) === nothing
        @test RRTMGP.Fluxes.set_sfc_two_band_to_zero!(nothing, 1) === nothing
        @test RRTMGP.Fluxes.accumulate_sfc_two_band!(
            nothing,
            FT(1),
            1,
            10,
            true,
        ) === nothing

        # Exercise matrix (level-1 only) and scalar (Int32-indexed) accumulation
        # including overwrite on `first = true` and addition afterwards.
        fill!(sfc.flux_dn_vis, FT(NaN))
        fill!(sfc.flux_dn_nir, FT(NaN))
        flux_dn = fill(FT(100), 3, 5)
        flux_dn[:, 2:end] .= FT(9999) # must read only level 1
        RRTMGP.Fluxes.accumulate_sfc_two_band!(sfc, flux_dn, 1, 5, true)
        RRTMGP.Fluxes.accumulate_sfc_two_band!(sfc, flux_dn, 1, 10, false)
        RRTMGP.Fluxes.accumulate_sfc_two_band!(sfc, flux_dn, 1, 12, false)
        RRTMGP.Fluxes.set_sfc_two_band_to_zero!(sfc, 2)
        RRTMGP.Fluxes.accumulate_sfc_two_band!(
            sfc,
            FT(100),
            Int32(3),
            Int32(5),
            true,
        )
        RRTMGP.Fluxes.accumulate_sfc_two_band!(
            sfc,
            FT(100),
            Int32(3),
            Int32(10),
            false,
        )
        RRTMGP.Fluxes.accumulate_sfc_two_band!(
            sfc,
            FT(100),
            Int32(3),
            Int32(12),
            false,
        )
        exp_vis = FT(100) * (FT(1) + FT(0.5258))
        exp_nir = FT(100) * (FT(1) + (FT(1) - FT(0.5258)))
        @test sfc.flux_dn_vis[1] ≈ exp_vis && sfc.flux_dn_nir[1] ≈ exp_nir
        @test sfc.flux_dn_vis[2] == FT(0) && sfc.flux_dn_nir[2] == FT(0)
        @test sfc.flux_dn_vis[3] ≈ exp_vis && sfc.flux_dn_nir[3] ≈ exp_nir

        # Row-1-only metric scaling and zero CPU allocation.
        sfc.flux_dn_vis .= FT[10, 20, 30]
        sfc.flux_dn_nir .= FT[40, 50, 60]
        sc = fill(FT(99), 5, 3)
        sc[1, :] .= FT[0.5, 0.75, 1.25]
        RRTMGP.Fluxes.apply_metric_scaling!(sfc, sc)
        @test sfc.flux_dn_vis == FT[5, 15, 37.5]
        @test sfc.flux_dn_nir == FT[20, 37.5, 75]
        @test _alloc_apply_scaling(sfc, sc) == 0
        @test_throws DimensionMismatch RRTMGP.Fluxes.apply_metric_scaling!(
            sfc,
            ones(FT, 5, 2),
        )
        @test_throws DimensionMismatch RRTMGP.Fluxes.apply_metric_scaling!(
            sfc,
            ones(FT, 0, 3),
        )
        # Generic AbstractArray broadcast method (via a view).
        sfc.flux_dn_vis .= FT[10, 20, 30]
        sfc.flux_dn_nir .= FT[40, 50, 60]
        RRTMGP.Fluxes.apply_metric_scaling!(sfc, view(sc, :, :))
        @test sfc.flux_dn_vis == FT[5, 15, 37.5]
        @test sfc.flux_dn_nir == FT[20, 37.5, 75]

        # TwoStreamSWRTE keyword and 9-arg positional compatibility.
        sw_kw = RRTMGP.RTE.TwoStreamSWRTE(
            gp;
            cos_zenith = fill(FT(0.5), 3),
            toa_flux = fill(FT(1361), 3),
            sfc_alb_direct = fill(FT(0.2), 14, 3),
            inc_flux_diffuse = nothing,
            sfc_alb_diffuse = fill(FT(0.2), 14, 3),
            sfc_sw_two_band = sfc,
        )
        @test sw_kw.sfc_sw_two_band === sfc
        sw_9 = RRTMGP.RTE.TwoStreamSWRTE(
            sw_kw.context,
            sw_kw.op,
            sw_kw.src,
            sw_kw.bcs,
            sw_kw.fluxb,
            sw_kw.flux,
            sw_kw.band_flux,
            sw_kw.state_cache,
            sw_kw.gpt_groups,
        )
        @test isnothing(sw_9.sfc_sw_two_band)
    end
end

@testset "surface_sw_two_band end-to-end ($FT)" for FT in (Float32, Float64)
    context = ClimaComms.context()
    device = ClimaComms.device(context)
    DA = ClimaComms.array_type(device)
    if device isa ClimaComms.CUDADevice
        CUDA.allowscalar(false)
    end
    domain_nlay = 14
    # 3 lit surfaces (desert, vegetation, snow) + horizon (0) + night (-0.35).
    α_vis = FT[0.307, 0.05, 0.85, 0.20, 0.15]
    α_nir = FT[0.509, 0.35, 0.55, 0.40, 0.25]
    cos_zen_host = FT[0.85, 0.60, 0.30, 0.0, -0.35]
    ncol = length(α_vis)
    w_vis = FT(0.5258)
    alb_host = _band10_albedo_matrix(α_vis, α_nir, w_vis)
    # 14-band summation-order roundoff on O(500–1000 W/m²) surface SW flux:
    # Float32 relative roundoff is ~1e-6 (~5e-4 W/m² absolute); grouped
    # warp-shuffle reductions allow up to 1e-5 relative in Float32.
    tol = FT === Float64 ? 1e-10 : 5e-4
    grp_rtol = FT === Float64 ? 1e-12 : 1e-5

    # Even `nlev = 16` with isothermal boundary layer; odd `nlev = 15` without.
    gp_even = RRTMGP.RRTMGPGridParams(
        FT;
        context,
        domain_nlay,
        ncol,
        isothermal_boundary_layer = true,
    )
    gp_odd = RRTMGP.RRTMGPGridParams(
        FT;
        context,
        domain_nlay,
        ncol,
        isothermal_boundary_layer = false,
    )
    params = RRTMGP.default_parameters(FT)
    lookups =
        RRTMGP.lookup_tables(gp_even, RRTMGP.AllSkyRadiation(false, false))
    nlev = gp_even.nlay + 1

    # Non-uniform deep-atmosphere scaling where row 1 differs from upper rows.
    sc_host = fill(FT(0.5), nlev, ncol)
    sc_host[1, :] .= FT[0.92, 0.95, 0.98, 0.90, 0.88]

    function build_solver(
        method;
        gp = gp_even,
        with_clouds::Bool,
        with_cloud_cover::Bool = true,
        kwargs...,
    )
        as, bcs_lw, bcs_sw = _make_two_band_inputs(
            FT,
            context,
            gp,
            lookups,
            alb_host,
            cos_zen_host;
            with_clouds,
            with_cloud_cover,
        )
        return RRTMGP.RRTMGPSolver(
            gp,
            method,
            params,
            bcs_lw,
            bcs_sw,
            as;
            lookups,
            interpolation = RRTMGP.ArithmeticMean(),
            bottom_extrapolation = RRTMGP.UseSurfaceTempAtBottom(),
            kwargs...,
        )
    end

    # 1. Single-sky paths and ungrouped fused both-skies (ngpt_groups = 1).
    modes = (
        ("ClearSky", RRTMGP.ClearSkyRadiation(false), false),
        ("AllSky", RRTMGP.AllSkyRadiation(false, false), true),
        (
            "AllSkyWithClear",
            RRTMGP.AllSkyRadiationWithClearSkyDiagnostics(false, false),
            true,
        ),
    )
    for (label, method, with_clouds) in modes
        @testset "$label (ungrouped)" begin
            s_off = build_solver(method; with_clouds, ngpt_groups = 1)
            s_on = build_solver(
                method;
                with_clouds,
                ngpt_groups = 1,
                surface_sw_two_band = true,
                sw_split_band = 10,
                sw_split_vis_weight = 0.5258,
            )
            s_ref = build_solver(
                method;
                with_clouds,
                ngpt_groups = 1,
                spectral_fluxes = true,
            )
            @test isnothing(s_off.sws.sfc_sw_two_band)
            @test !isnothing(s_on.sws.sfc_sw_two_band)
            @test isnothing(s_on.sws.band_flux) && isnothing(s_on.lws.band_flux)
            # Pre-solve zero initialization.
            @test all(iszero, Array(RRTMGP.surface_sw_flux_dn_vis(s_on)))
            @test all(iszero, Array(RRTMGP.surface_sw_flux_dn_nir(s_on)))
            @test_throws ErrorException RRTMGP.surface_sw_flux_dn_vis(s_off)
            @test_throws ErrorException RRTMGP.surface_sw_flux_dn_nir(s_off)

            # Poison buffers to verify lit-column overwrite and night zeroing.
            fill!(RRTMGP.surface_sw_flux_dn_vis(s_on), FT(NaN))
            fill!(RRTMGP.surface_sw_flux_dn_nir(s_on), FT(NaN))

            RRTMGP.update_fluxes!(s_off, 17)
            RRTMGP.update_fluxes!(s_on, 17)
            RRTMGP.update_fluxes!(s_ref, 17)

            # Bitwise 0-ULP broadband invariance vs default-OFF.
            @test Array(RRTMGP.sw_flux_dn(s_on)) ==
                  Array(RRTMGP.sw_flux_dn(s_off))
            @test Array(RRTMGP.sw_flux_up(s_on)) ==
                  Array(RRTMGP.sw_flux_up(s_off))
            @test Array(RRTMGP.lw_flux_dn(s_on)) ==
                  Array(RRTMGP.lw_flux_dn(s_off))
            @test Array(RRTMGP.lw_flux_up(s_on)) ==
                  Array(RRTMGP.lw_flux_up(s_off))

            vis_dev = @inferred RRTMGP.surface_sw_flux_dn_vis(s_on)
            nir_dev = @inferred RRTMGP.surface_sw_flux_dn_nir(s_on)
            @test vis_dev isa DA{FT, 1} && nir_dev isa DA{FT, 1}
            vis = Array(vis_dev)
            nir = Array(nir_dev)
            @test vis isa Vector{FT} && nir isa Vector{FT}
            sw_dn = Array(RRTMGP.sw_flux_dn(s_on))[1, :]
            sw_up = Array(RRTMGP.sw_flux_up(s_on))[1, :]
            ref_vis, ref_nir =
                _ref_split(Array(RRTMGP.spectral_sw_flux_dn(s_ref)), 10, w_vis)

            @test vis[4:5] == FT[0, 0] && nir[4:5] == FT[0, 0]
            @test all(vis[1:3] .> 0) && all(nir[1:3] .> 0)
            @test maximum(abs.(vis .- ref_vis)) <= tol
            @test maximum(abs.(nir .- ref_nir)) <= tol
            @test maximum(abs.(vis .+ nir .- sw_dn)) <= tol
            @test maximum(abs.(α_vis .* vis .+ α_nir .* nir .- sw_up)) <= tol

            # Deep-atmosphere metric scaling applies surface (row 1) factor.
            s_scaled = build_solver(
                method;
                with_clouds,
                ngpt_groups = 1,
                surface_sw_two_band = true,
                deep_atmosphere_inverse_scaling = DA{FT}(sc_host),
            )
            RRTMGP.update_fluxes!(s_scaled, 17)
            @test Array(RRTMGP.surface_sw_flux_dn_vis(s_scaled)) ==
                  vis .* sc_host[1, :]
            @test Array(RRTMGP.surface_sw_flux_dn_nir(s_scaled)) ==
                  nir .* sc_host[1, :]

            if device isa ClimaComms.CPUSingleThreaded
                # Assert `update_sw_fluxes!` (the path modified by `surface_sw_two_band`):
                # `prepare_atmosphere!` with `ArithmeticMean` + `isothermal_boundary_layer`
                # allocates slice views on Julia 1.10/1.11 independently of two-band mode.
                @test _alloc_update_sw_fluxes(s_on) == 0
                @test _alloc_update_sw_fluxes(s_scaled) == 0
                JET.@test_opt RRTMGP.update_fluxes!(s_on, 42)
                JET.@test_opt RRTMGP.update_fluxes!(s_scaled, 42)
            end
        end
    end

    # 2. Grouped fused both-skies across power-of-two lane counts (including
    #    idle lanes at ngroups = 32), cld_cover_sw === nothing, and both even
    #    (main loop) and odd (remainder loop) `nlev` in `sweep_down_sums!`.
    grouped_cases = (
        (2, true, true),
        (4, false, true),
        (16, true, true),
        (16, true, false),
        (32, true, true),
    )
    @testset "AllSkyWithClear (grouped, ng=$ng, cov=$with_cov, ibl=$ibl)" for (
            ng,
            with_cov,
            ibl,
        ) in grouped_cases

        gp = ibl ? gp_even : gp_odd
        method = RRTMGP.AllSkyRadiationWithClearSkyDiagnostics(false, false)
        s_off = build_solver(
            method;
            gp,
            with_clouds = true,
            with_cloud_cover = with_cov,
            ngpt_groups = ng,
        )
        s_grp = build_solver(
            method;
            gp,
            with_clouds = true,
            with_cloud_cover = with_cov,
            ngpt_groups = ng,
            surface_sw_two_band = true,
        )
        s_ref = build_solver(
            method;
            gp,
            with_clouds = true,
            with_cloud_cover = with_cov,
            ngpt_groups = 1,
            spectral_fluxes = true,
        )
        # Both SW and LW g-point grouping remain active; 3D band_flux stays off.
        @test !isnothing(s_grp.sws.gpt_groups)
        @test !isnothing(s_grp.lws.gpt_groups)
        @test isnothing(s_grp.sws.band_flux) && isnothing(s_grp.lws.band_flux)

        # Poison output buffers to verify overwrite and night-column zeroing.
        fill!(RRTMGP.surface_sw_flux_dn_vis(s_grp), FT(NaN))
        fill!(RRTMGP.surface_sw_flux_dn_nir(s_grp), FT(NaN))

        RRTMGP.update_fluxes!(s_off, 29)
        RRTMGP.update_fluxes!(s_grp, 29)
        RRTMGP.update_fluxes!(s_ref, 29)

        @test Array(RRTMGP.sw_flux_dn(s_grp)) == Array(RRTMGP.sw_flux_dn(s_off))
        @test Array(RRTMGP.sw_flux_up(s_grp)) == Array(RRTMGP.sw_flux_up(s_off))
        @test Array(RRTMGP.clear_sw_flux_dn(s_grp)) ==
              Array(RRTMGP.clear_sw_flux_dn(s_off))
        @test Array(RRTMGP.clear_sw_flux_up(s_grp)) ==
              Array(RRTMGP.clear_sw_flux_up(s_off))

        vis = Array(RRTMGP.surface_sw_flux_dn_vis(s_grp))
        nir = Array(RRTMGP.surface_sw_flux_dn_nir(s_grp))
        sw_dn = Array(RRTMGP.sw_flux_dn(s_grp))[1, :]
        sw_up = Array(RRTMGP.sw_flux_up(s_grp))[1, :]
        ref_vis, ref_nir =
            _ref_split(Array(RRTMGP.spectral_sw_flux_dn(s_ref)), 10, w_vis)

        @test vis[4:5] == FT[0, 0] && nir[4:5] == FT[0, 0]
        @test isapprox(vis, ref_vis; rtol = grp_rtol, atol = tol)
        @test isapprox(nir, ref_nir; rtol = grp_rtol, atol = tol)
        @test maximum(abs.(vis .+ nir .- sw_dn)) <= tol
        @test maximum(abs.(α_vis .* vis .+ α_nir .* nir .- sw_up)) <= tol

        if (ng, with_cov, ibl) == (16, true, true)
            s_scaled = build_solver(
                method;
                gp,
                with_clouds = true,
                with_cloud_cover = with_cov,
                ngpt_groups = ng,
                surface_sw_two_band = true,
                deep_atmosphere_inverse_scaling = DA{FT}(sc_host),
            )
            RRTMGP.update_fluxes!(s_scaled, 29)
            @test Array(RRTMGP.surface_sw_flux_dn_vis(s_scaled)) ==
                  vis .* sc_host[1, :]
            @test Array(RRTMGP.surface_sw_flux_dn_nir(s_scaled)) ==
                  nir .* sc_host[1, :]
        end
    end

    # 3. Custom and boundary `(sw_split_band, sw_split_vis_weight)` pairs on
    #    both ungrouped (`ng = 1`) and grouped (`ng = 16`) AllSkyWithClear.
    @testset "Custom and boundary split_band/weight" begin
        method = RRTMGP.AllSkyRadiationWithClearSkyDiagnostics(false, false)
        s_ref = build_solver(
            method;
            with_clouds = true,
            ngpt_groups = 1,
            spectral_fluxes = true,
        )
        RRTMGP.update_fluxes!(s_ref, 37)
        band_dn_ref = Array(RRTMGP.spectral_sw_flux_dn(s_ref))
        for ng in (1, 16), (sb, w) in ((1, 1.0), (14, 0.0), (9, 0.25))
            s_custom = build_solver(
                method;
                with_clouds = true,
                ngpt_groups = ng,
                surface_sw_two_band = true,
                sw_split_band = sb,
                sw_split_vis_weight = w,
            )
            RRTMGP.update_fluxes!(s_custom, 37)
            vis = Array(RRTMGP.surface_sw_flux_dn_vis(s_custom))
            nir = Array(RRTMGP.surface_sw_flux_dn_nir(s_custom))
            sw_dn = Array(RRTMGP.sw_flux_dn(s_custom))[1, :]
            ref_vis, ref_nir = _ref_split(band_dn_ref, sb, FT(w))
            if ng == 1
                @test maximum(abs.(vis .- ref_vis)) <= tol
                @test maximum(abs.(nir .- ref_nir)) <= tol
            else
                @test isapprox(vis, ref_vis; rtol = grp_rtol, atol = tol)
                @test isapprox(nir, ref_nir; rtol = grp_rtol, atol = tol)
            end
            @test maximum(abs.(vis .+ nir .- sw_dn)) <= tol
            @test vis[4:5] == FT[0, 0] && nir[4:5] == FT[0, 0]
            (sb, w) == (1, 1.0) && @test all(iszero, nir)
            (sb, w) == (14, 0.0) && @test all(iszero, vis)
        end
    end

    # 4. Coexistence with full spectral_fluxes = true and non-scattering LW.
    @testset "Coexistence and NoScatLWRTE" begin
        method = RRTMGP.AllSkyRadiationWithClearSkyDiagnostics(false, false)
        s_both = build_solver(
            method;
            with_clouds = true,
            spectral_fluxes = true,
            surface_sw_two_band = true,
        )
        RRTMGP.update_fluxes!(s_both, 11)
        ref_vis, ref_nir =
            _ref_split(Array(RRTMGP.spectral_sw_flux_dn(s_both)), 10, w_vis)
        @test maximum(
            abs.(Array(RRTMGP.surface_sw_flux_dn_vis(s_both)) .- ref_vis),
        ) <= tol
        @test maximum(
            abs.(Array(RRTMGP.surface_sw_flux_dn_nir(s_both)) .- ref_nir),
        ) <= tol

        s_noscat_lw = build_solver(
            RRTMGP.ClearSkyRadiation(false);
            with_clouds = false,
            op_lw = RRTMGP.Optics.OneScalar(gp_even),
            surface_sw_two_band = true,
        )
        RRTMGP.update_fluxes!(s_noscat_lw, 11)
        vis = Array(RRTMGP.surface_sw_flux_dn_vis(s_noscat_lw))
        nir = Array(RRTMGP.surface_sw_flux_dn_nir(s_noscat_lw))
        sw_dn = Array(RRTMGP.sw_flux_dn(s_noscat_lw))[1, :]
        @test maximum(abs.(vis .+ nir .- sw_dn)) <= tol
    end
end
