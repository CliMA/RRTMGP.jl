using Test
import ClimaComms
@static pkgversion(ClimaComms) >= v"0.6" && ClimaComms.@import_required_backends
import RRTMGP
import RRTMGP.RTE
import RRTMGP.RTE:
    LWGptGroups, SWGptGroups, default_ngpt_groups, gpt_group_bytes

# `default_ngpt_groups` bounds the group count by what the widened workspaces
# cost, and `gpt_group_bytes` counts that cost from the planes the constructors
# allocate. A field added to any of the structs those constructors build would
# make the count silently low, so it is checked against the arrays themselves
# rather than against a figure measured once.

# Bytes of every distinct array a workspace holds. The views share parents, so
# each is resolved to the array that owns the memory and counted once.
function workspace_bytes(x, seen = Base.IdSet{Any}())
    if x isa AbstractArray
        root = x
        while root !== parent(root)
            root = parent(root)
        end
        root in seen && return 0
        push!(seen, root)
        return sizeof(root)
    end
    isbits(x) && return 0
    total = 0
    for name in fieldnames(typeof(x))
        isdefined(x, name) &&
            (total += workspace_bytes(getfield(x, name), seen))
    end
    return total
end

# The default group count depends on the device, so this runs on whatever device
# the tests are on. A CPU gets one group. A GPU gets the smallest power of two
# that reaches the target of wide columns, unless `MAX_NGPT_GROUPS` or the byte
# bound stops it first. CUDA reports memory unsigned, so the count is also checked
# to be an `Int`, the type of the `ngpt_groups` keyword it is the default for.
# On a GPU with 12 to 192 GB of memory, each of these limits binds for some of
# the layer and column counts.
@testset "default group counts ($FT)" for FT in (Float32, Float64)
    context = ClimaComms.context()
    device = ClimaComms.device(context)
    for domain_nlay in (80, 400), ncol in (1, 2048, 24576, 393216)
        grid_params = RRTMGP.RRTMGPGridParams(
            FT;
            context,
            domain_nlay,
            ncol,
            isothermal_boundary_layer = false,
        )
        (; nlay) = grid_params
        ngroups = default_ngpt_groups(grid_params)
        @test ngroups isa Int
        if device isa ClimaComms.AbstractCPUDevice
            @test ngroups == 1
        else
            bound = RTE._gpt_group_byte_bound(device)
            bytes(n) = gpt_group_bytes(FT, ncol, nlay, n)
            @test ispow2(ngroups) && ngroups <= RTE.MAX_NGPT_GROUPS
            @test ngroups == 1 || bytes(ngroups) <= bound
            @test ngroups == 1 ||
                  (ngroups ÷ 2) * ncol < RTE.TARGET_GPT_GROUP_COLUMNS
            @test ngroups * ncol >= RTE.TARGET_GPT_GROUP_COLUMNS ||
                  ngroups == RTE.MAX_NGPT_GROUPS ||
                  bytes(2 * ngroups) > bound
        end
    end
end

# The workspaces are built on the CPU whatever the test device is: `sizeof` of a
# device array is its handle, not the memory the count is about.
@testset "grouped workspace bytes ($FT)" for FT in (Float32, Float64)
    context = ClimaComms.context(ClimaComms.CPUSingleThreaded())
    params = RRTMGP.default_parameters(FT)
    for ngroups in (1, 2, 4), (domain_nlay, ncol) in ((10, 16), (31, 48))
        grid_params = RRTMGP.RRTMGPGridParams(
            FT;
            context,
            domain_nlay,
            ncol,
            isothermal_boundary_layer = false,
        )
        (; nlay) = grid_params
        built =
            workspace_bytes(LWGptGroups(grid_params, ngroups; params)) +
            workspace_bytes(SWGptGroups(grid_params, ngroups))
        counted = gpt_group_bytes(FT, ncol, nlay, ngroups)
        # The optics and the mask are over layers and are charged a level each,
        # which is the whole of the slack: six optics planes and two mask bytes
        # per wide column. Nothing else may differ, in either direction.
        slack = ncol * ngroups * (6 * sizeof(FT) + 2 * sizeof(Bool))
        @test counted - built == slack
    end
end
