#=
GPU benchmark ratchet for the solver kernels.

Measures the minimum wall time of two things in both precisions, and compares
each against a recorded per-GPU baseline: `solve_lw!`/`solve_sw!` at high
resolution for the three production configurations (clear sky, all sky, all sky
with aerosols; two-stream longwave and shortwave), and one radiation update on
an `RRTMGPSolver`, called the way ClimaAtmos's `solve_fluxes!` calls it, at the
grid and flags ClimaAtmos's AMIP benchmark runs. The second is the call a
coupled model makes, and it is the only one that reaches the solver
constructor's own defaults:

    perf/benchmark_baselines/<device_key>.txt

A measurement slower than baseline × (1 + tolerance) fails its `@test`. The
tolerance defaults to 5% and can be overridden with the `RRTMGP_BENCH_TOL_PCT`
environment variable. Three runs of the Buildkite step on one commit agreed to
within 0.75% on every case, so 5% leaves room for which A100 the step lands on
and for other jobs on the node, and still sees a regression of a few percent.

A missing baseline for this GPU, or one recorded on another Julia version, is
an error: it leaves nothing to compare against, and recording it silently is
how a ratchet runs for weeks without ever comparing.

Recording a baseline. Every run writes its minima to
`perf/benchmark_baselines/measured_<device_key>.txt`, and the Buildkite step
"GPU high-resolution benchmark ratchet" (`.buildkite/A100_pipeline/`) uploads
it as an artifact. That step runs on an exclusive A100 at the toolchain the
baseline is keyed by, so its artifact is the baseline to commit:

    bk artifacts download --build <N> -p rrtmgp-clima-a100-pipeline \
        --path perf/benchmark_baselines/measured_nvidia_a100_sxm4_80gb.txt
    mv artifacts-build-<N>/perf/benchmark_baselines/measured_nvidia_a100_sxm4_80gb.txt \
        perf/benchmark_baselines/nvidia_a100_sxm4_80gb.txt

A PR that changes performance on purpose re-records the baseline in its own
diff from its own build, so the change shows as a ratchet delta rather than as
a looser tolerance. Recording locally with `RRTMGP_BENCH_WRITE_BASELINE=1`
writes the baseline file directly; it is a fallback, since a node shared with
other jobs is noisier than the lane.

Usage (needs a CUDA device):

    CLIMACOMMS_DEVICE=CUDA julia --project=test perf/benchmark_ratchet.jl

The lane is advisory: a regression turns its Buildkite pipeline's GitHub check
red, but that check is not a required one, so it does not block merges, per the
CliMA convention that `perf/` is not a gate.
=#

using Test
using Statistics
using Printf
import ClimaComms
@static pkgversion(ClimaComms) >= v"0.6" && ClimaComms.@import_required_backends

const context = ClimaComms.context()
const device = ClimaComms.device(context)

if !(device isa ClimaComms.CUDADevice)
    @info "benchmark_ratchet.jl requires a CUDA device; nothing to do." device
    exit(0)
end

using CUDA

# The target column count used by the benchmark scripts: a cubed sphere of
# 30² horizontal elements × 6 panels × 4² quadrature points, i.e. 86,400
# columns at roughly 80-km spacing, across 64 levels / 63 layers.
highres_ncol(; helems = 30, nq = 4) = Int(helems * helems * 6 * nq * nq)
const highres_nlay = 63

# Pull in benchmark_clear_sky / benchmark_all_sky /
# benchmark_all_sky_with_aerosols; their sweep loops are guarded behind
# `PROGRAM_FILE == @__FILE__`, so the includes only define functions.
const test_dir = joinpath(dirname(@__DIR__), "test")
include(joinpath(test_dir, "clear_sky_highres_gpu_benchmark.jl"))
include(joinpath(test_dir, "cloudy_sky_highres_gpu_benchmark.jl"))
include(joinpath(test_dir, "all_sky_with_aerosols_highres_gpu_benchmark.jl"))
include(joinpath(test_dir, "amip_solver_gpu_benchmark.jl"))

# Each `run` returns its BenchmarkTools trials named, and the name goes into the
# baseline key: the high-resolution cases time a band each, and the AMIP case
# times one radiation update that does both bands at once.
two_bands(f) = function (FT)
    trial_lw, trial_sw = f(FT)
    return (; lw = trial_lw, sw = trial_sw)
end

cases = [
    (
        key = "clear_sky",
        run = two_bands(
            FT -> benchmark_clear_sky(
                context,
                TwoStreamLWRTE,
                TwoStreamSWRTE,
                VmrGM,
                FT;
                ncol = highres_ncol(),
                nlay = highres_nlay,
            ),
        ),
    ),
    (
        key = "all_sky",
        run = two_bands(
            FT -> benchmark_all_sky(
                context,
                TwoStreamLWRTE,
                TwoStreamSWRTE,
                FT;
                ncol = highres_ncol(),
                nlay = highres_nlay,
                cldfrac = FT(1),
            ),
        ),
    ),
    (
        key = "all_sky_with_aerosols",
        run = two_bands(
            FT -> benchmark_all_sky_with_aerosols(
                context,
                TwoStreamLWRTE,
                TwoStreamSWRTE,
                FT;
                ncol = highres_ncol(),
                nlay = highres_nlay,
            ),
        ),
    ),
    (
        # The one case that goes through the public constructor, so the one that
        # measures what a coupled model's defaults choose.
        key = "amip",
        run = FT -> (; solve_fluxes = benchmark_amip_solver(context, FT)),
    ),
]

device_key() =
    replace(lowercase(CUDA.name(CUDA.device())), r"[^a-z0-9]+" => "_")

baseline_path(key) =
    joinpath(@__DIR__, "benchmark_baselines", string(key, ".txt"))

# Baseline file format: comment lines start with '#'; data lines are two
# whitespace-separated tokens, "<case>_<name>_<FT> <minimum_ns>", where <name> is
# a trial name from the case's `run` (`lw`/`sw`, or `solve_fluxes` for AMIP).
# The key is a single token (no embedded spaces) so the round-trip is unambiguous.
function read_baseline(path)
    baseline = Dict{String, Float64}()
    isfile(path) || return nothing
    for line in eachline(path)
        line = strip(line)
        (isempty(line) || startswith(line, "#")) && continue
        name, ns = split(line)
        baseline[name] = parse(Float64, ns)
    end
    return baseline
end

function write_baseline(path, results)
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "# RRTMGP GPU benchmark minima (ns)")
        println(io, "# device: $(CUDA.name(CUDA.device()))")
        println(io, "# julia: $(VERSION)")
        println(
            io,
            "# recorded: ",
            get(ENV, "BUILDKITE_BUILD_URL", "local run"),
        )
        println(
            io,
            "# to re-record, see the header of perf/benchmark_ratchet.jl",
        )
        for (name, ns) in sort(collect(results); by = first)
            println(io, "$name $ns")
        end
    end
    return path
end

# `read_baseline` drops the comment lines, so the recorded toolchain is read
# separately: a Julia upgrade moves register counts, and a baseline from another
# version is not a like comparison.
function baseline_julia(path)
    isfile(path) || return nothing
    for line in eachline(path)
        m = match(r"^#\s*julia:\s*(\S+)", line)
        isnothing(m) || return m.captures[1]
    end
    return nothing
end

const tol = parse(Float64, get(ENV, "RRTMGP_BENCH_TOL_PCT", "5")) / 100
const write_mode = get(ENV, "RRTMGP_BENCH_WRITE_BASELINE", "0") == "1"
const path = baseline_path(device_key())
const baseline = read_baseline(path)

results = Dict{String, Float64}()
for FT in (Float32, Float64), case in cases
    @info "benchmark_ratchet: running $(case.key) ($FT)"
    # `minimum` is the recommended timing statistic: it is the most resilient to
    # GC/scheduler noise on a shared cluster (CliMA DeveloperGuides,
    # performance/allocation_debugging.md §5), which also makes the ratchet
    # threshold reliable.
    for (name, trial) in pairs(case.run(FT))
        results[string(case.key, "_", name, "_", FT)] = minimum(trial).time # ns
    end
end

# Always persist the measured minima as an artifact, whatever the mode.
const measured_path =
    joinpath(@__DIR__, "benchmark_baselines", "measured_$(device_key()).txt")
write_baseline(measured_path, results)

println("\ndevice: $(CUDA.name(CUDA.device())) (key: $(device_key()))")
println("tolerance: +$(round(Int, 100 * tol))% over baseline\n")
@printf(
    "%-40s %14s %14s %9s\n",
    "case",
    "minimum [ms]",
    "baseline [ms]",
    "ratio"
)
for (name, ns) in sort(collect(results); by = first)
    base = isnothing(baseline) ? missing : get(baseline, name, missing)
    @printf(
        "%-40s %14.3f %14s %9s\n",
        name,
        ns / 1e6,
        ismissing(base) ? "—" : @sprintf("%.3f", base / 1e6),
        ismissing(base) ? "—" : @sprintf("%.2fx", ns / base),
    )
end

const recorded_julia = baseline_julia(path)

if write_mode
    write_baseline(path, results)
    @info "benchmark_ratchet: rewrote $path — commit it to arm the ratchet."
    println("\n--- baseline file contents ---")
    println(read(path, String))
elseif isnothing(baseline)
    error(
        "no baseline for this GPU at $path; record one with " *
        "RRTMGP_BENCH_WRITE_BASELINE=1 and commit it. The measured minima are " *
        "in $measured_path.",
    )
elseif !isnothing(recorded_julia) && recorded_julia != string(VERSION)
    # A toolchain change moves register counts, so the recorded times are not a
    # like comparison -- and the ratchet has nothing else to compare against.
    error(
        "baseline $path was recorded on Julia $recorded_julia and this is " *
        "$(VERSION); re-record with RRTMGP_BENCH_WRITE_BASELINE=1 and commit it.",
    )
else
    @testset "GPU benchmark ratchet ($(device_key()))" begin
        for (name, ns) in sort(collect(results); by = first)
            base = get(baseline, name, missing)
            if ismissing(base)
                @warn "no baseline entry for $name; rerun with " *
                      "RRTMGP_BENCH_WRITE_BASELINE=1 to record it"
                continue
            end
            @test ns <= base * (1 + tol)
        end
    end
end
