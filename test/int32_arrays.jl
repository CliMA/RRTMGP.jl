using Test
import CUDA
import RRTMGP

# The CUDA extension wraps the arrays of kernel arguments in Int32Arrays, whose
# indices are computed in 32 bits. Their indexing must match that of the wrapped
# array, which is checked here with CPU arrays.
const Int32Array = Base.get_extension(RRTMGP, :RRTMGPCUDAExt).Int32Array

@testset "Int32Array indexing" begin
    array = reshape(collect(1:60), 3, 4, 5)
    wrapped = Int32Array(array)
    @test size(wrapped) == size(array)
    @test all(wrapped[i] == array[i] for i in 1:length(array))
    @test all(wrapped[I] == array[I] for I in CartesianIndices(array))
    # fewer indices than dimensions, which Base allows when the rest have size 1
    flat = reshape(collect(1:12), 3, 4, 1)
    @test all(Int32Array(flat)[i, j] == flat[i, j] for i in 1:3, j in 1:4)
    # extra trailing indices that are 1
    @test wrapped[2, 3, 4, 1] == array[2, 3, 4, 1]
    @test wrapped[3, 4, 5, 1, 1] == array[3, 4, 5, 1, 1]

    wrapped[1, 2, 3] = 0
    @test array[1, 2, 3] == 0
    wrapped[7] = -7
    @test array[7] == -7
    wrapped[2, 2, 2, 1] = -1
    @test array[2, 2, 2] == -1
end
