module IntervalMatrixMain

include("types.jl")
using .TypesModule

include("convert.jl")
using .ConvertModule

include("operations.jl")
using .OperationsModule

export Interval, IntervalMatrix
export to_interval_matrix, to_elementwise_matrix
export interval_matrix_multiply

end # module