module cLib

using Libdl

export mulMatMat, mulScalMat, addMatMat, addMatMatInplace, subMatMat, subMatMatInplace

# CPU Check
model = lowercase(Sys.cpu_info()[1].model)

if occursin("intel", model)
    # println("Intel CPU detected")
    # println("Using Intel MKL")
    const lib_path = joinpath(@__DIR__, "../lib/lib_mkl.so")
else
    # println("Other CPU detected: $model")
    # println("Using OpenBLAS")
    const lib_path = joinpath(@__DIR__, "../lib/lib_openblas.so")
end

const lib_ref  = Ref{Ptr{Cvoid}}(C_NULL)


function __init__()
    try
        lib_ref[] = dlopen(lib_path)
    catch e
        @warn "Failed to load the shared library: $lib_path" exception=(e, catch_backtrace())
    end
end


function mulMatMat(A::Matrix{Float64}, B::Matrix{Float64}, C::Matrix{Float64}, m::Integer, n::Integer, k::Integer, lda::Integer, ldb::Integer, ldc::Integer, mode::Integer)
    @assert lib_ref[] ≠ C_NULL "The C library has not been loaded"
    func = dlsym(lib_ref[], :mul_mat_mat)

    ccall(func, Cvoid,
            (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Cint, Cint, Cint, Cint, Cint, Cint, Cint),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(A)),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(B)),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(C)),
            Cint(m), Cint(n), Cint(k), Cint(lda), Cint(ldb), Cint(ldc), Cint(mode))
end


function mulScalMat(constant::Float64, A::Matrix{Float64}, row::Integer, col::Integer, mode::Integer)
    @assert lib_ref[] ≠ C_NULL "The C library has not been loaded"
    func = dlsym(lib_ref[], :mul_scal_mat)

    ccall(func, Cvoid,
            (Cdouble, Ptr{Cdouble}, Cint, Cint, Cint),
            Cdouble(constant), Base.unsafe_convert(Ptr{Cdouble}, pointer(A)),
            Cint(row), Cint(col), Cint(mode))
end


function addMatMat(A::Matrix{Float64}, B::Matrix{Float64}, C::Matrix{Float64}, row::Integer, col::Integer, mode::Integer)
    @assert lib_ref[] ≠ C_NULL "The C library has not been loaded"
    func = dlsym(lib_ref[], :add_mat_mat)

    ccall(func, Cvoid,
            (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Cint, Cint, Cint),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(A)),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(B)),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(C)),
            Cint(row), Cint(col), Cint(mode))
end


function addMatMatInplace(A::Matrix{Float64}, B::Matrix{Float64}, row::Integer, col::Integer, lda::Integer, ldb::Integer, mode::Integer)
    @assert lib_ref[] ≠ C_NULL "The C library has not been loaded"
    func = dlsym(lib_ref[], :add_mat_mat_inplace)

    ccall(func, Cvoid,
            (Ptr{Cdouble}, Ptr{Cdouble}, Cint, Cint, Cint, Cint, Cint),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(A)),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(B)),
            Cint(row), Cint(col), Cint(lda), Cint(ldb), Cint(mode))
end


function subMatMat(A::Matrix{Float64}, B::Matrix{Float64}, C::Matrix{Float64}, row::Integer, col::Integer, mode::Integer)
    @assert lib_ref[] ≠ C_NULL "The C library has not been loaded"
    func = dlsym(lib_ref[], :sub_mat_mat)

    ccall(func, Cvoid,
            (Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Cint, Cint, Cint),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(A)),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(B)),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(C)),
            Cint(row), Cint(col), Cint(mode))
end


function subMatMatInplace(A::Matrix{Float64}, B::Matrix{Float64}, row::Integer, col::Integer, lda::Integer, ldb::Integer, mode::Integer)
    @assert lib_ref[] ≠ C_NULL "The C library has not been loaded"
    func = dlsym(lib_ref[], :sub_mat_mat_inplace)

    ccall(func, Cvoid,
            (Ptr{Cdouble}, Ptr{Cdouble}, Cint, Cint, Cint, Cint, Cint),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(A)),
            Base.unsafe_convert(Ptr{Cdouble}, pointer(B)),
            Cint(row), Cint(col), Cint(lda), Cint(ldb), Cint(mode))
end

end # module 