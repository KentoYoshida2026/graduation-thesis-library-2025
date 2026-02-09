module TypesModule

export Interval

# 区間型の定義
mutable struct Interval
    inf::Float64
    sup::Float64

    function Interval(inf::Float64, sup::Float64)
        new(inf, sup)
    end
end

# zero関数の定義
Base.zero(::Type{Interval}) = Interval(0.0, 0.0)


export IntervalMatrix

# 区間行列の定義
mutable struct IntervalMatrix
    inf::Matrix{Float64}  # 下端行列
    sup::Matrix{Float64}  # 上端行列
    
    function IntervalMatrix(inf::Matrix{Float64}, sup::Matrix{Float64})
        if size(inf) ≠ size(sup)
            error("下端行列と上端行列のサイズが一致しません")
        end
        new(inf, sup)
    end
end

end # module 