module OperationsModule

using Printf
using ..TypesModule
using BenchmarkTools
using Base: summarysize

# Cライブラリ関数をインクルード
include("./cLib.jl")
using .cLib

# 丸めモードの定数
const FE_TONEAREST  = 0
const FE_UPWARD     = 1
const FE_DOWNWARD   = 2

export interval_matrix_multiply

# 区間行列積計算
function interval_matrix_multiply(A::TypesModule.IntervalMatrix, B::TypesModule.IntervalMatrix)
    a_row, a_col = size(A.inf)
    b_row, b_col = size(B.inf)

    max_row = max(a_row, b_row)
    max_col = max(a_col, b_col)

    if a_col ≠ b_row
        error("行列積の条件を満たしません: A($a_row×$a_col) * B($b_row×$b_col)")
    end

    C = TypesModule.IntervalMatrix(zeros(a_row, b_col), zeros(a_row, b_col))

    A_mid = getMid(A)
    A_rad = getRad(A_mid, A.inf, a_row, a_col)
    B_mid = getMid(B)
    B_rad = getRad(B_mid, B.inf, max_row, max_col)

    C_rad = getCRad(A_mid, A_rad, B_mid, B_rad)

    convInfSup(C, A_mid, B_mid, C_rad)

    return C
end

# 実数行列 * 区間行列
function interval_matrix_multiply(A::Matrix{Float64}, B::TypesModule.IntervalMatrix)
    a_row, a_col = size(A)
    b_row, b_col = size(B.inf)

    if a_col ≠ b_row
        error("行列積の条件を満たしません: A($a_row×$a_col) * B($b_row×$b_col)")
    end

    C = TypesModule.IntervalMatrix(zeros(a_row, b_col), zeros(a_row, b_col))

    # A * BでAが実数行列の場合
    # midA = AでありradA = ゼロ行列
    # すなわち
    # R = |midA| * radB + radA * (|midB| + radB)
    # が
    # R = A * radB
    # になる

    B_mid = getMid(B)
    B_rad = getRad(B_mid, B.inf, b_row, b_col)

    # radC用の領域を確保
    C_rad = zeros(a_row, b_col)

    mulMatMat(A, B_rad, C_rad, 
              a_row, b_col, a_col, 
              size(A, 1), size(B_rad, 1), size(C_rad, 1), 
              FE_UPWARD) # radC = A * radB
    
    convInfSup(C, A, B_mid, C_rad)

    return C
end

# 区間行列 * 実数行列
function interval_matrix_multiply(A::TypesModule.IntervalMatrix, B::Matrix{Float64})
    a_row, a_col = size(A.inf)
    b_row, b_col = size(B)

    if a_col ≠ b_row
        error("行列積の条件を満たしません: A($a_row×$a_col) * B($b_row×$b_col)")
    end

    C = TypesModule.IntervalMatrix(zeros(a_row, b_col), zeros(a_row, b_col))

    # A * BでBが実数行列の場合
    # midB = BでありradB = ゼロ行列
    # すなわち
    # R = |midA| * radB + radA * (|midB| + radB)
    # が
    # R = radA * B
    # になる

    A_mid = getMid(A)
    A_rad = getRad(A_mid, A.inf, a_row, a_col)

    # radC用の領域を確保
    C_rad = zeros(a_row, b_col)

    mulMatMat(A_rad, B, C_rad, 
              a_row, b_col, a_col, 
              size(A_rad, 1), size(B, 1), size(C_rad, 1),
              FE_UPWARD) # radC = radA * B
    
    convInfSup(C, A_mid, B, C_rad)

    return C
end

# 上端下端型から中心を計算
function getMid(intmat::TypesModule.IntervalMatrix)
    row, col = size(intmat.inf)
    sup_tmp  = copy(intmat.sup)

    addMatMatInplace(sup_tmp, intmat.inf, 
                     row, col, 
                     size(sup_tmp, 1), size(sup_tmp, 1),
                     FE_UPWARD)
    mulScalMat(0.5, sup_tmp, row, col, FE_UPWARD)

    return sup_tmp
end

# 上端下端型から半径を計算
function getRad(MidMatrix::Matrix, InfMatrix::Matrix, alloc_row::Int, alloc_col::Int)
    # 実際のデータサイズ
    data_row, data_col = size(MidMatrix)

    # 指定サイズでゼロ初期化
    tmp = zeros(alloc_row, alloc_col)

    # tmpの物理ストライド
    ld_tmp = size(tmp, 1)
    # InfMatrixの物理ストライド
    ld_inf = size(InfMatrix, 1)

    # データを左上に格納
    tmp[1:data_row, 1:data_col] .= MidMatrix

    subMatMatInplace(tmp, InfMatrix, 
                     data_row, data_col, 
                     ld_tmp, ld_inf,
                     FE_UPWARD)  # tmp = midA - Ainf
    return tmp
end

# 中心行列と半径行列からCの半径を計算
function getCRad(A_mid::Matrix, A_rad::Matrix, B_mid::Matrix, B_rad::Matrix)
    a_row, a_col = size(A_mid)
    b_row, b_col = size(B_mid)

    max_row = max(a_row, b_row)
    max_col = max(a_col, b_col)
    mid_tmp = zeros(max_row, max_col) # A,Bの両方に対応するため，大きなほうに合わせて確保
    tmp     = zeros(a_row, b_col)

    ld_b_rad = size(B_rad, 1)  # B_radの物理ストライド
    ld_mid  = size(mid_tmp, 1) # mid_tmpの物理ストライド

    mid_tmp[1:a_row, 1:a_col] .= abs.(A_mid)   # mid_tmp = |midA|
    mulMatMat(mid_tmp, B_rad, tmp, 
              a_row, b_col, a_col, 
              ld_mid, ld_b_rad, size(tmp, 1),
              FE_UPWARD) # tmp = |midA| * radB

    mid_tmp[1:b_row, 1:b_col] .= abs.(B_mid)  # mid_tmp = |midB|
    addMatMatInplace(mid_tmp, B_rad, 
                     b_row, b_col, 
                     ld_mid, ld_b_rad, 
                     FE_UPWARD)  # mid_tmp = |midB| + radB

    mulMatMat(A_rad, mid_tmp, B_rad, 
              a_row, b_col, a_col, 
              size(A_rad, 1), ld_mid, ld_b_rad, 
              FE_UPWARD) # radB (領域再利用) = radA * mid_tmp

    addMatMatInplace(tmp, B_rad, 
                     a_row, b_col, 
                     size(tmp, 1), ld_b_rad, 
                     FE_UPWARD) # tmp = tmp + radB

    return tmp
end

# 求めたCを上端下端型に変換
function convInfSup(C::TypesModule.IntervalMatrix, A_mid::Matrix, B_mid::Matrix, C_rad::Matrix)
    a_row, b_col = size(C_rad)

    tmp = zeros(a_row, b_col)

    mulMatMat(A_mid, B_mid, tmp, 
              a_row, b_col, size(A_mid, 2), 
              size(A_mid, 1), size(B_mid, 1), size(tmp, 1),
              FE_UPWARD)  # tmp = midA * midB
    addMatMatInplace(tmp, C_rad, 
                     a_row, b_col, 
                     size(tmp, 1), size(C_rad, 1),
                     FE_UPWARD) # tmp = tmp + radC
    C.sup .= tmp

    mulMatMat(A_mid, B_mid, tmp, 
              a_row, b_col, size(A_mid, 2),
              size(A_mid, 1), size(B_mid, 1), size(tmp, 1),
              FE_DOWNWARD) # tmp = midA * midB
    subMatMatInplace(tmp, C_rad, 
                     a_row, b_col, 
                     size(tmp, 1), size(C_rad, 1),
                     FE_DOWNWARD) # tmp = tmp - radC
    C.inf .= tmp

    return C
end

# 区間行列 + 区間行列
function Base.:+(A::TypesModule.IntervalMatrix, B::TypesModule.IntervalMatrix)
    row, col = size(A.inf)
    inf = zeros(row, col)
    sup = zeros(row, col)

    addMatMat(A.sup, B.sup, sup, row, col, FE_UPWARD)
    addMatMat(A.inf, B.inf, inf, row, col, FE_DOWNWARD)

    return TypesModule.IntervalMatrix(inf, sup)
end

# 区間行列 - 区間行列
function Base.:-(A::TypesModule.IntervalMatrix, B::TypesModule.IntervalMatrix)
    row, col = size(A.inf)
    inf = zeros(row, col)
    sup = zeros(row, col)

    subMatMat(A.sup, B.inf, sup, row, col, FE_UPWARD)
    subMatMat(A.inf, B.sup, inf, row, col, FE_DOWNWARD)

    return TypesModule.IntervalMatrix(inf, sup)
end

# 区間行列 * 区間行列
function Base.:*(A::TypesModule.IntervalMatrix, B::TypesModule.IntervalMatrix)
    return interval_matrix_multiply(A, B)
end

# 実数行列 * 区間行列
function Base.:*(A::Matrix{Float64}, B::TypesModule.IntervalMatrix)
    return interval_matrix_multiply(A, B)
end

# 区間行列 * 実数行列
function Base.:*(A::TypesModule.IntervalMatrix, B::Matrix{Float64})
    return interval_matrix_multiply(A, B)
end

end # module
