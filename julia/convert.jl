module ConvertModule

using ..TypesModule

export to_interval_matrix, to_elementwise_matrix

function to_interval_matrix(mat::Matrix)
    
    row, col = size(mat)
    
    # 下端行列と上端行列を初期化
    inf_matrix = zeros(row, col)
    sup_matrix = zeros(row, col)
    
    # 各要素のinf, supを対応する行列に格納
    for i in 1:row
        for j in 1:col
            inf_matrix[i, j] = mat[i, j].inf
            sup_matrix[i, j] = mat[i, j].sup
        end
    end

    return TypesModule.IntervalMatrix(inf_matrix, sup_matrix)
end

function to_elementwise_matrix(imat::TypesModule.IntervalMatrix)
    
    row, col = size(imat.inf)
    
    mat = zeros(TypesModule.Interval, row, col)

    for i in 1:row
        for j in 1:col
            mat[i, j].inf = imat.inf[i, j]
            mat[i, j].sup = imat.sup[i, j]
        end
    end

    return mat
end

end # module 