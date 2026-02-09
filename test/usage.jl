include("./julia/IntervalMatrixMain.jl")
using .IntervalMatrixMain
using BenchmarkTools

#----------------------------------------
# n × n の区間行列積を1回実行
#----------------------------------------
function run_trial(n)
    println("=== Running test for n = $n ===")

    # 区間行列の生成
    r1 = rand(n, n); r2 = rand(n, n)
    A_inf = min.(r1, r2)
    A_sup = max.(r1, r2)

    r3 = rand(n, n); r4 = rand(n, n)
    B_inf = min.(r3, r4)
    B_sup = max.(r3, r4)

    A = IntervalMatrix(A_inf, A_sup)
    B = IntervalMatrix(B_inf, B_sup)

    # 区間行列積の実行
    bench = @benchmark result = $A * $B

    # メモリ情報を表示
    time = minimum(bench)
    mem_R = minimum(bench.memory)
    println(time)
    println("一時メモリ = $(mem_R/1024/1024/1024) GiB")
    println("=== Finished test for n = $n ===")
end

#----------------------------------------
# メイン処理部
#----------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 1
        n = parse(Int, ARGS[1])
        run_trial(n)
    else
        println("Usage:")
        println("  julia usage.jl [n]")
        println("Example:")
        println("  julia usage.jl 15000")
        exit(1)
    end
end
