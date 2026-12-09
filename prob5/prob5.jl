using LinearAlgebra, Random, Statistics

n = 256
Random.seed!(0)
A = randn(n, n)
A = A / opnorm(A)
A = A - 3 * I

function taylor_ss(A, m, j)
    A0 = A / 2^j
    B = A0
    T = I + A0
    for k in 2:m
        B = A0 * B / k
        T += B
    end

    for k in 1:j
        T = T^2
    end
    return T
end

taylor_ss(A, 1, 1)

m_list = 1:7
j_list = 0:7
E = exp(A)
for m in m_list
    for j in j_list
        time = [@elapsed taylor_ss(A, m, j) for _ in 1:100]
        T = taylor_ss(A, m, j)
        error = log10(opnorm(T - E))
        time = median(time)
        println("m = $m, j = $j: error: $error, time: $time")
    end
end


for i in 1:30
    T = taylor_ss(A, i, 0)
    time = [@elapsed taylor_ss(A, i, 0) for _ in 1:100]
    error = log10(opnorm(T - E))
    time = median(time)
    println("m = $i error: $error, time: $time")
end