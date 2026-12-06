using LinearAlgebra, LaTeXStrings, Plots
include("naive_hessenberg_red.jl")
include("../prob1/alpha_example.jl")

function hessenberg_red(A)
    n=size(A, 1)

    t0 = Int(time_ns())
    for k=1:(n-2)
        x = A[(k+1):n, k]
        p = -sign(x[1])
        alpha = p * norm(x)
        z = x
        z[1] -= alpha
        u = z / norm(z)
        A[k + 1:n, k:n] = A[k + 1:n, k:n] - 2 * u * (u' * A[k + 1:n, k:n])
        A[1:n, k + 1:n] = A[1:n, k + 1:n] - 2 * (A[1:n, k + 1:n] * u) * u'
    end
    hessenberg_time = (Int(time_ns()) - t0) / 1e9
    return H = A, hessenberg_time
end

# load functions
naive_hessenberg_red(rand(4, 4));
hessenberg_red(rand(4, 4));


m = [10, 100, 200, 300, 400]


for n in m
    A = alpha_example(1, n)
    H1, time1 = naive_hessenberg_red(A)
    H2, time2 = hessenberg_red(A)
    println(time1, " ", time2)
end



# shift d)

function QR_shifted(A, sigma)
    n = size(A, 1)
    A_shifted = A - sigma * I
    Q, R = qr(A_shifted)
    return Q, R
end


epsilons = [0.4, 0.1, 0.01, 0.001, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 0]

for eps in epsilons
    A = [3 2; eps 1]
    Q_shifted, R_shifted = QR_shifted(A, A[2, 2])
    Q, R = qr(A)

    H_shifted = Q_shifted' * A * Q_shifted
    H = Q' * A * Q

    println("H_2_1: ", abs(H[2,1]), ", H_shifted_2_1: ", H_shifted[2,1])
end