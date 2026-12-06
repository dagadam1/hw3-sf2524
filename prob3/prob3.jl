using LinearAlgebra, LaTeXStrings, Plots
include("schur_parlett.jl")

alpha = 3
beta = 4

A1 = [1.1 4.1 4;
    alpha -1 3;
    -1 4 beta]

schur_parlett(A1, z -> sin(z))


# b)

function naive_power(A, N)
    B = A

    t0 = Int(time_ns())
    for i in 1:(N-1)
        B = B * A
    end
    time = (Int(time_ns()) - t0) / 1e9
    return B, time
end


schur_parlett(rand(5, 5), z -> z^2)
naive_power(rand(5, 5), 2)

A = rand(100, 100) + 1im * rand(100, 100);
A = A / norm(A);

B = A



naive_times = []
schur_times = []

N_list = 1:200
for N in N_list
    _, naive_time = naive_power(B, N)
    push!(naive_times, naive_time)


    _, schur_time = schur_parlett(B, z -> z^N)
    push!(schur_times, schur_time)
end

p = plot(N_list, naive_times,
    label="Naive", xlabel="N", ylabel="CPU time", title="Naive Power Method vs Schur-Parlett Method")
plot!(p, N_list, schur_times,
    label="Schur-Parlett")
display(p)
savefig("prob3/prob3_comparison")