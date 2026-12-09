using LinearAlgebra, LaTeXStrings, Plots, Statistics
include("schur_parlett.jl")

alpha = 3
beta = 4

A1 = [1.1 4.1 4;
    alpha -1 3;
    -1 4 beta]

println(schur_parlett(A1, z -> sin(z)))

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


schur_parlett(rand(5, 5), z -> z^4)
naive_power(rand(5, 5), 2)

A = rand(100, 100) + 1im * rand(100, 100);
A = A / norm(A);



naive_times = []
schur_times = []

N_list = [1, 25, 50, 75, 100, 125, 150, 175, 200]
for N in N_list
    println(N)
    naive_time = [@elapsed naive_power(A, N) for _ in 1:10]
    push!(naive_times, median(naive_time))
    schur_time = [@elapsed schur_parlett(A, z -> z^N) for _ in 1:10]
    push!(schur_times, median(schur_time))
end

p = scatter(N_list, naive_times,
    label="Naive",
    marker=:xcross,
    color=:black,
    xlabel="N",
    ylabel="CPU time",
    title="Naive Power Method vs Schur-Parlett Method"
)
scatter!(p, N_list, schur_times,
    label="Schur-Parlett",
    color=:red
)
display(p)
savefig("prob3/prob3_comparison")