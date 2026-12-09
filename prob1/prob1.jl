using LinearAlgebra
using Plots
using LaTeXStrings
include("alpha_example.jl")

errfun(A) = maximum(abs.(tril(A, -1)))
tol = 1e-10

function QR_method(A, tol)
    A0 = A
    U0 = I
    iter = 0
    T = 0
    while errfun(A0) > tol
        Q, R = qr(A0)
        A0 = R * Q
        U0 = U0 * Q
        iter += 1
        T = A0
    end
    return T, U0, iter
end

alphas = 10 .^ range(1, 5, length=100)
iterations = []
predicted = []

for i in alphas
    println(i)
    A = alpha_example(i, 20)
    _, _, iter = QR_method(A, tol)
    push!(iterations, iter)
    lambda = sort(abs.(eigvals(A)))
    beta = abs(lambda[end-1]) / abs(lambda[end])
    push!(predicted, log(tol) / log(beta))
end

p = plot(alphas, iterations,
    color=:tomato,
    xscale=:log10,
    xlabel=L"\alpha",
    ylabel="iterations",
    title="QR Method Iterations vs Alpha",
    label="Number of Iterations",
    xlims=(10, 1e5)
)

plot!(alphas, predicted,
    color=:blue,
    label="Predicted Number of Iterations",
    line=:dashdot)

display(p)
savefig(p, "prob1/QR_iterations_vs_alpha.png")



