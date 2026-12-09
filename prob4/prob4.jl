using LinearAlgebra, LaTeXStrings, Plots

function jordan_method(A, f)
  D, V = eigen(A)
  F = diagm(f.(D))
  return V * F * inv(V)
 end 

exact_A(ε)= [exp(π) (exp(π+ε)-exp(π))/ε; 0 exp(π+ε) ]

A(ε) = [π 1; 0 π+ε]

plot()
ε_list = 10 .^ range(-10,stop=-1,length=50)
norms = []

for ε ∈ ε_list
  F = jordan_method(A(ε), exp)
  fA = exact_A(ε)
  push!(norms, opnorm(fA-F))
end

plot(ε_list, norms, xlabel="ε", legend=:none, ylabel=L"$||f(A)-F||$", xscale=:log10, yscale=:log10, ylims=(10e-15,1))

savefig("plot")
