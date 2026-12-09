using MAT, Plots, LinearAlgebra, LaTeXStrings, Statistics
include("create_adjacency.jl")

W=68
H=82
length = 288

const X = matread("mysterious_images.mat")["X"]

x = X[:, 15]
myimage = reshape(x, W, H)

plot_image(im, args...; kwargs...) = heatmap(im, yflip=true, ratio=:equal, colorbar=false, axis=false, framestyle=:none, colormap=:grays, args...; kwargs...)

# (a)
# plot_image(myimage)
# savefig("image")

# (b)
# anim = @animate for i ∈ 1:length
#   plot_image(reshape(X[:, i], W, H))
# end

# gif(anim, "animation.gif", fps=30)

A=create_adjacency(X, 0)

# (e)
# subgraph centrality for node i is s[i]
s=diag(exp(A))
time = [@elapsed exp(A) for _ in 1:50]
@show time
@show median(time), std(time)
s_perm=sortperm(s)
estrada = sum(s)
@show estrada

# 5 most central
most_central=[plot_image(reshape(X[:, i], W, H); title=L"$s_i=%$(s[i])$") for i ∈ s_perm[end:-1:(end-4)]]

fig = plot(most_central..., layout=(3, 2))
savefig("most_central")

# 5 least central
least_central=[plot_image(reshape(X[:, i], W, H); title=L"$s_i=%$(s[i])$") for i ∈ s_perm[1:5]]

fig = plot(least_central..., layout=(3, 2))
savefig("least_central")

# (f)
function trunc_taylor_exp(A)
  A² = A * A
  A³ = A² * A
  return I + (1/2)*A² + (1/6)*A³
end

s_t = diag(trunc_taylor_exp(A))
taylor_time = [@elapsed trunc_taylor_exp(A) for _ in 1:50]
# @show taylor_time
@show median(taylor_time), std(taylor_time)
s_perm_t=sortperm(s_t)
# 5 most central
most_central_t=[plot_image(reshape(X[:, i], W, H); title=L"$s_i=%$(s[i])$") for i ∈ s_perm_t[end:-1:(end-4)]]

fig = plot(most_central_t..., layout=(3, 2))
savefig("most_central_taylor")

# 5 least central
least_central_t=[plot_image(reshape(X[:, i], W, H); title=L"$s_i=%$(s[i])$") for i ∈ s_perm_t[1:5]]

fig = plot(least_central_t..., layout=(3, 2))
savefig("least_central_taylor")


# find first differing image
# println(s_perm, s_perm_t)
first_diff_idx = findlast(s_perm .!= s_perm_t) # last because these are smallest to largest
println("First differing image is number $(size(s_perm)[1]-first_diff_idx+1) in the ordering from largest to smallest s_i")
#
# find last differing image
first_diff_idx = findfirst(s_perm .!= s_perm_t) # last because these are smallest to largest
println("First differing image is number $(first_diff_idx) in the ordering from smallest to largest s_i")
