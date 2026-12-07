using MAT, Plots, LinearAlgebra, LaTeXStrings
include("create_adjacency.jl")

W=68
H=82
length = 288

X = matread("mysterious_images.mat")["X"]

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

# (c)
A=create_adjacency(X, 0)

# subgraph centrality for node i is s[i]
s=diag(exp(A))
s_perm=sortperm(s)

# 5 most central
most_central=[plot_image(reshape(X[:, i], W, H); title=L"$s_i=%$(s[i])$") for i ∈ s_perm[end:-1:(end-4)]]

fig = plot(most_central..., layout=(3, 2))
savefig("most_central")

# 5 least central
least_central=[plot_image(reshape(X[:, i], W, H); title=L"$s_i=%$(s[i])$") for i ∈ s_perm[1:5]]

fig = plot(least_central..., layout=(3, 2))
savefig("least_central")
