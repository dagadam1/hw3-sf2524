using LinearAlgebra

function naive_hessenberg_red(A)
    # A naive inefficient way of carrying out
    # the hessenberg reduction
    #
    n=size(A, 1)
    t0 = Int(time_ns())
    for k=1:(n-2)
        x = A[(k+1):n, k]
        p = -sign(x[1])
        alpha = p * norm(x)
        z = x
        z[1] -= alpha
        u = z / norm(z)
        P1=I-2*u*u'
        P0=Matrix{Float64}(I, k, k)
        P=[P0 zeros(k, n-k); zeros(n-k, k) P1]  # Equation (2.5) in lecture notes
        PA=P*A
        # PA should have zeros below the second off-diagonal in column k as described on page 6 in lecture notes.
        A=PA*P'
        # A should have the same zero-structure as PA
    end
    naive_hessenberg_time = (Int(time_ns()) - t0) / 1e9
    return H=A, naive_hessenberg_time # should be a hessenberg matrix with same eigenvalues as input A
end

#= A=rand(5, 5)
H=naive_hessenberg_red(A); =#


