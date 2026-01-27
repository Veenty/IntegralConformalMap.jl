using IntegralConformalMap
using CairoMakie
using BenchmarkTools
using ComplexPlots


function NewtonSolve(γ, γ′, s₀, z )

    #We want to solve f(s) = γ(s) - z = 0
    s = s₀
    for iter = 1:10
        f_s = γ(s) - z
        f′_s = γ′(s)
        Δs = - f_s / f′_s
        s += real(Δs)
        if abs(Δs) < 1e-14
            return real(s)    

        end

    end

    return real(s)
    error("Newton's method did not converge")


end


function NewtonMinimizer(f, f′, f′′, s₀, z; maxiter = 10)


    #We want to minimize ||f(z) - z||^2
    s = s₀
    for iter = 1:maxiter
        F_s = f(s) - z
        F′_s = f′(s)
        F″_s = f′′(s)
        grad = 2*real( conj(F_s)*F′_s )
        hess = 2*( abs(F′_s)^2 + real( conj(F_s)*F″_s ) )
        Δs = - grad / hess
        s += real(Δs)
        if abs(Δs) < 1e-14
            return real(s)
        end

    end

    return real(s)

end



NewtonSolve(γ, γ′, 0.5, γ(0.5+0.01) )
NewtonMinimizer(γ, γ′, γ′′, 0.5, γ(0.5+0.01); maxiter = 10)

ϵ = 0.25
k = 5
γ = s-> exp.(2π*1im*s)*(1 +ϵ*cos(2π*k*s)  )
γ′ = s-> 2π*1im*exp.(2π*1im*s)*(1 + ϵ*cos(2π*k*s)  + 1im*ϵ*k*sin(2π*k*s)  )
γ′′ = s-> -4*π^2*exp.(2π*1im*s)*(1 + ϵ*(k^2 +1)*cos(2π*k*s)  + 2im*ϵ*k*sin(2π*k*s)  )

N = 100
γ_disc = γ.(range(0,1,length=N+1)[1:end-1])
f, f′, f⁻¹ =  ConformalMapConstructor( γ_disc; L=1. , α = 2)




#Testing Inverse Map
∂Ω = collect(0:0.001:1)[2:end-1] .|> γ
G_∂Ω = similar(∂Ω)
f⁻¹(G_∂Ω, ∂Ω)
maximum(abs.( (G_∂Ω .|> abs) .- 1) )