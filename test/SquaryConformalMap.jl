using IntegralConformalMap
using CairoMakie
using BenchmarkTools
using ComplexPlots


#supperEllipse parametrization

α = 0.8
γ = s-> sign(cos(2π*s))*abs(cos(2π*s))^α + 1im*sign(sin(2π*s))*abs(sin(2π*s))^α

∂Ω = collect(0:0.001:1)[1:end-1] .|> γ

scatter(vec(∂Ω), markersize = 4, color = :blue)


N = 200
γ_disc = γ.(range(0,1,length=N+1)[1:end-1])
f, f′, f⁻¹ =  ConformalMapConstructor( γ_disc; L=1. , α = 1)
