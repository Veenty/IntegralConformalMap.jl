using IntegralConformalMap
using CairoMakie
using BenchmarkTools
using ComplexPlots


ϵ = 0.25
k = 5
γ = s-> exp.(2π*1im*s)*(1 +ϵ*cos(2π*k*s)  )


N = 100
γ_disc = γ.(range(0,1,length=N+1)[1:end-1])
f, f′, f⁻¹ =  ConformalMapConstructor( γ_disc; L=1. , α = 1)

#First Check, Disc to curve

∂D = collect(0:0.001:2π)[2:end-1] .|> cis

F_∂D = similar(∂D)
f(F_∂D, ∂D)
scatter(vec(F_∂D), markersize = 4, color = :red)
scatter!(vec(γ_disc))
current_figure()

#Second Check, curve to Disc
∂Ω = collect(0:0.001:1)[2:end-1] .|> γ
G_∂Ω = similar(∂Ω)
f⁻¹(G_∂Ω, ∂Ω)
scatter(vec(G_∂Ω), markersize = 4, color = :red)
scatter!(vec(collect(0:0.1:2π)[1:end-1] .|> cis))
current_figure()

function f_(ζ)
    # if abs(ζ) >1
    #     return NaN + im*NaN
    # end
    F = [ζ]
    f(F, [ζ])
    return F[1]
end


function f⁻¹_(z)
    G = [z]
    f⁻¹(G, [z])
    return G[1]
end


# f_(0.5im)


fig =Figure()
ax = Axis(fig[1,1])
zplot!(ax, z -> f⁻¹_(z), [-2, 2], [-2, 2],800)
scatter!(ax, vec(γ_disc))
fig



#Plot grid
fig_grid_circle = Figure(size = (800, 400))
ax1 = Axis(fig_grid_circle[1,1])
ax2 = Axis(fig_grid_circle[1,2])
#parallel lines
vertical_lines = collect(-1:0.1:1)[2:end-1]
dense_line = collect(-1:0.001:1)
for i in eachindex(vertical_lines)
    ζ =  vertical_lines[i] .+ 1im*dense_line
    ζ_restricted = ζ[abs.(ζ) .<= 1 ]
    lines!(ax1, vec(ζ_restricted), linewidth = 3)
    F = similar(ζ_restricted)
    f(F, ζ_restricted)
    lines!(ax2, vec(F), linewidth = 3)
end

#horizontal lines
horizontal_lines = collect(-1:0.1:1)[2:end-1]
for i in eachindex(horizontal_lines)
    ζ =  dense_line .+ 1im*horizontal_lines[i]
    ζ_restricted = ζ[abs.(ζ) .<= 1 ]
    lines!(ax1, vec(ζ_restricted), linewidth = 3)
    F = similar(ζ_restricted)
    f(F, ζ_restricted)
    lines!(ax2, vec(F), linewidth = 3)
end

fig_grid_circle