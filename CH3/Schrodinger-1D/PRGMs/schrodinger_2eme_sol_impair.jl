# Simple Harmonic Oscillator Problem
using OrdinaryDiffEqRKN, Plots

#Parameters
E = 158.0

#Initial Conditions
x₀ = [0.0]              #valeur de ψ à x = 0.0
dx₀ = [1.0]             #valeur de dψ à x = 0.0
                        #c'est relatif: seul l'amplitude de ψ change
tspan = (-0.5, 0.5)     #échelle des x (u.a) de -0.5 à +0.5

#Define the problem
function schrodingerbox1D(ddψ,dψ,ψ,E,t)
    ddψ .= -E * ψ
end

#Pass to solvers
prob = SecondOrderODEProblem(schrodingerbox1D, dx₀, x₀, tspan, E)
sol = solve(prob, DPRKN6())

#Plot
plot(sol, vars=[2], linewidth=2, xaxis = "x (u.a)", yaxis = "ψ(x)",
                        framestyle = :box, label = "2ème sol. impaire")
savefig("/home/aquarelle/schrodinger_1D_2eme_sol_impaire.pdf")
