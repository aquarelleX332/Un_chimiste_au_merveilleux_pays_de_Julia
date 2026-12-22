/* decomposition_ethane_ordre_1_PGFPlotsX.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/


# Schrödinger puits à 1D avec une particule de masse m
using OrdinaryDiffEqRKN, Plots

#Parameters
E = 9.9                 #première solution paire

#Initial Conditions
x₀ = [0.0]              #valeur de ψ à x = 0.0 (= -l/2)
dx₀ = [1.0]             #valeur de dψ à x = 0.0 (= -l/2)
                        #c'est relatif: seule l'amplitude de ψ change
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
                        framestyle = :box, label = "1ère sol. paire")
savefig("$HOME/Julia/CH3/Schrodinger-1D/schrodinger_1D_prem_sol_paire.pdf")
