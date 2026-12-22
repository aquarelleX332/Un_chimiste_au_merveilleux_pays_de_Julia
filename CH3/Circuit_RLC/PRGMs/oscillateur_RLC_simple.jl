/* oscillateur_RLC_simple.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/


# oscillateur RLC avec amortissement
using OrdinaryDiffEq, Plots

# constantes
R = 0.5       # en Ω 
C = 0.2       # en μF 330
L = 1         # en mH 

# conditions initiales
u₀ = [0,π/2]    #pour Ι et dΙ, respectivement
tspan = (0,8π)  #8 cycles

# definition du probleme
function circuitRLCsimple(du,u,p,t)
    Ι = u[1]
    dΙ = u[2]
    du[1] = dΙ
    du[2] = -Ι/(L*C) - R*(dΙ/L)
end

# passage au solveur
prob = ODEProblem(circuitRLCsimple, u₀, tspan)
sol = solve(prob,Tsit5())

# plot
plot(sol,linewidth=2,title ="Circuit RLC", xaxis = "Temps", yaxis = "Amplitude", label = ["I" "dI"])
savefig("$HOME/Julia/CH3/circuit_RLC_amorti.pdf")
