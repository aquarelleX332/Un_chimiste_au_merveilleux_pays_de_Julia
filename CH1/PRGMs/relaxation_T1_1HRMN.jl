/* relaxation_T1_1HRMN.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/

"""
Ce programme décrit la cinétique de relaxation spin-réseau
en ¹H-RMN.
Une comparaison est établie entre la solution analytique et
une résolution numérique à l'aide du solveur Tsit5()
"""

using DifferentialEquations, Plots

#------------------------ données (système S.I.) -------------
t₁ = 0.92 # temps de relaxation (s)
u₀ = -1.0 # valeur normalisée à H₀
tspan = (0.0,5.0) # échelle de temps (s)

#-------------------------------------------------------------
equation(u,p,t) = (1/t₁)*(1.0-u)

#------------------------ résolution numérique ---------------
probleme = ODEProblem(equation,u₀,tspan)
solution = solve(probleme, Tsit5(), reltol=1e-8, abstol=1e-8)

#------------------------ graphiques -------------------------
plot(solution)
plot!(solution.t, t->1.0-(2.0*exp(-t/t₁)))
savefig("$HOME/Julia/CH1/Figures/relaxation_T1-1HRMN_2.pdf")
