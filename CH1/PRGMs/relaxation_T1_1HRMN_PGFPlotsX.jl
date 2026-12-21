/* relaxation_T1_1HRMN_PGFPlotsX.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/

using DifferentialEquations
using PGFPlotsX
using LaTeXStrings

#données
t1 = 0.92 #temps de relaxation en s

#données pour la solution analytique
t = range(0; stop = 5, length = 100)
solution_exacte = 1 .- 2 * exp.(-t / t1)

#EDO
equation(u,p,t) = (1 / t1) * (1.0 - u)
u0 = -1.0
tspan = (0.0,5.0)
probleme = ODEProblem(equation,u0,tspan)
solution = solve(probleme, Tsit5(), reltol=1e-8, abstol=1e-8)

#solution contient 2 tableaux à séparer
x = solution.t
y = solution.u


push!(PGFPlotsX.CUSTOM_PREAMBLE, raw"\usepackage{amsmath}") #permet d'utiliser la commande lualatex
p = @pgf Axis(
    {
        xlabel = L"\text{Temps (s)}", ylabel = L"\mathrm{M}_z / \mathrm{M}_0",
        xmajorgrids, ymajorgrids,
        legend_pos = "south east"
    },
    Plot(#Tsit5
        {
            color = "red", style = { ultra_thick },
        },
        Coordinates(x,y)
    ),
        LegendEntry("Tsit5"),
    Plot(
        {
            color = "blue"
        },
        Coordinates(t, solution_exacte)
    ),
        LegendEntry("Analyt.")
)

pgfsave("$HOME/CH1/Figures/relaxation_T1_1HRMN_PGFPLotsX.tex",p)
pgfsave("$HOME/CH1/Figures/relaxation_T1_1HRMN_PGFPlotsX.pdf",p)

