/* decomposition_ethane_ordre_1_PGFPlotsX.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/


"""
du/dt=-ku cinétique de décomposition thermique de l'éthane
solution analytique u=u0*exp(-kt)
condition initiale u0=1
échelle de temps réduite pour graphique à 0-10
 => k_modif=k*1000
"""

using DifferentialEquations
using PGFPlotsX
using LaTeXStrings

k = 5.36e-4
k_modif = k * 1000.0

#solution analytique
t = range(0; stop = 10.0, length =100)
solution_exacte =  exp.(-k_modif * t)
t_half = log(2) / k_modif

#solution numérique
equation(u,p,t) = -k_modif * u
u0 = 1.0
tspan = (0.0,10.0)
probleme = ODEProblem(equation,u0,tspan)
solution = solve(probleme, Tsit5(), reltol=1e-8, abstol=1e-8)

#solution contient deux tableaux
x = solution.t
y = solution.u

push!(PGFPlotsX.CUSTOM_PREAMBLE, raw"\usepackage{amsmath}") #permet d'utiliser la commande lualatex
p = @pgf Axis(
    {
        xlabel = L"\text{Temps} ($\times 10^{-3}\ \mathrm{s}$)",
        ylabel   = L"\mathrm{[C}_2\mathrm{H}_6\mathrm{]}/\mathrm{[C}_2\mathrm{H}_6\mathrm{]}_0",
        xmajorgrids, ymajorgrids,
    },

    Plot(#solution solveur
        {
            color = "red", style = { ultra_thick },
        },
        Coordinates(x,y)
    ),
    LegendEntry("Tsit5"),

    Plot(#solution analytique
        {
            color = "blue",
        },
        Coordinates(t, solution_exacte)
    ),
    LegendEntry("Analyt."),
    HLine({ dashed, blue }, 0.5),
    VLine({ dashed, blue }, t_half)
)

pgfsave("$HOME/CH1/Figures/decomposition_ethane.tex", p)
pgfsave("$HOME/CH1/Figures/decomposition_ethane.pdf", p)
