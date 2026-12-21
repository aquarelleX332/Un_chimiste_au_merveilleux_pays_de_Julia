/* deux_reactions_consecutives_PGFPlotsX.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/

"""
Calcul de l'évolution des [X] et [Y] en fonction du temps
Cas d'un brusselator avec k1 = k2 = k3 = k4 =1 avec [B] = 3 et [A] = 1
Condition sinitiales: [X]0 = [Y]0 = 1
"""

using DifferentialEquations, PGFPlotsX, LaTeXStrings

function brusselator!(du,u,p,t)
    du[1] = 1 + (u[1]^2 * u[2]) - 4 * u[1]
    du[2] = 3 * u[1] - (u[1]^2 * u[2])
end

u0 = [1.0;1.0]
tspan = (0.0,50.0)

probleme = ODEProblem(brusselator!,u0,tspan)
solution = solve(probleme,Tsit5(),reltol=1e-8,abstol=1e-8)

v1 = [];
v2 = [];
for i in eachindex(solution.u)
    push!(v1,solution.u[i][1])
    push!(v2,solution.u[i][2])
end

v1_temps = PlotInc(Table(solution.t,v1))
v2_temps = PlotInc(Table(solution.t,v2))
v1_legend = LegendEntry(raw"[X]")
v2_legend = LegendEntry(raw"[Y]")

push!(PGFPlotsX.CUSTOM_PREAMBLE, raw"\usepackage{amsmath}") #permet d'utiliser la commande lualatex
p = @pgf Axis(
    {
    xlabel = L"\text{Temps (u.a)}", ylabel = L"\text{Concentrations (u.a)}",
    no_markers, xmajorgrids, ymajorgrids,
    },
    v1_temps, v1_legend,
    v2_temps, v2_legend
)

pgfsave("$HOME/Julia/CH2/Figures/brusselator2.tex", p)
pgfsave("$HOME/Julia/CH2/Figures/brusselator2.pdf", p)
