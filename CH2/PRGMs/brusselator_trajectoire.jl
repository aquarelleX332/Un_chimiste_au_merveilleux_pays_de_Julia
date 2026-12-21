/* brusselator_trajectoire.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/


"""
Calcul de la trajectoire d'un brusselator
Conditions de simulation: voir le code brusselator.jl
"""

using DifferentialEquations, PGFPlotsX, LaTeXStrings

function brusselator!(du,u,p,t)
    du[1] = 1 + u[1]^2 * u[2] - 4 * u[1]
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

push!(PGFPlotsX.CUSTOM_PREAMBLE, raw"\usepackage{amsmath}") #permet d'utiliser la commande lualatex
p = @pgf Axis(
    {
    xlabel = L"\text{[X]\ (u.a)}", ylabel = L"\text{[Y]\ (u.a)}",
    no_markers
    },
    Plot(
    {
        color = "blue",
    }, Coordinates(v1, v2)
    )
)

pgfsave("$HOME/Julia/CH2/Figures/brusselator_trajectoire.tex", p)
pgfsave("$HOME/Julia/CH2/Figures/brusselator_trajectoire.pdf", p)
