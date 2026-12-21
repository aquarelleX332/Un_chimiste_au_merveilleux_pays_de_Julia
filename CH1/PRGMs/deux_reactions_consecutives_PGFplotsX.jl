/* decomposition_ethane_ordre_1_PGFPlotsX.jl */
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

ENV["GKS_ENCODING"]="utf-8"

function reaction_elementaire_consecutive!(du,u,p,t)
    du[1] = -6.3 * u[1]
    du[2] = 6.3 * u[1] - 0.28 * u[2]
    du[3] = 0.28 * u[2]
end

u0 = [1.0;0.0;0.0]
tspan = (0.0,5.0)
probleme = ODEProblem(reaction_elementaire_consecutive!,u0,tspan)
solution = solve(probleme,Tsit5(),reltol=1e-8,abstol=1e-8)

v1 = [];
v2 = [];
v3 = [];
for i in eachindex(solution.u)
    push!(v1,solution.u[i][1])
    push!(v2,solution.u[i][2])
    push!(v3,solution.u[i][3])
end


v1_temps = PlotInc(Table(solution.t,v1))
v2_temps = PlotInc(Table(solution.t,v2))
v3_temps = PlotInc(Table(solution.t,v3))
v1_legend = LegendEntry(L"\mathrm{[A]}/\mathrm{[A]}_0")
v2_legend = LegendEntry(L"\mathrm{[B]}/\mathrm{[A]}_0")
v3_legend = LegendEntry(L"\mathrm{[C]}/\mathrm{[A]}_0")

push!(PGFPlotsX.CUSTOM_PREAMBLE, raw"\usepackage{amsmath}") #permet d'utiliser la commande lualatex
p = @pgf Axis(
    {
            xlabel = label = L"\text{Temps} ($\times 10^{-3}\ \mathrm{s}$)",
            ylabel = L"\mathrm{[X]}/\mathrm{[A]}_0",
            no_markers, xmajorgrids, ymajorgrids,
    },
    v1_temps, v1_legend,
    v2_temps, v2_legend,
    v3_temps, v3_legend
)

pgfsave("$HOME/CH1/Figures/deux_reactions_consecutives.tex",p)
pgfsave("$HOME/CH1/Figures/deux_reactions_consecutives.pdf",p)
