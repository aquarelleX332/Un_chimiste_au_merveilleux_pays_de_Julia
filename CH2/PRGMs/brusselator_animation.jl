/* deux_reactions_consecutives_PGFPlotsX.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/

"""
Code pour l'annimation du  cycle limite d'un Brusselator
"""

using DifferentialEquations, Plots

Base.@kwdef mutable struct Brusselator
    dt::Float64 = 0.02
    σ::Float64 = 4
    β::Float64 = 3
    ρ::Float64 = 1
    x::Float64 = 1
    y::Float64 = 1
end

function DiffEqBase.step!(b::Brusselator)
    dx = b.ρ + (b.x*b.x*b.y) - (b.σ*b.x);     b.x += b.dt * dx
    dy = b.β * b.x - (b.x*b.x*b.y);           b.y += b.dt * dy
end

attractor = Brusselator()

#initialisation graphe 2D avec une série vide
push!(PGFPlotsX.CUSTOM_PREAMBLE, raw"\usepackage{amsmath}") #permet d'utiliser la commande lualatex
plt = plot(
    1, framestyle=:box,
    xlabel="[X] u.a.", ylabel="[Y] u.a.",
    xlim=(0.0,4), ylim=(0.0,5),
    lab = "Attracteur"
)
# créer un gif animé en injectant les nouveaux pts dans le graphe
# tout les 5 images
anim = @gif for i = 1:1000
    step!(attractor)
    push!(plt, attractor.x, attractor.y)
end every 5
