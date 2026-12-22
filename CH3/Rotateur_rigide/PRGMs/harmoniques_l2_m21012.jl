/* decomposition_ethane_ordre_1_PGFPlotsX.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/


"""
Ce code utilise SphéricalHarmonics pour calculer les lobes
dans le cas d'un rotateur avec l = 2 et m = -2, -1, 0, 1, 2
Le PRGM harmoniques_l3_m3210123.jl est un exercice supplémentaire
"""

using SphericalHarmonics, Plots, LaTeXStrings

# ------------------------------------------------------------
# Grille angulaire physique : θ ∈ [0, π], φ ∈ [0, 2π]
# ------------------------------------------------------------
N     = 120
theta = range(0, π,   length = N)   # colatitude
phi   = range(0, 2π,  length = N)   # azimut

# ------------------------------------------------------------
# Calcul : un seul appel à computeYlm par point de grille,
# puis extraction de tous les m ∈ [-l, l]
# Harmoniques réelles demandées explicitement (pas de real() nécessaire)
# ------------------------------------------------------------
function harmoniques(l, theta, phi)
    Y = [computeYlm(θ, φ; lmax = l, SHType = SphericalHarmonics.RealHarmonics())
         for θ in theta, φ in phi]
    return Dict(m => [y[(l, m)] for y in Y] for m in -l:l)
end

# ------------------------------------------------------------
# Lobes : rayon r = |Y|, couleur = valeur signée de Y
#   x = r sinθ cosφ,  y = r sinθ sinφ,  z = r cosθ
# ------------------------------------------------------------
function lobe_xyz(R, theta, phi)
    r = abs.(R)
    X = r .* sin.(theta) .* cos.(phi)'
    Y = r .* sin.(theta) .* sin.(phi)'
    Z = r .* cos.(theta) .* ones(length(phi))'
    return X, Y, Z
end

# ------------------------------------------------------------
# Tracé : colormap centrée sur 0, rouge = positif, bleu = négatif
# ------------------------------------------------------------
function plot_lobe(R, theta, phi, l, m, lim, cmax)
    X, Y, Z = lobe_xyz(R, theta, phi)
    surface(
        X, Y, Z;
        fill_z       = R,
        color        = cgrad(:RdBu, rev = true),  # rev : rouge = positif
        clims        = (-cmax, cmax),             # blanc exactement à 0
        colorbar     = false,
        xlims        = (-lim, lim), ylims = (-lim, lim), zlims = (-lim, lim),  # mêmes bornes pour tous les m
        linewidth    = 0,
        title        = latexstring("Y_{$(l)}^{$(m)}(\\theta,\\varphi)"),
        xlabel       = L"x", ylabel = L"y", zlabel = L"z",
        ticks        = false,   # r = |Y| est sans dimension : seule la forme compte
        aspect_ratio = :equal,
        camera       = (40, 30),
        legend       = false,
        margin       = 5Plots.mm,   # mêmes marges pour tous les panneaux
    )
end

# ------------------------------------------------------------
# Calcul pour l = 2
# ------------------------------------------------------------
l  = 2
Yl = harmoniques(l, theta, phi)
# Échelle commune à tous les m (bornes des axes et échelle de couleur)
NORMALISER_CHAQUE = false   # true : chaque Y_l^m est ramenée à un maximum de 1
if NORMALISER_CHAQUE
    Yl = Dict(m => Yl[m] ./ maximum(abs, Yl[m]) for m in -l:l)
end
cmax = maximum(maximum(abs, Yl[m]) for m in -l:l)   # échelle de couleur commune
lim  = 1.20 * cmax                                   # bornes des axes, avec une marge de 15 %

p  = Dict(m => plot_lobe(Yl[m], theta, phi, l, m, lim, cmax) for m in -l:l)

# ------------------------------------------------------------
# Figures et sauvegarde (chemins relatifs au script)
# ------------------------------------------------------------
outdir = @__DIR__

plot(p[0]; size = (500, 500), dpi = 150)   # 500 × 500 = taille d'un panneau des figures en paires
savefig(joinpath(outdir, "$HOME/JUlia/CH3/Rotateur_Rigide/harmoniques_l2_m0.png"))

plot(p[-1], p[1]; layout = (1, 2), size = (1000, 500), dpi = 150)
savefig(joinpath(outdir, "$HOME/JUlia/CH3/Rotateur_Rigide/harmoniques_l2_m-1m1.png"))

plot(p[-2], p[2]; layout = (1, 2), size = (1000, 500), dpi = 150)
savefig(joinpath(outdir, "$HOME/JUlia/CH3/Rotateur_Rigide/harmoniques_l2_m-2m2.png"))
