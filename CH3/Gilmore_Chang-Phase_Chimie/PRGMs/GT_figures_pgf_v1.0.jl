/* oscillateur_RLC_simple.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/


# ═══════════════════════════════════════════════════════════════════════
# GT_figures_pgf_v1.0.jl — figures du livre avec PGFPlotsX (chargé automatiquement par GT_CP_CH_v1.0.jl)
#     include("GT_CP_CH_v1.0.jl")
#     res = run_GT(n_cyc = 2)
#     pgf_R_cycle(res);  pgf_R_collapse(res)        # R(t)            → R_cycle.pdf, R_collapse.pdf
#     pgf_T_cycle(res);  pgf_T_collapse(res)        # T(t) au centre  → T_cycle.pdf, T_collapse.pdf
#     pgf_P_cycle(res);  pgf_P_collapse(res)        # P(t) du gaz     → P_cycle.pdf, P_collapse.pdf
#     pgf_N_cycle(res)                              # N(H₂O)(t) et N(Ar)(t) → N_cycle.pdf  (grandeur = :eau : atomes O)
#     diag_N_collapse(res)                          # creux de N(H₂O) au collapse : chimie ou artefact ?
#     pgf_especes_collapse(res)                     # H₂O, H, O, OH, H₂, O₂ à t_c ± 5 ns → especes_collapse.pdf
#     pgf_T_profils(res)                            # T(r) sur [−R, R] : (a) −5…0 ns, (b) 0…+5 ns → T_profils.pdf
#     pgf_T_profils_3D(res)                         # mêmes profils en 3D (courbes séparées)      → T_profils_3D.pdf
#     pgf_esp_profils(res, espece = :H2O);  pgf_esp_profils_3D(res, espece = :OH)   # ségrégation : x_s(r) (ou grandeur = :densite)
#     tableau_rebonds(res)                          # collapse + rebonds : T_max, τ(T>3000 K), P_max, dissociation… → rebonds.tex
#     pgf_tout(res)                                 # toutes les figures ci-dessus
# Sur un cycle : t compté depuis le début du cycle (µs). Autour du collapse : t − t_c (ns), t_c = instant du
# rayon minimum du collapse principal. Le cycle tracé est par défaut le dernier calculé (k = res.n_cyc) ; il
# n'est mentionné nulle part sur les figures. Pas de légende (sauf pgf_especes_collapse et pgf_T_profils).
# Options communes : k, fichier (".pdf" par défaut ; ".tex" = tikzpicture seul, à \input{} dans le livre,
#   préambule : \usepackage{pgfplots}, \usepgfplotslibrary{groupplots} et \usepackage{siunitx}), ylog (échelle log en ordonnée).
# La sortie PDF demande une installation LaTeX (lualatex par défaut dans PGFPlotsX).
# ═══════════════════════════════════════════════════════════════════════

import PGFPlotsX
using PGFPlotsX: @pgf, pgfsave
const PGFX = PGFPlotsX            # noms qualifiés : pas de conflit avec Plots.jl

const _PREAMB_SI = raw"\usepackage{siunitx}"
_PREAMB_SI in PGFX.CUSTOM_PREAMBLE || push!(PGFX.CUSTOM_PREAMBLE, _PREAMB_SI)

const _LAB_T_US = raw"$t$ (\si{\micro\second})"
const _LAB_T_NS = raw"$t - t_c$ (\si{\nano\second})"

# Réduction du nombre de points (le collapse est échantillonné à 5 ps) : dans chaque intervalle de temps,
# on garde le minimum et le maximum de y, de sorte que le collapse et les rebonds ne sont pas écrêtés.
function _decime(x, y, nb)
    n = length(x)
    n ≤ 2nb && return x, y
    x0, x1 = x[1], x[end]
    garde = [1]; b = 0; imin = imax = 1
    for i in 1:n
        bi = min(floor(Int, (x[i] - x0) / (x1 - x0) * nb), nb - 1)
        if bi != b
            append!(garde, sort(unique([imin, imax])))
            b = bi; imin = imax = i
        else
            y[i] < y[imin] && (imin = i)
            y[i] > y[imax] && (imax = i)
        end
    end
    append!(garde, sort(unique([imin, imax])))
    push!(garde, n)
    garde = unique(garde)
    return x[garde], y[garde]
end

# indices du cycle k, temps en µs depuis le début du cycle
function _fen_cycle(res, k)
    t1, t2 = (k - 1) / νac, k / νac
    idx = findall(t -> t1 ≤ t ≤ t2, res.t)
    return idx, (res.t[idx] .- t1) .* 1e6
end

# indices de la fenêtre t_c ± demi, temps en ns depuis t_c
function _fen_collapse(res, k, demi)
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi, res.t)
    (res.t[idx[1]] - tc > -0.99demi || res.t[idx[end]] - tc < 0.99demi) &&
        @warn "Les données ne couvrent pas toute la fenêtre ±$(demi*1e9) ns"
    return idx, (res.t[idx] .- tc) .* 1e9, jc
end

function _courbe(x, y; style = "solid", trailing = ())
    opt = @pgf {"no markers", thick, color = "black", "line join" = "round"}
    opt[style] = nothing                          # clé sans valeur (solid, densely dotted, …)
    return PGFX.Plot(opt, PGFX.Table(x, y), trailing...)
end

# axe commun ; courbes = PGFX.Plot
function _axe(xlabel, ylabel, xmin, xmax, courbes...; ylog = false, ymin = nothing, ymax = nothing, ydata = nothing)
    opt = @pgf {
        xlabel = xlabel, ylabel = ylabel,
        xmin = xmin, xmax = xmax,
        width = "12cm", height = "7cm",
        grid = "major", "grid style" = "{gray!25}",
        "scaled ticks" = false,
    }
    ylog && (opt["ymode"] = "log")
    if ylog && ydata !== nothing                      # échelle log : bornes et graduations en puissances entières de 10
        a, b = _decades(ydata)
        opt["ymin"] = 10.0^a; opt["ymax"] = 10.0^b
        opt["ytick"] = [10.0^e for e in a:b]
    end
    ymin === nothing || (opt["ymin"] = ymin)
    ymax === nothing || (opt["ymax"] = ymax)
    return PGFX.Axis(opt, courbes...)
end

function _sauve(fig, fichier)
    fichier === nothing || (pgfsave(fichier, fig); println("  ✓ ", fichier))
    return fig
end

_pos(y) = max.(y, floatmin(Float64))            # échelle log : pas de zéro
# décades entières qui encadrent les valeurs positives de y
function _decades(y)
    yp = filter(v -> v > 1e-300 && isfinite(v), y)
    a = floor(Int, log10(minimum(yp))); b = ceil(Int, log10(maximum(yp)))
    return a, max(b, a + 1)
end

push!(PGFPlotsX.CUSTOM_PREAMBLE, raw"\usepackage{amsmath}")

# ── R(t) ────────────────────────────────────────────────────────────────
"""
    pgf_R_cycle(res; k = res.n_cyc, nbins = 3000, fichier = "R_cycle.pdf")
"""
function pgf_R_cycle(res; k = res.n_cyc, nbins = 3000, fichier = "R_cycle.pdf")
    idx, tμ = _fen_cycle(res, k)
    x, y = _decime(tμ, res.R[idx] .* 1e6, nbins)
    fig = _axe(_LAB_T_US, raw"$R$ (\si{\micro\metre})", 0, 1e6 / νac, _courbe(x, y); ymin = 0)
    return _sauve(fig, fichier)
end

"""
    pgf_R_collapse(res; k = res.n_cyc, demi_fenetre = 5e-9, unite = :auto, fichier = "R_collapse.pdf")

unite = :nm, :um ou :auto (nm si R reste sous 1 µm dans la fenêtre).
"""
function pgf_R_collapse(res; k = res.n_cyc, demi_fenetre = 5e-9, unite = :auto, fichier = "R_collapse.pdf")
    idx, tn, jc = _fen_collapse(res, k, demi_fenetre)
    Rw  = res.R[idx]
    nm  = unite === :nm || (unite === :auto && maximum(Rw) < 1e-6)
    lab = nm ? raw"$R$ (\si{\nano\metre})" : raw"$R$ (\si{\micro\metre})"
    d   = demi_fenetre * 1e9
    fig = _axe(_LAB_T_NS, lab, -d, d, _courbe(tn, Rw .* (nm ? 1e9 : 1e6)); ymin = 0)
    @printf("  Collapse : R_min = %.1f nm à t_c = %.4f µs (depuis le début du cycle)\n", res.R[jc] * 1e9, (res.t[jc] - (k - 1) / νac) * 1e6)
    return _sauve(fig, fichier)
end

# ── T(t) ────────────────────────────────────────────────────────────────
# quelle = :centre (res.T, cellule centrale) | :moyenne (moyenne pondérée par les moles) | :paroi (dernière cellule de gaz)
function _T_serie(res, idx, quelle)
    quelle === :centre && return res.T[idx]
    quelle === :paroi  && return [res.Tcell[j][end] for j in idx]
    quelle === :moyenne && return [begin n = vec(sum(res.Nsp[j], dims = 1)); sum(n .* res.Tcell[j]) / sum(n) end for j in idx]
    error("quelle = :centre, :moyenne ou :paroi")
end
_T_lab(quelle) = quelle === :centre  ? raw"$T$ au centre (\si{\kelvin})" :
                 quelle === :moyenne ? raw"$\bar{T}$ (\si{\kelvin})" : raw"$T$ près de la paroi (\si{\kelvin})"

"""
    pgf_T_cycle(res; k = res.n_cyc, quelle = :centre, ylog = true, nbins = 3000, fichier = "T_cycle.pdf")
"""
function pgf_T_cycle(res; k = res.n_cyc, quelle = :centre, ylog = true, nbins = 3000, fichier = "T_cycle.pdf")
    idx, tμ = _fen_cycle(res, k)
    x, y = _decime(tμ, _T_serie(res, idx, quelle), nbins)
    fig = _axe(_LAB_T_US, _T_lab(quelle), 0, 1e6 / νac, _courbe(x, y); ylog = ylog, ydata = y)
    return _sauve(fig, fichier)
end

"""
    pgf_T_collapse(res; k = res.n_cyc, demi_fenetre = 5e-9, quelle = :centre, ylog = false, fichier = "T_collapse.pdf")
"""
function pgf_T_collapse(res; k = res.n_cyc, demi_fenetre = 5e-9, quelle = :centre, ylog = false, fichier = "T_collapse.pdf")
    idx, tn, _ = _fen_collapse(res, k, demi_fenetre)
    y = _T_serie(res, idx, quelle)
    d = demi_fenetre * 1e9
    fig = _axe(_LAB_T_NS, _T_lab(quelle), -d, d, _courbe(tn, y); ylog = ylog, ymin = ylog ? nothing : 0, ydata = y)
    i = argmax(y)
    @printf("  T max = %.0f K à t − t_c = %+.3f ns\n", y[i], tn[i])
    return _sauve(fig, fichier)
end

# ── P(t) du gaz (uniforme dans la bulle), en bar ───────────────────────
"""
    pgf_P_cycle(res; k = res.n_cyc, ylog = true, nbins = 3000, fichier = "P_cycle.pdf")
"""
function pgf_P_cycle(res; k = res.n_cyc, ylog = true, nbins = 3000, fichier = "P_cycle.pdf")
    idx, tμ = _fen_cycle(res, k)
    x, y = _decime(tμ, res.P[idx] ./ 1e5, nbins)
    fig = _axe(_LAB_T_US, raw"$P$ (\si{\bar})", 0, 1e6 / νac, _courbe(x, _pos(y)); ylog = ylog, ydata = y)
    return _sauve(fig, fichier)
end

"""
    pgf_P_collapse(res; k = res.n_cyc, demi_fenetre = 5e-9, ylog = true, fichier = "P_collapse.pdf")
"""
function pgf_P_collapse(res; k = res.n_cyc, demi_fenetre = 5e-9, ylog = true, fichier = "P_collapse.pdf")
    idx, tn, _ = _fen_collapse(res, k, demi_fenetre)
    y = res.P[idx] ./ 1e5
    d = demi_fenetre * 1e9
    fig = _axe(_LAB_T_NS, raw"$P$ (\si{\bar})", -d, d, _courbe(tn, _pos(y)); ylog = ylog, ymin = ylog ? nothing : 0, ydata = y)
    i = argmax(y)
    @printf("  P max = %.3e bar à t − t_c = %+.3f ns\n", y[i], tn[i])
    return _sauve(fig, fichier)
end

# ── N(H₂O)(t) et N(Ar)(t) sur un cycle ─────────────────────────────────
# Espèces (res.Nsp[j][s, i], s = 1..9) : H2O, H, OH, O, H2, O2, HO2, H2O2, Ar
const _NO_ATOMES = [1, 0, 1, 1, 0, 2, 2, 2, 0]      # atomes O par espèce
const _NH_ATOMES = [2, 1, 1, 0, 2, 0, 1, 2, 0]      # atomes H par espèce
_Ntot(res, j, s) = sum(@view res.Nsp[j][s, :]) * NA
_atomes(res, j, nat) = sum(nat[s] * _Ntot(res, j, s) for s in 1:9)

"""
    pgf_N_cycle(res; k = res.n_cyc, grandeur = :H2O, nbins = 3000, etiquette_Ar = true, fichier = "N_cycle.pdf")

Trait plein : grandeur = :H2O → molécules de H₂O présentes (la dissociation au collapse les fait chuter) ;
              grandeur = :eau → « eau totale » = nombre d'atomes O dans la bulle (H₂O + OH + O + 2 O₂ + 2 HO₂ + 2 H₂O₂),
              c.-à-d. l'eau entrée par la paroi, insensible à la chimie (grandeur comparable à S&S 2000, sans chimie).
Pointillé noir : N(Ar), calculé à partir de res.Nsp (doit rester constant). Ordonnée log en puissances entières de 10.
"""
function pgf_N_cycle(res; k = res.n_cyc, grandeur = :H2O, nbins = 3000, etiquette_Ar = true, fichier = "N_cycle.pdf")
    idx, tμ = _fen_cycle(res, k)
    Nw  = grandeur === :H2O ? [_Ntot(res, j, 1) for j in idx] :
          grandeur === :eau ? [_atomes(res, j, _NO_ATOMES) for j in idx] : error("grandeur = :H2O ou :eau")
    NAr = [_Ntot(res, j, 9) for j in idx]
    xw, yw = _decime(tμ, _pos(Nw), nbins)
    xa, ya = _decime(tμ, NAr, nbins)
    ta = etiquette_Ar ? (raw"node[pos=0.97, above left, font=\small] {Ar}",) : ()
    lab = grandeur === :H2O ? "nombre de molécules" : "nombre de molécules (eau : atomes O)"
    fig = _axe(_LAB_T_US, lab, 0, 1e6 / νac,
               _courbe(xw, yw),
               _courbe(xa, ya; style = "densely dotted", trailing = ta); ylog = true, ydata = vcat(Nw, NAr))
    @printf("  N(Ar) : %.6e (variation relative max sur le cycle : %.1e) | %s : min %.3e, max %.3e\n",
            NAr[1], (maximum(NAr) - minimum(NAr)) / NAr[1], grandeur === :H2O ? "N(H₂O)" : "eau totale", minimum(Nw), maximum(Nw))
    return _sauve(fig, fichier)
end

"""
    diag_N_collapse(res; k = res.n_cyc, demi_fenetre = 5e-9)

Le creux de N(H₂O) au collapse est-il de la chimie (dissociation) ou un artefact numérique ?
Affiche, au minimum de N(H₂O) et à −5 ns : N(H₂O), H, OH, O, H₂, O₂, le total d'atomes O et H, le rapport H/O
(= 2 si la matière est conservée ; la paroi n'échange que H₂O), T au centre, la durée du creux (sous la moitié de
la valeur à −5 ns) et le nombre de points stockés dans ce creux.
  • atomes O et H conservés, H et OH qui montent, creux de plusieurs centaines de ps → dissociation (physique) ;
  • atomes O et H qui chutent eux aussi, ou creux d'un ou deux points → artefact (interpolation, valeurs négatives).
"""
function diag_N_collapse(res; k = res.n_cyc, demi_fenetre = 5e-9)
    idx, tn, jc = _fen_collapse(res, k, demi_fenetre)
    Nw  = [_Ntot(res, j, 1) for j in idx]
    m   = argmin(Nw); jm = idx[m]; j0 = idx[1]
    println("\n  Diagnostic du creux de N(H₂O) autour du collapse (t_c = rayon minimum)")
    @printf("  %-22s %-11s %-11s %-11s %-11s %-11s %-11s %-11s %-11s %-6s %-8s\n",
            "instant", "H2O", "H", "OH", "O", "H2", "O2", "atomes O", "atomes H", "H/O", "T_ctr")
    for (lab, j) in ((@sprintf("t − t_c = %+.3f ns", tn[1]), j0), (@sprintf("min : %+.3f ns", tn[m]), jm))
        NO = _atomes(res, j, _NO_ATOMES); NH = _atomes(res, j, _NH_ATOMES)
        @printf("  %-22s %-11.3e %-11.3e %-11.3e %-11.3e %-11.3e %-11.3e %-11.3e %-11.3e %-6.3f %-8.0f\n", lab,
                _Ntot(res, j, 1), _Ntot(res, j, 2), _Ntot(res, j, 3), _Ntot(res, j, 4), _Ntot(res, j, 5), _Ntot(res, j, 6),
                NO, NH, NH / NO, res.T[j])
    end
    sous = findall(<(Nw[1] / 2), Nw)
    if isempty(sous)
        println("  N(H₂O) ne descend pas sous la moitié de sa valeur initiale dans la fenêtre.")
    else
        @printf("  Creux (N < moitié de la valeur à %+.1f ns) : de %+.3f à %+.3f ns, %d points stockés (pas ≈ %.0f ps)\n",
                tn[1], tn[sous[1]], tn[sous[end]], length(sous), 1e3 * (tn[end] - tn[1]) / (length(tn) - 1))
    end
    @printf("  Minimum de N(H₂O) : %.3e (%.1f %% de la valeur à %+.1f ns)\n", Nw[m], 100 * Nw[m] / Nw[1], tn[1])
    return nothing
end

# ── Espèces autour du collapse (nombres de molécules) ──────────────────
# (indice dans res.Nsp, nom LaTeX, couleur) — livre numérique : traits pleins, couleurs distinctes
const _ESP_STYLE = [
    (1, raw"H$_2$O",     "black"),
    (2, raw"H",          "blue"),
    (4, raw"O",          "red"),
    (3, raw"OH",         "green!60!black"),
    (5, raw"H$_2$",      "cyan!70!blue"),
    (6, raw"O$_2$",      "orange"),
    (7, raw"HO$_2$",     "violet"),
    (8, raw"H$_2$O$_2$", "brown"),
]

"""
    pgf_especes_collapse(res; k = res.n_cyc, demi_fenetre = 5e-9, especes = [1,2,4,3,5,6], plancher = 1e3,
                         legende = true, fichier = "especes_collapse.pdf")

Nombre de molécules de chaque espèce (somme sur les cellules) pour t − t_c ∈ [−5 ns, +5 ns], ordonnée log en
puissances entières de 10. especes : indices de res.Nsp (1 H2O, 2 H, 3 OH, 4 O, 5 H2, 6 O2 ; 7 HO2 et 8 H2O2 possibles) ;
plancher : valeur basse de l'axe (les valeurs inférieures sont tracées au plancher). Légende à droite du graphe.
"""
function pgf_especes_collapse(res; k = res.n_cyc, demi_fenetre = 5e-9, especes = [1, 2, 4, 3, 5, 6], plancher = 1e3,
                              legende = true, fichier = "especes_collapse.pdf")
    idx, tn, _ = _fen_collapse(res, k, demi_fenetre)
    d = demi_fenetre * 1e9
    courbes = Any[]; toutes = Float64[]
    for (s, nom, coul) in _ESP_STYLE
        s in especes || continue
        N = max.([_Ntot(res, j, s) for j in idx], plancher)
        append!(toutes, N)
        opt = @pgf {"no markers", thick, color = coul, "line join" = "round"}
        push!(courbes, PGFX.Plot(opt, PGFX.Table(tn, N)))
        legende && push!(courbes, PGFX.LegendEntry(nom))
        @printf("  %-5s : à −%.0f ns %.3e | max %.3e à %+.3f ns | à +%.0f ns %.3e\n", SPN[s], d,
                _Ntot(res, idx[1], s), maximum(N), tn[argmax(N)], d, _Ntot(res, idx[end], s))
    end
    fig = _axe(_LAB_T_NS, "nombre de molécules", -d, d, courbes...; ylog = true, ydata = toutes)
    fig.options["ymin"] = max(fig.options["ymin"], plancher)
    if legende
        fig.options["legend style"] = raw"{at={(1.03,1)}, anchor=north west, draw=none, font=\small}"
        fig.options["legend cell align"] = "left"
    end
    return _sauve(fig, fichier)
end

# ── Profils spatiaux autour du collapse : T(r), x_s(r), n_s(r) ─────────
const _PREAMB_GP = raw"\usepgfplotslibrary{groupplots}"
_PREAMB_GP in PGFX.CUSTOM_PREAMBLE || push!(PGFX.CUSTOM_PREAMBLE, _PREAMB_GP)

# palette « inferno » (foncé → clair), RGB 0–255 ; la couleur code |t − t_c| : clair = proche du collapse
const _INFERNO = [(0, 0, 4), (50, 10, 94), (120, 28, 109), (188, 55, 84), (237, 105, 37), (251, 182, 26)]
_coul(i) = (c = _INFERNO[clamp(i, 1, length(_INFERNO))]; "{rgb,255:red,$(c[1]);green,$(c[2]);blue,$(c[3])}")
_coul_d(d) = _coul(length(_INFERNO) - round(Int, abs(d)))

# profil T(r) symétrisé sur [−R, +R] : centres des cellules + interface (T_int en r = ±R)
function _profil_T_sym(res, j)
    r_mid, _, _ = rayons_cellules(res, j)
    r = vcat(r_mid, res.R[j]); T = vcat(res.Tcell[j], res.Tint[j])
    return vcat(-reverse(r), r), vcat(reverse(T), T)
end

# profil d'une espèce symétrisé : centres des cellules ; grandeur = :fraction (%) ou :densite (cm⁻³)
const _ESP_IDX = Dict(:H2O => 1, :H => 2, :OH => 3, :O => 4, :H2 => 5, :O2 => 6, :HO2 => 7, :H2O2 => 8)
const _ESP_TEX = Dict(:H2O => raw"H_2O", :H => "H", :OH => "OH", :O => "O", :H2 => raw"H_2", :O2 => raw"O_2",
                      :HO2 => raw"HO_2", :H2O2 => raw"H_2O_2")
function _profil_esp_sym(res, j, espece, grandeur)
    s = _ESP_IDX[espece]
    r_mid, _, V = rayons_cellules(res, j)
    M = res.Nsp[j]
    v = grandeur === :fraction ? [100 * M[s, i] / sum(@view M[:, i]) for i in 1:Ng] :
        grandeur === :densite  ? [M[s, i] * NA / (V[i] * 1e6) for i in 1:Ng] : error("grandeur = :fraction ou :densite")
    return vcat(-reverse(r_mid), r_mid), vcat(reverse(v), v)
end
_esp_lab(espece, grandeur) = grandeur === :fraction ?
    "\$x_{\\mathrm{$(_ESP_TEX[espece])}}\$ (\\si{\\percent})" :
    "\$n_{\\mathrm{$(_ESP_TEX[espece])}}\$ (\\si{\\per\\cubic\\centi\\metre})"

# indices des instants t_c + d (d en ns)
function _instants(res, k, ds)
    jc = collapse_principal(res, k); tc = res.t[jc]
    return [begin
                t = tc + d * 1e-9; j = argmin(abs.(res.t .- t))
                abs(res.t[j] - t) > 0.1e-9 && @warn "pas de donnée à moins de 0,1 ns de t_c $(d ≥ 0 ? "+" : "−") $(abs(d)) ns"
                j
            end for d in ds]
end

function _unite_r(res, js, unite)
    Rmax = maximum(res.R[js])
    nm   = unite === :nm || (unite === :auto && Rmax < 1e-6)
    return nm ? 1e9 : 1e6, nm ? raw"$r$ (\si{\nano\metre})" : raw"$r$ (\si{\micro\metre})", 1.05 * Rmax * (nm ? 1e9 : 1e6)
end

# ylog = nothing : automatique (log si les valeurs positives couvrent plus de 2 décades)
function _bornes_y!(opt, vals, ylog, cle_min, cle_max, cle_mode, cle_tick)
    yp = filter(v -> v > 1e-300 && isfinite(v), vals)
    ylog === nothing && (ylog = maximum(yp) / minimum(yp) > 100)
    if ylog
        a, b = _decades(yp)
        opt[cle_mode] = "log"; opt[cle_min] = 10.0^a; opt[cle_max] = 10.0^b; opt[cle_tick] = [10.0^e for e in a:b]
    else
        opt[cle_min] = 0; opt[cle_max] = 1.05 * maximum(vals)
    end
    return ylog
end

# ── cœurs génériques : profil(j) → (x en m, valeurs) ──
function _profils_2D(res, profil, ylab; k, decalages_a, decalages_b, unite, ylog, fichier)
    ja = _instants(res, k, decalages_a); jb = _instants(res, k, decalages_b)
    fx, xlab, xm = _unite_r(res, vcat(ja, jb), unite)
    pr = Dict(j => profil(j) for j in vcat(ja, jb))
    lg = ylog
    function panneau(js, ds, lettre)
        cont = Any[]
        for (j, d) in zip(js, ds)
            x, y = pr[j]
            opt = @pgf {"no markers", thick, color = _coul_d(d), "line join" = "round"}
            push!(cont, PGFX.Plot(opt, PGFX.Table(x .* fx, lg ? _pos(y) : y)))
            push!(cont, PGFX.LegendEntry(d == 0 ? raw"$t_c$" : @sprintf("\$%+d\$ ns", d)))
        end
        push!(cont, raw"\node[anchor=north west, font=\bfseries] at (rel axis cs:0.02,0.98) {(" * lettre * raw")};")
        return cont
    end
    opt = @pgf {
        "group style" = {"group size" = "2 by 1", "horizontal sep" = "0.6cm", "y descriptions at" = "edge left"},
        width = "8cm", height = "7cm",
        xmin = -xm, xmax = xm, xlabel = xlab, ylabel = ylab,
        grid = "major", "grid style" = "{gray!25}", "scaled ticks" = false,
        "legend style" = raw"{at={(0.5,-0.2)}, anchor=north, draw=none, font=\small, legend columns=3}",
        "legend cell align" = "left",
    }
    lg = _bornes_y!(opt, vcat([pr[j][2] for j in keys(pr)]...), ylog, "ymin", "ymax", "ymode", "ytick")
    fig = PGFX.GroupPlot(opt, PGFX.Options(), panneau(ja, decalages_a, "a")..., PGFX.Options(), panneau(jb, decalages_b, "b")...)
    return _sauve(fig, fichier)
end

function _profils_3D(res, profil, zlab; k, decalages_a, decalages_b, unite, ylog, vue, inverser_b, fichier)
    ja = _instants(res, k, decalages_a); jb = _instants(res, k, decalages_b)
    fx, xlab, xm = _unite_r(res, vcat(ja, jb), unite)
    pr = Dict(j => profil(j) for j in vcat(ja, jb))
    opt = @pgf {
        "group style" = {"group size" = "2 by 1", "horizontal sep" = "2.2cm"},
        width = "8.5cm", height = "8cm",
        view = "{$(vue[1])}{$(vue[2])}",
        xmin = -xm, xmax = xm,
        xlabel = xlab, ylabel = raw"$t - t_c$ (\si{\nano\second})", zlabel = zlab,
        grid = "major", "grid style" = "{gray!25}", "scaled ticks" = false,
        "title style" = raw"{font=\bfseries}",
    }
    lg = _bornes_y!(opt, vcat([pr[j][2] for j in keys(pr)]...), ylog, "zmin", "zmax", "zmode", "ztick")
    function panneau(js, ds, lettre)
        o = @pgf {title = "(" * lettre * ")", ymin = minimum(ds), ymax = maximum(ds), ytick = collect(ds)}
        (lettre == "b" && inverser_b) && (o["y dir"] = "reverse")
        cont = Any[o]
        for (j, d) in zip(js, ds)
            x, z = pr[j]
            opt = @pgf {"no markers", thick, color = _coul_d(d), "line join" = "round"}
            push!(cont, PGFX.Plot3(opt, PGFX.Table(x .* fx, fill(Float64(d), length(x)), lg ? _pos(z) : z)))
        end
        return cont
    end
    fig = PGFX.GroupPlot(opt, panneau(ja, decalages_a, "a")..., panneau(jb, decalages_b, "b")...)
    return _sauve(fig, fichier)
end

# ── T(r) ──
"""
    pgf_T_profils(res; k = res.n_cyc, decalages_a = -5:0, decalages_b = 0:5, unite = :auto, ylog = false,
                  fichier = "T_profils.pdf")

Deux graphes côte à côte de MÊME échelle : (a) T(r) de t_c − 5 ns à t_c par pas de 1 ns ; (b) de t_c à t_c + 5 ns.
r en valeur absolue, de −R à +R (profil symétrisé), interface comprise (T_int en r = ±R).
Couleur : |t − t_c| (clair = collapse). decalages_a / decalages_b en ns. unite = :nm, :um ou :auto.
"""
function pgf_T_profils(res; k = res.n_cyc, decalages_a = -5:0, decalages_b = 0:5, unite = :auto, ylog = false,
                       fichier = "T_profils.pdf")
    for d in vcat(collect(decalages_a), collect(decalages_b))
        j = _instants(res, k, [d])[1]
        @printf("  t − t_c = %+d ns : R = %.0f nm | T_centre = %.0f K | T_max = %.0f K à r = %.0f nm | T_int = %.0f K\n",
                d, res.R[j] * 1e9, res.Tcell[j][1], maximum(res.Tcell[j]),
                rayons_cellules(res, j)[1][argmax(res.Tcell[j])] * 1e9, res.Tint[j])
    end
    return _profils_2D(res, j -> _profil_T_sym(res, j), raw"$T$ (\si{\kelvin})";
                       k, decalages_a, decalages_b, unite, ylog, fichier)
end

"""
    pgf_T_profils_3D(res; k = res.n_cyc, decalages_a = -5:0, decalages_b = 0:5, unite = :auto, vue = (-35, 25),
                     inverser_b = true, fichier = "T_profils_3D.pdf")

Mêmes profils en 3D : x = r, y = t − t_c (ns), z = T ; courbes individuelles (pas de surface).
(a) −5 → 0 ns (T croissant), (b) 0 → +5 ns (T décroissant) ; inverser_b = true : 0 ns au fond, +5 ns à l'avant sur (b).
"""
pgf_T_profils_3D(res; k = res.n_cyc, decalages_a = -5:0, decalages_b = 0:5, unite = :auto, vue = (-35, 25),
                 inverser_b = true, ylog = false, fichier = "T_profils_3D.pdf") =
    _profils_3D(res, j -> _profil_T_sym(res, j), raw"$T$ (\si{\kelvin})";
                k, decalages_a, decalages_b, unite, ylog, vue, inverser_b, fichier)

# ── espèces (ségrégation) ──
"""
    pgf_esp_profils(res; espece = :H2O, grandeur = :fraction, k = res.n_cyc, decalages_a = -5:0, decalages_b = 0:5,
                    unite = :auto, ylog = nothing, fichier = "profils_<espece>_<grandeur>.pdf")

Comme pgf_T_profils, pour une espèce (:H2O, :OH, :H, :O, :H2, :O2…) :
  grandeur = :fraction → fraction molaire x_s (%) dans chaque cellule : ségrégation par rapport à l'argon ;
  grandeur = :densite  → densité n_s = N_s,i / V_i (cm⁻³), qui inclut l'effet de la compression.
ylog = nothing : échelle log choisie automatiquement si les valeurs couvrent plus de 2 décades.
"""
function pgf_esp_profils(res; espece = :H2O, grandeur = :fraction, k = res.n_cyc, decalages_a = -5:0, decalages_b = 0:5,
                         unite = :auto, ylog = nothing, fichier = "profils_$(espece)_$(grandeur).pdf")
    return _profils_2D(res, j -> _profil_esp_sym(res, j, espece, grandeur), _esp_lab(espece, grandeur);
                       k, decalages_a, decalages_b, unite, ylog, fichier)
end

"""
    pgf_esp_profils_3D(res; espece = :H2O, grandeur = :fraction, k = res.n_cyc, decalages_a = -5:0, decalages_b = 0:5,
                       unite = :auto, ylog = nothing, vue = (-35, 25), inverser_b = true,
                       fichier = "profils_3D_<espece>_<grandeur>.pdf")
"""
function pgf_esp_profils_3D(res; espece = :H2O, grandeur = :fraction, k = res.n_cyc, decalages_a = -5:0, decalages_b = 0:5,
                            unite = :auto, ylog = nothing, vue = (-35, 25), inverser_b = true,
                            fichier = "profils_3D_$(espece)_$(grandeur).pdf")
    return _profils_3D(res, j -> _profil_esp_sym(res, j, espece, grandeur), _esp_lab(espece, grandeur);
                       k, decalages_a, decalages_b, unite, ylog, vue, inverser_b, fichier)
end

# ── Tableau : collapse principal et rebonds ────────────────────────────
"""
    tableau_rebonds(res; k = res.n_cyc, duree = 15e-6, seuil_T = 3000.0, fichier_tex = "rebonds.tex")

Collapse principal du cycle k et rebonds qui le suivent (minima locaux de R sur `duree`). Pour chaque minimum, sur la
fenêtre comprise entre le maximum de R qui le précède et celui qui le suit :
  t − t_c, R_min, T_max au centre, durée au-dessus de seuil_T (au centre), P_max, densité moyenne du gaz au minimum
  (molécules/cm³), part de H₂O dissociée (1 − N_min/N au maximum de R précédent), N(OH) max et N(H) max,
  pas de stockage au minimum.
ATTENTION : seuls les minima qui descendent sous R0/3 sont intégrés en « phase de collapse » et stockés toutes les 5 ps ;
les autres le sont toutes les 20 ns : leurs pics (T, P, OH) sont alors sous-échantillonnés (signalé par « ! »).
fichier_tex : tableau LaTeX (booktabs + siunitx) à \\input{} dans le livre ; nothing pour ne pas l'écrire.
"""
function tableau_rebonds(res; k = res.n_cyc, duree = 15e-6, seuil_T = 3000.0, fichier_tex = "rebonds.tex")
    jc = collapse_principal(res, k); tc = res.t[jc]
    idc, _ = _fen_cycle(res, k)
    jm0 = idc[argmax(res.R[idc[idc .≤ jc]])]                         # R_max avant le collapse
    j1  = findlast(j -> res.t[j] - tc ≤ duree, eachindex(res.t))
    R   = res.R
    mins = [jc; [j for j in jc+1:j1-1 if R[j] < R[j-1] && R[j] ≤ R[j+1]]]
    maxs = [jm0]
    for a in 1:length(mins)
        b = a < length(mins) ? mins[a+1] : j1
        push!(maxs, mins[a] + argmax(R[mins[a]:b]) - 1)
    end
    NOH(j) = _Ntot(res, j, 3); NH(j) = _Ntot(res, j, 2); NW(j) = _Ntot(res, j, 1)
    lignes = []
    for (n, m) in enumerate(mins)
        lo, hi = maxs[n], maxs[n+1]
        w   = lo:hi
        Tw  = res.T[w]
        τ   = sum((res.t[j+1] - res.t[j]) for j in lo:hi-1 if res.T[j] > seuil_T && res.T[j+1] > seuil_T; init = 0.0)
        pas = (res.t[min(m + 1, end)] - res.t[max(m - 1, 1)]) / 2
        ntot = sum(res.Nsp[m]) * NA / ((4/3) * π * R[m]^3 * 1e6)
        diss = 100 * (1 - minimum(NW(j) for j in w) / NW(lo))
        push!(lignes, (nom = n == 1 ? "collapse" : "rebond $(n-1)", dt = (res.t[m] - tc) * 1e6, Rmin = R[m] * 1e9,
                       Tmax = maximum(Tw), τ = τ * 1e12, Pmax = maximum(res.P[w]) / 1e5, ntot = ntot, diss = diss,
                       OH = maximum(NOH(j) for j in w), H = maximum(NH(j) for j in w), pas = pas * 1e12,
                       grossier = pas > 50e-12))
    end
    println("\n  Collapse principal et rebonds (fenêtre de $(duree*1e6) µs après t_c ; T au centre ; « ! » : pas de stockage > 50 ps)")
    @printf("  %-10s %9s %8s %8s %11s %10s %10s %9s %10s %10s %9s\n", "", "t−t_c[µs]", "Rmin[nm]", "Tmax[K]",
            @sprintf("τ>%gK[ps]", seuil_T), "Pmax[bar]", "n[cm⁻³]", "H₂O diss%", "N(OH)max", "N(H)max", "pas[ps]")
    for l in lignes
        @printf("  %-10s %9.3f %8.0f %8.0f %11.0f %10.3e %10.3e %9.1f %10.3e %10.3e %8.0f%s\n", l.nom, l.dt, l.Rmin, l.Tmax,
                l.τ, l.Pmax, l.ntot, l.diss, l.OH, l.H, l.pas, l.grossier ? " !" : "")
    end
    if fichier_tex !== nothing
        e(x) = @sprintf("\\num{%.2e}", x)
        open(fichier_tex, "w") do f
            println(f, raw"\begin{tabular}{lrrrrrrrr}")
            println(f, raw"\toprule")
            println(f, " & \$t - t_c\$ (\\si{\\micro\\second}) & \$R_{\\min}\$ (\\si{\\nano\\metre}) & \$T_{\\max}\$ (\\si{\\kelvin})" *
                       " & \$\\tau_{T > $(round(Int, seuil_T))\\,\\mathrm{K}}\$ (\\si{\\pico\\second}) & \$P_{\\max}\$ (\\si{\\bar})" *
                       " & \$\\bar{n}\$ (\\si{\\per\\cubic\\centi\\metre}) & H\$_2\$O dissociée (\\si{\\percent}) & \$N_{\\mathrm{OH}}^{\\max}\$ \\\\")
            println(f, raw"\midrule")
            for l in lignes
                @printf(f, "%s%s & \\num{%.3f} & \\num{%.0f} & \\num{%.0f} & \\num{%.0f} & %s & %s & \\num{%.1f} & %s \\\\\n",
                        l.nom, l.grossier ? "\$^{*}\$" : "", l.dt, l.Rmin, l.Tmax, l.τ, e(l.Pmax), e(l.ntot), l.diss, e(l.OH))
            end
            println(f, raw"\bottomrule")
            println(f, raw"\end{tabular}")
            any(l -> l.grossier, lignes) &&
                println(f, raw"\par\smallskip{\footnotesize $^{*}$ minimum échantillonné à 20 ns : pics sous-estimés.}")
        end
        println("  ✓ ", fichier_tex, "  (préambule : \\usepackage{booktabs}, \\usepackage{siunitx})")
    end
    return lignes
end

# ── Tout ───────────────────────────────────────────────────────────────
function pgf_tout(res; k = res.n_cyc)
    tâches = Any[pgf_R_cycle, pgf_R_collapse, pgf_T_cycle, pgf_T_collapse, pgf_P_cycle, pgf_P_collapse, pgf_N_cycle,
                 pgf_especes_collapse, pgf_T_profils, pgf_T_profils_3D]
    for e in (:H2O, :OH)
        push!(tâches, (r; k) -> pgf_esp_profils(r; espece = e, k = k))
        push!(tâches, (r; k) -> pgf_esp_profils_3D(r; espece = e, k = k))
    end
    for f in tâches
        try
            f(res; k = k)
        catch e
            println("  ✗ ", f, " : ", sprint(showerror, e))
        end
    end
    return nothing
end

println("  GT_figures_pgf_v1.0.jl chargé ✓ — pgf_tout(res)  ou  pgf_R_cycle, pgf_R_collapse, pgf_T_cycle, pgf_T_collapse, pgf_P_cycle, pgf_P_collapse, pgf_N_cycle, diag_N_collapse, pgf_especes_collapse, pgf_T_profils, pgf_T_profils_3D, pgf_esp_profils, pgf_esp_profils_3D, tableau_rebonds")
