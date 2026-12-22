/* GT_données_v1.0.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/


# ═══════════════════════════════════════════════════════════════════════
# data_v43.jl — Constantes, thermodynamique, transport et grille pour KMP v43
# = data_v42.jl + (i) jeu « SS » à T0 = 298.15 K (Pv0, μ, σ de l'eau à 25 °C),
# (ii) propriétés de transport du mélange Ar/H₂O de S&S (2000), annexe A :
# Chapman–Enskog + règles de mélange de Chung + σ_Ar(T) + correction d'Enskog.
# À charger dans une session Julia propre.
# Réf. : Storey & Szeri (2000) Proc. R. Soc. Lond. A 456, 1685-1709
# ═══════════════════════════════════════════════════════════════════════

using Printf

# ── 1. PARAMÈTRES PHYSIQUES (= v40) ─────────────────────────────────────
# Jeu de paramètres : "standard" (R0 = 4.0 µm, Pac = 1.30 bar) ou "SS"
# (S&S 2000, cas II : R0 = 4.5 µm, Pac = 1.20 bar). Choisir AVANT l'include :
#     ENV["KMP_JEU"] = "SS"      (session propre)
const JEU     = get(ENV, "KMP_JEU", "standard")
const R0      = JEU == "SS" ? 4.5e-6 : 4.0e-6
const γ       = 5/3
const R_SEUIL_COLLAPSE = R0 / 3.0
const R_MAX_LIMITE     = 200e-6

const λ_Ar    = 0.01772
const ρg0     = 1.784
const cp_Ar   = 520.0
const α_Ar    = λ_Ar / (ρg0 * cp_Ar)

const Rg      = 8.314
const NA      = 6.02214076e23
const T0      = JEU == "SS" ? 298.15 : 293.15     # S&S : eau à 25 °C
const P0      = 101325.0

const ρL      = 998.0
# Vitesse du son dans le liquide. ENV["KMP_CL"] = "1e6" ≈ limite Rayleigh–Plesset
# (sans amortissement par rayonnement) : test de sensibilité du nombre de rebonds.
const c_L     = parse(Float64, get(ENV, "KMP_CL", "1481.0"))
const μ       = JEU == "SS" ? 0.89e-3 : 1e-3
const σ_surf  = JEU == "SS" ? 0.0720 : 0.0725
#const Pv0     = JEU == "SS" ? 3169.0 : 2330.0    # P_sat(25 °C) / P_sat(20 °C)
const Pv0     = parse(Float64, get(ENV, "KMP_PV0", JEU == "SS" ? "3169.0" : "2330.0"))
const M_H2O   = 18.015e-3

# Coefficients d'évaporation / condensation — DÉFAUT v42 : σ_e = σ_c = 0.4 (S&S 2000,
# Hertz–Knudsen à un seul coefficient ; réversibilité : stationnaire = P_sat).
# L'ancien choix (Prosperetti : σ_e = 1.0, σ_c = 0.4) donnait un stationnaire à 2.5 × P_sat.
# Pour le retrouver :   ENV["KMP_SE"] = "1.0"   (avant l'include)
const σ_e     = parse(Float64, get(ENV, "KMP_SE", "0.4"))
const σ_c     = parse(Float64, get(ENV, "KMP_SC", "0.4"))
const β_HK    = 1.0 / sqrt(2π * M_H2O * Rg)

const Pac     = JEU == "SS" ? 1.20e5 : 1.30e5
const νac     = 26500.0
const ω       = 2π * νac
const φ0      = 0.0

# ── 2. CONDITIONS INITIALES / VAN DER WAALS ─────────────────────────────
const Pb0     = P0
const V0      = (4/3) * π * R0^3
const n_tot0  = Pb0 * V0 / (Rg * T0)           # moles de gaz total au repos
const Y0_eq   = Pv0 / Pb0                      # fraction molaire H₂O au repos
const n_Ar    = n_tot0 * (1 - Y0_eq)           # Ar (conservé)
const n_H2O_0 = n_tot0 * Y0_eq                 # = Pv0·V0/(Rg·T0)
# Rayon de cœur dur van der Waals : R0/HC (défaut 12 = v40). Valeur « argon »
# de la littérature (Toegel et al.) : 8.86  →  ENV["KMP_HC"] = "8.86"
const HC_DIV  = parse(Float64, get(ENV, "KMP_HC", "12"))
const R_min0  = R0 / HC_DIV
const h3      = R_min0^3
const NUM0    = R0^3 - h3
const MARGE_VDW = 1.0e-9
const M0      = 4π * R0^3 * Pv0 / (Rg * T0)  # M_i initial : C = Pv0/(Rg T0) uniforme

# ── 3. THERMODYNAMIQUE INTERNE (= v40) ──────────────────────────────────
# Pression PARTIELLE D'ARGON (la vapeur d'eau est traitée à part : v42 la couple
# à la dynamique). Au repos : P_Ar + Pv0 = Pb0 = P0.
# KMP_EQ = "1" : pression de gaz de la bulle À L'ÉQUILIBRE au repos, P0 + 2σ/R0
# (sinon P0, comme v40 : la bulle n'est alors pas en équilibre à t = 0).
const EQ_GAZ     = get(ENV, "KMP_EQ", "0") == "1"
const PB_AUCUNE  = EQ_GAZ ? P0 + 2σ_surf / R0 : P0        # argon seul (mode :aucune)
const Pb0_Ar     = PB_AUCUNE - Pv0                        # argon + vapeur séparée
@inline function P_vdW(R, κ)
    dR3 = R^3 - h3
    dR3 ≤ 0.0 && return 1e30
    return Pb0_Ar * (NUM0 / dR3)^κ
end

@inline function Ṗ_vdW(R, Ṙ, Pg, κ)
    dR3 = R^3 - h3
    dR3 ≤ 0.0 && return 0.0
    return -3κ * Pg * R^2 * Ṙ / dR3
end

@inline function alpha_local(R)
    dR3   = max(R^3 - h3, 1e-30)
    ratio = clamp(NUM0 / dR3, 1.0, 1e12)
    return λ_Ar / (ρg0 * ratio * cp_Ar)
end

# κ_eff(Pe) — MÊMES valeurs que v40 hors des seuils, mais RACCORDÉ de façon
# continue. v40 avait deux sauts : κ 1.0 → 1.267 à Pe = 1e-6 (passage Ṙ = 0 au
# rebond) et κ ≈ 1.0 → γ à Pe = 1e4 (entrée/sortie du collapse). Un saut du
# second membre force le solveur à dt → 0 (« dt forced below epsilon »).
@inline smoothstep(x) = (y = clamp(x, 0.0, 1.0); y * y * (3.0 - 2.0 * y))

# KMP_KAPPA = "monotone" : κ(Pe) = γ − 3(γ−1)·f(x),  x = Pe/3,  f = (x·coth x − 1)/x²
#   → κ = 1 (isotherme) à Pe → 0 et κ = γ (adiabatique) à Pe → ∞, continu, sans seuil.
# "v40" (ancien défaut) : formule historique (κ = 1 + 3(γ−1)²/γ · f, soit 1.267 à Pe → 0,
# raccordée par rampes aux seuils Pe = 1e-6 et 1e4).
const KAPPA_MODE = get(ENV, "KMP_KAPPA", "monotone")

function kappa_eff(R, Ṙ)
    α_loc = alpha_local(R)
    Pe    = R * abs(Ṙ) / α_loc
    x  = Pe / 3.0
    f  = x < 1e-3 ? (1/3 - x^2/45) : (x > 20.0 ? (x - 1.0) / x^2 : (x / tanh(x) - 1.0) / x^2)
    if KAPPA_MODE == "monotone"
        return clamp(γ - 3(γ-1) * f, 1.0, γ)
    end
    Pe ≤ 1e-12 && return 1.0
    κ_raw = 1.0 + 3(γ-1) * f * (γ-1) / γ
    lp    = log10(Pe)
    s_low  = smoothstep((lp + 6.0) / 3.0)      # 1e-6 → 1e-3 : 1.0 → κ_raw
    s_high = smoothstep(lp - 3.5)              # 10^3.5 → 10^4.5 : κ_raw → γ
    κ = 1.0 + (κ_raw - 1.0) * s_low
    κ = κ + (γ - κ) * s_high
    return clamp(κ, 1.0, γ)
end

@inline function T_kappa_coupled(R, Ṙ)
    dR3 = R^3 - h3
    dR3 ≤ 0.0 && return T0, 1.0
    ratio = clamp(NUM0 / dR3, 0.0, 1e12)
    κ     = kappa_eff(R, Ṙ)
    T     = max(T0 * ratio^(κ - 1.0), T0)
    return T, κ
end

function T_interne(R, Ṙ)
    dR3 = R^3 - h3
    dR3 ≤ 0.0 && return T0
    T_poly, κ = T_kappa_coupled(R, Ṙ)
    Pe_amb = R * abs(Ṙ) / α_Ar
    if R >= R0 && Ṙ > 0.0 && Pe_amb < 1.0
        w = (κ - 1.0) / (γ - 1.0)
        return max(w * T_poly + (1.0 - w) * T0, T0)
    else
        return max(T_poly, T0)
    end
end

# ── 4. DIFFUSION BINAIRE H₂O/Ar (Chapman-Enskog simplifié) ──────────────
const D0_H2O_Ar = 2.65e-5      # m²/s à 298.15 K, 1 atm
const T_ref_D   = 298.15
const P_ref_D   = 101325.0
const exp_D     = 1.75

function D_H2O_Ar(T, P)
    T_c = max(T, 200.0)
    P_c = max(P, 1.0)
    return D0_H2O_Ar * (T_c/T_ref_D)^exp_D / (P_c/P_ref_D)
end

# ── 5. GRILLE RADIALE — volumes finis, cellules centrées ────────────────
#   ξ = r/R(t) ∈ [0,1], N_r cellules uniformes en ξ.
#   Faces ξ_f[j] = j/N_r (j=0..N_r) ; centres ξ_c[i] = (i-½)/N_r.
#   w[i] = (ξ_f[i]³ − ξ_f[i-1]³)/3 : volume relatif de la cellule
#   (Σ w = 1/3 ⇒ V_cellule = 4π R³ w[i]).  Schéma conservatif de H₂O.
const N_r    = 60
const dξ     = 1.0 / N_r
const ξ_f    = collect(range(0.0, 1.0, length = N_r + 1))
const ξ_c    = [(i - 0.5) * dξ for i in 1:N_r]
const w_cell = [(ξ_f[i+1]^3 - ξ_f[i]^3) / 3 for i in 1:N_r]
const W_TOT  = sum(w_cell)                     # = 1/3


# ── 6. PROPRIÉTÉS DE TRANSPORT DU MÉLANGE Ar/H₂O (S&S 2000, annexe) ─────
#  Chapman–Enskog (A1, A2) ; règles de mélange de Chung (A3–A9) ;
#  σ_Ar(T) (A17) ; correction de haute densité d'Enskog (A11–A14).
#  Correction d'Eucken : λ = μ (c_v + 9R/4M) (= 15R μ/4M pour un gaz monoatomique).
#  Paramètres de H₂O (Reid et al. 1987) : σ = 2.641 Å, ε/k = 809.1 K (non donnés par S&S).
const M_Ar_kg  = 39.948e-3
const EPS_Ar   = 124.0                 # ε/k [K] Ar (Hirschfelder et al. 1954)
const SIG_H2O  = 2.641                 # Å
const EPS_H2O  = 809.1                 # K
const CV_Ar    = 1.5 * Rg              # J/mol/K (translation)
const CV_W     = parse(Float64, get(ENV, "KMP_CVW", "3.0")) * Rg   # H₂O : translation + rotation (vibration figée)

# Vibration de H₂O (3 modes : 2295, 5262, 5404 K). KMP_VIB=1 : c_v(H₂O) dépend de T (Einstein).
# Défaut 0 ici (= v43). KMP_v44.jl met KMP_VIB=1 par défaut avant de charger ce fichier.
const VIB_ON = get(ENV, "KMP_VIB", "0") == "1"
const TH_VIB = (2295.0, 5262.0, 5404.0)
@inline function uW(T)                                  # énergie interne molaire de H₂O [J/mol]
    u = CV_W * T
    VIB_ON && (for θv in TH_VIB; u += Rg * θv / expm1(θv / T); end)
    return u
end
@inline function cvW(T)                                 # c_v de H₂O [J/mol/K]
    c = CV_W
    VIB_ON && (for θv in TH_VIB; z = θv / T; c += Rg * z^2 * exp(z) / expm1(z)^2; end)
    return c
end

@inline σ_Ar_T(T) = -5412.661 + 3.103 / T - 627.974 / T^0.01 + 6043.671 / T^0.001   # Å (A17)
@inline Ω22(Ts) = 1.16145 * Ts^-0.14874 + 0.52487 * exp(-0.77320 * Ts) + 2.16178 * exp(-2.43787 * Ts)

# T [K], x_w = fraction molaire de H₂O, ρ̄ = densité molaire totale [mol/m³] → λ [W/m/K]
function k_melange(T, x_w, ρ̄)
    T  = clamp(T, 150.0, 2.0e5)
    xa = 1.0 - x_w
    σa = σ_Ar_T(T); σw = SIG_H2O
    s12 = sqrt(σa * σw)                                   # σ_ij = (σ_i σ_j)^½
    σ3  = xa^2 * σa^3 + 2xa * x_w * s12^3 + x_w^2 * σw^3                      # (A6)
    e12 = sqrt(EPS_Ar * EPS_H2O)                                              # (A4)
    ε3  = (xa^2 * EPS_Ar * σa^3 + 2xa * x_w * e12 * s12^3 + x_w^2 * EPS_H2O * σw^3)   # numérateur de (A7)
    εm  = ε3 / σ3                                                             # (A7)
    σm  = cbrt(σ3)
    Ma  = M_Ar_kg * 1e3; Mw = M_H2O * 1e3                                     # g/mol
    Maw = 2Ma * Mw / (Ma + Mw)                                                # (A5)
    num = xa^2 * EPS_Ar * σa^2 * sqrt(Ma) + 2xa * x_w * e12 * s12^2 * sqrt(Maw) +
          x_w^2 * EPS_H2O * σw^2 * sqrt(Mw)
    Mm  = (num / (εm * σm^2))^2                                               # (A9) (carré : Reid 9-5.28)
    μm  = 2.6693e-6 * sqrt(Mm * T) / (σm^2 * Ω22(T / εm))                     # Pa·s (A1)
    Mmix = xa * M_Ar_kg + x_w * M_H2O                                         # kg/mol
    cvm  = (xa * CV_Ar + x_w * cvW(T)) / Mmix                                   # J/kg/K
    k0   = μm * (cvm + 2.25 * Rg / Mmix)                                      # Eucken (A2)
    br   = (2/3) * π * NA * (σm * 1e-10)^3 * ρ̄                                # b₀ρ̄
    g    = 1.0 + 0.6250 * br + 0.2869 * br^2 + 0.115 * br^3                   # y = br·g (A14)
    fk   = 1.0 / g + br * (1.2 + 0.755 * br * g)                              # k/k₀ (A12)
    return k0 * fk
end

# Quantité d'argon (mol) : pression totale au repos PB_AUCUNE dans le volume libre V0−V_h
const n_Ar_mel = PB_AUCUNE * ((4/3) * π * (R0^3 - h3)) / (Rg * T0) - n_H2O_0

@printf("  Jeu de paramètres : %s  (R0 = %.2f µm, Pac = %.2f bar) | gaz au repos : %s (%.1f kPa)\n", JEU, R0*1e6, Pac/1e5, EQ_GAZ ? "équilibre P0+2σ/R0" : "P0", PB_AUCUNE/1e3)
@printf("  κ_eff : %s | c_L = %.0f m/s\n", KAPPA_MODE, c_L)
@printf("  Coefficients HK : σ_e = %.2f, σ_c = %.2f (stationnaire : P_vap = %.2f × Pv0)\n", σ_e, σ_c, σ_e/σ_c)
@printf("  Cœur dur van der Waals : R0/%.2f = %.0f nm\n", HC_DIV, R_min0*1e9)
@printf("  T0 = %.2f K | Pv0 = %.0f Pa | μ = %.3f mPa·s | σ = %.4f N/m | c_v(H₂O) = %.1f R (vibration : %s) | λ_Ar(T0) = %.4f W/m/K\n", T0, Pv0, μ*1e3, σ_surf, CV_W/Rg, VIB_ON ? "oui" : "non", k_melange(T0, 0.0, 0.0))
println("  GT_donnees_v1.0.jl chargé ✓  (N_r=$(N_r), volumes finis conservatifs)")
@printf("  Y_eq(T0,P0) = %.3f %%   n_H2O_0 = %.4g mol (%.4g molécules)\n",
        100*Y0_eq, n_H2O_0, n_H2O_0*NA)
@printf("  D_H2O_Ar(300 K, 1 atm) = %.3g m²/s\n", D_H2O_Ar(300.0, 101325.0))
