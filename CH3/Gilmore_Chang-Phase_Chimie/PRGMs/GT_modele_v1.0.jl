/* GT_modele_v1.0.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/

"""
KMP v45 — chimie COUPLÉE À DEUX SENS (énergie, pression, composition) dans le gaz de la v44
═══════════════════════════════════════════════════════════════════════════════════════
Hérite de v43 (données, callbacks, graphiques) : `include("KMP_v43.jl")`.

Gaz : pression UNIFORME P(t), N_g = 30 cellules LAGRANGIENNES. Par cellule : T_i et les moles de 9 espèces
  H₂O, H, OH, O, H₂, O₂, HO₂, H₂O₂, Ar (état = n_s/nc0). Le nombre total de moles d'une cellule varie (chimie).
Chimie : Maas & Warnatz (1988), Table 1, 37 réactions (chaque sens écrit), M = [Ar] + 6,5[H₂O] + 0,35[O₂] + 1,0[H₂].
Énergie : u_s(T) = énergie de formation + translation + rotation + vibration (Einstein) ; la chaleur de réaction
  apparaît automatiquement :  n c_v Ṫ = −P V̇ + (F_{i−1/2} − F_{i+1/2}) − Σ_s u_s ṅ_s   (chimie + diffusion + paroi).
  Fermeture exacte de Ṗ par ΣV_i = V_b(R).
Transport (annexe de S&S) : λ (Chung + Eucken + Enskog, v43) avec la composition « non-Ar » traitée comme H₂O ;
  D₁₂ = (A10) avec σ_Ar(T) (A17) et correction de haute densité (A15–A16) ; thermodiffusion : α_T(T) de Chapman–Enskog
  (table issue de Cantera : ≈ 0 à 300 K, 0,12 à 1000 K, 0,19 au-delà de 3000 K). Les radicaux diffusent comme H₂O × facteur de masse réduite.
Paroi : HK avec P_sat(T_int), σ(T_int) de Carey ; liquide : couche limite (Fyrillas & Szeri).
Dynamique : GILMORE + équation d'état de Tait (S&S 1999 éq. 2.10 ; n = 7,15, B = 3049,13 bar), KMP_DYN=km pour Keller–Miksis.

Utilisation (session propre) :
    ENV["KMP_JEU"]="SS"; ENV["KMP_EQ"]="1"
    # ENV["KMP_PACFAC"]="1.01325"      # si Pac = 1,2 atm (et non 1,2 bar)
    include("KMP_v45.jl")
    res = run_v45(n_cyc = 2)
    especes_collapse(res, 2);  plot_chimie(res; k = 2);  rebonds_collapse(res, 2)
Réglages (avant l'include) : KMP_DYN (gilmore|km), KMP_PACFAC, KMP_ALPHAT (nombre : α_T constant ; sinon table), KMP_PIF (0/1 : π dans A16), KMP_VIB.
Limites : produits non échangés avec le liquide ; conduction réactive et contrainte visqueuse du gaz (τ_rr) ignorées.
"""

ENV["KMP_VIB"] = get(ENV, "KMP_VIB", "1")
include("GT_base_v1.0.jl")

# ── Constantes ──────────────────────────────────────────────────────────
const Ng        = N_r
const Nl        = 40
const Tc_H2O    = 647.096
const Pc_H2O    = 22.064e6
const k_liq     = 0.607
const α_liq     = 1.457e-7
const CP_Ar     = CV_Ar + Rg
const NSP       = 9                                   # espèces : 1 H2O, 2 H, 3 OH, 4 O, 5 H2, 6 O2, 7 HO2, 8 H2O2, 9 Ar
const SPN       = ["H2O", "H", "OH", "O", "H2", "O2", "HO2", "H2O2", "Ar"]
const DYN       = lowercase(get(ENV, "KMP_DYN", "gilmore"))
const PACFAC    = parse(Float64, get(ENV, "KMP_PACFAC", "1.0"))
const PAC_EFF   = Pac * PACFAC
const ALPHAT_CST = haskey(ENV, "KMP_ALPHAT") ? parse(Float64, ENV["KMP_ALPHAT"]) : NaN
const LAMFAC    = parse(Float64, get(ENV, "KMP_LAMFAC", "1.0"))       # facteur multiplicatif sur λ_gaz (test de sensibilité)
const DIFFAC    = parse(Float64, get(ENV, "KMP_DIFFAC", "1.0"))       # facteur multiplicatif sur D₁₂ (test de sensibilité)
const HKSUP      = lowercase(get(ENV, "KMP_HKSUP", "cap"))              # interface T > T_crit : cap (P_sat plafonnée, défaut) | off | noevap | ext (P_sat prolongée) | antoine (Antoine de Reid, extrapolée) | cc (Clausius–Clapeyron, L constante)
const LATM       = parse(Float64, get(ENV, "KMP_LATM", "44000"))       # chaleur latente molaire [J/mol] du mode « cc »
const PIF_D     = get(ENV, "KMP_PIF", "0") == "1" ? π : 1.0     # facteur π de (A16) : 1 = tel qu'imprimé

const Pgas0     = PB_AUCUNE
const Ntot0     = Pgas0 * ((4/3) * π * (R0^3 - h3)) / (Rg * T0)
const bcov      = ((4/3) * π * h3) / Ntot0
const x0v       = Pv0 / Pgas0
const nc0       = Ntot0 / Ng

function Psat_H2O(T)
    Tm = min(T, 0.9999 * Tc_H2O)
    τ  = 1 - Tm / Tc_H2O
    return Pc_H2O * exp(Tc_H2O / Tm * (-7.85951783τ + 1.84408259τ^1.5 - 11.7866497τ^3 +
                                         22.6807411τ^3.5 - 15.9618719τ^4 + 1.80122502τ^7.5))
end
σ_carey(T) = T ≥ Tc_H2O ? zero(T) : (q = 1 - T / Tc_H2O; 0.2358 * q^1.256 * (1 - 0.625q))
const SIG_FAC = σ_surf / σ_carey(T0)

const Y1_LIQ, YMAX_LIQ = 2e-21, 3e-14
function _ratio_liq()
    lo, hi = 1.0001, 3.0
    for _ in 1:200
        mid = (lo + hi) / 2
        (Y1_LIQ * (mid^Nl - 1) / (mid - 1) > YMAX_LIQ) ? (hi = mid) : (lo = mid)
    end
    return (lo + hi) / 2
end
const dyl = Y1_LIQ .* _ratio_liq() .^ (0:Nl-1)
const yc_l = 0.5 .* (vcat(0.0, cumsum(dyl))[2:end] .+ vcat(0.0, cumsum(dyl))[1:end-1])
const dyc_l = yc_l[2:end] .- yc_l[1:end-1]

# Indices de l'état : [R, Ṙ, T_1..T_Ng, w[s,i] (s = 1..9, i = 1..Ng ; ordre s-majeur : iW0 + (s-1)Ng + i), θ_1..θ_Nl]
const iT0 = 2
const iW0 = 2 + Ng
const iθ0 = 2 + Ng + NSP * Ng
@inline iw(s, i) = iW0 + (s - 1) * Ng + i

# ── Mécanisme de Maas & Warnatz 1988, Table 1 ───────────────────────────
const MW_A  = [2e+14, 1.46e+13, 50600, 22400, 1e+08, 4.45e+08, 1.5e+09, 1.51e+10, 1.8e+18, 6.99e+18, 2.2e+22, 3.8e+23, 2.9e+17, 6.81e+18, 2.3e+18, 3.26e+18, 1.5e+14, 1.33e+13, 2.5e+13, 6.84e+13, 3e+13, 2.67e+13, 1.8e+13, 2.18e+13, 6e+13, 7.31e+14, 2.5e+11, 3.25e+22, 2.1e+24, 1.7e+12, 1.15e+12, 1e+13, 2.67e+12, 2.8e+13, 8.4e+12, 5.4e+12, 1.63e+13]
const MW_B  = [0, 0, 2.67, 2.67, 1.6, 1.6, 1.14, 1.14, -1, -1, -2, -2, -1, -1, -0.8, -0.8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -2, 0, 0, 0, 0, 0, 0, 0, 0]
const MW_E  = [70300, 2080, 26300, 18400, 13800, 77130, 420, 71640, 0, 436080, 0, 499410, 0, 496410, 0, 195880, 4200, 168300, 2900, 243100, 7200, 242520, -1700, 230610, 0, 303530, -5200, 0, 206800, 15700, 80880, 15000, 307510, 26800, 84090, 4200, 132710]     # J/mol (Table 1 : kJ/mol × 1000)
const MW_M  = [false, false, false, false, false, false, false, false, true, true, true, true, true, true, true, true, false, false, false, false, false, false, false, false, false, false, false, true, true, false, false, false, false, false, false, false, false]
const MW_R  = [(6, 2), (3, 4), (5, 4), (3, 2), (5, 3), (1, 2), (3, 3), (1, 4), (2, 2), (5,), (2, 3), (1,), (4, 4), (6,), (2, 6), (7,), (7, 2), (3, 3), (7, 2), (5, 6), (7, 2), (1, 4), (7, 4), (3, 6), (7, 3), (1, 6), (7, 7), (3, 3), (8,), (8, 2), (5, 7), (8, 2), (1, 3), (8, 4), (3, 7), (8, 3), (1, 7)]
const MW_NU = [0 0 0 0 1 -1 1 -1 0 0 1 -1 0 0 0 0 0 0 0 0 1 -1 0 0 1 -1 0 0 0 0 0 1 -1 0 0 1 -1; -1 1 1 -1 1 -1 0 0 -2 2 -1 1 0 0 -1 1 -1 1 -1 1 -1 1 0 0 0 0 0 0 0 -1 1 -1 1 0 0 0 0; 1 -1 1 -1 -1 1 -2 2 0 0 -1 1 0 0 0 0 2 -2 0 0 0 0 1 -1 -1 1 0 -2 2 0 0 1 -1 1 -1 -1 1; 1 -1 -1 1 0 0 1 -1 0 0 0 0 -2 2 0 0 0 0 0 0 1 -1 -1 1 0 0 0 0 0 0 0 0 0 -1 1 0 0; 0 0 -1 1 -1 1 0 0 1 -1 0 0 0 0 0 0 0 0 1 -1 0 0 0 0 0 0 0 0 0 1 -1 0 0 0 0 0 0; -1 1 0 0 0 0 0 0 0 0 0 0 1 -1 -1 1 0 0 1 -1 0 0 1 -1 1 -1 1 0 0 0 0 0 0 0 0 0 0; 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 -1 -1 1 -1 1 -1 1 -1 1 -1 1 -2 0 0 1 -1 0 0 1 -1 1 -1; 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 1 -1 -1 1 -1 1 -1 1 -1 1]
const NMW   = 37

const MW_EFF = [6.5, 0.0, 0.0, 0.0, 1.0, 0.35, 0.0, 0.0]      # efficacités de tiers corps (Ar = 1)

# ── Thermochimie des 8 espèces (énergie interne absolue, J/mol) ─────────
const ROT_S = [1.5, 0.0, 1.0, 0.0, 1.0, 1.0, 1.5, 1.5]
const THV_S = ((2295.0, 5262.0, 5404.0), (), (5137.0,), (), (5990.0,), (2239.0,),
               (4944.0, 2003.0, 1580.0), (5178.0, 5191.0, 2007.0, 1822.0, 1252.0, 547.0))
const HF_S  = [-241825.0, 217997.0, 39347.0, 249174.0, 0.0, 0.0, 12552.0, -135879.0]   # J/mol à 298,15 K (GRI-Mech)
@inline function uth_s(s, T)
    u = (1.5 + ROT_S[s]) * Rg * T
    if VIB_ON
        for θv in THV_S[s]; u += Rg * θv / expm1(θv / T); end
    end
    return u
end
@inline function cv_s(s, T)
    c = (1.5 + ROT_S[s]) * Rg
    if VIB_ON
        for θv in THV_S[s]; z = θv / T; c += Rg * z^2 * exp(z) / expm1(z)^2; end
    end
    return c
end
const U0_S = [HF_S[s] - Rg * 298.15 - uth_s(s, 298.15) for s in 1:8]
@inline u_sp(s, T) = U0_S[s] + uth_s(s, T)

# ── Transport : D₁₂ (A10, A15–A16) et α_T(T) ────────────────────────────
@inline Ω11(Ts) = 1.06036 * Ts^-0.15610 + 0.19300 * exp(-0.47635 * Ts) + 1.03587 * exp(-1.52996 * Ts) + 1.76474 * exp(-3.89411 * Ts)
const M12_gmol = 2 * (M_Ar_kg * 1e3) * (M_H2O * 1e3) / (M_Ar_kg * 1e3 + M_H2O * 1e3)
# T [K], P [Pa], xn = fraction « non-Ar » (traitée comme H₂O), ρ̄ [mol/m³] → D₁₂ [m²/s]
function D12_SS(T, P, xn, ρ̄)
    T   = clamp(T, 150.0, 2.0e5)
    σa  = σ_Ar_T(T); σ12 = sqrt(σa * SIG_H2O); e12 = sqrt(EPS_Ar * EPS_H2O)
    D0  = 0.002628 * sqrt(T^3 / M12_gmol) / ((P / 101325.0) * σ12^2 * Ω11(T / e12)) * 1e-4
    n   = ρ̄ * NA; n1 = (1 - xn) * n; n2 = xn * n
    s1  = σa * 1e-10; s2 = SIG_H2O * 1e-10
    Y   = 1 + PIF_D * (2/3) * n1 * s1^3 * (s1 + 4s2) / (4s1 + 4s2) + PIF_D * (2/3) * n2 * s2^3 * (s2 + 4s1) / (4s1 + 4s2)
    return D0 / Y
end
const AT_T = [150.0, 300.0, 1000.0, 3000.0, 6000.0, 9000.0, 2.0e5]
const AT_V = [0.0, 0.002, 0.117, 0.178, 0.188, 0.189, 0.189]
@inline function alphaT(T)
    isnan(ALPHAT_CST) || return ALPHAT_CST
    isfinite(T) || return AT_V[1]
    T ≤ AT_T[1] && return AT_V[1]
    T ≥ AT_T[end] && return AT_V[end]
    j = searchsortedlast(AT_T, T)
    f = (T - AT_T[j]) / (AT_T[j+1] - AT_T[j])
    return (1 - f) * AT_V[j] + f * AT_V[j+1]
end
const DFAC = [1.0, 3.5, 1.0, 1.1, 2.8, 0.85, 0.8, 0.8]      # D_s / D_H2O,Ar (masse réduite, σ)

# Équation d'état de Tait (S&S 1999) pour Gilmore
const TAIT_n = 7.15
const TAIT_B = 3.04913e8
const TAIT_P0 = 101325.0

# ═══════════════════════════════════════════════════════════════════════
# Second membre : p = (hk = Bool, chem = Bool, diag = Ref{Float64})
# ═══════════════════════════════════════════════════════════════════════
function kmp_v45!(du, u, p, t)
    Tn  = eltype(u)
    R   = u[1]
    Ṙ   = DYN == "km" ? clamp(u[2], -0.99 * c_L, 0.99 * c_L) : u[2]
    R_c = max(R, R_min0 * 1.001)

    ns = Matrix{Tn}(undef, NSP, Ng); n = Vector{Tn}(undef, Ng); xw = Vector{Tn}(undef, Ng); xn = Vector{Tn}(undef, Ng)
    for i in 1:Ng
        nt = zero(Tn)
        for s in 1:NSP
            ns[s, i] = max(u[iw(s, i)], 0.0) * nc0
            nt += ns[s, i]
        end
        n[i]  = max(nt, 1e-30 * nc0)
        xw[i] = ns[1, i] / n[i]
        xn[i] = clamp(1 - ns[9, i] / n[i], 0.0, 1.0)         # fraction « non-Ar »
    end
    Tg = Vector{Tn}(undef, Ng)
    for i in 1:Ng; Tg[i] = clamp(u[iT0 + i], 50.0, 1.0e6); end
    Ntot = sum(n)
    Vb   = (4/3) * π * R_c^3
    ΣnRT = zero(Tn)
    for i in 1:Ng; ΣnRT += n[i] * Rg * Tg[i]; end
    P = max(ΣnRT / max(Vb - bcov * Ntot, 1e-3 * (4/3) * π * h3), 1.0)

    v = Vector{Tn}(undef, Ng); V = Vector{Tn}(undef, Ng)
    rf = Vector{Tn}(undef, Ng); rc = Vector{Tn}(undef, Ng)
    cum = zero(Tn)
    for i in 1:Ng
        v[i] = Rg * Tg[i] / P + bcov
        V[i] = n[i] * v[i]
        rin3 = cum
        cum += V[i] * 3 / (4π)
        rf[i] = cbrt(cum)
        rc[i] = cbrt((rin3 + cum) / 2)
    end

    # flux internes : 8 espèces (l'argon compense) + énergie
    Jv = Matrix{Tn}(undef, 8, Ng - 1); Jsum = Vector{Tn}(undef, Ng - 1); F = Vector{Tn}(undef, Ng - 1)
    for i in 1:Ng-1
        Ti, Tj = Tg[i], Tg[i+1]
        Tf  = (Ti + Tj) / 2; xnf = (xn[i] + xn[i+1]) / 2
        ρf  = (n[i] / V[i] + n[i+1] / V[i+1]) / 2
        λf  = LAMFAC * k_melange(Tf, xnf, ρf)
        dr  = rc[i+1] - rc[i]; A = 4π * rf[i]^2
        dTdr = (Tj - Ti) / dr
        Df  = DIFFAC * D12_SS(Tf, P, xnf, ρf)
        cf  = P / (Rg * Tf)
        αTf = alphaT(Tf)
        hAr = CP_Ar * Tf
        Fi  = -λf * A * dTdr
        js  = zero(Tn)
        for s in 1:8
            xa = ns[s, i] / n[i]; xb = ns[s, i+1] / n[i+1]
            soret = s == 1 ? (-αTf * ((xa + xb) / 2) * (1 - (xa + xb) / 2)) * dTdr / Tf : zero(Tn)
            J_s = -A * cf * Df * DFAC[s] * ((xb - xa) / dr + soret)
            Jv[s, i] = J_s
            js += J_s
            Fi += ((u_sp(s, Tf) + Rg * Tf) - hAr) * J_s
        end
        Jsum[i] = js; F[i] = Fi
    end

    # paroi
    TN  = Tg[Ng]
    λw  = LAMFAC * k_melange(TN, xn[Ng], n[Ng] / V[Ng])
    Aw  = 4π * R_c^2
    a_w = λw * Aw / max(R_c - rc[Ng], 1e-12)
    c_w = yc_l[1] / (Aw * k_liq * R_c^2)
    θ1  = u[iθ0 + 1]
    Tw  = clamp((T0 + θ1 + c_w * a_w * TN) / (1 + c_w * a_w), 150.0, 1.0e5)
    Qw  = a_w * (TN - Tw)
    Tw isa Float64 && (p.diag[] = Tw)
    Pvs = Pv0 * Psat_H2O(Tw) / Psat_H2O(T0)
    # mode « ext » : au-delà du point critique, P_sat prolongée exponentiellement avec la pente de la courbe de saturation au point critique
    # (dP/dT ≈ 0,268 MPa/K → dlnP/dT ≈ 0,01215 K⁻¹) ; test de sensibilité, sans sens physique strict
    (HKSUP == "ext" && Tw > Tc_H2O) && (Pvs = Pv0 * Pc_H2O * exp(0.01215 * (Tw - Tc_H2O)) / Psat_H2O(T0))
    # mode « antoine » : P_sat par la corrélation d'Antoine de Reid, Prausnitz & Poling (4e éd.) pour l'eau, valable à 284–441 K, extrapolée au-delà :
    # ln P[mmHg] = 18,3036 − 3816,44 / (T − 46,13). Constantes citées de mémoire : à vérifier.
    HKSUP == "antoine" && (Pvs = Pv0 * exp(-3816.44 / (Tw - 46.13) + 3816.44 / (T0 - 46.13)))
    # mode « cc » : Clausius–Clapeyron intégrée à chaleur latente constante (L_mol en J/mol, défaut 44 000)
    HKSUP == "cc" && (Pvs = Pv0 * exp(-(LATM / Rg) * (1 / Tw - 1 / T0)))
    J   = p.hk ? Aw * β_HK * (σ_e * Pvs / sqrt(Tw) - σ_c * xw[Ng] * P / sqrt(TN)) : zero(Tn)
    if Tw > Tc_H2O                                           # interface au-delà du point critique de l'eau
        HKSUP == "off"    && (J = zero(Tn))                  # pas d'échange de masse
        HKSUP == "noevap" && (J = min(J, zero(Tn)))          # condensation permise, évaporation supprimée
    end

    # liquide
    D   = α_liq * R_c^4
    Φ   = Qw / Aw / (k_liq * R_c^2)
    Fl  = Vector{Tn}(undef, Nl + 1)
    Fl[1] = D * Φ
    for j in 1:Nl-1; Fl[j+1] = -D * (u[iθ0 + j + 1] - u[iθ0 + j]) / dyc_l[j]; end
    Fl[Nl+1] = D * u[iθ0 + Nl] / (0.5 * dyl[Nl])
    for j in 1:Nl; du[iθ0 + j] = (Fl[j] - Fl[j+1]) / dyl[j]; end

    # bilans de moles par espèce [mol/s]
    dns = zeros(Tn, NSP, Ng)
    for i in 1:Ng
        for s in 1:8
            d = zero(Tn)
            i > 1  && (d += Jv[s, i-1])
            i < Ng && (d -= Jv[s, i])
            dns[s, i] = d
        end
        d = zero(Tn)
        i > 1  && (d -= Jsum[i-1])
        i < Ng && (d += Jsum[i])
        dns[9, i] = d
    end
    dns[1, Ng] += J
    if p.chem
        kr = Vector{Tn}(undef, NMW)
        for i in 1:Ng
            T    = Tg[i]
            Vcm  = V[i] * 1e6
            cAr  = ns[9, i] / Vcm
            M    = cAr
            for s in 1:8; M += MW_EFF[s] * ns[s, i] / Vcm; end
            for j in 1:NMW
                k = MW_A[j] * T^MW_B[j] * exp(-MW_E[j] / (Rg * T))
                for s in MW_R[j]; k *= ns[s, i] / Vcm; end
                MW_M[j] && (k *= M)
                kr[j] = k * Vcm                                   # mol/s
            end
            for s in 1:8
                acc = zero(Tn)
                for j in 1:NMW
                    nuj = MW_NU[s, j]
                    nuj != 0 && (acc += nuj * kr[j])
                end
                dns[s, i] += acc
            end
        end
    end

    # énergie et fermeture de Ṗ
    G = Vector{Tn}(undef, Ng); cpt = Vector{Tn}(undef, Ng); cvt = Vector{Tn}(undef, Ng); dn = Vector{Tn}(undef, Ng)
    for i in 1:Ng
        Fin  = i == 1  ? zero(Tn) : F[i-1]
        Fout = i == Ng ? Qw : F[i]
        Ti   = Tg[i]
        E    = Fin - Fout - CV_Ar * Ti * dns[9, i]
        cvn  = ns[9, i] * CV_Ar
        dni  = dns[9, i]
        for s in 1:8
            E   -= u_sp(s, Ti) * dns[s, i]
            cvn += ns[s, i] * cv_s(s, Ti)
            dni += dns[s, i]
        end
        if i == Ng
            Tin = J > 0 ? Tw : TN
            E += (u_sp(1, Tin) + Rg * Tin) * J
        end
        dn[i]  = dni
        cvt[i] = cvn / n[i]
        cpt[i] = cvt[i] + Rg
        G[i]   = -P * dn[i] * v[i] + E
    end
    num = -4π * R_c^2 * Ṙ
    den = zero(Tn)
    for i in 1:Ng
        num += (Rg / P) * G[i] / cpt[i] + dn[i] * v[i]
        den += n[i] * Rg * Tg[i] * cvt[i] / cpt[i]
    end
    Ṗ = P^2 * num / den
    for i in 1:Ng
        du[iT0 + i] = (n[i] * Rg * Tg[i] * Ṗ / P + G[i]) / (n[i] * cpt[i])
        for s in 1:NSP; du[iw(s, i)] = dns[s, i] / nc0; end
    end

    # dynamique de la bulle
    σT  = σ_surf * σ_carey(Tw) / σ_carey(T0)
    P∞  = P0 - PAC_EFF * sin(ω * t + φ0)
    Ṗ∞  = -PAC_EFF * ω * cos(ω * t + φ0)
    surf  = 2σT / R_c
    visc  = 4μ * Ṙ / R_c
    dsurf = 2σT * Ṙ / R_c^2
    dvisc = 4μ * Ṙ^2 / R_c^2
    du[1] = Ṙ
    if DYN == "km"
        mach  = clamp(Ṙ / c_L, -0.99, 0.99)
        denom = max((1.0 - mach) * R_c, R_min0 * 0.01)
        A_km = 1.5 * Ṙ^2 * (1.0 - mach / 3.0)
        B_km = (1.0 + mach) * (P - surf - visc - P∞) / ρL + (R_c / c_L) * (Ṗ + dsurf + dvisc - Ṗ∞) / ρL
        du[2] = (B_km - A_km) / denom
    else                                                       # Gilmore + Tait
        Pb   = P - surf - visc
        Pbd  = Ṗ + dsurf + dvisc
        Kt   = (TAIT_P0 + TAIT_B)^(1 / TAIT_n) / ρL
        a1   = (TAIT_n - 1) / TAIT_n
        Bb   = max(Pb + TAIT_B, 1e6); B∞ = P∞ + TAIT_B
        H    = TAIT_n * Kt / (TAIT_n - 1) * (Bb^a1 - B∞^a1)
        Hd   = Kt * (Bb^(-1 / TAIT_n) * Pbd - B∞^(-1 / TAIT_n) * Ṗ∞)
        ρb   = ρL * (Bb / (TAIT_P0 + TAIT_B))^(1 / TAIT_n)
        Cb   = sqrt(TAIT_n * Bb / ρb)
        Mb   = clamp(Ṙ / Cb, -0.99, 0.99)
        du[2] = ((1 + Mb) * H + R_c / Cb * (1 - Mb) * Hd - 1.5 * (1 - Mb / 3) * Ṙ^2) / ((1 - Mb) * R_c)
    end
    return nothing
end

# ═══════════════════════════════════════════════════════════════════════
# Intégration
# ═══════════════════════════════════════════════════════════════════════
# hors domaine : rayon sous le cœur dur, ou état non fini (NaN/Inf) dans un étage du solveur
hors_domaine45(u, p, t) = !all(isfinite, u) || hors_domaine(u, p, t)

const ATOL_V45 = vcat([1e-12, 1e-6], fill(1e-6, Ng), fill(1e-12, NSP * Ng), fill(1e-4, Nl))

function solve_v45(u0, t0, t1, p, rapide)
    prob = ODEProblem(kmp_v45!, u0, (t0, t1), p)
    if rapide
        return solve(prob, Rodas5P(),
                     callback = CallbackSet(cb_Rmax, cb_sortie_raide),
                     isoutofdomain = hors_domaine45,
                     reltol = 1e-7, abstol = ATOL_V45, dt = 1e-14,
                     dtmin = 1e-22, force_dtmin = false, maxiters = 200_000_000)
    else
        return solve(prob, Rodas5P(),
                     callback = CallbackSet(cb_Rmax, cb_entree_raide),
                     isoutofdomain = hors_domaine45,
                     reltol = 1e-7, abstol = ATOL_V45, dt = 1e-12,
                     dtmin = 1e-20, force_dtmin = true, maxiters = 100_000_000)
    end
end

# Pression du gaz à partir d'un état v
function P_gaz(v)
    Rj  = max(v[1], R_min0 * 1.001)
    nt  = 0.0; SnRT = 0.0
    for i in 1:Ng
        ni = sum(max(v[iw(s, i)], 0.0) for s in 1:NSP) * nc0
        nt += ni; SnRT += ni * Rg * clamp(v[iT0 + i], 50.0, 1e6)
    end
    return max(SnRT / max((4/3) * π * Rj^3 - bcov * nt, 1e-3 * (4/3) * π * h3), 1.0)
end

function _run_pass_v45(; n_cyc = 2, hk = true, chem = true, verbose = true)
    T_end = n_cyc / νac
    p     = (hk = hk, chem = chem, diag = Ref(T0))
    u     = zeros(2 + Ng + NSP * Ng + Nl)
    u[1] = R0
    for i in 1:Ng
        u[iT0 + i] = T0
        u[iw(1, i)] = x0v
        u[iw(9, i)] = 1 - x0v
    end
    t     = 0.0
    ts = Float64[]; Rs = Float64[]; Rds = Float64[]; Tc_ = Float64[]; Ti_ = Float64[]; Nw = Float64[]
    Ps = Float64[]; NNs = Float64[]
    Xs = Vector{Vector{Float64}}(); Tcell = Vector{Vector{Float64}}(); Nsp = Vector{Matrix{Float64}}()
    du = zeros(length(u))

    function stocke!(sol, dt_save, premier; fine = 0.0)
        t0, t1 = sol.t[1], sol.t[end]
        grille = collect(t0:dt_save:t1)
        (isempty(grille) || grille[end] < t1) && push!(grille, t1)
        if fine > 0                                       # fin de phase lente : pas de stockage de 5 ps sur les `fine` dernières secondes
            tf = max(t0, t1 - fine)
            grille = vcat(filter(<(tf), grille), collect(tf:5e-12:t1))
            grille[end] < t1 && push!(grille, t1)
        end
        for j in (premier ? 1 : 2):length(grille)
            v = sol(grille[j])
            kmp_v45!(du, v, p, grille[j])
            M = [max(v[iw(s, i)], 0.0) * nc0 for s in 1:NSP, i in 1:Ng]
            nv = vec(sum(M, dims = 1))
            push!(Ps, P_gaz(v)); push!(NNs, nv[Ng])
            push!(ts, grille[j]); push!(Rs, v[1]); push!(Rds, v[2])
            push!(Tc_, v[iT0 + 1]); push!(Ti_, p.diag[]); push!(Nw, sum(M[1, :]))
            push!(Xs, clamp.(M[1, :] ./ nv, 0.0, 1.0)); push!(Tcell, collect(v[iT0+1:iT0+Ng])); push!(Nsp, M)
        end
    end

    nphase = 0
    while t < T_end - 1e-12
        sol = solve_v45(u, t, T_end, p, false)
        stocke!(sol, 2e-8, isempty(ts); fine = 6e-9)
        t = sol.t[end]; u = copy(sol.u[end])
        verbose && @printf("  [lente]    t=%.4f µs  R=%.3f µm  T_ctr=%.0f K  N_H2O=%.3e  (%s)\n",
                           t*1e6, u[1]*1e6, u[iT0+1], nc0*sum(u[iw(1, i)] for i in 1:Ng)*NA, string(sol.retcode))
        if !(sol.retcode in (ReturnCode.Success, ReturnCode.Terminated))
            @warn "Phase lente en échec ($(sol.retcode)) à t=$(t*1e6) µs — arrêt"; break
        end
        (t ≥ T_end - 1e-12 || u[1] > R_MAX_LIMITE || u[1] > R_SEUIL_COLLAPSE * 1.001) && break

        sol = solve_v45(u, t, T_end, p, true)
        stocke!(sol, 5e-12, false)
        t = sol.t[end]; u = copy(sol.u[end])
        nphase += 1
        verbose && @printf("  [collapse %2d] t=%.4f µs  R=%.3f µm  T_ctr=%.0f K  N_H2O=%.3e  (%s)\n",
                           nphase, t*1e6, u[1]*1e6, u[iT0+1], nc0*sum(u[iw(1, i)] for i in 1:Ng)*NA, string(sol.retcode))
        if !(sol.retcode in (ReturnCode.Success, ReturnCode.Terminated))
            @warn "Phase de collapse en échec ($(sol.retcode)) à t=$(t*1e6) µs — arrêt"; break
        end
    end
    return (t = ts, R = Rs, Rdot = Rds, T = Tc_, Tint = Ti_, nH2O = Nw, x = Xs, Tcell = Tcell, P = Ps, nN = NNs,
            Nsp = Nsp, n_cyc = n_cyc)
end

"""
    run_v45(; n_cyc, hk, chem)

Modèle v45 : gaz à pression uniforme avec chimie H/O (Maas & Warnatz) couplée à deux sens + liquide (couche limite) +
Gilmore/Tait. res.T = T au centre ; res.Tcell[j] = T par cellule ; res.Nsp[j] = matrice 9×Ng des moles par espèce
(H2O,H,OH,O,H2,O2,HO2,H2O2,Ar) ; res.x[j] = fraction molaire de H₂O par cellule.
"""
function run_v45(; n_cyc = 2, hk = true, chem = true, verbose = true)
    verbose && println("\n══ v45 : chimie couplée (M&W 37 réactions), $(DYN == "km" ? "Keller–Miksis" : "Gilmore+Tait"), Pac_eff = $(round(PAC_EFF/1e5, digits=4)) bar ══")
    res = _run_pass_v45(; n_cyc = n_cyc, hk = hk, chem = chem, verbose = verbose)
    jc  = collapse_principal(res, n_cyc)
    idx = findall(tt -> (n_cyc-1)/νac ≤ tt < n_cyc/νac, res.t)
    @printf("  → R_max = %.2f µm | R_min(coll) = %.0f nm | T_ctr,max = %.0f K | T_cell,max = %.0f K | T_int,max = %.0f K | N_H2O(coll) = %.3e | N_max = %.3e\n",
            maximum(res.R[idx])*1e6, res.R[jc]*1e9, maximum(res.T[idx]), maximum(maximum(res.Tcell[j]) for j in idx), maximum(res.Tint[idx]),
            res.nH2O[jc]*NA, maximum(res.nH2O[idx])*NA)
    bilan_cycles(res)
    return res
end

# ═══════════════════════════════════════════════════════════════════════
# Analyse chimie autour du collapse principal du cycle k
# ═══════════════════════════════════════════════════════════════════════
function especes_collapse(res, k = 2; demi_fenetre = 8e-9)
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi_fenetre, res.t)
    tot(s, j) = sum(res.Nsp[j][s, :]) * NA
    @printf("\n  Espèces autour du collapse (cycle %d, ±%.0f ns, %d points) — molécules, somme sur les cellules\n", k, demi_fenetre*1e9, length(idx))
    @printf("  %-5s %-12s %-12s %-12s\n", "", "max", "au collapse", "fin fenêtre")
    for s in 1:8
        @printf("  %-5s %-12.3e %-12.3e %-12.3e\n", SPN[s], maximum(tot(s, j) for j in idx), tot(s, jc), tot(s, idx[end]))
    end
    jm = argmax([res.T[j] for j in idx]); 
    for dt in (-5e-9, 0.0, 5e-9)
        j = argmin(abs.(res.t .- (tc + dt)))
        @printf("  N(H2O) à %+.0f ns : %.3e\n", dt*1e9, tot(1, j))
    end
    @printf("  T_centre max (fenêtre) = %.0f K | H₂O dissocié au collapse : %.0f %% (par rapport à −5 ns)\n", maximum(res.T[idx]),
            100 * (1 - tot(1, jc) / tot(1, argmin(abs.(res.t .- (tc - 5e-9))))))
    return nothing
end

# Rayons des cellules (volumes cumulés) à l'indice j
function rayons_cellules(res, j)
    M  = res.Nsp[j]
    n  = vec(sum(M, dims = 1))
    V  = [n[i] * (Rg * res.Tcell[j][i] / res.P[j] + bcov) for i in 1:Ng]
    r_ext = cbrt.(cumsum(V) .* (3 / (4π))); r_int = [0.0; r_ext[1:end-1]]
    r_mid = cbrt.((r_int .^ 3 .+ r_ext .^ 3) ./ 2)
    return r_mid, r_ext, V
end

"""
    plot_chimie(res; k = 2, demi_fenetre = 8e-9, decalages_ns = [-1,-0.5,0,0.5,1,2,4], fichier = nothing)

4 panneaux autour du collapse (origine : maximum de T au centre) : (1) nombres de molécules des 8 espèces (log) ;
(2) T(t) centre, interface, cellules ; (3) profils T(r) ; (4) densité de H₂O n(r) = N_i/V_i.
"""
function plot_chimie(res; k = 2, demi_fenetre = 8e-9, decalages_ns = [-1, -0.5, 0, 0.5, 1, 2, 4], fichier = nothing)
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi_fenetre, res.t)
    jT  = idx[argmax(res.T[idx])]; t0 = res.t[jT]
    tn  = (res.t[idx] .- t0) .* 1e9
    noms = ["H₂O", "H", "OH", "O", "H₂", "O₂", "HO₂", "H₂O₂"]
    p1 = plot(xlabel = "t − t(T_max)  [ns]", ylabel = "nombre de molécules", yscale = :log10, ylims = (1e3, 1e10),
              yticks = (10.0 .^ (3:10), ["10" * join(Dict('0'=>'⁰','1'=>'¹','2'=>'²','3'=>'³','4'=>'⁴','5'=>'⁵','6'=>'⁶','7'=>'⁷','8'=>'⁸','9'=>'⁹')[c] for c in string(k10)) for k10 in 3:10]),
              title = "Espèces (somme sur les cellules)", legend = :bottomright)
    for s in 1:8
        plot!(p1, tn, [max(sum(res.Nsp[j][s, :]) * NA, 1.0) for j in idx], lw = 2, label = noms[s])
    end
    p2 = plot(xlabel = "t − t(T_max)  [ns]", ylabel = "T [K]", title = "Température", legend = :topright)
    plot!(p2, tn, res.T[idx], lw = 2.5, color = :black, label = "centre")
    plot!(p2, tn, res.Tint[idx], lw = 2, ls = :dash, color = :gray, label = "interface")
    for i in (5, 10, 15, 20, 25)
        plot!(p2, tn, [res.Tcell[j][i] for j in idx], lw = 1.2, label = "cellule $i")
    end
    p3 = plot(xlabel = "r [nm]", ylabel = "T [K]", title = "Profil T(r)", legend = :topright)
    p4 = plot(xlabel = "r [nm]", ylabel = "n(H₂O) = N_i/V_i  [cm⁻³]", yscale = :log10, title = "Densité de H₂O", legend = :bottomleft)
    for d in decalages_ns
        t = t0 + d * 1e-9
        (t < res.t[idx[1]] || t > res.t[idx[end]]) && continue
        j = min(searchsortedfirst(res.t, t), length(res.t))
        rm, re, V = rayons_cellules(res, j)
        lab = @sprintf("%+.1f ns (R = %.0f nm)", d, res.R[j] * 1e9)
        plot!(p3, [rm .* 1e9; res.R[j] * 1e9], [res.Tcell[j]; res.Tint[j]], lw = 2, label = lab)
        plot!(p4, rm .* 1e9, [max(res.Nsp[j][1, i], 1e-30) * NA / (V[i] * 1e6) for i in 1:Ng], lw = 2, label = lab)
    end
    fig = plot(p1, p2, p3, p4, layout = (2, 2), size = (1300, 950), left_margin = 6Plots.mm, bottom_margin = 4Plots.mm)
    fichier === nothing || savefig(fig, fichier)
    return fig
end

"""
    plot_T_cycle(res; k = 2, tmax_zoom = nothing, fichier = nothing)

Évolution de la température du gaz sur le cycle k. Panneau du haut : R(t). Milieu : T(t) en échelle linéaire (centre,
cellules 5/10/15/20/25, dernière cellule au contact du liquide, température moyenne pondérée par les moles, et
T de l'interface liquide) zoomée sur l'expansion (de t = début du cycle à t(R_max) + 1 µs, ou jusqu'à `tmax_zoom` en µs).
Bas : tout le cycle, T en échelle log.
"""
function plot_T_cycle(res; k = 2, tmax_zoom = nothing, fichier = nothing)
    t1 = (k - 1) / νac; t2 = k / νac
    idx = findall(t -> t1 ≤ t < t2, res.t)
    tμ  = (res.t[idx] .- t1) .* 1e6
    iR  = argmax(res.R[idx]); tRm = tμ[iR]
    Tmoy = [begin
                M = res.Nsp[j]; n = vec(sum(M, dims = 1))
                sum(n .* res.Tcell[j]) / sum(n)
            end for j in idx]
    tz  = tmax_zoom === nothing ? tRm + 1.0 : tmax_zoom
    iz  = findall(≤(tz), tμ)
    p1 = plot(tμ, res.R[idx] .* 1e6, lw = 2, color = :black, xlabel = "t [µs]", ylabel = "R [µm]", legend = false,
              title = @sprintf("Cycle %d : R_max = %.2f µm à t = %.2f µs", k, maximum(res.R[idx]) * 1e6, tRm))
    function courbes!(p, ii)
        plot!(p, tμ[ii], res.T[idx][ii], lw = 2.5, color = :black, label = "centre")
        for i in (5, 10, 15, 20, 25)
            plot!(p, tμ[ii], [res.Tcell[j][i] for j in idx[ii]], lw = 1.2, label = "cellule $i")
        end
        plot!(p, tμ[ii], [res.Tcell[j][Ng] for j in idx[ii]], lw = 1.8, color = :red, label = "dernière cellule (paroi)")
        plot!(p, tμ[ii], Tmoy[ii], lw = 2, ls = :dash, color = :blue, label = "T moyenne (pondérée)")
        plot!(p, tμ[ii], res.Tint[idx][ii], lw = 2, ls = :dot, color = :gray, label = "interface liquide")
    end
    p2 = plot(xlabel = "t [µs]", ylabel = "T [K]", title = "Expansion (zoom, échelle linéaire)", legend = :best)
    courbes!(p2, iz)
    hline!(p2, [T0], color = :green, ls = :dashdot, label = "T₀ = 298,15 K")
    p3 = plot(xlabel = "t [µs]", ylabel = "T [K]", yscale = :log10, ylims = (50, 2e4), title = "Cycle complet (échelle log)", legend = false)
    courbes!(p3, 1:length(idx))
    fig = plot(p1, p2, p3, layout = (3, 1), size = (1100, 1100), left_margin = 6Plots.mm, bottom_margin = 3Plots.mm)
    fichier === nothing || savefig(fig, fichier)
    # petit bilan numérique de l'expansion
    j0 = idx[1:iR]
    @printf("\n  Expansion (cycle %d) : T centre min = %.1f K | T moyenne min = %.1f K | T paroi (dernière cellule) : min %.1f K, max %.1f K | T interface : min %.1f K, max %.1f K\n",
            k, minimum(res.T[j0]), minimum(Tmoy[1:iR]), minimum(res.Tcell[j][Ng] for j in j0), maximum(res.Tcell[j][Ng] for j in j0),
            minimum(res.Tint[j0]), maximum(res.Tint[j0]))
    return fig
end

"""
    bilan_energie_chimie(res; k = 2, demi_fenetre = 8e-9)

Énergie chimique stockée dans les produits autour du collapse du cycle k (J), calculée à partir de res.Nsp :
E_chim(t) = Σ_s U0_s·N_s (énergie de formation, sans la part thermique), rapportée à l'état initial (H₂O pur).
Affiche, à −5 ns, au collapse et à +5 ns : énergie chimique par espèce, énergie chimique totale, énergie thermique du gaz
Σ N_s·u_th_s(T) (somme sur cellules) et énergie chimique par molécule de H₂O dissociée.
"""
function bilan_energie_chimie(res; k = 2, demi_fenetre = 8e-9)
    jc = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi_fenetre, res.t)
    jT = idx[argmax(res.T[idx])]
    pts = [("−5 ns", argmin(abs.(res.t .- (tc - 5e-9)))), ("collapse", jc), ("T max", jT), ("+5 ns", argmin(abs.(res.t .- (tc + 5e-9))))]
    # référence : H₂O au moment −5 ns (énergie chimique du H₂O seul vs produits)
    nm = SPN[1:8]
    println("\n  Bilan d'énergie chimique autour du collapse (cycle $k) — J par bulle ; U0 de GRI-Mech, 298,15 K")
    @printf("  %-9s %-11s %-11s %-12s %-12s %-12s %-13s\n", "instant", "N(H₂O)", "dissociés", "E_chim [nJ]", "E_therm [nJ]", "T_ctr [K]", "E_chim/diss [eV]")
    j0 = pts[1][2]
    Nh0 = sum(res.Nsp[j0][1, :])
    for (lab, j) in pts
        M = res.Nsp[j]
        Echim = sum(U0_S[s] * sum(M[s, :]) for s in 1:8)                    # J (U0 en J/mol × mol)
        Etherm = 0.0
        for i in 1:Ng
            Etherm += sum(M[s, i] * uth_s(s, res.Tcell[j][i]) for s in 1:8) + M[9, i] * CV_Ar * res.Tcell[j][i]
        end
        Nh = sum(M[1, :]); diss = max(Nh0 - Nh, 1e-30)
        if j == j0                                                           # ligne de référence : pas de quantité « dissociée »
            @printf("  %-9s %-11.3e %-11s %-12.4f %-12.4f %-12.0f %-13s\n", lab, Nh * NA, "(réf.)", 0.0,
                    sum(sum(M[s, i] * uth_s(s, res.Tcell[j][i]) for s in 1:8) + M[9, i] * CV_Ar * res.Tcell[j][i] for i in 1:Ng) * 1e9, res.Tcell[j][1], "—")
            continue
        end
        Eref = U0_S[1] * Nh0                                                 # même matière, tout en H₂O
        @printf("  %-9s %-11.3e %-11.3e %-12.4f %-12.4f %-12.0f %-13.2f\n", lab, Nh * NA, diss * NA,
                (Echim - Eref) * 1e9, Etherm * 1e9, res.Tcell[j][1], (Echim - Eref) / (diss * NA) / 1.602176634e-19)
    end
    j = jc; M = res.Nsp[j]
    println("\n  Répartition de l'énergie chimique au collapse (nJ, par rapport à H₂O seul), par espèce :")
    for s in 1:8
        @printf("    %-5s N = %.3e  U0·N = %+.4f nJ\n", nm[s], sum(M[s, :]) * NA, U0_S[s] * sum(M[s, :]) * 1e9)
    end
    return nothing
end

"""
    plot_cumul(res; k = 2, demi_fenetre = 5e-9, fichier = nothing)

Figure 6 de S&S : nombres cumulés de molécules (somme sur toutes les cellules), de bas en haut : H₂O, +H₂, +O₂, +OH, +H, +O
(H₂O₂ et HO₂ négligés). Origine des temps : collapse (R minimum). Affiche aussi les incréments de chaque espèce au collapse.
"""
function plot_cumul(res; k = 2, demi_fenetre = 5e-9, fichier = nothing)
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi_fenetre, res.t)
    ordre = [1, 5, 6, 3, 2, 4]                       # H₂O, H₂, O₂, OH, H, O
    noms  = ["H₂O", "+ H₂", "+ O₂", "+ OH", "+ H", "+ O"]
    tn = (res.t[idx] .- tc) .* 1e9
    cum = zeros(length(idx)); bas = zeros(length(idx))
    p = plot(xlabel = "t − t(R min)  [ns]", ylabel = "nombre cumulé de molécules", title = "Cumul des espèces (type fig. 6 S&S)",
             legend = :topleft, ylims = (0, :auto))
    for (n, s) in enumerate(ordre)
        cum = bas .+ [sum(res.Nsp[j][s, :]) * NA for j in idx]
        plot!(p, tn, cum, fillrange = bas, fillalpha = 0.25, lw = 2, label = noms[n])
        bas = copy(cum)
    end
    fichier === nothing || savefig(p, fichier)
    @printf("\n  Cumul au collapse (cycle %d) : ", k)
    for (n, s) in enumerate(ordre)
        @printf("%s = %.2e   ", SPN[s], sum(res.Nsp[jc][s, :]) * NA)
    end
    @printf("\n  Total des molécules (hors H₂O₂, HO₂) = %.3e\n", sum(sum(res.Nsp[jc][s, :]) for s in ordre) * NA)
    return p
end

"""
    plot_fenetre_collapse(res; k = 2, demi_fenetre = 5e-9, fichier = nothing)

R(t), P(t) du gaz et T au centre autour du collapse du cycle k, pour comprendre les détails de la dynamique (par ex. une bosse
du nombre de molécules à ≈ +1 ns).
"""
function plot_fenetre_collapse(res; k = 2, demi_fenetre = 5e-9, fichier = nothing)
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi_fenetre, res.t)
    tn  = (res.t[idx] .- tc) .* 1e9
    p1 = plot(tn, res.R[idx] .* 1e9, lw = 2, legend = false, ylabel = "R [nm]", title = "Autour du collapse (cycle $k)")
    p2 = plot(tn, res.P[idx] ./ 1e9, lw = 2, legend = false, ylabel = "P gaz [GPa]")
    p3 = plot(tn, res.T[idx], lw = 2, legend = false, ylabel = "T centre [K]", xlabel = "t − t(R min)  [ns]")
    fig = plot(p1, p2, p3, layout = (3, 1), size = (900, 900), left_margin = 6Plots.mm)
    fichier === nothing || savefig(fig, fichier)
    return fig
end

"""
    plot_OH(res; k = 2, demi_fenetre = 5e-9, fichier = nothing)

Nombre de molécules OH, H, O (somme sur les cellules) autour du collapse du cycle k, échelle linéaire, pour comparer la forme de OH(t)
à la fig. 7 de S&S (forme « en M »). Affiche aussi l'instant et la valeur des maxima, et la largeur à mi-hauteur (FWHM) du pic principal de OH.
"""
function plot_OH(res; k = 2, demi_fenetre = 5e-9, fichier = nothing)
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi_fenetre, res.t)
    tn  = (res.t[idx] .- tc) .* 1e9
    tot(s) = [sum(res.Nsp[j][s, :]) * NA for j in idx]
    OH, H, O = tot(3), tot(2), tot(4)
    p = plot(tn, OH, lw = 2.5, label = "OH", xlabel = "t − t(R min)  [ns]", ylabel = "nombre de molécules", title = "OH, H, O autour du collapse (cycle $k)")
    plot!(p, tn, H, lw = 2, label = "H"); plot!(p, tn, O, lw = 2, label = "O")
    fichier === nothing || savefig(p, fichier)
    for (nom, v) in (("OH", OH), ("H", H), ("O", O))
        i = argmax(v); demi = v[i] / 2
        i1 = findlast(<(demi), v[1:i]); i2 = findfirst(<(demi), v[i:end])
        fw = (i1 === nothing || i2 === nothing) ? NaN : (tn[i + i2 - 1] - tn[i1]) * 1e3
        @printf("  %-2s : max = %.3e à t − t(R min) = %+.3f ns | FWHM ≈ %.0f ps\n", nom, v[i], tn[i], fw)
    end
    return p
end

"""
    emission_thermique_OH(res; k = 2, demi_fenetre = 5e-9, dE_eV = 4.05, A21 = 1.45e6, gA = 2.0, gX = 4.0)

Estimation de base : OH(A) en équilibre de Boltzmann avec OH(X) dans chaque cellule (valable si le quenching collisionnel domine nettement l'émission,
ce qui est le cas aux densités du collapse). N*_i = N_OH,i·(gA/gX)·exp(−ΔE/kT_i) ; taux de photons = A21·ΣN*_i.
Constantes À VÉRIFIER (citées de mémoire) : ΔE(A²Σ⁺–X²Π, v=0) ≈ 4,05 eV, A21 ≈ 1,45·10⁶ s⁻¹, dégénérescences électroniques 2 (A) et 4 (X) ;
les fonctions de partition rovibrationnelles sont ignorées. Donne le nombre de photons par collapse, l'instant du pic et sa FWHM.
Ne contient PAS la chimiluminescence (H + O + M → OH* + M, etc.), à ajouter quand le schéma sera disponible.
"""
function emission_thermique_OH(res; k = 2, demi_fenetre = 5e-9, dE_eV = 4.05, A21 = 1.45e6, gA = 2.0, gX = 4.0)
    kB_eV = 8.617333262e-5
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi_fenetre, res.t)
    tn  = (res.t[idx] .- tc)
    Nst = [sum(res.Nsp[j][3, i] * NA * (gA / gX) * exp(-dE_eV / (kB_eV * res.Tcell[j][i])) for i in 1:Ng) for j in idx]
    taux = A21 .* Nst                                          # photons/s
    phot = sum(0.5 * (taux[m] + taux[m+1]) * (tn[m+1] - tn[m]) for m in 1:length(tn)-1)
    i = argmax(taux); demi = taux[i] / 2
    i1 = findlast(<(demi), taux[1:i]); i2 = findfirst(<(demi), taux[i:end])
    fw = (i1 === nothing || i2 === nothing) ? NaN : (tn[i + i2 - 1] - tn[i1]) * 1e12
    @printf("\n  Émission thermique de OH(A) (Boltzmann, à vérifier) — cycle %d\n", k)
    @printf("    N*(OH A) max = %.3e à t − t(R min) = %+.3f ns | photons par collapse ≈ %.3e | FWHM du taux ≈ %.0f ps\n",
            maximum(Nst), tn[i] * 1e9, phot, fw)
    p = plot(tn .* 1e9, taux ./ 1e18, lw = 2.5, legend = false, xlabel = "t − t(R min)  [ns]", ylabel = "taux de photons [10¹⁸ s⁻¹]",
             title = "OH(A) thermique (estimation)")
    return p
end

"""
    plot_especes_vs_T(res; k = 2, demi_fenetre = 5e-9, fichier = nothing)

Nombre total de molécules de chaque espèce (H₂O, H, OH, O, H₂, O₂) en fonction de la température au centre, le long de la fenêtre
t(R_min) ± demi_fenetre : courbe paramétrique (montée puis descente de T), donc hystérésis visible. Tracé en ordonnée logarithmique.
"""
function plot_especes_vs_T(res; k = 2, demi_fenetre = 5e-9, fichier = nothing)
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi_fenetre, res.t)
    Tc  = res.T[idx]
    p = plot(xlabel = "T au centre [K]", ylabel = "nombre de molécules", yscale = :log10, ylims = (1e3, 1e11),
             title = "Espèces en fonction de T (cycle $k)", legend = :bottomright)
    for s in 1:6
        N = [max(sum(res.Nsp[j][s, :]) * NA, 1.0) for j in idx]
        plot!(p, Tc, N, lw = 2, label = SPN[s])
    end
    fichier === nothing || savefig(p, fichier)
    return p
end

# ═══════════════════════════════════════════════════════════════════════
# Sous-schéma OH* de Kathrotia, Fikri, Bozkurt, Hartmann, Riedel, Schulz,
# Combust. Flame 157 (2010) 1261–1273, Table 2.   k = A·Tⁿ·exp(−E/RT)  [cm, mol, s]
#   R1  : H + O + M(1) → OH* + M(1)      A = 1,5e13 cm⁶/mol²/s, n = 0, E = +25 kJ/mol (pas de signe moins dans le résumé de l'article,
#                                         mais « exp(−25 kJ/RT) » dans la conclusion et E = 25,0 dans la Table 2)
#   R2  : OH* → OH + hν                  k2 = 1,45e6 s⁻¹
#   R3,j: OH* + M_j → OH + M_j           (quenching ; ci-dessous)
#   R−3 : OH + M_j → OH* + M_j           excitation thermique, par bilan détaillé : k_{−3} = k_3·(g_A/g_X)·exp(−ΔE/RT)
# Validité mesurée : 1400–3300 K, ~1 bar ; extrapolation à plus haute T, à plus haute densité : À JUSTIFIER.
# Non pris en compte (à discuter) : R−1 (OH* + M → H + O + M, jugé négligeable par l'article), H + OH + OH → OH* + H2O (R6, ~10× moins sensible),
#   rapport des fonctions de partition rovibrationnelles A/X (≈ 1,2), O et HO2/H2O2 comme partenaires de quenching.
# ═══════════════════════════════════════════════════════════════════════
const OHS_A21 = 1.45e6
const OHS_K1  = (1.5e13, 0.0, 25.0e3)                 # (A, n, E [J/mol])
const OHS_Q   = [(6, 2.10e12, 0.5, -2.0e3),           # O2
                 (1, 5.93e12, 0.5, -3.6e3),           # H2O
                 (5, 2.95e12, 0.5, -1.9e3),           # H2
                 (3, 6.01e12, 0.5, -3.2e3),           # OH
                 (2, 1.31e12, 0.5, -0.7e3),           # H
                 (9, 1.69e12, 0.0, 17.3e3),           # Ar
                 (4, 1.31e12, 0.5, -0.7e3)]           # O : ABSENT de l'article → valeur de H par défaut (PLACEHOLDER)
const OHS_DE  = 4.05 * 96485.332                      # J/mol (≈ 390 kJ/mol ; cohérent avec ΔfH de l'article)
const OHS_GR  = 2.0 / 4.0                             # g_A / g_X

# concentrations c[s] en mol/cm³ (ordre : H2O, H, OH, O, H2, O2, HO2, H2O2, Ar) → (formation chimique, formation thermique, perte) [mol/cm³/s, mol/cm³/s, s⁻¹]
function oh_star_cell(T, c; fk1 = 1.0, fq = 1.0)
    M1  = c[5] + 6.5 * c[1] + 0.4 * c[6] + 0.35 * c[9]          # M(1) de l'article (sans N₂)
    k1  = fk1 * OHS_K1[1] * exp(-OHS_K1[3] / (Rg * T))
    Fc  = k1 * c[2] * c[4] * M1
    bz  = OHS_GR * exp(-OHS_DE / (Rg * T))
    Fth = 0.0; L = OHS_A21
    for (s, A, n, E) in OHS_Q
        kq  = fq * A * T^n * exp(-E / (Rg * T))
        L  += kq * c[s]
        Fth += kq * bz * c[3] * c[s]
    end
    return Fc, Fth, L
end

function _fwhm_ps(tn, y)
    i = argmax(y); demi = y[i] / 2
    i1 = findlast(<(demi), y[1:i]); i2 = findfirst(<(demi), y[i:end])
    return (i1 === nothing || i2 === nothing) ? NaN : (tn[i + i2 - 1] - tn[i1]) * 1e12
end

# Noyau de calcul : retourne séries temporelles et bilans par cellule (pas d'affichage)
function _OHstar_calc(res; k = 2, demi_fenetre = 5e-9, fk1 = 1.0, fq = 1.0)
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi_fenetre, res.t)
    tn  = res.t[idx] .- tc; nj = length(idx)
    w   = [(m == 1 ? tn[2] - tn[1] : m == nj ? tn[nj] - tn[nj-1] : (tn[m+1] - tn[m-1]) / 2) for m in 1:nj]
    Nc = zeros(nj); Nt = zeros(nj); Tc_w = zeros(nj); Tt_w = zeros(nj)
    phc = zeros(Ng); pht = zeros(Ng); form = 0.0
    for (m, j) in enumerate(idx)
        Mj = res.Nsp[j]; P = res.P[j]
        for i in 1:Ng
            T   = res.Tcell[j][i]
            ni  = sum(@view Mj[:, i])
            Vcm = ni * (Rg * T / P + bcov) * 1e6                  # cm³
            c   = [Mj[s, i] / Vcm for s in 1:NSP]                 # mol/cm³
            Fc, Fth, L = oh_star_cell(T, c; fk1 = fk1, fq = fq)
            nc_ = Fc / L * Vcm * NA; nt_ = Fth / L * Vcm * NA      # molécules OH*
            Nc[m] += nc_; Nt[m] += nt_
            Tc_w[m] += OHS_A21 * nc_ * T; Tt_w[m] += OHS_A21 * nt_ * T
            phc[i] += OHS_A21 * nc_ * w[m]; pht[i] += OHS_A21 * nt_ * w[m]
            form += (Fc + Fth) * Vcm * NA * w[m]
        end
    end
    return (tn = tn, w = w, Nc = Nc, Nt = Nt, rc = OHS_A21 .* Nc, rt = OHS_A21 .* Nt, Tc_w = Tc_w, Tt_w = Tt_w,
            phc = phc, pht = pht, form = form)
end

"""
    emission_OHstar(res; k = 2, demi_fenetre = 5e-9, fk1 = 1.0, fq = 1.0, ylog = false)

OH* en état quasi-stationnaire dans chaque cellule : [OH*] = (F_chim + F_th) / (A21 + Σ k3_j [M_j]),
avec F_chim = k1[H][O][M(1)] et F_th = Σ k_{−3,j}[OH][M_j]. Émission : A21·Σ N*_i.
Affiche, par canal (chimique, thermique) : N* max, photons par collapse, FWHM, T moyenne pondérée par l'émission,
fraction des photons venant des cellules externes (i > Ng/2) et rendement radiatif. fk1, fq : facteurs de sensibilité sur k1 et sur le quenching.
ylog = true : ordonnée logarithmique (voir les flancs, où le canal chimique domine). Retourne le tracé.
"""
function emission_OHstar(res; k = 2, demi_fenetre = 5e-9, fk1 = 1.0, fq = 1.0, ylog = false)
    d = _OHstar_calc(res; k = k, demi_fenetre = demi_fenetre, fk1 = fk1, fq = fq)
    tn, w = d.tn, d.w; rc, rt = d.rc, d.rt; rtot = rc .+ rt
    Pc = sum(d.phc); Pt = sum(d.pht)
    @printf("\n  OH* (Kathrotia et al. 2010, QSSA) — cycle %d, fk1 = %.2g, fq = %.2g\n", k, fk1, fq)
    for (nom, N, r, P_, ph, Tw) in (("chimique (R1)  ", d.Nc, rc, Pc, d.phc, d.Tc_w), ("thermique (R-3)", d.Nt, rt, Pt, d.pht, d.Tt_w))
        i = argmax(r)
        Tm = sum(Tw .* w) / max(sum(r .* w), 1e-300)
        ext = sum(ph[Ng÷2+1:end]) / max(sum(ph), 1e-300)
        @printf("    %s : N* max = %.3e à %+.3f ns | photons/collapse = %.3e | FWHM = %.0f ps | T pondérée = %.0f K | %.0f %% des photons dans la moitié externe\n",
                nom, maximum(N), tn[i] * 1e9, P_, _fwhm_ps(tn, r), Tm, 100 * ext)
    end
    @printf("    total : photons/collapse = %.3e | FWHM = %.0f ps | rendement radiatif = photons / OH* formés = %.2e\n",
            Pc + Pt, _fwhm_ps(tn, rtot), (Pc + Pt) / max(d.form, 1e-300))
    yl = ylog ? (yscale = :log10, ylims = (1e3, 2 * maximum(rtot))) : NamedTuple()
    p = plot(tn .* 1e9, max.(rc, 1.0), lw = 2.5, label = "chimique (R1)", xlabel = "t − t(R min)  [ns]", ylabel = "taux de photons [s⁻¹]",
             title = "OH* : émission par canal (cycle $k)"; yl...)
    plot!(p, tn .* 1e9, max.(rt, 1.0), lw = 2.5, label = "thermique (R-3)")
    plot!(p, tn .* 1e9, max.(rtot, 1.0), lw = 2, ls = :dash, color = :black, label = "total")
    return p
end

"""
    plot_OHstar_diag(res; k = 2, demi_fenetre = 5e-9, fk1 = 1.0, fq = 1.0)

Trois panneaux en fonction de t − t(R_min) : (1) taux de photons par canal (ordonnée log), (2) part du canal chimique dans l'émission,
(3) température moyenne pondérée par l'émission (totale, et par canal). Montre la différenciation temporelle des deux canaux.
"""
function plot_OHstar_diag(res; k = 2, demi_fenetre = 5e-9, fk1 = 1.0, fq = 1.0)
    d = _OHstar_calc(res; k = k, demi_fenetre = demi_fenetre, fk1 = fk1, fq = fq)
    tn = d.tn .* 1e9; rc, rt = d.rc, d.rt; rtot = rc .+ rt
    ok = rtot .> 1e-3 * maximum(rtot)                       # masque : là où l'émission n'est pas négligeable
    fch = [rtot[m] > 0 ? rc[m] / rtot[m] : NaN for m in eachindex(tn)]
    Ttot = [rtot[m] > 0 ? (d.Tc_w[m] + d.Tt_w[m]) / rtot[m] : NaN for m in eachindex(tn)]
    Tch  = [rc[m] > 0 ? d.Tc_w[m] / rc[m] : NaN for m in eachindex(tn)]
    Tth  = [rt[m] > 0 ? d.Tt_w[m] / rt[m] : NaN for m in eachindex(tn)]
    p1 = plot(tn, max.(rc, 1.0), lw = 2, label = "chimique", yscale = :log10, ylims = (1e3, 2 * maximum(rtot)), ylabel = "photons/s",
              title = "OH* : canaux, part chimique, T pondérée (cycle $k)")
    plot!(p1, tn, max.(rt, 1.0), lw = 2, label = "thermique"); plot!(p1, tn, max.(rtot, 1.0), lw = 2, ls = :dash, color = :black, label = "total")
    p2 = plot(tn, 100 .* fch, lw = 2, legend = false, ylabel = "part chimique [%]", ylims = (0, 100))
    p3 = plot(tn[ok], Ttot[ok], lw = 2.5, color = :black, label = "T pondérée (total)", ylabel = "T [K]", xlabel = "t − t(R min)  [ns]", legend = :bottomright)
    plot!(p3, tn[ok], Tch[ok], lw = 1.5, label = "canal chimique"); plot!(p3, tn[ok], Tth[ok], lw = 1.5, label = "canal thermique")
    hline!(p3, [2800.0], ls = :dot, color = :gray, label = "2800 K")
    return plot(p1, p2, p3, layout = (3, 1), size = (900, 1000), left_margin = 6Plots.mm)
end

"""
    scan_OHstar(res; k = 2, fk1s = [0.5, 1.0, 2.0], fqs = [0.5, 1.0, 2.0], demi_fenetre = 5e-9)

Balayage de sensibilité sur k1 (fk1) et sur le quenching (fq), SANS refaire la simulation (recalcul sur `res`).
Tableau : photons par collapse (chimique, thermique, total) et FWHM du total.
"""
function scan_OHstar(res; k = 2, fk1s = [0.5, 1.0, 2.0], fqs = [0.5, 1.0, 2.0], demi_fenetre = 5e-9)
    @printf("\n  Sensibilité OH* (cycle %d) : photons par collapse\n", k)
    @printf("    %5s %5s | %11s %11s %11s | %9s\n", "fk1", "fq", "chimique", "thermique", "total", "FWHM ps")
    for fq in fqs, fk1 in fk1s
        d = _OHstar_calc(res; k = k, demi_fenetre = demi_fenetre, fk1 = fk1, fq = fq)
        Pc = sum(d.phc); Pt = sum(d.pht)
        @printf("    %5.2f %5.2f | %11.3e %11.3e %11.3e | %9.0f\n", fk1, fq, Pc, Pt, Pc + Pt, _fwhm_ps(d.tn, d.rc .+ d.rt))
    end
    return nothing
end

# ═══════════════════════════════════════════════════════════════════════
# Figures pour le livre : espèces autour du collapse, profils 3D de T et de x(H₂O)
# ═══════════════════════════════════════════════════════════════════════
_pow10_ticks(lo, hi) = (a = floor(Int, log10(lo)); b = ceil(Int, log10(hi)); (10.0 .^ (a:b), [_sup(e) for e in a:b]))

"""
    plot_especes_collapse(res; k = 2, demi_fenetre = 4e-9, ymin = 1e4, fichier = nothing)

Deux graphiques côte à côte, centrés sur le collapse : (gauche) H, O, OH, HO₂ ; (droite) H₂, O₂, H₂O.
Nombre total de molécules dans la bulle (somme sur les cellules), ordonnée logarithmique en puissances entières de 10.
"""
function plot_especes_collapse(res; k = 2, demi_fenetre = 4e-9, ymin = 1e4, fichier = nothing)
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> abs(t - tc) ≤ demi_fenetre, res.t); tn = (res.t[idx] .- tc) .* 1e9
    N(s) = [max(sum(res.Nsp[j][s, :]) * NA, 1.0) for j in idx]
    gauche = [2, 4, 3, 7]; droite = [5, 6, 1]
    ymax = maximum(maximum(N(s)) for s in vcat(gauche, droite))
    yt = _pow10_ticks(ymin, ymax)
    kw = (yscale = :log10, ylims = (10.0^floor(log10(ymin)), 10.0^ceil(log10(ymax))), yticks = yt, xlabel = "t − t(R min)  [ns]", lw = 2.5, legend = :best)
    p1 = plot(; ylabel = "nombre de molécules", title = "Radicaux", kw...)
    for s in gauche; plot!(p1, tn, N(s), label = SPN[s]); end
    p2 = plot(; title = "H₂, O₂ et H₂O", kw...)
    for s in droite; plot!(p2, tn, N(s), label = SPN[s]); end
    fig = plot(p1, p2, layout = (1, 2), size = (1300, 500), left_margin = 6Plots.mm, bottom_margin = 4Plots.mm)
    fichier === nothing || savefig(fig, fichier)
    return fig
end

# interpolation linéaire (xs croissant), constante hors de [xs[1], xs[end]]
function _interp1(x, xs, ys)
    x ≤ xs[1] && return ys[1]
    x ≥ xs[end] && return ys[end]
    j = searchsortedlast(xs, x)
    f = (x - xs[j]) / (xs[j+1] - xs[j])
    return (1 - f) * ys[j] + f * ys[j+1]
end

# surface (ξ = r/R de −1 à +1) × temps d'un champ cellulaire champ(j) → vecteur de longueur Ng
function _surface_profil(res, champ; k = 2, fenetre = (-2e-9, 1e-9), n_t = 80, n_xi = 41, zlabel = "", titre = "",
                         camera = (40, 30), mode = :surface, clims = nothing, fichier = nothing)
    jc  = collapse_principal(res, k); tc = res.t[jc]
    idx = findall(t -> fenetre[1] ≤ t - tc ≤ fenetre[2], res.t)
    pas = max(1, length(idx) ÷ n_t); idx = idx[1:pas:end]
    ξg  = collect(range(0.0, 1.0, length = n_xi))
    xi_full = vcat(-reverse(ξg), ξg[2:end])
    Z = zeros(length(idx), length(xi_full))
    for (m, j) in enumerate(idx)
        r_mid, _, _ = rayons_cellules(res, j)
        ξc = r_mid ./ res.R[j]; v = champ(j)
        prof = [_interp1(x, ξc, v) for x in ξg]
        Z[m, :] = vcat(reverse(prof), prof[2:end])
    end
    tn = (res.t[idx] .- tc) .* 1e9
    kwc = clims === nothing ? NamedTuple() : (clims = clims,)
    fig = mode == :heatmap ?
        heatmap(xi_full, tn, Z; xlabel = "r / R", ylabel = "t − t(R min)  [ns]", title = titre, c = :inferno, kwc...) :
        surface(xi_full, tn, Z; xlabel = "r / R", ylabel = "t − t(R min)  [ns]", zlabel = zlabel, title = titre, camera = camera, c = :inferno, kwc...)
    fichier === nothing || savefig(fig, fichier)
    return fig
end

"""
    plot_T_3D(res; k = 2, fenetre = (-2e-9, 1e-9), mode = :surface, fichier = nothing)

T(r, t) en coordonnée normalisée r/R de −1 à +1 (profil symétrique), au fil du collapse. `mode = :heatmap` : carte 2D (plus lisible, sans perspective).
"""
plot_T_3D(res; kw...) = _surface_profil(res, j -> res.Tcell[j]; zlabel = "T [K]", titre = "Température T(r, t)", kw...)

"""
    plot_xH2O_3D(res; k = 2, fenetre = (-2e-9, 2e-9), mode = :surface, fichier = nothing)

Fraction molaire de H₂O (en %) en fonction de r/R et du temps : ségrégation de la vapeur d'eau pendant le collapse.
"""
plot_xH2O_3D(res; fenetre = (-2e-9, 2e-9), kw...) = _surface_profil(res, j -> 100 .* res.x[j]; fenetre = fenetre, zlabel = "x(H₂O) [%]", titre = "Fraction molaire de H₂O", kw...)

"""
    figures_livre(res; k = 2, dossier = ".")

Écrit en PDF les figures du chapitre (une erreur sur l'une n'arrête pas les autres).
"""
function figures_livre(res; k = 2, dossier = ".")
    f(nom) = joinpath(dossier, nom)
    tâches = [("R_cycle.pdf",          () -> plot_R_cycle(res; k = k, fichier = f("R_cycle.pdf"))),
              ("N_H2O_cycle.pdf",      () -> plot_cycle(res; k = k, fichier = f("N_H2O_cycle.pdf"))),
              ("T_cycle.pdf",          () -> plot_T_cycle(res; k = k, fichier = f("T_cycle.pdf"))),
              ("fenetre_collapse.pdf", () -> plot_fenetre_collapse(res; k = k, fichier = f("fenetre_collapse.pdf"))),
              ("especes_collapse.pdf", () -> plot_especes_collapse(res; k = k, fichier = f("especes_collapse.pdf"))),
              ("especes_vs_T.pdf",     () -> plot_especes_vs_T(res; k = k, fichier = f("especes_vs_T.pdf"))),
              ("T_3D.pdf",             () -> plot_T_3D(res; k = k, fichier = f("T_3D.pdf"))),
              ("xH2O_3D.pdf",          () -> plot_xH2O_3D(res; k = k, fichier = f("xH2O_3D.pdf"))),
              ("T_carte.pdf",          () -> plot_T_3D(res; k = k, mode = :heatmap, fichier = f("T_carte.pdf"))),
              ("OH_star.pdf",          () -> savefig(plot_OHstar_diag(res; k = k), f("OH_star.pdf")))]
    for (nom, g) in tâches
        try
            g(); println("  ✓ ", nom)
        catch e
            println("  ✗ ", nom, " : ", sprint(showerror, e))
        end
    end
    return nothing
end

println("\n  GT_modele_v1.0.jl chargé ✓")
@printf("  v45 : N_g = %d, N_l = %d, 9 espèces, mécanisme M&W (%d réactions), dynamique : %s, Pac_eff = %.4f bar, α_T : %s, π dans A16 : %s, facteur λ_gaz : %.3g, facteur D₁₂ : %.3g\n",
        Ng, Nl, NMW, DYN, PAC_EFF/1e5, isnan(ALPHAT_CST) ? "table(T)" : string(ALPHAT_CST), PIF_D == 1.0 ? "non (tel qu'imprimé)" : "oui", LAMFAC, DIFFAC)
@printf("  réglages : HC = %.2f | HKSUP = %s | Pv0 = %.0f Pa | σ_e/σ_c = %.2f/%.2f | PACFAC = %.3f | OH* : emission_OHstar, plot_OHstar_diag, scan_OHstar\n",
        HC_DIV, HKSUP, Pv0, σ_e, σ_c, PACFAC)
