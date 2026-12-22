/* GT_base_v1.0.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/


"""
KMP v43 — [NOUVEAU : voir section 2d, run_v43()]  (hérite de v42)
──────────────────────────────────────────────────────────────────
v43 : la polytrope κ_eff est remplacée par une équation d'énergie de la température
MOYENNE du gaz (modèle de Toegel et al.) : perte par conduction vers la paroi
(longueur ℓ = min(√(χR/|Ṙ|), R/π)), mélange Ar + H₂O (c_v = 1.5R / 3R), conductivité
de S&S (annexe : Chapman–Enskog, Chung, σ_Ar(T), Enskog). État : [R, Ṙ, θ=T̄/T0, m_i].
Le code v42 (sections 1–5) est conservé tel quel pour comparaison.

KMP v42 — Keller–Miksis–Prosperetti + diffusion radiale H₂O/Ar + Hertz–Knudsen
═══════════════════════════════════════════════════════════════════════
Mécanismes de piégeage de S&S (2000) :
  (1) transfert limité par la diffusion  → diffusion radiale de H₂O dans Ar
  (2) changement de phase hors équilibre → flux Hertz–Knudsen à la paroi

État : M_i = 4πR³·C_i  [mol par unité de volume relatif], C_i = concentration
molaire de H₂O de la cellule i (formulation lagrangienne : M_i est inchangé
par la compression seule).

  w_i dM_i/dt = (D/R²)(1/dξ)[ξ_{i-1/2}²(M_{i-1}−M_i) + ξ_{i+1/2}²(M_{i+1}−M_i)]
  paroi :  w_N dM_N/dt += J_HK ,  J_HK = 4πR²β(σ_e Pv0/√T0 − σ_c C_N Rg T_B/√T_B)

Aucun plafonnement de fraction molaire : la vapeur peut dominer (expansion,
P_Ar < Pv0), n_H2O = Σ w_i M_i monte alors vers Pv0·V/(Rg T0).
Conservation exacte de H₂O (seule source/puits : flux HK à la paroi).

Architecture : R(t) par la dynamique éprouvée de v40 (Tsit5 lente ↔ RadauIIA5
collapse, ODE à 2 variables, solution dense) ; M(ξ,t) intégré ensuite phase
par phase (Rodas5P) sur cette R(t). M est transmis d'une phase à l'autre
⇒ accumulation sur les cycles.

Couplage vapeur ↔ dynamique (P_w dans la pression de la bulle) par itération.

Utilisation (session propre) :
    include("KMP_v42.jl")
    res = run_v42(n_cyc = 6)          # simulation + bilan par cycle
    test_conservation()               # HK coupé : n_H2O doit rester constant
    plot_v42(res)
"""

using DifferentialEquations, OrdinaryDiffEq
using ADTypes: AutoFiniteDiff
# Selon la version d'OrdinaryDiffEq, les solveurs sont dans des sous-paquets ;
# on les charge s'ils sont installés, sans échec s'ils sont absents.
try; @eval using OrdinaryDiffEqRosenbrock; catch; end
try; @eval using OrdinaryDiffEqFIRK; catch; end
using Plots
using Printf
gr()

include("GT_donnees_v1.0.jl")

# ═══════════════════════════════════════════════════════════════════════
# 1. DYNAMIQUE R(t) — ODE mécanique à 2 variables (identique à v40, éprouvée)
# ═══════════════════════════════════════════════════════════════════════
function kmp!(du, u, p, t)
    R   = u[1]
    Ṙ   = clamp(u[2], -0.99 * c_L, 0.99 * c_L)
    R_c = max(R, R_min0 * 1.001)

    κ   = kappa_eff(R_c, Ṙ)
    Pg  = P_vdW(R_c, κ)
    Ṗg  = Ṗ_vdW(R_c, Ṙ, Pg, κ)

    # Vapeur d'eau dans la dynamique — p.mode :
    #   :aucune  → argon seul avec P0 (= v40, découplé)
    #   :Pv0     → argon (P0−Pv0) + Pv0 constant
    #   :couplee → argon (P0−Pv0) + P_w = n_H2O(t)·Rg·T_B/V  (n_H2O de la passe précédente)
    mode = p.mode
    if mode === :aucune
        f  = PB_AUCUNE / Pb0_Ar
        Pg = Pg * f;  Ṗg = Ṗg * f
    elseif mode === :Pv0
        Pg = Pg + Pv0
    else
        T_B = max(T_interne(R_c, Ṙ), T0)
        Pw  = p.nw(t) * Rg * T_B / ((4/3) * π * R_c^3)
        Pg  = Pg + Pw
        Ṗg  = Ṗg - 3κ * Pw * Ṙ / R_c
    end

    P∞  = P0 - Pac * sin(ω * t + φ0)
    Ṗ∞  = -Pac * ω * cos(ω * t + φ0)

    surf  = 2σ_surf / R_c
    visc  = 4μ * Ṙ / R_c
    dsurf = 2σ_surf * Ṙ / R_c^2
    dvisc = 4μ * Ṙ^2 / R_c^2

    mach  = clamp(Ṙ / c_L, -0.99, 0.99)
    denom = max((1.0 - mach) * R_c, R_min0 * 0.01)

    A_km = 1.5 * Ṙ^2 * (1.0 - mach / 3.0)
    B_km = (1.0 + mach) * (Pg - surf - visc - P∞) / ρL +
           (R_c / c_L) * (Ṗg + dsurf + dvisc - Ṗ∞) / ρL

    du[1] = Ṙ
    du[2] = (B_km - A_km) / denom
    return nothing
end

# ═══════════════════════════════════════════════════════════════════════
# 2. TRANSPORT DE H₂O — diffusion radiale + Hertz–Knudsen (volumes finis)
#    Y_i = fraction molaire de H₂O ; R(t), Ṙ(t) fournis par la solution
#    dense de la dynamique (découplage justifié : P_H2O << P_Ar, cf. v40).
#    p = (hk = true/false, solR = solution dense de kmp!)
# ═══════════════════════════════════════════════════════════════════════
# Transport de H₂O dans la bulle (volumes finis) + flux HK à la paroi.
# M en unités de M0. Retourne J_HK [mol/s] (ṅ_H2O total, la diffusion conserve).
function transport!(dM, M, R_c, T_B, P_tot, hkon, Tw_opt, fD)
    D_sR2 = min(fD * D_H2O_Ar(T_B, P_tot) / R_c^2, 1e14)  # s⁻¹
    J = zero(eltype(dM))
    @inbounds for i in 1:N_r
        flux = zero(eltype(dM))
        i > 1   && (flux += ξ_f[i]^2   * (M[i-1] - M[i]))
        i < N_r && (flux += ξ_f[i+1]^2 * (M[i+1] - M[i]))
        d = D_sR2 * flux / (dξ * w_cell[i])
        if i == N_r && hkon                          # Hertz–Knudsen à la paroi
            C_w  = M0 * M[N_r] / (4π * R_c^3)
            # T_gaz à la paroi pour la condensation : T_B par défaut, ou Tw_opt
            Tw   = Tw_opt === nothing ? T_B : Tw_opt
            hk   = β_HK * (σ_e * Pv0 / sqrt(T0) - σ_c * C_w * Rg * T_B / sqrt(Tw))
            J    = 4π * R_c^2 * hk
            d   += J / (w_cell[N_r] * M0)
        end
        dM[i] = d
    end
    return J
end

# Y(ξ,t) sur R(t) donnée (vapeur :aucune / :Pv0 / :couplee)
function rhs_Y!(dM, M, p, t)
    uR  = p.solR(t)
    Ṙ   = clamp(uR[2], -0.99 * c_L, 0.99 * c_L)
    R_c = max(uR[1], R_min0 * 1.001)
    V   = (4/3) * π * R_c^3
    κ   = kappa_eff(R_c, Ṙ)
    T_B = max(T_interne(R_c, Ṙ), T0)
    Pg  = P_vdW(R_c, κ)
    n_w = M0 * sum(w_cell[i] * M[i] for i in 1:N_r)
    P_tot = max(Pg + max(n_w, 0.0) * Rg * T_B / V, 1.0)
    transport!(dM, M, R_c, T_B, P_tot, p.hk, p.Tw, p.fD)
    return nothing
end

# ═══════════════════════════════════════════════════════════════════════
# 2b. COUPLAGE COMPLET (vapeur = :ode) : u = [R, Ṙ, m_1 … m_Nr]
#     La vapeur agit sur la dynamique : P_b = P_Ar + P_w,  P_w = n_H2O·Rg·T_B/V,
#     Ṗ_w = P_w (ṅ/n − 3κṘ/R),  ṅ = J_HK exact.
# ═══════════════════════════════════════════════════════════════════════
function kmp_couple!(du, u, p, t)
    R   = u[1]
    Ṙ   = clamp(u[2], -0.99 * c_L, 0.99 * c_L)
    R_c = max(R, R_min0 * 1.001)
    V   = (4/3) * π * R_c^3
    M   = @view u[3:end]
    dM  = @view du[3:end]

    κ   = kappa_eff(R_c, Ṙ)
    T_B = max(T_interne(R_c, Ṙ), T0)
    Pg  = P_vdW(R_c, κ)
    Ṗg  = Ṗ_vdW(R_c, Ṙ, Pg, κ)

    n_w = M0 * sum(w_cell[i] * M[i] for i in 1:N_r)
    Pw  = max(n_w, 0.0) * Rg * T_B / V
    J   = transport!(dM, M, R_c, T_B, max(Pg + Pw, 1.0), p.hk, p.Tw, p.fD)
    Ṗw  = n_w > 1e-30 ? Pw * (J / n_w - 3κ * Ṙ / R_c) : 0.0

    Pb  = Pg + Pw
    Ṗb  = Ṗg + Ṗw

    P∞  = P0 - Pac * sin(ω * t + φ0)
    Ṗ∞  = -Pac * ω * cos(ω * t + φ0)

    surf  = 2σ_surf / R_c
    visc  = 4μ * Ṙ / R_c
    dsurf = 2σ_surf * Ṙ / R_c^2
    dvisc = 4μ * Ṙ^2 / R_c^2

    mach  = clamp(Ṙ / c_L, -0.99, 0.99)
    denom = max((1.0 - mach) * R_c, R_min0 * 0.01)

    A_km = 1.5 * Ṙ^2 * (1.0 - mach / 3.0)
    B_km = (1.0 + mach) * (Pb - surf - visc - P∞) / ρL +
           (R_c / c_L) * (Ṗb + dsurf + dvisc - Ṗ∞) / ρL

    du[1] = Ṙ
    du[2] = (B_km - A_km) / denom
    return nothing
end

@inline nH2O_from_Y(M) = sum(w_cell[i] * M[i] for i in 1:N_r)     # [mol]

# fraction molaire de H₂O de la cellule i à l'instant j (diagnostic, v43) :
# concentration totale uniforme c = (n_Ar + n_H2O)/V ; x_i = C_i / c
function frac_mol(res, j, i)
    hasproperty(res, :x) && return res.x[j][i]          # v44 : fraction par cellule
    R_c = max(res.R[j], R_min0 * 1.001)
    C_i = res.Y[j][i] / (4π * R_c^3)
    c   = (n_Ar_mel + res.nH2O[j]) / ((4/3) * π * R_c^3)
    return min(C_i / c, 1.0)
end

# ═══════════════════════════════════════════════════════════════════════
# 3. SOLVEURS PAR PHASE
# ═══════════════════════════════════════════════════════════════════════
hors_domaine(u, p, t) = u[1] ≤ R_min0 + MARGE_VDW

cb_Rmax = DiscreteCallback((u, t, int) -> u[1] > R_MAX_LIMITE,
                           int -> terminate!(int))
cb_entree_raide = ContinuousCallback((u, t, int) -> u[1] - R_SEUIL_COLLAPSE,
                                     nothing, int -> terminate!(int);
                                     save_positions = (true, false))
cb_sortie_raide = ContinuousCallback((u, t, int) -> u[1] - 1.5 * R_SEUIL_COLLAPSE,
                                     int -> terminate!(int), nothing;
                                     save_positions = (false, true))

# R(t) : phase lente — Tsit5 (comme v40) ; solution dense conservée
function solve_lente_R(u0, t0, t1, nw = nothing, mode = :aucune)
    prob = ODEProblem(kmp!, u0, (t0, t1), (nw = nw, mode = mode))
    return solve(prob, Tsit5(),
                 callback = CallbackSet(cb_Rmax, cb_entree_raide),
                 isoutofdomain = hors_domaine,
                 reltol = 1e-6, abstol = 1e-8,
                 dtmin = 1e-20, force_dtmin = true,
                 maxiters = 100_000_000)
end

# R(t) : phase de collapse — RadauIIA5 (comme v40) ; repli Rodas5P
function solve_raide_R(u0, t0, t1, nw = nothing, mode = :aucune)
    prob = ODEProblem(kmp!, u0, (t0, t1), (nw = nw, mode = mode))
    alg  = isdefined(@__MODULE__, :RadauIIA5) ? RadauIIA5() : Rodas5P()
    return solve(prob, alg,
                 callback = CallbackSet(cb_Rmax, cb_sortie_raide),
                 isoutofdomain = hors_domaine,
                 dt = 1e-14, adaptive = true,
                 reltol = 1e-9, abstol = 1e-12,
                 dtmin = 1e-22, force_dtmin = false,
                 maxiters = 200_000_000)
end

# Y(ξ,t) sur une phase, à partir de la solution dense de R(t)
function integre_Y(solR, Y0, p; dt_save, dtmax)
    t0, t1 = solR.t[1], solR.t[end]
    grille = collect(t0:dt_save:t1)
    (isempty(grille) || grille[end] < t1) && push!(grille, t1)
    prob = ODEProblem(rhs_Y!, Y0 ./ M0, (t0, t1), (hk = p.hk, solR = solR, Tw = p.Tw, fD = p.fD))   # état en unités de M0
    sol  = solve(prob, Rodas5P(), saveat = grille,
                 reltol = 1e-8, abstol = 1e-10, dtmax = dtmax,
                 maxiters = 100_000_000)
    for u in sol.u; u .*= M0; end          # retour en mol / unité de volume relatif
    return sol
end

# ═══════════════════════════════════════════════════════════════════════
# 4. BOUCLE MULTI-CYCLES
# ═══════════════════════════════════════════════════════════════════════
function _run_pass(nw, mode; n_cyc = 6, hk = true, verbose = true, Y_init = nothing, Tw = nothing, fD = 1.0)
    T_end = n_cyc / νac
    uR    = [R0, 0.0]
    Y     = Y_init === nothing ? fill(M0, N_r) : copy(Y_init)
    t     = 0.0

    ts = Float64[]; Rs = Float64[]; Rds = Float64[]
    Ys = Vector{Vector{Float64}}()

    function phase!(solR, solY, premier)
        k0 = premier ? 1 : 2
        for j in k0:length(solY.t)
            tj = solY.t[j]
            push!(ts, tj); push!(Rs, solR(tj)[1]); push!(Rds, solR(tj)[2])
            push!(Ys, max.(solY.u[j], 0.0))
        end
    end

    nphase = 0
    while t < T_end - 1e-12
        # ── phase lente ──
        solR = solve_lente_R(uR, t, T_end, nw, mode)
        pp   = (hk = hk, solR = solR, Tw = Tw, fD = fD)
        solY = integre_Y(solR, Y, pp; dt_save = 2e-8, dtmax = Inf)
        phase!(solR, solY, isempty(ts))
        t = solR.t[end]; uR = copy(solR.u[end]); Y = copy(solY.u[end])
        verbose && @printf("  [lente]    t=%.4f µs  R=%.3f µm  n_H2O=%.3e  (%s/%s)\n",
                           t*1e6, uR[1]*1e6, nH2O_from_Y(Y)*NA, string(solR.retcode), string(solY.retcode))
        if !(solR.retcode in (ReturnCode.Success, ReturnCode.Terminated))
            @warn "Phase lente en échec ($(solR.retcode)) à t=$(t*1e6) µs — arrêt"; break
        end
        (t ≥ T_end - 1e-12 || uR[1] > R_MAX_LIMITE || uR[1] > R_SEUIL_COLLAPSE * 1.001) && break

        # ── phase de collapse ──
        solR = solve_raide_R(uR, t, T_end, nw, mode)
        pp   = (hk = hk, solR = solR, Tw = Tw, fD = fD)
        solY = integre_Y(solR, Y, pp; dt_save = 5e-12, dtmax = 2e-12)
        phase!(solR, solY, false)
        t = solR.t[end]; uR = copy(solR.u[end]); Y = copy(solY.u[end])
        nphase += 1
        verbose && @printf("  [collapse %2d] t=%.4f µs  R=%.3f µm  N_H2O=%.3e  (%s/%s)\n",
                           nphase, t*1e6, uR[1]*1e6, nH2O_from_Y(Y)*NA,
                           string(solR.retcode), string(solY.retcode))
        if !(solR.retcode in (ReturnCode.Success, ReturnCode.Terminated))
            @warn "Phase de collapse en échec ($(solR.retcode)) à t=$(t*1e6) µs — arrêt"; break
        end
    end

    T_all = [T_interne(max(Rs[j], R_min0*1.001), Rds[j]) for j in eachindex(ts)]
    n_all = [nH2O_from_Y(Ys[j]) for j in eachindex(ts)]
    res = (t = ts, R = Rs, Rdot = Rds, Y = Ys, T = T_all, nH2O = n_all, n_cyc = n_cyc)
    return res
end

# ── Couplage complet : une seule ODE [R, Ṙ, m…], phases lente/collapse ───
function solve_couple(u0, t0, t1, p, rapide)
    prob = ODEProblem(kmp_couple!, u0, (t0, t1), p)
    if rapide
        alg = isdefined(@__MODULE__, :RadauIIA5) ? RadauIIA5() : Rodas5P()
        return solve(prob, alg,
                     callback = CallbackSet(cb_Rmax, cb_sortie_raide),
                     isoutofdomain = hors_domaine,
                     dt = 1e-14, adaptive = true,
                     reltol = 1e-9, abstol = 1e-12,       # scalaire : RadauIIA5 n'accepte pas un abstol vectoriel
                     dtmin = 1e-22, force_dtmin = false, maxiters = 200_000_000)
    else
        return solve(prob, Rodas5P(),
                     callback = CallbackSet(cb_Rmax, cb_entree_raide),
                     isoutofdomain = hors_domaine,
                     reltol = 1e-7, abstol = vcat([1e-10, 1e-8], fill(1e-10, N_r)),
                     dtmin = 1e-20, force_dtmin = true, maxiters = 100_000_000)
    end
end

function _run_pass_couple(; n_cyc = 6, hk = true, verbose = true, Tw = nothing, fD = 1.0)
    T_end = n_cyc / νac
    p     = (hk = hk, Tw = Tw, fD = fD)
    u     = vcat([R0, 0.0], fill(1.0, N_r))          # m_i = M_i/M0 = 1 au repos
    t     = 0.0
    ts = Float64[]; Rs = Float64[]; Rds = Float64[]
    Ys = Vector{Vector{Float64}}()

    function stocke!(sol, dt_save, premier)
        t0, t1 = sol.t[1], sol.t[end]
        grille = collect(t0:dt_save:t1)
        (isempty(grille) || grille[end] < t1) && push!(grille, t1)
        for j in (premier ? 1 : 2):length(grille)
            v = sol(grille[j])
            push!(ts, grille[j]); push!(Rs, v[1]); push!(Rds, v[2])
            push!(Ys, max.(v[3:end], 0.0) .* M0)
        end
    end

    nphase = 0
    while t < T_end - 1e-12
        sol = solve_couple(u, t, T_end, p, false)
        stocke!(sol, 2e-8, isempty(ts))
        t = sol.t[end]; u = copy(sol.u[end])
        verbose && @printf("  [lente]    t=%.4f µs  R=%.3f µm  n_H2O=%.3e  (%s)\n",
                           t*1e6, u[1]*1e6, M0*sum(w_cell .* u[3:end])*NA, string(sol.retcode))
        if !(sol.retcode in (ReturnCode.Success, ReturnCode.Terminated))
            @warn "Phase lente en échec ($(sol.retcode)) à t=$(t*1e6) µs — arrêt"; break
        end
        (t ≥ T_end - 1e-12 || u[1] > R_MAX_LIMITE || u[1] > R_SEUIL_COLLAPSE * 1.001) && break

        sol = solve_couple(u, t, T_end, p, true)
        stocke!(sol, 5e-12, false)
        t = sol.t[end]; u = copy(sol.u[end])
        nphase += 1
        verbose && @printf("  [collapse %2d] t=%.4f µs  R=%.3f µm  N_H2O=%.3e  (%s)\n",
                           nphase, t*1e6, u[1]*1e6, M0*sum(w_cell .* u[3:end])*NA, string(sol.retcode))
        if !(sol.retcode in (ReturnCode.Success, ReturnCode.Terminated))
            @warn "Phase de collapse en échec ($(sol.retcode)) à t=$(t*1e6) µs — arrêt"; break
        end
    end

    T_all = [T_interne(max(Rs[j], R_min0*1.001), Rds[j]) for j in eachindex(ts)]
    n_all = [nH2O_from_Y(Ys[j]) for j in eachindex(ts)]
    return (t = ts, R = Rs, Rdot = Rds, Y = Ys, T = T_all, nH2O = n_all, n_cyc = n_cyc)
end

# Rebonds du cycle k : minima locaux de R(t) sous `seuil` (défaut R0/2).
# Compte tous les rebonds, y compris ceux qui ne descendent pas sous R0/3.
function rebonds(res, k = 2; seuil = R0 / 2)
    idx = findall(tt -> (k-1)/νac ≤ tt < k/νac, res.t)
    R   = res.R[idx]; t = res.t[idx]
    mins = [i for i in 2:length(R)-1 if R[i] < R[i-1] && R[i] ≤ R[i+1] && R[i] < seuil]
    @printf("  Cycle %d : %d minima de R(t) sous %.2f µm\n", k, length(mins), seuil*1e6)
    for i in mins
        @printf("    t = %8.3f µs   R_min = %7.1f nm   N_H2O = %.3e\n",
                t[i]*1e6, R[i]*1e9, res.nH2O[idx[i]]*NA)
    end
    return length(mins)
end

# Rebonds qui suivent le collapse principal du cycle k : minima locaux de R(t)
# depuis ce collapse jusqu'à ce que R repasse au-dessus de R0 (réexpansion).
function rebonds_collapse(res, k = 2; seuil = Inf, duree = 15e-6)
    jc = collapse_principal(res, k)
    j1 = findlast(j -> res.t[j] - res.t[jc] ≤ duree, 1:length(res.t))
    R = res.R[jc:j1]; t = res.t[jc:j1]
    mins = [i for i in 1:length(R)-1 if (i == 1 || R[i] < R[i-1]) && R[i] ≤ R[i+1] && R[i] < seuil]
    @printf("  Cycle %d : collapse principal + %d rebond(s) dans %.1f µs apres le collapse\n",
            k, length(mins) - 1, duree*1e6)
    for i in mins
        imax = findnext(j -> j == length(R) || R[j+1] < R[j], 1:length(R), i)
        Rp = imax === nothing ? NaN : R[imax]
        @printf("    t - t_coll = %7.3f µs   R_min = %7.1f nm   R_max suivant = %6.2f µm\n",
                (t[i]-t[1])*1e6, R[i]*1e9, Rp*1e6)
    end
    return length(mins) - 1
end

# Collapse PRINCIPAL du cycle k : le premier collapse après R_max (et non le
# minimum de R du cycle, qui peut tomber sur un rebond ultérieur).
function collapse_principal(res, k)
    idx = findall(tt -> (k-1)/νac ≤ tt < k/νac, res.t)
    isempty(idx) && return 0
    jm  = idx[argmax(res.R[idx])]
    i1  = findfirst(j -> j > jm && res.R[j] < R_SEUIL_COLLAPSE, idx)
    i1 === nothing && return idx[argmin(res.R[idx])]
    t1  = res.t[idx[i1]]
    fen = [j for j in idx if t1 ≤ res.t[j] ≤ t1 + 1e-7]
    return fen[argmin(res.R[fen])]
end

# n_H2O(t) interpolé linéairement dans le temps (couplage vapeur → dynamique)
function make_nw(res)
    ts, ns = res.t, res.nH2O
    return function (t)
        j = clamp(searchsortedlast(ts, t), 1, length(ts) - 1)
        f = clamp((t - ts[j]) / (ts[j+1] - ts[j]), 0.0, 1.0)
        return (1 - f) * ns[j] + f * ns[j+1]
    end
end

"""
    run_v42(; n_cyc, hk, vapeur, n_iter, verbose, Y_init)

facteur_D = 1.0 : multiplicateur de D_H2O_Ar (test de sensibilité, diagnostic).
T_paroi = nothing (défaut) : condensation HK avec T_B (T uniforme de la bulle) ;
          T_paroi = 293.15 (ex.) : température du gaz au contact du liquide.

vapeur = :ode : COUPLAGE COMPLET (R, Ṙ et M dans une seule ODE) — recommandé avec vapeur.
         :aucune  (défaut) : dynamique de l'argon seul, comme v40 (découplé)
         :Pv0                : + pression de vapeur constante Pv0
         :couplee            : + P_w = n_H2O(t)·Rg·T_B/V par itération de point fixe
                               (n_H2O(t) de la passe précédente ; critère 0.5 %)
"""
function run_v42(; n_cyc = 6, hk = true, vapeur = :aucune, n_iter = 4,
                   verbose = true, Y_init = nothing, T_paroi = nothing, facteur_D = 1.0)
    if vapeur === :ode
        verbose && println("\n══ Couplage complet (ODE unique R, Ṙ, M) ══")
        res = _run_pass_couple(; n_cyc = n_cyc, hk = hk, verbose = verbose,
                                 Tw = T_paroi, fD = facteur_D)
        jc = collapse_principal(res, n_cyc)
        @printf("  → R_max = %.2f µm | N_H2O(collapse principal, dernier cycle) = %.3e | N_max = %.3e\n",
                maximum(res.R)*1e6, res.nH2O[jc]*NA, maximum(res.nH2O)*NA)
        bilan_cycles(res)
        return res
    end
    nw  = nothing
    res = nothing
    Rmax_old = NaN; Ncol_old = NaN
    n_pass = vapeur === :couplee ? n_iter : 1
    for it in 0:(n_pass - 1)
        mode = (vapeur === :couplee && it == 0) ? :Pv0 : vapeur
        verbose && println("\n══ Passe $it  (vapeur = $mode) ══")
        res = _run_pass(nw, mode; n_cyc = n_cyc, hk = hk, verbose = verbose, Y_init = Y_init, Tw = T_paroi, fD = facteur_D)
        Rmax = maximum(res.R)
        jc   = collapse_principal(res, n_cyc)
        Ncol = res.nH2O[jc] * NA
        @printf("  → passe %d : R_max = %.2f µm | N_H2O(collapse principal, dernier cycle) = %.3e | N_max = %.3e\n",
                it, Rmax*1e6, Ncol, maximum(res.nH2O)*NA)
        if it > 0 && abs(Rmax - Rmax_old)/Rmax_old < 5e-3 && abs(Ncol - Ncol_old)/Ncol_old < 5e-3
            println("  convergé ✓"); break
        end
        Rmax_old, Ncol_old = Rmax, Ncol
        vapeur === :couplee && (nw = make_nw(res))
    end
    bilan_cycles(res)
    return res
end

# ═══════════════════════════════════════════════════════════════════════
# 2d. v43 — COUPLAGE COMPLET AVEC ÉQUATION D'ÉNERGIE (température moyenne)
#     u = [R, Ṙ, θ = T̄/T0, m_1 … m_Nr]   (m_i = M_i / M0)
#     P = (n_Ar + n_H2O) Rg T̄ / (V − V_h)           (gaz parfait + cœur dur)
#     (n_Ar c_vAr + n_H2O c_vW) dT̄/dt = −P dV/dt + Q̇ + J·c_vW·(T0 − T̄)·[J>0]
#     Q̇ = −4πR² λ(T̄, x_w, ρ̄) (T̄ − T0)/ℓ ,  ℓ = min(√(χR/|Ṙ|), R/π)
#     Ṗ = P (J/n + Ṫ/T̄ − 3R²Ṙ/(R³ − h³))
#     J = flux HK à la paroi (ṅ_H2O) ; chaleur latente portée par le liquide (T_int = T0).
# ═══════════════════════════════════════════════════════════════════════
function kmp_v43!(du, u, p, t)
    R   = u[1]
    Ṙ   = clamp(u[2], -0.99 * c_L, 0.99 * c_L)
    θ   = max(u[3], 0.2)
    T   = θ * T0
    R_c = max(R, R_min0 * 1.001)
    V   = (4/3) * π * R_c^3
    Vv  = (4/3) * π * (R_c^3 - h3)
    M   = @view u[4:end]
    dM  = @view du[4:end]

    n_w   = max(M0 * sum(w_cell[i] * M[i] for i in 1:N_r), 0.0)
    n_tot = n_Ar_mel + n_w
    P     = n_tot * Rg * T / Vv

    J = transport!(dM, M, R_c, T, max(P, 1.0), p.hk, p.Tw, p.fD)   # diffusion + HK

    # énergie du gaz
    λ   = k_melange(T, n_w / n_tot, n_tot / V)
    Cp  = n_Ar_mel * (CV_Ar + Rg) + n_w * (CV_W + Rg)
    χ   = λ * V / Cp
    ℓ   = min(sqrt(χ * R_c / sqrt(Ṙ^2 + 1e-6)), R_c / π)
    Q   = -4π * R_c^2 * λ * (T - T0) / ℓ
    Cv  = n_Ar_mel * CV_Ar + n_w * CV_W
    Ṫ   = (-P * 4π * R_c^2 * Ṙ + Q + (J > 0 ? J * CV_W * (T0 - T) : 0.0)) / Cv
    Ṗ   = P * (J / n_tot + Ṫ / T - 3 * R_c^2 * Ṙ / (R_c^3 - h3))

    P∞  = P0 - Pac * sin(ω * t + φ0)
    Ṗ∞  = -Pac * ω * cos(ω * t + φ0)
    surf  = 2σ_surf / R_c
    visc  = 4μ * Ṙ / R_c
    dsurf = 2σ_surf * Ṙ / R_c^2
    dvisc = 4μ * Ṙ^2 / R_c^2
    mach  = clamp(Ṙ / c_L, -0.99, 0.99)
    denom = max((1.0 - mach) * R_c, R_min0 * 0.01)
    A_km = 1.5 * Ṙ^2 * (1.0 - mach / 3.0)
    B_km = (1.0 + mach) * (P - surf - visc - P∞) / ρL +
           (R_c / c_L) * (Ṗ + dsurf + dvisc - Ṗ∞) / ρL

    du[1] = Ṙ
    du[2] = (B_km - A_km) / denom
    du[3] = Ṫ / T0
    return nothing
end

function solve_v43(u0, t0, t1, p, rapide)
    prob = ODEProblem(kmp_v43!, u0, (t0, t1), p)
    if rapide
        alg = isdefined(@__MODULE__, :RadauIIA5) ? RadauIIA5() : Rodas5P()
        return solve(prob, alg,
                     callback = CallbackSet(cb_Rmax, cb_sortie_raide),
                     isoutofdomain = hors_domaine,
                     dt = 1e-14, adaptive = true,
                     reltol = 1e-9, abstol = 1e-12,
                     dtmin = 1e-22, force_dtmin = false, maxiters = 200_000_000)
    else
        return solve(prob, Rodas5P(),
                     callback = CallbackSet(cb_Rmax, cb_entree_raide),
                     isoutofdomain = hors_domaine,
                     reltol = 1e-7, abstol = vcat([1e-10, 1e-8, 1e-9], fill(1e-10, N_r)),
                     dtmin = 1e-20, force_dtmin = true, maxiters = 100_000_000)
    end
end

function _run_pass_v43(; n_cyc = 6, hk = true, verbose = true, Tw = nothing, fD = 1.0)
    T_end = n_cyc / νac
    p     = (hk = hk, Tw = Tw, fD = fD)
    u     = vcat([R0, 0.0, 1.0], fill(1.0, N_r))       # θ = 1, m_i = 1 au repos
    t     = 0.0
    ts = Float64[]; Rs = Float64[]; Rds = Float64[]; Ts = Float64[]
    Ys = Vector{Vector{Float64}}()

    function stocke!(sol, dt_save, premier)
        t0, t1 = sol.t[1], sol.t[end]
        grille = collect(t0:dt_save:t1)
        (isempty(grille) || grille[end] < t1) && push!(grille, t1)
        for j in (premier ? 1 : 2):length(grille)
            v = sol(grille[j])
            push!(ts, grille[j]); push!(Rs, v[1]); push!(Rds, v[2]); push!(Ts, v[3] * T0)
            push!(Ys, max.(v[4:end], 0.0) .* M0)
        end
    end

    nphase = 0
    while t < T_end - 1e-12
        sol = solve_v43(u, t, T_end, p, false)
        stocke!(sol, 2e-8, isempty(ts))
        t = sol.t[end]; u = copy(sol.u[end])
        verbose && @printf("  [lente]    t=%.4f µs  R=%.3f µm  T=%.0f K  n_H2O=%.3e  (%s)\n",
                           t*1e6, u[1]*1e6, u[3]*T0, M0*sum(w_cell .* u[4:end])*NA, string(sol.retcode))
        if !(sol.retcode in (ReturnCode.Success, ReturnCode.Terminated))
            @warn "Phase lente en échec ($(sol.retcode)) à t=$(t*1e6) µs — arrêt"; break
        end
        (t ≥ T_end - 1e-12 || u[1] > R_MAX_LIMITE || u[1] > R_SEUIL_COLLAPSE * 1.001) && break

        sol = solve_v43(u, t, T_end, p, true)
        stocke!(sol, 5e-12, false)
        t = sol.t[end]; u = copy(sol.u[end])
        nphase += 1
        verbose && @printf("  [collapse %2d] t=%.4f µs  R=%.3f µm  T=%.0f K  N_H2O=%.3e  (%s)\n",
                           nphase, t*1e6, u[1]*1e6, u[3]*T0, M0*sum(w_cell .* u[4:end])*NA, string(sol.retcode))
        if !(sol.retcode in (ReturnCode.Success, ReturnCode.Terminated))
            @warn "Phase de collapse en échec ($(sol.retcode)) à t=$(t*1e6) µs — arrêt"; break
        end
    end
    n_all = [nH2O_from_Y(Ys[j]) for j in eachindex(ts)]
    return (t = ts, R = Rs, Rdot = Rds, Y = Ys, T = Ts, nH2O = n_all, n_cyc = n_cyc)
end

"""
    run_v43(; n_cyc, hk, T_paroi, facteur_D)

Modèle v43 (température moyenne + mélange Ar/H₂O). Recommandé :
    ENV["KMP_JEU"] = "SS"; ENV["KMP_EQ"] = "1"      # avant l'include (session propre)
    res = run_v43(n_cyc = 2);  rebonds_collapse(res, 2)
"""
function run_v43(; n_cyc = 6, hk = true, verbose = true, T_paroi = nothing, facteur_D = 1.0)
    verbose && println("\n══ v43 : ODE unique [R, Ṙ, T̄, M] ══")
    res = _run_pass_v43(; n_cyc = n_cyc, hk = hk, verbose = verbose, Tw = T_paroi, fD = facteur_D)
    jc  = collapse_principal(res, n_cyc)
    idx = findall(tt -> (n_cyc-1)/νac ≤ tt < n_cyc/νac, res.t)
    @printf("  → R_max = %.2f µm | R_min(coll) = %.0f nm | T̄_max = %.0f K | N_H2O(coll) = %.3e | N_max = %.3e\n",
            maximum(res.R[idx])*1e6, res.R[jc]*1e9, maximum(res.T[idx]), res.nH2O[jc]*NA, maximum(res.nH2O[idx])*NA)
    bilan_cycles(res)
    return res
end

# ═══════════════════════════════════════════════════════════════════════
# 5. BILAN PAR CYCLE
# ═══════════════════════════════════════════════════════════════════════
function bilan_cycles(res)
    println("\n", "═"^78)
    println("  Bilan par cycle (collapse principal = 1er après R_max)  [S&S : N_coll ≈ 2e9]")
    println("═"^78)
    @printf("  %-4s %-10s %-9s %-11s %-11s %-9s %-9s %-9s\n",
            "cyc", "t_coll[µs]", "R_min[nm]", "N_H2O coll", "N_H2O max", "T_max[K]", "x_ctr[%]", "x_wall[%]")
    for k in 1:res.n_cyc
        idx = findall(tt -> (k-1)/νac ≤ tt < k/νac, res.t)
        isempty(idx) && continue
        j  = collapse_principal(res, k)
        @printf("  %-4d %-10.3f %-9.1f %-11.3e %-11.3e %-9.0f %-9.3f %-9.3f\n",
                k, res.t[j]*1e6, res.R[j]*1e9,
                res.nH2O[j]*NA, maximum(res.nH2O[idx])*NA, maximum(res.T[idx]),
                100*frac_mol(res, j, 1), 100*frac_mol(res, j, N_r))
    end
    println("═"^78)
end

# ═══════════════════════════════════════════════════════════════════════
# 6. TEST DE CONSERVATION (HK coupé ⇒ n_H2O constant)
# ═══════════════════════════════════════════════════════════════════════
function test_conservation(; n_cyc = 1)
    println("\n  Test conservation : flux HK coupé, profil Y initial NON uniforme")
    Yi  = [M0 * (1 + 0.8 * cos(π * ξ)) for ξ in ξ_c]     # centre riche, paroi pauvre
    n_i = nH2O_from_Y(Yi)
    res = run_v42(n_cyc = n_cyc, hk = false, verbose = true, Y_init = Yi)
    nmin, nmax = minimum(res.nH2O), maximum(res.nH2O)
    @printf("  n_H2O initial = %.6e mol | min = %.6e | max = %.6e\n", n_i, nmin, nmax)
    @printf("  écart relatif max = %.2e  (attendu ≲ 1e-6)\n",
            max(abs(nmax - n_i), abs(nmin - n_i)) / n_i)
    @printf("  M_ctr/M_paroi final = %.4e / %.4e  (homogénéisation par diffusion)\n",
            res.Y[end][1], res.Y[end][end])
    return nothing
end

# ═══════════════════════════════════════════════════════════════════════
# 7. GRAPHIQUES
# ═══════════════════════════════════════════════════════════════════════
function plot_v42(res; fen = 1.5e-9)
    # dernier collapse
    jc = argmin(res.R[findall(tt -> tt > (res.n_cyc-1)/νac, res.t)]) +
         findfirst(tt -> tt > (res.n_cyc-1)/νac, res.t) - 1
    tc = res.t[jc]
    w  = findall(tt -> abs(tt - tc) ≤ fen, res.t)

    p1 = plot(res.t .* 1e6, res.nH2O .* NA, yscale = :log10, lw = 1.5, legend = false,
              xlabel = "t [µs]", ylabel = "N_H2O", title = "N_H2O(t) — tous cycles")
    p2 = plot((res.t[w] .- tc) .* 1e9, res.nH2O[w] .* NA, yscale = :log10, lw = 1.5,
              legend = false, xlabel = "t − t_coll [ns]", ylabel = "N_H2O",
              title = "Dernier collapse")
    p3 = plot(ξ_c, [100*frac_mol(res, jc, i) for i in 1:N_r], marker = :o, lw = 1.5, legend = false,
              xlabel = "ξ = r/R", ylabel = "x_H2O [%]", title = "Profil radial au collapse")
    p4 = plot((res.t[w] .- tc) .* 1e9, res.T[w], lw = 1.5, legend = false,
              xlabel = "t − t_coll [ns]", ylabel = "T [K]", title = "T(t)")
    fig = plot(p1, p2, p3, p4, layout = (2, 2), size = (1100, 800))
    savefig(fig, "KMP_v43.png")
    display(fig)
    return fig
end

# ── Cycle isolé : N_H2O(t) en ordonnée logarithmique (puissances entières) ──
function _sup(n)
    sup = Dict('0'=>'⁰','1'=>'¹','2'=>'²','3'=>'³','4'=>'⁴','5'=>'⁵','6'=>'⁶',
               '7'=>'⁷','8'=>'⁸','9'=>'⁹','-'=>'⁻')
    return "10" * join(sup[c] for c in string(n))
end

function plot_cycle(res; k = 5, fichier = "N_H2O_cycle.png")
    k > res.n_cyc && error("le cycle $k n'existe pas (n_cyc = $(res.n_cyc))")
    t0, t1 = (k-1)/νac, k/νac
    idx = findall(tt -> t0 ≤ tt ≤ t1, res.t)
    τ   = (res.t[idx] .- t0) .* 1e6                    # µs depuis le début du cycle
    N   = res.nH2O[idx] .* NA
    nz  = count(x -> !(x > 0), N)
    if nz > 0
        j0 = idx[findfirst(x -> !(x > 0), N)]
        @warn "$nz points avec N(H₂O) ≤ 0 ou NaN dans ce cycle (premier à t = $(res.t[j0]*1e6) µs, R = $(res.R[j0]*1e9) nm) — tracés au plancher 1"
    end
    N   = max.(replace(N, NaN => 0.0), 1.0)
    nAr_at = n_Ar_mel * NA                                   # atomes d'argon (constant)
    e0, e1 = floor(Int, log10(minimum(N))), ceil(Int, log10(max(maximum(N), nAr_at)))
    ticks = 10.0 .^ (e0:e1)
    fig = plot(τ, N, yscale = :log10, lw = 1.8, color = :royalblue, legend = false,
               xlabel = "t − t_début du cycle $k  [µs]", ylabel = "N(H₂O)  [molécules]",
               title = "N(H₂O)(t) — cycle $k",
               ylims = (10.0^e0, 10.0^e1), yticks = (ticks, _sup.(e0:e1)),
               yminorticks = 9, yminorgrid = true, size = (1000, 600))
    hline!(fig, [n_H2O_0 * NA], ls = :dash, color = :gray)    # H₂O à l'équilibre au repos
    hline!(fig, [nAr_at], ls = :dot, color = :darkorange, lw = 1.5)   # atomes d'Ar
    annotate!(fig, τ[end] * 0.98, nAr_at * 1.5, text(@sprintf("N(Ar) = %.2e", nAr_at), 9, :darkorange, :right))
    savefig(fig, fichier)
    display(fig)
    @printf("  Cycle %d : N_min = %.3e  N_max = %.3e  (repos : %.3e)\n",
            k, minimum(N), maximum(N), n_H2O_0 * NA)
    return fig
end

# ── R(t) : cycle entier (échelle lin.) + zoom après le collapse principal ──
#   plot_R_cycle(res, k = 2)               # cycle k + zoom de 15 µs après le collapse
#   plot_R_cycle(res, k = 2, duree = 10e-6, ylog = true)
function plot_R_cycle(res; k = 2, duree = 15e-6, ylog = false, fichier = "R_cycle.png")
    k > res.n_cyc && error("le cycle $k n'existe pas (n_cyc = $(res.n_cyc))")
    t0, t1 = (k-1)/νac, k/νac
    idx = findall(tt -> t0 ≤ tt ≤ t1, res.t)
    p1  = plot((res.t[idx] .- t0) .* 1e6, res.R[idx] .* 1e6, lw = 1.8, color = :royalblue,
               legend = false, xlabel = "t − t_début du cycle $k  [µs]", ylabel = "R  [µm]",
               title = "R(t) — cycle $k")
    jc  = collapse_principal(res, k)
    w   = findall(j -> res.t[j] ≥ res.t[jc] && res.t[j] - res.t[jc] ≤ duree, 1:length(res.t))
    p2  = plot((res.t[w] .- res.t[jc]) .* 1e6, res.R[w] .* 1e6, lw = 1.8, color = :crimson,
               legend = false, xlabel = "t − t_collapse  [µs]", ylabel = "R  [µm]",
               yscale = ylog ? :log10 : :identity, title = "Rebonds après le collapse principal")
    hline!(p2, [R0 * 1e6], ls = :dash, color = :gray)         # R0
    fig = plot(p1, p2, layout = (1, 2), size = (1300, 500))
    savefig(fig, fichier)
    display(fig)
    return fig
end

println("\n  GT_base_v1.0.jl chargé ✓")
