/* GT_CP_CH_v1.0.jl */
/* Copyright (C) 2026 Thierry Lepoint */
/*
* Ce programme est un logiciel libre : vous pouvez le redistribuer
* et/ou le modifier sous les termes de la licence GNU General Public
* License publiée par la Free Software Foundation, soit la version 3
* de la Licence, soit (à votre choix) toute version ultérieure.
*/


"""
GT_CP_CH_v1.0.jl  —  « GT-CP-CH v1.0 »  (Gilmore–Tait, changement de phase, chimie intrabulle)
═══════════════════════════════════════════════════════════════════════════════
Modèle de l'ex-KMP_v45.jl (Gilmore + Tait, changement de phase
Hertz–Knudsen, chimie H/O de Maas & Warnatz couplée à deux sens, couche limite liquide), INCHANGÉ.
Ce fichier ne fait que trois choses :
  1. fixer TOUS les réglages ENV en un seul endroit (le « jeu de référence » ci-dessous) ;
  2. charger GT_modele_v1.0.jl (lequel charge GT_base_v1.0.jl puis GT_donnees_v1.0.jl), puis GT_figures_pgf_v1.0.jl ;
  3. mémoriser les réglages : affichage (reglages()), copie dans le résultat (res.reglages) et
     fichier texte écrit à côté des figures (reglages_GT-CP-CH_v1.0.txt).

Utilisation (session Julia PROPRE — les réglages sont des `const`, lus une seule fois au chargement) :
    include("GT_CP_CH_v1.0.jl")
    res = run_GT(n_cyc = 2)                    # = run_v45 + réglages mémorisés
    reglages()                                 # rappel des réglages actifs
    figures_livre(res; k = 2)

Pour changer un réglage SANS toucher au fichier : le mettre dans ENV avant l'include, par exemple
    ENV["KMP_HKSUP"] = "noevap";  include("GT_CP_CH_v1.0.jl")
(get! ne remplace jamais une valeur déjà présente dans ENV.)
"""

const MODEL_TAG = "GT-CP-CH v1.0"     # Gilmore + Tait + changement de phase (HK) + chimie intrabulle

if isdefined(Main, :NSP)
    @warn "Le modèle est déjà chargé dans cette session : les réglages ENV ne seront PAS pris en compte. Redémarrer Julia."
end

# ═══════════════════════════════════════════════════════════════════════
# 1. JEU DE RÉFÉRENCE — tous les réglages, avec leur valeur par défaut
#    (clé, valeur par défaut, fichier qui la lit, signification)
# ═══════════════════════════════════════════════════════════════════════
const REGLAGES_GT = [
    # ── GT_donnees_v1.0.jl ──
    ("KMP_JEU",    "SS",       "donnees",  "jeu de paramètres : SS (R0 = 4,5 µm, Pac = 1,20 bar, T0 = 298,15 K) | standard"),
    ("KMP_EQ",     "1",        "donnees",  "1 : gaz au repos à P0 + 2σ/R0 (équilibre) | 0 : P0"),
    ("KMP_PV0",    "3169.0",   "donnees",  "P_sat(T0) [Pa] (3169 à 25 °C, 2330 à 20 °C)"),
    ("KMP_SE",     "0.4",      "donnees",  "coefficient d'évaporation σ_e (HK)"),
    ("KMP_SC",     "0.4",      "donnees",  "coefficient de condensation σ_c (HK)"),
    ("KMP_HC",     "8.86",     "donnees",  "cœur dur van der Waals : R0/HC (8.86 = valeur argon de Toegel et al.)"),
    ("KMP_CL",     "1481.0",   "donnees",  "vitesse du son dans le liquide [m/s] (Keller–Miksis seulement)"),
    ("KMP_CVW",    "3.0",      "donnees",  "c_v(H₂O) hors vibration, en unités de R (conductivité du mélange)"),
    ("KMP_VIB",    "1",        "donnees",  "1 : vibration (Einstein) de H₂O et des espèces | 0 : figée"),
    ("KMP_KAPPA",  "monotone", "donnees",  "κ_eff (sert seulement aux fonctions v42 héritées)"),
    # ── GT_modele_v1.0.jl ──
    ("KMP_DYN",    "gilmore",  "modele",   "dynamique : gilmore (+ Tait) | km (Keller–Miksis)"),
    ("KMP_PACFAC", "1.02",     "modele",   "facteur sur Pac : 1,02 × 1,20 bar = 1,224 bar → R_max = 31,71 µm (référence du livre)"),
    ("KMP_HKSUP",  "antoine",  "modele",   "interface > T_c : cap | off | noevap | ext | antoine | cc"),
    ("KMP_LATM",   "44000",    "modele",   "chaleur latente molaire [J/mol] du mode « cc »"),
    ("KMP_LAMFAC", "1.0",      "modele",   "facteur sur λ_gaz (sensibilité)"),
    ("KMP_DIFFAC", "1.0",      "modele",   "facteur sur D₁₂ (sensibilité)"),
    ("KMP_PIF",    "0",        "modele",   "1 : facteur π dans (A16) | 0 : tel qu'imprimé"),
    ("KMP_ALPHAT", "",         "modele",   "α_T constant (nombre) | vide : table α_T(T) de Chapman–Enskog"),
]

for (cle, defaut, _, _) in REGLAGES_GT
    isempty(defaut) && continue          # KMP_ALPHAT : absence = table(T) ; ne pas la créer
    get!(ENV, cle, defaut)
end

# ═══════════════════════════════════════════════════════════════════════
# 2. MODÈLE
# ═══════════════════════════════════════════════════════════════════════
include("GT_modele_v1.0.jl")

# ═══════════════════════════════════════════════════════════════════════
# 3. MÉMOIRE DES RÉGLAGES
# ═══════════════════════════════════════════════════════════════════════
# Instantané pris AU CHARGEMENT : ce sont ces valeurs que les `const` ont lues.
const REGLAGES_ACTIFS = Dict(cle => get(ENV, cle, "(table)") for (cle, _, _, _) in REGLAGES_GT)

"""
    reglages(; io = stdout)

Affiche les réglages ENV lus au chargement ; « * » marque ceux qui diffèrent du jeu de référence.
"""
function reglages(; io = stdout)
    println(io, "\n  Réglages actifs — ", MODEL_TAG)
    for (cle, defaut, src, sens) in REGLAGES_GT
        val = REGLAGES_ACTIFS[cle]
        mark = (isempty(defaut) ? val != "(table)" : val != defaut) ? "*" : " "
        @printf(io, "  %s %-11s = %-9s [%-7s] %s\n", mark, cle, val, src, sens)
    end
    @printf(io, "  → R0 = %.2f µm | Pac_eff = %.4f bar | T0 = %.2f K | Pv0 = %.0f Pa | dynamique : %s\n",
            R0 * 1e6, PAC_EFF / 1e5, T0, Pv0, DYN)
    return nothing
end

"""
    run_GT(; n_cyc = 2, hk = true, chem = true, verbose = true, fichier_reglages = true)

= run_v45, avec les réglages joints au résultat (res.reglages, res.tag) et écrits dans
« reglages_GT-CP-CH_v1.0.txt » (fichier_reglages = false pour ne pas l'écrire).
"""
function run_GT(; n_cyc = 2, hk = true, chem = true, verbose = true, fichier_reglages = true)
    verbose && reglages()
    res = run_v45(; n_cyc = n_cyc, hk = hk, chem = chem, verbose = verbose)
    if fichier_reglages
        nom = "reglages_" * replace(MODEL_TAG, " " => "_") * ".txt"
        open(nom, "w") do f
            reglages(io = f)
            @printf(f, "  run : n_cyc = %d, hk = %s, chem = %s\n", n_cyc, hk, chem)
        end
        verbose && println("  réglages écrits dans ", nom)
    end
    return merge(res, (reglages = copy(REGLAGES_ACTIFS), tag = MODEL_TAG))
end

println("\n  ", MODEL_TAG, " chargé ✓ — lancer : res = run_GT(n_cyc = 2);  reglages();  figures_livre(res; k = 2)")
reglages()

# Figures PGFPlotsX (PDF) : pgf_R_cycle(res), pgf_R_collapse(res)
include("GT_figures_pgf_v1.0.jl")
