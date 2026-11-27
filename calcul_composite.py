#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CALCUL COMPOSITE
================
Reprise en Python de la feuille Excel « Feuille_calcul_Composite.xlsx » :

  1. Pli UD      : micromécanique (loi des mélanges, Halpin-Tsaï, auto-cohérent,
                   Puck) + tissu sergé et mat, taux de fibres, épaisseur, résistances.
  2. Stratifié   : théorie classique des stratifiés (matrice [A]), modules
                   équivalents Ex, Ey, Gxy, νxy et contraintes de première rupture
                   ΣX+, ΣX-, ΣY+, ΣY-, ΣXY (critère quadratique de Hill).

Trois formules erronées du tableur sont corrigées (voir micromecanique() et
facteur_hill()). Avec les formules du tableur telles quelles, les résultats
étaient identiques au fichier Excel.

LANCEMENT
---------
    python3 calcul_composite.py          (ouvre l'interface dans le navigateur)
ou  streamlit run calcul_composite.py

Dépendance unique à installer :  python3 -m pip install streamlit
(numpy, pandas et altair sont installés automatiquement avec streamlit)

Les fonctions de calcul (parties 1 et 2 ci-dessous) sont utilisables seules,
par exemple dans un notebook :  from calcul_composite import micromecanique
"""
from __future__ import annotations

import math
from dataclasses import dataclass, asdict
from decimal import Decimal, ROUND_HALF_UP

import numpy as np


# =============================================================================
#  OUTILS
# =============================================================================
def arrondi_excel(x: float, n: int = 0) -> float:
    """ROUND() d'Excel : arrondi « au plus proche, 0,5 vers le haut »
    (le round() de Python arrondit au pair, ce qui peut donner un écart)."""
    if x is None or not math.isfinite(x):
        return x
    d = Decimal(f"{x:.15g}")
    return float(d.quantize(Decimal(1).scaleb(-n), rounding=ROUND_HALF_UP))


# =============================================================================
#  1. MICROMÉCANIQUE DU PLI  (feuille « Caract_pli_ »)
# =============================================================================
@dataclass
class Fibre:
    EL: float = 72000.0      # module longitudinal [MPa]
    ET: float = 72000.0      # module transverse [MPa]
    GLT: float = 30000.0     # module de cisaillement [MPa]
    sigma_t: float = 2800.0  # σ+ résistance en traction [MPa]
    sigma_c: float = 1300.0  # σ- résistance en compression [MPa] (non utilisée par la feuille)
    nu: float = 0.2          # coefficient de Poisson
    rho: float = 2.56        # masse volumique [g/cm³]
    MSf: float = 280.0       # masse surfacique du renfort [g/m²]


@dataclass
class Resine:
    E: float = 4000.0        # module d'Young [MPa]  (EL = ET pour la résine)
    G: float = 1400.0        # module de cisaillement [MPa]
    sigma_t: float = 70.0    # σ+ [MPa]
    sigma_c: float = 65.0    # σ- [MPa] (non utilisée par la feuille)
    nu: float = 0.35         # coefficient de Poisson
    rho: float = 1.19        # masse volumique [g/cm³]
    tau: float = 50.0        # τ résistance au cisaillement [MPa]


MODELES = [
    "UD – Loi des mélanges",
    "UD – Halpin-Tsaï",
    "UD – Auto-cohérent",
    "UD – Puck",
    "Sergé – Loi des mélanges",
    "Mat – Loi des mélanges",
]
MODELES_UD = MODELES[:4]

# Lignes du tableau de résultats : (clé, libellé, format d'affichage)
LIGNES_PLI = [
    ("Vf", "Vf  – taux volumique de fibres", "{:.3f}"),
    ("Mf", "Mf  – taux massique de fibres", "{:.2f}"),
    ("Vm", "Vm  – taux volumique de résine", "{:.2f}"),
    ("Mm", "Mm  – taux massique de résine", "{:.2f}"),
    ("rho", "ρc  [g/cm³]", "{:.4f}"),
    ("E1", "EL (sergé : EX, mat : E)  [MPa]", "{:,.0f}"),
    ("E2", "ET (sergé : EY, mat : E)  [MPa]", "{:,.0f}"),
    ("G12", "GLT (sergé : GXY, mat : G)  [MPa]", "{:,.0f}"),
    ("nu12", "νLT (sergé : νXY, mat : ν)", "{:.4f}"),
    ("e", "e pli  [mm]", "{:.4f}"),
    ("Xt", "X+  [MPa]", "{:,.1f}"),
    ("Xc", "X-  [MPa]", "{:,.1f}"),
    ("Yt", "Y+  [MPa]", "{:,.1f}"),
    ("Yc", "Y-  [MPa]", "{:,.1f}"),
    ("S", "S  [MPa]", "{:,.1f}"),
]


def taux_fibres(f: Fibre, m: Resine, mode: str, Vf: float = 0.55, Mf: float = 0.0,
                Vv: float = 0.0) -> dict:
    """Conversion taux volumique <-> taux massique (cellules E13:I15 de la feuille).
    mode = "Vf" : on donne Vf (et le taux de vide Vv) -> on calcule Mf
    mode = "Mf" : on donne Mf -> on calcule Vf"""
    if mode == "Mf":
        Mf_brut = Mf
        Vf_brut = (Mf * m.rho) / (f.rho - (f.rho - m.rho) * Mf)
    else:
        Vf_brut = Vf
        Mf_brut = Vf * f.rho / ((1 - Vv) * m.rho + Vf * (f.rho - m.rho))
    return {"Vf_brut": Vf_brut, "Mf_brut": Mf_brut}


def micromecanique(f: Fibre, m: Resine, mode: str = "Vf", Vf: float = 0.55,
                   Mf: float = 0.0, Vv: float = 0.0, K: float = 0.5) -> dict:
    """Calcule les 6 colonnes de la feuille « Caract_pli_ », avec deux formules
    du tableur corrigées :
       • X+ : le tableur calculait Vf·σf+ + Vm·Em/Ef (terme sans unité ajouté à des MPa)
              -> corrigé en X+ = σf+·(Vf + Vm·Em/Ef).
       • ET de Puck : le tableur utilisait (1 - Vm²) -> corrigé en (1 - νm²).

    Retourne {"modeles": {nom: {clé: valeur}}, "intermediaires": {...}}.
    """
    t = taux_fibres(f, m, mode, Vf, Mf, Vv)
    # Arrondis faits par la feuille (lignes 19 à 22)
    Vf3 = arrondi_excel(t["Vf_brut"], 3)      # colonnes UD
    Vf2 = arrondi_excel(t["Vf_brut"], 2)      # colonnes sergé / mat (affichage)
    Mf2 = arrondi_excel(t["Mf_brut"], 2)
    Vm = arrondi_excel(1 - Vf3, 2)
    Mm = arrondi_excel(1 - Mf2, 2)
    rho_c = 1 / (Mf2 / f.rho + Mm / m.rho)
    commun = {"Mf": Mf2, "Vm": Vm, "Mm": Mm, "rho": rho_c}

    # Épaisseur d'un pli à partir de la masse surfacique du renfort
    e_pli = (f.MSf / (1000 * f.rho)) + ((1 - Mf2) / Mf2) * (f.MSf / (1000 * m.rho))

    def resistances(Vf_: float, Vm_: float, ET: float, GLT: float) -> dict:
        return {
            "Xt": f.sigma_t * (Vf_ + Vm_ * m.E / f.EL),
            "Xc": 0.63 * GLT * (1 - Vf_),
            "Yt": m.sigma_t * (1 - Vf_ ** (1 / 3)) * (ET / m.E),
            "Yc": m.sigma_t * (1 - Vf_ ** 0.5 * (m.E / f.ET)),
            "S": m.tau * (1 - Vf_ ** 0.5 * (m.G / f.GLT)),
        }

    res = {}

    # --- UD : loi des mélanges -------------------------------------------------
    EL = f.EL * Vf3 + m.E * Vm
    ET_ldm = 1 / ((Vf3 / f.ET) + (Vm / m.E))
    GLT_ldm = 1 / (Vf3 / f.GLT + Vm / m.G)
    nuLT = f.nu * Vf3 + m.nu * Vm
    base = {"Vf": Vf3, **commun, "E1": EL, "nu12": nuLT, "e": e_pli}
    res[MODELES[0]] = {**base, "E2": ET_ldm, "G12": GLT_ldm,
                       **resistances(Vf3, Vm, ET_ldm, GLT_ldm)}

    # --- UD : Halpin-Tsaï ----------------------------------------------------------
    eta_e = ((f.ET / m.E) - 1) / ((f.ET / m.E) + 2)
    eta_G = ((f.GLT / m.G) - 1) / ((f.GLT / m.G) + 1)
    ET_ht = m.E * ((1 + eta_e * 2 * Vf3) / (1 - eta_e * Vf3))
    GLT_ht = m.G * ((1 + eta_G * Vf3) / (1 - eta_G * Vf3))
    res[MODELES[1]] = {**base, "E2": ET_ht, "G12": GLT_ht,
                       **resistances(Vf3, Vm, ET_ht, GLT_ht)}

    # --- UD : modèle auto-cohérent (AUCO) ----------------------------------------
    Km = m.G / (1 - 2 * m.nu)
    Kf = f.GLT / (1 - 2 * f.nu)
    Kc = ((Kf + m.G) * Km + (Kf - Km) * m.G * Vf3) / (Kf + m.G - (Kf - Km) * Vf3)
    GTT = m.G * ((Km * (f.GLT + m.G) + 2 * f.GLT * m.G + Km * (f.GLT - m.G) * Vf3)
                 / (Km * (f.GLT + m.G) + 2 * f.GLT * m.G
                    - (Km + 2 * m.G) * (f.GLT - m.G) * Vf3))
    ET_ac = 1 / ((1 / (4 * Kc)) + (1 / (4 * GTT)) + (nuLT ** 2 / EL))
    GLT_ac = m.G * ((1 - Vf3) * m.G + (1 + Vf3) * f.GLT) / ((1 - Vf3) * f.GLT + (1 + Vf3) * m.G)
    res[MODELES[2]] = {**base, "E2": ET_ac, "G12": GLT_ac,
                       **resistances(Vf3, Vm, ET_ac, GLT_ac)}

    # --- UD : Puck ------------------------------------------------------------------
    ET_pk = (m.E * (1 + 0.85 * Vf3 ** 2)) / (
        (1 - m.nu ** 2) * ((1 - Vf3) ** 1.25 + (m.E * Vf3) / (f.ET * (1 - m.nu ** 2))))
    GLT_pk = m.G * (1 + 0.6 * Vf3 ** 0.5) / ((1 - Vf3) ** 1.25 + ((m.G * Vf3) / f.GLT))
    res[MODELES[3]] = {**base, "E2": ET_pk, "G12": GLT_pk,
                       **resistances(Vf3, Vm, ET_pk, GLT_pk)}

    # --- Tissu sergé (K = part de fibres dans le sens chaîne) -------------------
    res[MODELES[4]] = {
        "Vf": Vf2, **commun,
        "E1": K * EL + (1 - K) * ET_ldm,
        "E2": K * ET_ldm + (1 - K) * EL,
        "G12": GLT_ldm,
        "nu12": arrondi_excel(nuLT / (K + (1 - K) * EL / ET_ldm), 3),
        "e": arrondi_excel(e_pli, 2),
    }

    # --- Mat (fibres aléatoires, quasi isotrope) -------------------------------
    E_mat = arrondi_excel(3 / 8 * EL + 5 / 8 * ET_ldm, 0)
    G_mat = arrondi_excel(1 / 8 * EL + 1 / 4 * ET_ldm, 0)
    res[MODELES[5]] = {
        "Vf": Vf2, **commun,
        "E1": E_mat, "E2": E_mat, "G12": G_mat,
        "nu12": arrondi_excel(E_mat / (2 * G_mat) - 1, 2),
        "e": arrondi_excel(e_pli, 2),
    }

    inter = {
        "ηe (Halpin-Tsaï)": eta_e, "ηG (Halpin-Tsaï)": eta_G,
        "Km (auto-cohérent) [MPa]": Km, "Kf (auto-cohérent) [MPa]": Kf,
        "K (auto-cohérent) [MPa]": Kc, "GTT' (auto-cohérent) [MPa]": GTT,
        "Vf non arrondi": t["Vf_brut"], "Mf non arrondi": t["Mf_brut"],
    }
    return {"modeles": res, "intermediaires": inter}


# =============================================================================
#  2. STRATIFIÉ  (feuille « Caractéristiques stratifié »)
# =============================================================================
@dataclass
class Pli:
    materiau: str = "UD preg carbone/époxy M7.9/34%/UD300/CHS"
    EL: float = 135000.0
    ET: float = 10000.0
    GLT: float = 4200.0
    nuLT: float = 0.3
    Xt: float = 2100.0   # X+
    Xc: float = 1400.0   # X-
    Yt: float = 50.0     # Y+
    Yc: float = 150.0    # Y-
    S: float = 80.0
    e: float = 0.3       # épaisseur [mm]
    theta: float = 0.0   # orientation [°]
    actif: bool = True   # pris en compte dans la recherche du pli critique


CAS_UNITAIRES = {
    "ΣX+": np.array([1.0, 0.0, 0.0]),
    "ΣX-": np.array([-1.0, 0.0, 0.0]),
    "ΣY+": np.array([0.0, 1.0, 0.0]),
    "ΣY-": np.array([0.0, -1.0, 0.0]),
    "ΣXY": np.array([0.0, 0.0, 1.0]),
}


def matrice_Q0(p: Pli) -> np.ndarray:
    """Matrice de rigidité du pli dans ses axes (L, T)."""
    nuTL = (p.ET / p.EL) * p.nuLT
    d = 1 - p.nuLT * nuTL
    return np.array([
        [p.EL / d, p.nuLT * p.ET / d, 0.0],
        [nuTL * p.EL / d, p.ET / d, 0.0],
        [0.0, 0.0, p.GLT],
    ])


def matrice_J(theta_deg: float) -> np.ndarray:
    """Matrice de changement de repère [Jθ] : {σL, σT, τLT} = [Jθ]·{σX, σY, τXY}."""
    t = math.radians(theta_deg)
    c, s = math.cos(t), math.sin(t)
    return np.array([
        [c ** 2, s ** 2, 2 * c * s],
        [s ** 2, c ** 2, -2 * c * s],
        [-c * s, c * s, c ** 2 - s ** 2],
    ])


def matrice_Qk(p: Pli) -> np.ndarray:
    """Rigidité du pli dans le repère du stratifié : [Q]k = [Jθ]⁻¹·[Q]0·([Jθ]ᵀ)⁻¹."""
    J = matrice_J(p.theta)
    return np.linalg.inv(J) @ matrice_Q0(p) @ np.linalg.inv(J.T)


def facteur_hill(sL: float, sT: float, tLT: float, p: Pli) -> float:
    """Facteur de réserve R du critère quadratique (Hill) utilisé par la feuille :
    R = 1 / √[(σL/X)² + (σT/Y)² + (τLT/S)²]   avec X = X+ ou X-, Y = Y+ ou Y-.

    Correction : le tableur avait =SQRT(1/((σL/X)^2)+(σT/Y)^2+(τ/S)^2) — parenthèse
    mal placée, ce qui revenait pratiquement à X/σL (seule la rupture fibre comptait)."""
    X = p.Xt if sL > 0 else p.Xc
    Y = p.Yt if sT > 0 else p.Yc
    f = (sL / X) ** 2 + (sT / Y) ** 2 + (tLT / p.S) ** 2
    return float("inf") if f == 0 else 1 / math.sqrt(f)


def stratifie(plis: list) -> dict:
    """Comportement de membrane du stratifié et contraintes de première rupture.

    plis : liste de Pli (le pli n°1 est le premier de la liste). Les plis
           d'épaisseur nulle sont ignorés. Les plis « inactifs » comptent dans la
           rigidité mais pas dans la recherche du pli critique.
    """
    plis = [p for p in plis if p.e > 0 and p.EL > 0]
    if not plis:
        raise ValueError("Aucun pli valide (épaisseur et EL doivent être > 0).")
    h = sum(p.e for p in plis)
    Qk = [matrice_Qk(p) for p in plis]
    A = sum(Q * p.e for Q, p in zip(Qk, plis))
    A_h = A / h
    try:
        a = np.linalg.inv(A_h)
    except np.linalg.LinAlgError:
        raise ValueError("La matrice [A] n'est pas inversible : vérifie les propriétés des plis.")

    resultats = {
        "h": h, "n": len(plis), "A": A, "A_h": A_h, "a": a, "Qk": Qk,
        "Ex": 1 / a[0, 0], "Ey": 1 / a[1, 1], "Gxy": 1 / a[2, 2],
        "nuxy": -a[0, 1] * (1 / a[0, 0]),
        "cas": {},
    }
    for nom, sigma0 in CAS_UNITAIRES.items():
        eps0 = a @ sigma0
        details = []
        for k, (p, Q) in enumerate(zip(plis, Qk), start=1):
            s_xy = Q @ eps0
            s_lt = matrice_J(p.theta) @ s_xy
            R = facteur_hill(*s_lt, p)
            details.append({"pli": k, "sigma_xy": s_xy, "sigma_lt": s_lt, "R": R, "actif": p.actif})
        candidats = [(d["R"], d["pli"]) for d in details if d["actif"] and not math.isnan(d["R"])]
        R_min, pli_crit = min(candidats) if candidats else (float("nan"), None)
        resultats["cas"][nom] = {"eps0": eps0, "plis": details, "R": R_min, "pli_critique": pli_crit}
    return resultats


def lire_sequence(texte: str) -> list:
    """Transforme une séquence d'empilement en liste d'angles.
    Exemples : "45/-45/0/0/0/0/-45/45", "[45/-45/0_2]s", "[±45/0]2s", "0,90,90,0"."""
    t = texte.strip().replace(" ", "").replace(",", "/").replace(";", "/")
    t = t.replace("+-", "±").replace("+/-", "±")
    if not t:
        raise ValueError("Séquence vide.")
    rep, sym = 1, False
    if t.startswith("["):
        fin = t.find("]")
        if fin < 0:
            raise ValueError("Crochet fermant « ] » manquant.")
        suffixe = t[fin + 1:].lower()
        t = t[1:fin]
        if suffixe.endswith("s"):
            sym = True
            suffixe = suffixe[:-1]
        if suffixe:
            if not suffixe.isdigit():
                raise ValueError(f"Suffixe « {suffixe} » non compris après le crochet.")
            rep = int(suffixe)
    angles = []
    for morceau in t.split("/"):
        if not morceau:
            continue
        nb = 1
        for sep in ("_", "x", "*"):
            if sep in morceau:
                morceau, n_txt = morceau.split(sep, 1)
                nb = int(n_txt)
        if morceau.startswith("±"):
            v = float(morceau[1:])
            angles += [v, -v] * nb
        else:
            angles += [float(morceau)] * nb
    angles = angles * rep
    if sym:
        angles = angles + angles[::-1]
    if not angles:
        raise ValueError("Aucun angle reconnu.")
    return angles


# =============================================================================
#  INTERFACE GRAPHIQUE (Streamlit)
# =============================================================================
COULEURS = {"bleu": "#257de0", "orange": "#f47230", "aqua": "#00b894", "jaune": "#f2a600",
            "violet": "#6a4ce2", "critique": "#dc3c3d", "gris": "#8a8a8a"}

COLONNES_PLI = ["materiau", "theta", "e", "actif", "EL", "ET", "GLT", "nuLT", "Xt", "Xc", "Yt", "Yc", "S"]
COLONNES_NUM = ["EL", "ET", "GLT", "nuLT", "Xt", "Xc", "Yt", "Yc", "S", "e", "theta"]
SEQUENCE_TABLEUR = [45, -45, 0, 0, 0, 0, -45, 45]

# Valeurs de départ des saisies de l'onglet ① (celles du tableur)
DEFAUTS = {
    "f_EL": 72000.0, "f_ET": 72000.0, "f_G": 30000.0, "f_st": 2800.0, "f_sc": 1300.0,
    "f_nu": 0.20, "f_rho": 2.56, "f_msf": 280.0,
    "m_E": 4000.0, "m_G": 1400.0, "m_st": 70.0, "m_sc": 65.0, "m_nu": 0.35, "m_rho": 1.19,
    "m_tau": 50.0,
    "mode_taux": "Vf", "Vf": 0.55, "Vv": 0.0, "Mf": 0.70, "K": 0.5,
}
TAILLE_HISTORIQUE = 50


def nb(x, d: int = 0) -> str:
    """Nombre lisible : espace comme séparateur de milliers, point décimal."""
    if x is None:
        return "—"
    if isinstance(x, float) and math.isnan(x):
        return "—"
    if isinstance(x, float) and math.isinf(x):
        return "∞"
    return f"{x:,.{d}f}".replace(",", "\u202f")


def angle_txt(theta: float) -> str:
    t = f"{theta:g}"
    return f"+{t}°" if theta > 0 else f"{t}°"


def couleur_angle(theta: float) -> str:
    t = theta % 180
    if t > 90:
        t -= 180
    return {0: COULEURS["bleu"], 45: COULEURS["orange"], -45: COULEURS["aqua"],
            90: COULEURS["jaune"]}.get(round(t, 6), COULEURS["violet"])


def tex_matrice(M, nom: str) -> str:
    """Matrice 3x3 en LaTeX (les valeurs ~0 dues aux arrondis machine sont mises à 0)."""
    M = np.asarray(M, dtype=float)
    seuil = 1e-10 * (np.abs(M).max() or 1)

    def f(x):
        if abs(x) < seuil:
            return "0"
        if abs(x) >= 1e6 or abs(x) < 1e-3:
            e = int(math.floor(math.log10(abs(x))))
            return f"{x / 10 ** e:.4f}" + r"\times10^{" + str(e) + "}"
        if abs(x) >= 100:
            return f"{x:,.1f}".replace(",", r"\,")
        return f"{x:.5g}"

    lignes = r" \\ ".join(" & ".join(f(v) for v in ligne) for ligne in M)
    return nom + r" = \begin{bmatrix}" + lignes + r"\end{bmatrix}"


def svg_empilement(plis: list) -> str:
    """Schéma de l'empilement : une bande hachurée par pli, hachures = direction des fibres."""
    n = len(plis)
    hb = 26 if n <= 14 else max(8, 364 // n)
    gap = 3 if hb >= 14 else 1
    W, x0, wb = 380, 52, 190
    parts = []
    for i, p in enumerate(plis):
        y = i * (hb + gap)
        col = couleur_angle(p.theta)
        op = 1.0 if p.actif else 0.35
        parts.append(
            f'<pattern id="h{i}" patternUnits="userSpaceOnUse" width="7" height="7" '
            f'patternTransform="rotate({-p.theta:g})"><line x1="0" y1="3.5" x2="7" y2="3.5" '
            f'stroke="{col}" stroke-width="1.6"/></pattern>')
        parts.append(f'<g opacity="{op}"><rect x="{x0}" y="{y}" width="{wb}" height="{hb}" rx="4" '
                     f'fill="{col}" fill-opacity="0.13"/>'
                     f'<rect x="{x0}" y="{y}" width="{wb}" height="{hb}" rx="4" fill="url(#h{i})" '
                     f'stroke="{col}" stroke-width="1.2"/></g>')
        if hb >= 14:
            yc = y + hb / 2
            parts.append(f'<text x="0" y="{yc}" dominant-baseline="central" font-size="12.5" '
                         f'fill="currentColor" fill-opacity="0.65">Pli {i + 1}</text>')
            inactif = " · inactif" if not p.actif else ""
            parts.append(f'<text x="{x0 + wb + 12}" y="{yc}" dominant-baseline="central" font-size="13" '
                         f'fill="currentColor"><tspan font-weight="600">{angle_txt(p.theta)}</tspan>'
                         f'<tspan fill-opacity="0.65"> · {p.e:g} mm{inactif}</tspan></text>')
    H = n * (hb + gap)
    return (f'<svg viewBox="0 0 {W} {H}" width="100%" style="max-width:{W}px;font-family:inherit;'
            f'color:inherit" role="img" aria-label="Schéma de l\'empilement">'
            f'<defs>{"".join(p for p in parts if p.startswith("<pattern"))}</defs>'
            f'{"".join(p for p in parts if not p.startswith("<pattern"))}</svg>')


CSS = """
<style>
  .block-container {padding-top: 2.2rem; max-width: 1500px;}
  [data-testid="stMetricValue"] {font-size: 1.55rem; font-variant-numeric: tabular-nums;}
  [data-testid="stMetricLabel"] p {font-size: 0.85rem; opacity: .8;}
  .stTabs [data-baseweb="tab-list"] {gap: .25rem;}
  .stTabs [data-baseweb="tab"] {font-size: 1rem; padding: .5rem 1rem;}
  table {font-variant-numeric: tabular-nums;}
  .petit {font-size: .85rem; opacity: .75;}
</style>
"""


def app():  # noqa: C901  (une page = une fonction, plus simple à lire pour un étudiant)
    import altair as alt
    import pandas as pd
    import streamlit as st

    st.set_page_config(page_title="Calcul composite", page_icon="🧵", layout="wide")
    st.markdown(CSS, unsafe_allow_html=True)
    ss = st.session_state

    # ---------- état initial -------------------------------------------------------
    for cle, val in DEFAUTS.items():
        ss.setdefault(cle, val)
    if "biblio" not in ss:
        ref = asdict(Pli())
        ss.biblio = {ref["materiau"]: {k: ref[k] for k in COLONNES_NUM if k != "theta"}}
    if "plis_df" not in ss:
        ss.plis_df = pd.DataFrame([asdict(Pli(theta=a)) for a in SEQUENCE_TABLEUR])[COLONNES_PLI]
        ss.version_editeur = 0
    if "historique" not in ss:
        ss.historique = []

    def retour_en_arriere():
        """Remet les saisies et le tableau des plis dans l'état précédent."""
        if len(ss.historique) < 2:
            return
        ss.historique.pop()
        precedent = ss.historique[-1]
        for cle, val in precedent["valeurs"].items():
            ss[cle] = val
        ss.plis_df = precedent["plis"].copy()
        ss.version_editeur += 1

    # ---------- en-tête ---------------------------------------------------------------
    titre, zone_bouton = st.columns([3, 1], vertical_alignment="center")
    with titre:
        st.title("Calcul composite")
        st.markdown('<p class="petit">Calcule les propriétés d\'un pli composite à partir de la '
                    'fibre et de la résine, puis la rigidité et la résistance d\'un stratifié.</p>',
                    unsafe_allow_html=True)
    zone_bouton = zone_bouton.empty()   # le bouton est dessiné à la fin, une fois l'historique à jour

    onglet1, onglet2 = st.tabs(["① Pli — micromécanique", "② Stratifié"])

    # =========================================================================
    #  ONGLET 1 : PLI
    # =========================================================================
    with onglet1:
        cf, cm, ct = st.columns([1.15, 1.15, 1], gap="medium")
        with cf, st.container(border=True):
            st.markdown("##### Fibres")
            a, b = st.columns(2)
            f = Fibre(
                EL=a.number_input("EL [MPa]", step=1000.0, format="%.0f", key="f_EL"),
                ET=b.number_input("ET [MPa]", step=1000.0, format="%.0f", key="f_ET"),
                GLT=a.number_input("GLT [MPa]", step=500.0, format="%.0f", key="f_G"),
                sigma_t=b.number_input("σ+ [MPa]", step=50.0, format="%.0f", key="f_st"),
                sigma_c=a.number_input("σ- [MPa]", step=50.0, format="%.0f", key="f_sc",
                                       help="Présente dans le tableur mais utilisée par aucune formule."),
                nu=b.number_input("ν", step=0.01, format="%.3f", key="f_nu"),
                rho=a.number_input("ρ [g/cm³]", step=0.01, format="%.3f", key="f_rho",
                                   min_value=0.01),
                MSf=b.number_input("MSf [g/m²]", step=10.0, format="%.0f", key="f_msf",
                                   help="Masse surfacique du renfort (sert au calcul de l'épaisseur)."),
            )
        with cm, st.container(border=True):
            st.markdown("##### Résine")
            a, b = st.columns(2)
            m = Resine(
                E=a.number_input("E [MPa]", step=100.0, format="%.0f", key="m_E",
                                 help="EL = ET pour la résine."),
                G=b.number_input("G [MPa]", step=50.0, format="%.0f", key="m_G"),
                sigma_t=a.number_input("σ+ [MPa]", step=1.0, format="%.1f", key="m_st"),
                sigma_c=b.number_input("σ- [MPa]", step=1.0, format="%.1f", key="m_sc",
                                       help="Présente dans le tableur mais utilisée par aucune formule."),
                nu=a.number_input("ν", step=0.01, format="%.3f", key="m_nu"),
                rho=b.number_input("ρ [g/cm³]", step=0.01, format="%.3f", key="m_rho",
                                   min_value=0.01),
                tau=a.number_input("τ [MPa]", step=1.0, format="%.1f", key="m_tau"),
            )
        with ct, st.container(border=True):
            st.markdown("##### Taux de fibres")
            mode = st.radio("Je connais…", ["Vf", "Mf"], horizontal=True, key="mode_taux",
                            format_func=lambda x: {"Vf": "le taux volumique Vf",
                                                   "Mf": "le taux massique Mf"}[x])
            if mode == "Vf":
                a, b = st.columns(2)
                Vf_in = a.number_input("Vf", min_value=0.01, max_value=0.95,
                                       step=0.01, format="%.3f", key="Vf")
                Vv_in = b.number_input("Taux de vide Vv", min_value=0.0, max_value=0.5,
                                       step=0.01, format="%.3f", key="Vv")
                Mf_in = 0.0
            else:
                Mf_in = st.number_input("Mf", min_value=0.01, max_value=0.99,
                                        step=0.01, format="%.3f", key="Mf")
                Vf_in, Vv_in = 0.0, 0.0
            K = st.number_input("K du sergé (part chaîne)", min_value=0.0, max_value=1.0,
                                step=0.05, format="%.2f", key="K",
                                help="Fraction des fibres dans le sens chaîne (0,5 = tissu équilibré).")

        try:
            r = micromecanique(f, m, mode, Vf_in, Mf_in, Vv_in, K)
        except (ZeroDivisionError, ValueError):
            r = None
            st.error("Calcul impossible avec ces valeurs (division par zéro). "
                     "Corrige la saisie ou clique sur « ↶ Retour ».")
        if r:
            mod = r["modeles"]
            ud = mod[MODELES[0]]

            st.write("")
            c = st.columns(4)
            c[0].metric("Vf (taux volumique)", f"{ud['Vf']:.3f}", border=True)
            c[1].metric("Mf (taux massique)", f"{ud['Mf']:.2f}", border=True,
                        help=f"Valeur non arrondie : {r['intermediaires']['Mf non arrondi']:.4f}")
            c[2].metric("ρc composite", f"{ud['rho']:.3f} g/cm³", border=True)
            c[3].metric("Épaisseur d'un pli", f"{ud['e']:.3f} mm", border=True)

            st.markdown("#### Caractéristiques du pli selon le modèle")
            tab = pd.DataFrame({nom: [mod[nom].get(k) for k, _, _ in LIGNES_PLI] for nom in MODELES},
                               index=[lib for _, lib, _ in LIGNES_PLI])
            sty = tab.style
            for (k, lib, fm) in LIGNES_PLI:
                sty = sty.format(lambda v, fm=fm: "—" if v is None or pd.isna(v) else fm.format(v).replace(",", " "),
                                 subset=pd.IndexSlice[[lib], :])
            st.table(sty)
            st.caption("Sergé : axes X (chaîne) et Y (trame), K = "
                       f"{K:g}. Mat : comportement quasi isotrope. Les résistances ne sont calculées que "
                       "pour les plis UD (comme dans le tableur).")


    # =========================================================================
    #  ONGLET 2 : STRATIFIÉ
    # =========================================================================
    with onglet2:
        with st.expander("⚡ Générer un empilement à partir d'une séquence", expanded=False):
            a, b, c = st.columns([1.3, 1.6, 0.7], vertical_alignment="bottom")
            seq = a.text_input("Séquence", value="[45/-45/0/0]s", key="seq",
                               help="Exemples : 45/-45/0/0/0/0/-45/45 · [45/-45/0_2]s · [±45/0]2s · 0,90,90,0")
            if ss.get("mat_gen") not in ss.biblio:
                ss.mat_gen = list(ss.biblio)[-1]
            mat = b.selectbox("Matériau", list(ss.biblio.keys()), key="mat_gen")
            if c.button("Générer", type="primary", width="stretch"):
                try:
                    angles = lire_sequence(seq)
                    lignes = [{"materiau": mat, **ss.biblio[mat], "theta": t, "actif": True} for t in angles]
                    ss.plis_df = pd.DataFrame(lignes)[COLONNES_PLI]
                    ss.version_editeur += 1
                except (ValueError, IndexError) as err:
                    st.error(f"Séquence non comprise : {err}")

        st.markdown("#### Définition des couches")
        st.caption("Modifie directement les cellules. Ajoute/supprime des lignes en bas du tableau "
                   "ou avec la case à gauche de chaque ligne. Le pli 1 est la première ligne.")
        cfg = {
            "materiau": st.column_config.TextColumn("Matériau", width="medium"),
            "EL": st.column_config.NumberColumn("EL [MPa]", format="%.0f", min_value=0.0),
            "ET": st.column_config.NumberColumn("ET [MPa]", format="%.0f", min_value=0.0),
            "GLT": st.column_config.NumberColumn("GLT [MPa]", format="%.0f", min_value=0.0),
            "nuLT": st.column_config.NumberColumn("νLT", width="small", format="%.3f"),
            "Xt": st.column_config.NumberColumn("X+", width="small", format="%.0f", min_value=0.0),
            "Xc": st.column_config.NumberColumn("X-", width="small", format="%.0f", min_value=0.0),
            "Yt": st.column_config.NumberColumn("Y+", width="small", format="%.0f", min_value=0.0),
            "Yc": st.column_config.NumberColumn("Y-", width="small", format="%.0f", min_value=0.0),
            "S": st.column_config.NumberColumn("S", width="small", format="%.0f", min_value=0.0),
            "e": st.column_config.NumberColumn("e [mm]", format="%.3f", min_value=0.0),
            "theta": st.column_config.NumberColumn("θ [°]", width="small", format="%.1f", min_value=-180.0,
                                                   max_value=180.0),
            "actif": st.column_config.CheckboxColumn(
                "Actif", width="small", help="Décoché : le pli compte dans la rigidité mais est exclu de la "
                              "recherche du pli critique."),
        }
        df = st.data_editor(ss.plis_df, key=f"editeur_{ss.version_editeur}", num_rows="dynamic",
                            column_config=cfg, hide_index=True, width="stretch")

        plis, ignores = [], 0
        for _, ligne in df.iterrows():
            if any(pd.isna(ligne[k]) for k in COLONNES_NUM) or ligne["e"] <= 0 or ligne["EL"] <= 0:
                ignores += 1
                continue
            plis.append(Pli(materiau="" if pd.isna(ligne["materiau"]) else str(ligne["materiau"]),
                            actif=True if pd.isna(ligne["actif"]) else bool(ligne["actif"]),
                            **{k: float(ligne[k]) for k in COLONNES_NUM}))
        if ignores:
            st.warning(f"{ignores} ligne(s) incomplète(s) ou d'épaisseur nulle ignorée(s).")
        if not plis:
            st.info("Ajoute au moins un pli complet pour lancer le calcul.")
        else:
            try:
                s = stratifie(plis)
            except (ValueError, ZeroDivisionError) as err:
                st.error(str(err))
                s = None
            if s:
                schema, modules = st.columns([1, 1.9], gap="large")
                with schema:
                    st.markdown("#### Empilement")
                    st.markdown(svg_empilement(plis), unsafe_allow_html=True)
                    st.caption("Hachures = direction des fibres (0° = axe X). Pli 1 en haut.")
                with modules:
                    st.markdown("#### Modules équivalents (membrane)")
                    c = st.columns(3)
                    c[0].metric("Ex", f"{nb(s['Ex'])} MPa", border=True)
                    c[1].metric("Ey", f"{nb(s['Ey'])} MPa", border=True)
                    c[2].metric("Gxy", f"{nb(s['Gxy'])} MPa", border=True)
                    c[0].metric("νxy", f"{s['nuxy']:.4f}", border=True)
                    c[1].metric("Épaisseur totale h", f"{s['h']:.3f} mm", border=True)
                    c[2].metric("Nombre de plis", s["n"], border=True)
                    with st.expander("Matrices du stratifié  [A], [A]/h et ([A]/h)⁻¹"):
                        st.latex(tex_matrice(s["A"], r"[A]\ (\mathrm{N/mm})"))
                        st.latex(tex_matrice(s["A_h"], r"\frac{[A]}{h}\ (\mathrm{MPa})"))
                        st.latex(tex_matrice(s["a"], r"\left(\frac{[A]}{h}\right)^{-1}\ (\mathrm{MPa^{-1}})"))
                        st.caption("Ex = 1/a₁₁ · Ey = 1/a₂₂ · Gxy = 1/a₃₃ · νxy = −a₁₂/a₁₁, "
                                   "avec a = ([A]/h)⁻¹.")

                st.markdown("#### Contraintes moyennes de première rupture")
                st.caption("Contrainte moyenne σ = N/h qui fait rompre le premier pli, pour chaque "
                           "sollicitation simple. Critère quadratique de Hill : "
                           "R = 1/√[(σL/X)² + (σT/Y)² + (τLT/S)²].")
                c = st.columns(5)
                libelles = {"ΣX+": "Traction X", "ΣX-": "Compression X", "ΣY+": "Traction Y",
                            "ΣY-": "Compression Y", "ΣXY": "Cisaillement XY"}
                for col, (nom, cas) in zip(c, s["cas"].items()):
                    crit = cas["pli_critique"]
                    col.metric(f"{nom} · {libelles[nom]}", f"{nb(cas['R'], 1)} MPa", border=True,
                               help="N = Σ·h : flux d'effort (N/mm) correspondant.")
                    if crit:
                        col.markdown(f'<p class="petit">Pli critique : n°{crit} '
                                     f'({angle_txt(plis[crit - 1].theta)})<br>N = '
                                     f'{nb(cas["R"] * s["h"], 0)} N/mm</p>', unsafe_allow_html=True)

                t1, t2 = st.columns([1.25, 1], gap="large")
                with t1:
                    st.markdown("##### Contrainte de rupture vue par chaque pli [MPa]")
                    tabR = pd.DataFrame(
                        {nom: [d["R"] for d in cas["plis"]] for nom, cas in s["cas"].items()},
                        index=[f"Pli {k + 1} · {angle_txt(p.theta)}" + ("" if p.actif else " (inactif)")
                               for k, p in enumerate(plis)])

                    def surligner(colonne):
                        crit = s["cas"][colonne.name]["pli_critique"]
                        return ["background-color: rgba(220,60,61,.18); font-weight: 700"
                                if crit is not None and i == crit - 1 else "" for i in range(len(colonne))]

                    st.dataframe(tabR.style.apply(surligner).format(lambda v: nb(v, 1)),
                                 width="stretch")
                    st.caption("En rouge : le pli critique (valeur minimale) de chaque colonne. "
                               "∞ : pli non sollicité.")
                with t2:
                    st.markdown("##### Par pli, pour une sollicitation")
                    cas_choisi = st.segmented_control("Sollicitation", list(s["cas"].keys()),
                                                      default="ΣX+", key="cas_graphe",
                                                      label_visibility="collapsed") or "ΣX+"
                    cas = s["cas"][cas_choisi]
                    dfb = pd.DataFrame([{
                        "Pli": f"{d['pli']} ({angle_txt(plis[d['pli'] - 1].theta)})", "n": d["pli"],
                        "R": d["R"], "Statut": "Pli critique" if d["pli"] == cas["pli_critique"] else "Autres plis"}
                        for d in cas["plis"] if math.isfinite(d["R"])])
                    if dfb.empty:
                        st.info("Aucun pli n'est sollicité.")
                    else:
                        ordre = list(dfb.sort_values("n")["Pli"])
                        base = alt.Chart(dfb).encode(
                            x=alt.X("Pli:N", sort=ordre, title="Pli (orientation)", axis=alt.Axis(labelAngle=0)),
                            y=alt.Y("R:Q", title="Contrainte moyenne de rupture [MPa]", axis=alt.Axis(format="d")),
                            tooltip=["Pli", alt.Tooltip("R:Q", format=".1f", title="Σ [MPa]"), "Statut"])
                        barres = base.mark_bar(cornerRadiusTopLeft=4, cornerRadiusTopRight=4).encode(
                            color=alt.Color("Statut:N", scale=alt.Scale(
                                domain=["Pli critique", "Autres plis"],
                                range=[COULEURS["critique"], COULEURS["bleu"]]),
                                legend=alt.Legend(orient="top", title=None)))
                        etiq = base.transform_filter(alt.datum.Statut == "Pli critique").mark_text(
                            dy=-8, fontSize=12, fontWeight="bold").encode(
                            text=alt.Text("R:Q", format=".0f"), color=alt.value("gray"))
                        st.altair_chart((barres + etiq).properties(height=300), width="stretch")

                with st.expander("Détail d'un pli : matrices et contraintes"):
                    choix_plis = [f"Pli {i} · {angle_txt(q.theta)} · {q.materiau}" for i, q in enumerate(plis, 1)]
                    k = choix_plis.index(st.selectbox("Pli", choix_plis, key="pli_detail")) + 1
                    p = plis[k - 1]
                    J = matrice_J(p.theta)
                    a, b, c = st.columns(3)
                    a.latex(tex_matrice(matrice_Q0(p), r"[Q]_0"))
                    b.latex(tex_matrice(J, r"[J_\theta]"))
                    c.latex(tex_matrice(s["Qk"][k - 1], r"[Q]_k"))
                    a, b, c = st.columns(3)
                    a.latex(tex_matrice(np.linalg.inv(J), r"[J_\theta]^{-1}"))
                    b.latex(tex_matrice(J.T, r"[J_\theta]^{T}"))
                    c.latex(tex_matrice(np.linalg.inv(J.T), r"([J_\theta]^{T})^{-1}"))
                    lignes = []
                    for nom, cas in s["cas"].items():
                        d = cas["plis"][k - 1]
                        lignes.append({"Sollicitation": nom,
                                       "ε0X": cas["eps0"][0], "ε0Y": cas["eps0"][1], "γ0XY": cas["eps0"][2],
                                       "σX": d["sigma_xy"][0], "σY": d["sigma_xy"][1], "τXY": d["sigma_xy"][2],
                                       "σL": d["sigma_lt"][0], "σT": d["sigma_lt"][1], "τLT": d["sigma_lt"][2],
                                       "Σ rupture [MPa]": d["R"]})
                    dfd = pd.DataFrame(lignes).set_index("Sollicitation")
                    st.dataframe(dfd.style.format(lambda v: "0" if abs(v) < 1e-12 else (
                        f"{v:.3e}" if abs(v) < 1e-3 else nb(v, 4))).format(
                        lambda v: nb(v, 1), subset=["Σ rupture [MPa]"]), width="stretch")
                    st.caption("Contraintes dans le pli pour une contrainte moyenne unitaire (1 MPa).")


    # =========================================================================
    #  HISTORIQUE (bouton « Retour en arrière »)
    # =========================================================================
    valeurs = {cle: ss.get(cle) for cle in DEFAUTS}
    signature = (tuple(valeurs.values()), df.reset_index(drop=True).to_json(orient="values"))
    if not ss.historique or ss.historique[-1]["signature"] != signature:
        ss.historique.append({"valeurs": valeurs, "plis": df.copy(), "signature": signature})
        del ss.historique[:-TAILLE_HISTORIQUE]
    nb_retours = len(ss.historique) - 1
    zone_bouton.button("↶ Retour", on_click=retour_en_arriere, disabled=nb_retours < 1,
                       shortcut="Cmd+Z", width="stretch", key="bouton_retour",
                       help="Revenir en arrière : annule la dernière modification (saisies de "
                            "l'onglet ① ou tableau des couches de l'onglet ②). " +
                            (f"{nb_retours} retour(s) possible(s)." if nb_retours else
                             "Rien à annuler pour l'instant."))


# =============================================================================
#  LANCEMENT
# =============================================================================
def _dans_streamlit() -> bool:
    try:
        from streamlit.runtime import exists
        return exists()
    except Exception:
        return False


def _lancer():
    """« python3 calcul_composite.py » : démarre Streamlit et ouvre le navigateur."""
    import os
    import socket
    import subprocess
    import sys
    import threading
    import webbrowser
    try:
        import streamlit  # noqa: F401
    except ImportError:
        print("\n  Streamlit n'est pas installé. Tape cette commande puis relance :\n"
              f"      {os.path.basename(sys.executable)} -m pip install streamlit\n")
        sys.exit(1)
    with socket.socket() as so:
        so.bind(("127.0.0.1", 0))
        port = so.getsockname()[1]
    url = f"http://localhost:{port}"
    print(f"\n  Calcul composite → {url}\n  (la page s'ouvre dans le navigateur ; Ctrl+C ici pour arrêter)\n")
    threading.Timer(2.5, lambda: webbrowser.open(url)).start()
    try:
        subprocess.run([sys.executable, "-m", "streamlit", "run", os.path.abspath(__file__),
                        "--server.headless", "true", "--server.port", str(port),
                        "--browser.gatherUsageStats", "false",
                        "--theme.primaryColor", COULEURS["bleu"]])
    except KeyboardInterrupt:
        print("\n  Programme arrêté.")


if __name__ == "__main__":
    if _dans_streamlit():
        app()
    else:
        _lancer()
