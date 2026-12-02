import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import odr
from scipy.stats import chi2, norm

# ==================================================================
# CONFIGURAZIONE
# ==================================================================
DIR = "Diodo/"

FILE_DIODO = DIR + "Data/IV.tsv"
#   Formato (6 colonne, separatore tab, decimali con la virgola, 1 riga di intestazione):
#   VD (mV) | fondo scala (mV) | ID (uA) | fondo scala (uA) | R (kOhm) | fondo scala (kOhm)

FILE_RADDR = DIR + "Data/raddrizzatore.tsv"   # opzionale: se non esiste viene saltato
#   colonne: nome  f[Hz]  R[kOhm]  C[uF]  Vin_pp  Vin/div  Vout_max  Vout/div
#            Vdc  D_Vdc  ripple_pp  ripple/div
#   - C[uF], ripple_pp, ripple/div vuoti per il caso senza condensatore
#   - R[kOhm] = carico EFFETTIVO (RL in parallelo all'ingresso della sonda)
#   - Vout_max misurata rispetto alla baseline

FILE_SIM = DIR + "Sim/sim_diodo.txt"   # export LTspice: colonne V, I(D) [A]

OUT_TXT = DIR + "risultati_diodo.txt"
OUT_PNG = DIR + "fit_diodo.png"

# --- Multimetro: sigma = (perc/100)*L + n*D,  D = fondo_scala / COUNTS ----
# !!! PLACEHOLDER: completare con il datasheet del multimetro, PER PORTATA.
#     (perc, n) e COUNTS (numero di conteggi della portata) di V e I non sono
#     specifiche reali. Per R, (0.07, 8) e COUNTS=1e5 sono quelli dello script
#     dell'amplificatore (portate 10 kOhm e 100 kOhm): verifica la portata 1 MOhm.
SPEC_V, COUNTS_V = (0.1, 3), 1e5      # <-- TODO
SPEC_I, COUNTS_I = (0.5, 5), 1e5      # <-- TODO
SPEC_R, COUNTS_R = (0.07, 8), 1e5     # <-- TODO per la portata 1 MOhm
SPEC_VDC = (0.1, 3)                   # <-- TODO (raddrizzatore, Vdc)

T_K, sT_K = 295.0, 2.0                # temperatura [K] e incertezza
K_B, Q_E = 1.380649e-23, 1.602176634e-19
VT = K_B * T_K / Q_E

# Correzione: corrente assorbita dal voltmetro in parallelo al diodo.
# True se l'amperometro misura (corrente nel diodo + corrente nel voltmetro).
CORREZIONE_VOLTMETRO = False
R_V = 10e6                            # resistenza interna voltmetro [Ohm] (±10% assunto)
# Caduta sull'amperometro, se il voltmetro misura diodo + amperometro in serie.
R_AMP = 0.0                           # [Ohm]; 0 = voltmetro solo ai capi del diodo

I_MIN, I_MAX = 0.0, np.inf            # finestra di corrente [A] usata nel fit
FIT_RS = True                         # secondo fit con resistenza serie Rs libera
CONFRONTO_SPICE = False

REL_R = 0.01                          # incertezza relativa su R (raddrizzatore)
REL_C = 0.20                          # tolleranza tipica elettrolitici
ALPHA = 0.05


# ==================================================================
# 1. LETTURA DATI
# ==================================================================
def s_multi(L, fs, spec, counts):
    """sigma = perc/100 * lettura + n * D, con D = fondo scala / counts."""
    return spec[0] / 100 * np.abs(L) + spec[1] * (fs / counts)


def s_scope(x, div):
    return np.sqrt((0.04 * div)**2 + (0.012 * x)**2)


def leggi_diodo(path):
    df = pd.read_csv(path, sep="\t", decimal=",")
    df.columns = ["VD_mV", "FS_V_mV", "ID_uA", "FS_I_uA", "R_k", "FS_R_k"]
    d = df.astype(float)

    V = d["VD_mV"].to_numpy() * 1e-3                                  # [V]
    sV = s_multi(d["VD_mV"].to_numpy(), d["FS_V_mV"].to_numpy(), SPEC_V, COUNTS_V) * 1e-3
    I = d["ID_uA"].to_numpy() * 1e-6                                  # [A]
    sI = s_multi(d["ID_uA"].to_numpy(), d["FS_I_uA"].to_numpy(), SPEC_I, COUNTS_I) * 1e-6
    R = d["R_k"].to_numpy()                                           # [kOhm]
    sR = s_multi(R, d["FS_R_k"].to_numpy(), SPEC_R, COUNTS_R)

    if R_AMP > 0:                      # tolgo la caduta sull'amperometro
        V = V - I * R_AMP
        sV = np.hypot(sV, 0.1 * I * R_AMP)
    if CORREZIONE_VOLTMETRO:           # tolgo la corrente del voltmetro
        corr = V / R_V
        I = I - corr
        sI = np.hypot(sI, 0.1 * corr)

    m = (I > I_MIN) & (I <= I_MAX) & (I > 0)
    return V[m], I[m], sV[m], sI[m], R[m], sR[m]


def carica_sim(path):
    """S(V) = ln I simulata, per interpolazione dell'export LTspice."""
    df = pd.read_csv(path, sep="\t")
    v = df.iloc[:, 0].to_numpy(float)
    i = np.abs(df.iloc[:, 1].to_numpy(float))
    k = np.argsort(v)
    v, i = v[k], i[k]
    ok = i > 0
    return lambda x: np.interp(x, v[ok], np.log(i[ok]))


# ==================================================================
# 2. UTILITÀ STATISTICHE
# ==================================================================
def compat(a, sa, b, sb):
    t = abs(a - b) / np.hypot(sa, sb)
    return t, 2 * norm.sf(t)


def propaga(f, v, s):
    v, s = np.array(v, float), np.array(s, float)
    var = 0.0
    for i in range(len(v)):
        h = 1e-6 * abs(v[i]) if v[i] != 0 else 1e-9
        vp, vm = v.copy(), v.copy()
        vp[i] += h
        vm[i] -= h
        var += ((f(vp) - f(vm)) / (2 * h) * s[i])**2
    return f(v), np.sqrt(var)


def _esito(p, alpha=ALPHA):
    return "compatibili" if p > alpha else "NON compatibili"


# ==================================================================
# 3. CALCOLO
# ==================================================================
def fit_odr(f, b0, x, y, sx, sy):
    """Fit ODR generico y = f(beta, x). ndof = N - n_parametri."""
    out = odr.ODR(odr.RealData(x, y, sx=sx, sy=sy),
                  odr.Model(f), beta0=b0).run()
    ndof = len(x) - len(b0)
    scala = max(1.0, np.sqrt(out.res_var))     # scala solo se chi2_rid > 1
    cov = out.cov_beta * scala**2
    b = out.beta
    h = 1e-6 * max(np.abs(x).max(), 1e-12)
    slope = (f(b, x + h) - f(b, x - h)) / (2 * h)
    seff = np.sqrt(sy**2 + (slope * sx)**2)
    res = y - f(b, x)
    c2 = out.sum_square
    return dict(beta=b, sb=np.sqrt(np.diag(cov)), cov=cov, info=out.info,
                res=res, sig=seff, pull=res / seff,
                chi2=c2, ndof=ndof, chi2r=c2 / ndof, p=chi2.sf(c2, ndof))


def _lin(b, x):
    return b[0] * x + b[1]


def _shockley_rs(b, I):
    """V(I) con Rs: b = [n, ln Is, Rs]"""
    return b[0] * VT * np.log(I / np.exp(b[1]) + 1) + I * b[2]


def fit_ideale(V, I, sV, sI):
    """ln I = q + m V (ODR). Restituisce anche n, Is."""
    y, sy = np.log(I), sI / I
    m0, q0 = np.polyfit(V, y, 1)
    r = fit_odr(_lin, [m0, q0], V, y, sV, sy)
    m, q = r["beta"]
    sm, sq = r["sb"]
    n = 1 / (m * VT)
    sn = n * np.hypot(sm / m, sT_K / T_K)
    r.update(m=m, q=q, sm=sm, sq=sq,
             rho=r["cov"][0, 1] / (sm * sq),
             n=n, sn=sn, Is=np.exp(q), sIs=np.exp(q) * sq)
    return r


def fit_con_rs(V, I, sV, sI, r0):
    """V = n VT ln(I/Is + 1) + I Rs (ODR, 3 parametri)."""
    r = fit_odr(_shockley_rs, [r0["n"], r0["q"], 0.5], I, V, sI, sV)
    n, lnIs, Rs = r["beta"]
    sn, sl, sR = r["sb"]
    r.update(n=n, sn=sn, Is=np.exp(lnIs), sIs=np.exp(lnIs) * sl, Rs=Rs, sRs=sR)
    return r


def vd_modello(r, I, sI):
    """V_D prevista dal fit ideale alla corrente I, con covarianza."""
    m, q = r["m"], r["q"]
    L = np.log(I)
    dVdm, dVdq, dVdL = -(L - q) / m**2, -1 / m, 1 / m
    C = r["cov"]
    var = (dVdm**2 * C[0, 0] + dVdq**2 * C[1, 1] + 2 * dVdm * dVdq * C[0, 1]
           + (dVdL * sI / I)**2)
    return (L - q) / m, np.sqrt(var)


def confronto_sim(V, I, sV, sI, S):
    y, sy = np.log(I), sI / I
    h = 1e-4 * max(V.max(), 1e-9)
    slope = (S(V + h) - S(V - h)) / (2 * h)
    sig = np.sqrt(sy**2 + (slope * sV)**2)
    res = y - S(V)
    c2 = float(np.sum((res / sig)**2))
    ndof = len(V)
    return dict(res=res, sig=sig, pull=res / sig, chi2=c2, ndof=ndof,
                chi2r=c2 / ndof, p=chi2.sf(c2, ndof))


def vdc_semionda(v):
    """Valor medio di Vp sin(t) - Von sulla semionda conduttiva (v = [Vp, Von])."""
    Vp, Von = v
    a = np.arcsin(Von / Vp)
    return Vp * np.cos(a) / np.pi - Von * (np.pi - 2 * a) / (2 * np.pi)


def analisi_raddrizzatore(path, rfit):
    df = pd.read_csv(path, sep="\t", decimal=",")
    righe = []
    for _, r in df.iterrows():
        d = dict(nome=r["nome"])
        Vp = r["Vin_pp"] / 2
        sVp = s_scope(r["Vin_pp"], r["Vin/div"]) / 2
        Vo = r["Vout_max"]
        sVo = s_scope(Vo, r["Vout/div"])
        R = r["R[kOhm]"]
        sR = REL_R * R
        Von, sVon = Vp - Vo, np.hypot(sVp, sVo)
        d.update(Vp=(Vp, sVp), Vo=(Vo, sVo), Von=(Von, sVon))

        Vdc = r["Vdc"]
        d["Vdc"] = (Vdc, SPEC_VDC[0] / 100 * abs(Vdc) + SPEC_VDC[1] * r["D_Vdc"])

        if np.isnan(r["C[uF]"]):                  # senza condensatore
            I = Vo / (R * 1e3)
            sI = I * np.hypot(sVo / Vo, sR / R)
            d["VD_fit"] = vd_modello(rfit, I, sI)
            d["Vdc_att"] = propaga(lambda v: vdc_semionda([v[0], v[0] - v[1]]),
                                   [Vp, Vo], [sVp, sVo])
        else:                                      # con condensatore
            C, f = r["C[uF]"], r["f[Hz]"]
            sC = REL_C * C
            rip = lambda v: v[0] * (1 - np.exp(-1 / (f * v[1] * 1e3 * v[2] * 1e-6)))
            d["rip_att"] = propaga(rip, [Vo, R, C], [sVo, sR, sC])
            d["Vdc_att"] = propaga(lambda v: v[0] - rip(v) / 2,
                                   [Vo, R, C], [sVo, sR, sC])
            d["rip"] = (r["ripple_pp"], s_scope(r["ripple_pp"], r["ripple/div"]))
        righe.append(d)
    return righe


# ==================================================================
# 4. REPORT TESTUALE
# ==================================================================
def _riga_test(f, nome, t, p):
    print(f"  {nome}: t = {t:.2f}, p = {p:.3f} -> {_esito(p)} (alpha = {ALPHA})", file=f)


def _riga_bonta(f, r, prefisso="  "):
    print(f"{prefisso}chi2/ndof = {r['chi2']:.2f}/{r['ndof']} = {r['chi2r']:.2f}, "
          f"p = {r['p']:.3f}", end="", file=f)


def report_dati(f, V, I, sV, sI, R, sR):
    print("=== DATI (incertezze strumentali) ===", file=f)
    print("  VD [V] ± s | ID [A] ± s | R [kOhm] ± s (R non entra nel fit)", file=f)
    for v, s_v, i, s_i, r, s_r in zip(V, sV, I, sI, R, sR):
        print(f"  {v:.4f} ± {s_v:.1e} | {i:.4e} ± {s_i:.1e} | {r:.3f} ± {s_r:.1e}", file=f)


def report_diodo(f, r, rrs):
    print(f"\n=== DIODO: fit ideale ln I = q + m V  (T = {T_K:.0f} ± {sT_K:.0f} K, "
          f"VT = {VT*1e3:.2f} mV) ===", file=f)
    print(f"m = {r['m']:.4g} ± {r['sm']:.2g} 1/V,  q = {r['q']:.4g} ± {r['sq']:.2g},"
          f"  rho(m,q) = {r['rho']:.3f}", file=f)
    print(f"n  = {r['n']:.4g} ± {r['sn']:.2g}", file=f)
    print(f"Is = {r['Is']:.4g} ± {r['sIs']:.2g} A", file=f)
    _riga_bonta(f, r)
    print(f"  (ODR info = {r['info']})", file=f)
    if rrs is not None:
        print("\n=== DIODO: fit con Rs libera  V = n VT ln(I/Is+1) + I Rs ===", file=f)
        print(f"n  = {rrs['n']:.4g} ± {rrs['sn']:.2g}", file=f)
        print(f"Is = {rrs['Is']:.4g} ± {rrs['sIs']:.2g} A", file=f)
        print(f"Rs = {rrs['Rs']:.4g} ± {rrs['sRs']:.2g} Ohm", file=f)
        _riga_bonta(f, rrs)
        print(f"  (ODR info = {rrs['info']})", file=f)
        _riga_test(f, "n (ideale) vs n (con Rs)", *compat(r["n"], r["sn"], rrs["n"], rrs["sn"]))
        _riga_test(f, "Rs vs 0", *compat(rrs["Rs"], rrs["sRs"], 0.0, 0.0))
        print(f"  Delta chi2 (ideale - con Rs) = {r['chi2'] - rrs['chi2']:.2f} "
              f"per 1 parametro in più", file=f)


def report_sim(f, c):
    print("\n=== CONFRONTO DATI vs LTspice (in ln I) ===", file=f)
    _riga_bonta(f, c, prefisso="")
    print(f" -> {_esito(c['p'])}; pull medio = {np.mean(c['pull']):+.2f}", file=f)


def report_raddrizzatore(f, righe):
    print("\n=== RADDRIZZATORE ===", file=f)
    for d in righe:
        print(f"\n[{d['nome']}]", file=f)
        print(f"  Vp,in = {d['Vp'][0]:.4g} ± {d['Vp'][1]:.2g} V;  "
              f"Vout,max = {d['Vo'][0]:.4g} ± {d['Vo'][1]:.2g} V", file=f)
        print(f"  V_ON = Vp,in - Vout,max = {d['Von'][0]:.4g} ± {d['Von'][1]:.2g} V", file=f)
        if "VD_fit" in d:
            vd, svd = d["VD_fit"]
            print(f"  V_D prevista dal fit I-V alla corrente di picco = "
                  f"{vd:.4g} ± {svd:.2g} V", file=f)
            _riga_test(f, "V_ON vs V_D(fit I-V)", *compat(*d["Von"], vd, svd))
        a, sa = d["Vdc_att"]
        m, sm = d["Vdc"]
        print(f"  Vdc misurata = {m:.4g} ± {sm:.2g} V;  attesa = {a:.4g} ± {sa:.2g} V", file=f)
        _riga_test(f, "Vdc vs attesa", *compat(m, sm, a, sa))
        if "rip" in d:
            ra, sra = d["rip_att"]
            rm, srm = d["rip"]
            print(f"  ripple misurato = {rm:.4g} ± {srm:.2g} V;  atteso = {ra:.4g} ± {sra:.2g} V",
                  file=f)
            _riga_test(f, "ripple vs atteso", *compat(rm, srm, ra, sra))


# ==================================================================
# 5. GRAFICI
# ==================================================================
def grafici(V, I, sV, sI, r, rrs, S, c):
    fig, ax = plt.subplots(2, 1, figsize=(7, 8), sharex=True,
                           gridspec_kw={"height_ratios": [3, 1]})
    vv = np.linspace(V.min() * 0.98, V.max() * 1.02, 300)

    ax[0].errorbar(V, I, xerr=sV, yerr=sI, fmt="o", ms=4, capsize=2, label="dati")
    ax[0].plot(vv, np.exp(r["q"] + r["m"] * vv), label=(
        f"fit ideale: n={r['n']:.3f}±{r['sn']:.3f}, Is={r['Is']:.2g} A\n"
        rf"$\chi^2$/ndof={r['chi2r']:.2f}, p={r['p']:.2f}"))
    if rrs is not None:
        ii = np.logspace(np.log10(I.min()), np.log10(I.max()), 300)
        ax[0].plot(_shockley_rs(rrs["beta"], ii), ii, "--", label=(
            f"fit con Rs={rrs['Rs']:.2f}±{rrs['sRs']:.2f} Ω\n"
            rf"$\chi^2$/ndof={rrs['chi2r']:.2f}, p={rrs['p']:.2f}"))
    if S is not None:
        ax[0].plot(vv, np.exp(S(vv)), ":", lw=2,
                   label=rf"LTspice ($\chi^2$/ndof={c['chi2r']:.2f}, p={c['p']:.2f})")
    ax[0].set_yscale("log")
    ax[0].set_ylabel("$I_D$ [A]")
    ax[0].set_title("Caratteristica I-V del diodo 1N4148")
    ax[0].legend(fontsize=8)
    ax[0].grid(alpha=.3, which="both")

    ax[1].axhline(0, color="k", lw=.8)
    ax[1].axhspan(-1, 1, color="gray", alpha=.2)
    ax[1].plot(V, r["pull"], "o", label="fit ideale")
    if rrs is not None:
        ax[1].plot(V, rrs["pull"], "s", mfc="none", label="fit con Rs")
    if S is not None:
        ax[1].plot(V, c["pull"], "^", mfc="none", label="LTspice")
    ax[1].set_xlabel("$V_D$ [V]")
    ax[1].set_ylabel("residui / σ_eff")
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=200)
    plt.show()


# ==================================================================
# 6. ANALISI COMPLETA
# ==================================================================
def main():
    V, I, sV, sI, R, sR = leggi_diodo(FILE_DIODO)
    r = fit_ideale(V, I, sV, sI)
    rrs = fit_con_rs(V, I, sV, sI, r) if FIT_RS else None

    S = c = None
    if CONFRONTO_SPICE:
        S = carica_sim(FILE_SIM)
        c = confronto_sim(V, I, sV, sI, S)

    righe = (analisi_raddrizzatore(FILE_RADDR, r)
             if os.path.exists(FILE_RADDR) else None)

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        report_dati(f, V, I, sV, sI, R, sR)
        report_diodo(f, r, rrs)
        if CONFRONTO_SPICE:
            report_sim(f, c)
        if righe is not None:
            report_raddrizzatore(f, righe)

    grafici(V, I, sV, sI, r, rrs, S, c)


if __name__ == "__main__":
    main()
