import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import odr
from scipy.stats import chi2, norm

from incertezze_sperimentali import sigma_metrix, sigma_osc_tensione

# Stile adatto a una presentazione
plt.rcParams.update({
    "font.size": 14, "axes.titlesize": 18, "axes.labelsize": 15,
    "legend.fontsize": 12, "xtick.labelsize": 13, "ytick.labelsize": 13,
})

# ==================================================================
# CONFIGURAZIONE
# ==================================================================
DIR = "Amplificatore Differenze/"

# Ogni file ha le colonne: Vin[V], Vin/div, Vout[V], Vout/div, LTspice [V]
FILES = {
    "A1 (invertente)":     DIR + "Data/invertente.tsv",
    "A2 (non invertente)": DIR + "Data/non_invertente.tsv",
    "AC (modo comune)":    DIR + "Data/comune.tsv",
}

OUT_TXT = DIR + "risultati_amplificatore_differenze.txt"
OUT_PNG = {                      # una figura per ciascun blocco
    "A1 (invertente)":     DIR + "grafico_A1.png",
    "A2 (non invertente)": DIR + "grafico_A2.png",
    "AC (modo comune)":    DIR + "grafico_AC.png",
}

R1, sR1 = 6.8,  sigma_metrix(6.8,  10,  "resistenza", 1e3)    # fondo scala 10 kOhm
Rf, sRf = 26.8, sigma_metrix(26.8, 100, "resistenza", 1e3)    # fondo scala 100 kOhm
R3, sR3 = 6.8,  sigma_metrix(6.8,  10,  "resistenza", 1e3)    # fondo scala 10 kOhm
R4, sR4 = 26.7, sigma_metrix(26.7, 100, "resistenza", 1e3)    # fondo scala 100 kOhm

VOUT_MAX = 15          # soglia di saturazione [V]
ALPHA = 0.05           # livello di significatività dei test


# ==================================================================
# 1. LETTURA DATI
# ==================================================================
def leggi(path, vout_max=None):
    """Restituisce x, y, sx, sy (incertezze strumentali) e ysim (LTspice)."""
    df = pd.read_csv(path, sep="\t", decimal=",")
    if vout_max is not None:
        df = df[df["Vout[V]"].abs() <= vout_max]
    x = df["Vin[V]"].to_numpy()
    y = df["Vout[V]"].to_numpy()
    div_x = df["Vin/div"].to_numpy()
    div_y = df["Vout/div"].to_numpy()
    col_sim = "LTspice[V]" if "LTspice[V]" in df.columns else df.columns[-1]
    ysim = df[col_sim].to_numpy(float)
    sx = np.array([sigma_osc_tensione(v, d) for v, d in zip(x, div_x)])
    sy = np.array([sigma_osc_tensione(v, d) for v, d in zip(y, div_y)])
    return x, y, sx, sy, ysim


# ==================================================================
# 2. UTILITÀ STATISTICHE
# ==================================================================
def compat(a, sa, b, sb):
    """Test di compatibilità: restituisce (t, p-value a due code)."""
    t = abs(a - b) / np.hypot(sa, sb)
    return t, 2 * norm.sf(t)


def propaga(f, v, s):
    """Propagazione numerica (incertezze indipendenti)."""
    v, s = np.array(v, float), np.array(s, float)
    var = 0.0
    for i in range(len(v)):
        h = 1e-6 * abs(v[i])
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
def _bonta(pull, ndof):
    c2 = float(np.sum(pull**2))
    return dict(pull=pull, chi2=c2, ndof=ndof, chi2r=c2 / ndof, p=chi2.sf(c2, ndof))


def fit_odr(x, y, sx, sy):
    """Fit lineare ODR (retta con parametri liberi, ndof = N - 2)."""
    m0, q0 = np.polyfit(x, y, 1)
    modello = odr.Model(lambda b, x: b[0] * x + b[1])
    out = odr.ODR(odr.RealData(x, y, sx=sx, sy=sy), modello, beta0=[m0, q0]).run()

    ndof = len(x) - 2
    cov = out.cov_beta
    scala = max(1.0, np.sqrt(out.res_var))
    s = np.sqrt(np.diag(cov)) * scala
    m, q = out.beta

    seff = np.sqrt(sy**2 + (m * sx)**2)
    pull = (y - (m * x + q)) / seff
    return dict(
        m=m, q=q, sm=s[0], sq=s[1],
        rho=cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1]),
        info=out.info,
        res=y - (m * x + q), sig=seff,
        **{**_bonta(pull, ndof), "chi2": out.sum_square,
           "chi2r": out.sum_square / ndof, "p": chi2.sf(out.sum_square, ndof)},
    )


def pendenza_sim(x, ysim):
    """dVout_sim/dVin nei punti misurati (per propagare sx sulla simulazione)."""
    i = np.argsort(x)
    xs, ys = x[i], ysim[i]
    if len(xs) > 1 and np.all(np.diff(xs) > 0):
        g = np.gradient(ys, xs)
    else:
        g = np.full_like(xs, np.polyfit(x, ysim, 1)[0])
    out = np.empty_like(g)
    out[i] = g
    return out


def confronto_sim(x, y, sx, sy, ysim):
    """Confronto dati - simulazione (nessun parametro libero, ndof = N)."""
    slope = pendenza_sim(x, ysim)
    sig = np.sqrt(sy**2 + (slope * sx)**2)
    res = y - ysim
    return dict(res=res, sig=sig, **_bonta(res / sig, len(x)))


def valori_attesi():
    R = [R1, Rf, R3, R4]
    sR = [sR1, sRf, sR3, sR4]
    A1 = propaga(lambda v: v[1] / v[0], [R1, Rf], [sR1, sRf])
    A2 = propaga(lambda v: v[3] / (v[2] + v[3]) * (1 + v[1] / v[0]), R, sR)
    AD = propaga(lambda v: 0.5 * (v[1] / v[0] + v[3] / (v[2] + v[3]) * (1 + v[1] / v[0])), R, sR)
    return dict(A1=A1, A2=A2, AD=AD)


def grandezze_derivate(ris):
    k1, k2, kc = ris.values()
    A1, sA1 = abs(k1["m"]), k1["sm"]
    A2, sA2 = abs(k2["m"]), k2["sm"]
    AD, sAD = 0.5 * (A1 + A2), 0.5 * np.hypot(sA1, sA2)
    AC, sAC = abs(kc["m"]), kc["sm"]

    d = dict(A1=(A1, sA1), A2=(A2, sA2), AD=(AD, sAD), AC=(kc["m"], sAC))
    if abs(kc["m"]) > 2 * sAC:
        r = AD / AC
        sr = r * np.hypot(sAD / AD, sAC / AC)
        d["CMRR"] = dict(misura=True, r=r, sr=sr,
                         db=20 * np.log10(r), sdb=20 / np.log(10) * sr / r)
    else:
        lim = AD / (AC + 2 * sAC)
        d["CMRR"] = dict(misura=False, lim=lim, db=20 * np.log10(lim))
    return d


# ==================================================================
# 4. REPORT TESTUALE
# ==================================================================
def _riga_test(f, nome, t, p):
    print(f"  {nome}: t = {t:.2f}, p = {p:.3f} -> {_esito(p)} (alpha = {ALPHA})", file=f)


def _riga_bonta(f, r, prefisso="  "):
    print(f"{prefisso}chi2/ndof = {r['chi2']:.2f}/{r['ndof']} = {r['chi2r']:.2f}, p = {r['p']:.3f}",
          end="", file=f)


def report_fit(f, ris):
    print("=== FIT ===", file=f)
    for nome, r in ris.items():
        print(f"{nome}: m = {r['m']:.4g} ± {r['sm']:.2g}, q = {r['q']:.3g} ± {r['sq']:.2g} V, "
              f"rho = {r['rho']:.2f}", file=f)
        _riga_bonta(f, r)
        print(f"  (ODR info = {r['info']})", file=f)
        _riga_test(f, "intercetta vs 0", *compat(r["q"], r["sq"], 0.0, 0.0))


def report_confronto_sim(f, out):
    print("\n=== CONFRONTO DATI vs LTspice ===", file=f)
    for nome, c in out.items():
        print(f"{nome}: ", end="", file=f)
        _riga_bonta(f, c, prefisso="")
        print(f" -> {_esito(c['p'])}; pull medio = {np.mean(c['pull']):+.2f}", file=f)


def report_attesi(f, der, att):
    print("\n=== COMPATIBILITÀ CON I VALORI ATTESI ===", file=f)
    for chiave, nome in [("A1", "|A1|"), ("A2", "|A2|")]:
        (a, sa), (aa, saa) = der[chiave], att[chiave]
        print(f"{nome} = {a:.4g} ± {sa:.2g}   atteso {aa:.4g} ± {saa:.2g}", file=f)
        _riga_test(f, f"{chiave} vs atteso", *compat(a, sa, aa, saa))
    _riga_test(f, "|A1| vs |A2|", *compat(*der["A1"], *der["A2"]))


def report_derivate(f, der, att):
    print("\n=== GRANDEZZE DERIVATE ===", file=f)
    (AD, sAD), (ADa, sADa) = der["AD"], att["AD"]
    print(f"AD = (|A1|+|A2|)/2 = {AD:.4g} ± {sAD:.2g}   atteso {ADa:.4g} ± {sADa:.2g}", file=f)
    _riga_test(f, "AD vs atteso", *compat(AD, sAD, ADa, sADa))

    AC, sAC = der["AC"]
    print(f"AC = {AC:.3g} ± {sAC:.2g}", file=f)
    _riga_test(f, "AC vs 0", *compat(AC, sAC, 0.0, 0.0))

    c = der["CMRR"]
    if c["misura"]:
        print(f"CMRR = {c['r']:.3g} ± {c['sr']:.2g}  ->  {c['db']:.1f} ± {c['sdb']:.1f} dB", file=f)
    else:
        print("AC compatibile con 0: la misura dà solo un limite inferiore.", file=f)
        print(f"CMRR > {c['lim']:.3g}  ->  > {c['db']:.1f} dB (circa 95%)", file=f)

def report_pull(f, ris, dati):
    print("\n=== PULL DEI DATI RISPETTO AL FIT ===", file=f)
    for nome, r in ris.items():
        x = dati[nome][0]
        p = r["pull"]
        k = np.argmax(np.abs(p))
        print(f"{nome}: pull medio = {p.mean():+.2f}, rms = {np.sqrt(np.mean(p**2)):.2f}, "
              f"max|pull| = {abs(p[k]):.2f} (Vin = {x[k]:.3g} V), "
              f"punti con |pull|>2: {int(np.sum(np.abs(p) > 2))}/{len(p)}", file=f)
        for xi, pi in zip(x, p):
            print(f"    Vin = {xi:9.4g} V   pull = {pi:+.2f}", file=f)


# ==================================================================
# 5. GRAFICI: una figura per blocco, 3 pannelli
#    (1) dati + fit + LTspice   (2) pull del fit   (3) residui dati - sim
# ==================================================================

import math

def fmt(v, s):
    """Formatta v ± s con s a una cifra significativa e v con gli stessi decimali."""
    if s == 0 or not math.isfinite(s):
        return f"{v:g} ± {s:g}"
    exp = math.floor(math.log10(abs(s)))
    s_r = round(s, -exp)
    # l'arrotondamento può portare a 10 (es. 0.096 -> 0.10): ricalcola l'esponente
    exp = math.floor(math.log10(abs(s_r)))
    dec = max(0, -exp)
    return f"{v:.{dec}f} ± {s_r:.{dec}f}"

def grafico_blocco(nome, d, ysim, r, c, path):
    x, y, sx, sy = d
    i = np.argsort(x)
    xx = np.linspace(min(0, x.min()), x.max() * 1.05, 400)

    fig, ax = plt.subplots(3, 1, figsize=(12, 8), sharex=True,
                           gridspec_kw={"height_ratios": [3, 1, 1], "hspace": 0.08})

    # --- pannello 1: dati, fit, LTspice ---
    ax[0].errorbar(x, y, xerr=sx, yerr=sy, fmt="o", ms=5, capsize=3, label="dati")
    ax[0].plot(xx, r["m"] * xx + r["q"], "--", lw=1.5, label=(
        f"fit: m = {fmt(r['m'], r['sm'])}, q = {fmt(r['q'], r['sq'])} V\n"
        rf"$\chi^2$/ndof = {r['chi2r']:.2f}, p = {r['p']:.2f}"))
    ax[0].scatter(x[i], ysim[i], s=50, marker="s", color="green",
              label=rf"LTspice ($\chi^2$/ndof = {c['chi2r']:.2f}, p = {c['p']:.2g})")
    ax[0].set_title(nome)
    ax[0].set_ylabel("Vout [V]")
    ax[0].legend()
    ax[0].grid(alpha=.3)

    # --- pannello 2: residui del fit (normalizzati) ---
    ax[1].axhline(0, color="k", lw=.8)
    #ax[1].axhspan(-1, 1, color="gray", alpha=.2)
    ax[1].plot(x, r["pull"], "o", color="orange")
    ax[1].set_ylabel("residui fit\n/ σ_eff")
    ax[1].grid(alpha=.3)

    # --- pannello 3: residui dati - LTspice ---
    ax[2].errorbar(x, c["res"], yerr=c["sig"], fmt="o", ms=5, capsize=3, color="green")
    ax[2].axhline(0, color="k", lw=.8)
    ax[2].set_ylabel("dati − sim [V]")
    ax[2].set_xlabel("Vin [V]")
    ax[2].grid(alpha=.3)

    fig.savefig(path, dpi=200, bbox_inches="tight")


# ==================================================================
# 6. ANALISI COMPLETA
# ==================================================================
def main():
    letti = {nome: leggi(p, VOUT_MAX) for nome, p in FILES.items()}
    dati = {nome: v[:4] for nome, v in letti.items()}      # x, y, sx, sy
    sims = {nome: v[4] for nome, v in letti.items()}       # Vout simulato
    ris = {nome: fit_odr(*d) for nome, d in dati.items()}
    out = {nome: confronto_sim(*dati[nome], sims[nome]) for nome in dati}
    att = valori_attesi()
    der = grandezze_derivate(ris)

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        report_fit(f, ris)
        report_pull(f, ris, dati)   
        report_confronto_sim(f, out)
        report_attesi(f, der, att)
        report_derivate(f, der, att)

    for nome in dati:
        grafico_blocco(nome, dati[nome], sims[nome], ris[nome], out[nome], OUT_PNG[nome])


if __name__ == "__main__":
    main()