import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import odr
from scipy.stats import chi2, norm

from incertezze_sperimentali import sigma_metrix, sigma_osc_tensione

# ==================================================================
# CONFIGURAZIONE
# ==================================================================
DIR = "Amplificatore Differenze/"

# Ogni file ha le colonne: Vin[V], Vin/div, Vout[V], Vout/div, LTspice [V]
# (l'ultima e' il Vout simulato con LTspice in corrispondenza di quel Vin)
FILES = {
    "A1 (invertente)":     DIR + "Data/invertente.tsv",
    "A2 (non invertente)": DIR + "Data/non_invertente.tsv",
    "AC (modo comune)":    DIR + "Data/comune.tsv",
}

OUT_TXT = DIR + "risultati_amplificatore_differenze.txt"
OUT_FIT_PNG = DIR + "fit_amplificatore_differenze.png"
OUT_SIM_PNG = DIR + "confronto_spice.png"

# Resistenze [kOhm], misurate col Metrix MTX 3292 (valore, fondo scala dal logbook).
# L'incertezza la calcola sigma_metrix (unita' = 1e3 perche' lavoriamo in kOhm).
R1, sR1 = 6.8,  sigma_metrix(6.8,  10,  "resistenza", 1e3)    # fondo scala 10 kOhm
Rf, sRf = 26.8, sigma_metrix(26.8, 100, "resistenza", 1e3)    # fondo scala 100 kOhm
R3, sR3 = 6.8,  sigma_metrix(6.8,  10,  "resistenza", 1e3)    # fondo scala 10 kOhm
R4, sR4 = 26.7, sigma_metrix(26.7, 100, "resistenza", 1e3)    # fondo scala 100 kOhm

VOUT_MAX = 15          # soglia di saturazione [V]
ALPHA = 0.05           # livello di significatività dei test
CONFRONTO_SPICE = True  # True per includere il confronto con LTspice (colonna "LTspice [V]")


# ==================================================================
# 1. LETTURA DATI
# ==================================================================
def leggi(path, vout_max=None):
    """Legge un file di misure e restituisce x, y, sx, sy (incertezze strumentali)
    e ysim (Vout simulato con LTspice negli stessi punti di Vin)."""
    df = pd.read_csv(path, sep="\t", decimal=",")
    if vout_max is not None:
        df = df[df["Vout[V]"].abs() <= vout_max]
    x = df["Vin[V]"].to_numpy()
    y = df["Vout[V]"].to_numpy()
    div_x = df["Vin/div"].to_numpy()
    div_y = df["Vout/div"].to_numpy()
    # ultima colonna = simulazione (cerco per nome, altrimenti prendo l'ultima)
    col_sim = "LTspice [V]" if "LTspice [V]" in df.columns else df.columns[-1]
    ysim = df[col_sim].to_numpy(float)
    # misure con l'oscilloscopio: lettura e V/div nella stessa unita' (V)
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
# 3. CALCOLO (nessuna stampa, nessun grafico)
#    Ogni funzione restituisce un dizionario di risultati con le
#    stesse chiavi di bontà: chi2, ndof, chi2r, p, pull.
# ==================================================================
def _bonta(pull, ndof):
    """Chi2 e p-value a partire dai pull."""
    c2 = float(np.sum(pull**2))
    return dict(pull=pull, chi2=c2, ndof=ndof, chi2r=c2 / ndof, p=chi2.sf(c2, ndof))


def fit_odr(x, y, sx, sy):
    """Fit lineare ODR (retta con parametri liberi, ndof = N - 2)."""
    m0, q0 = np.polyfit(x, y, 1)
    modello = odr.Model(lambda b, x: b[0] * x + b[1])
    out = odr.ODR(odr.RealData(x, y, sx=sx, sy=sy), modello, beta0=[m0, q0]).run()

    ndof = len(x) - 2
    cov = out.cov_beta                       # NON scalata
    scala = max(1.0, np.sqrt(out.res_var))   # scala solo se chi2_rid > 1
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
    """dVout_sim/dVin nei punti misurati (serve a propagare sx sulla simulazione).
    Derivata numerica sui punti ordinati; se ci sono Vin ripetuti uso la pendenza di una retta."""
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
    """Guadagni attesi dai valori nominali delle resistenze."""
    R = [R1, Rf, R3, R4]
    sR = [sR1, sRf, sR3, sR4]
    A1 = propaga(lambda v: v[1] / v[0], [R1, Rf], [sR1, sRf])
    A2 = propaga(lambda v: v[3] / (v[2] + v[3]) * (1 + v[1] / v[0]), R, sR)
    AD = propaga(lambda v: 0.5 * (v[1] / v[0] + v[3] / (v[2] + v[3]) * (1 + v[1] / v[0])), R, sR)
    return dict(A1=A1, A2=A2, AD=AD)


def grandezze_derivate(ris):
    """A1, A2, AD, AC e (se possibile) CMRR a partire dai fit."""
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
# 4. REPORT TESTUALE (tutto su file)
#    Una funzione per sezione, tutte con la stessa firma (f, ...).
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


# ==================================================================
# 5. GRAFICI
#    Stessa impalcatura (dati + modello in alto, residui in basso).
# ==================================================================
def _figura(n):
    return plt.subplots(2, n, figsize=(5 * n, 6), squeeze=False,
                        gridspec_kw={"height_ratios": [3, 1]})


def grafici_fit(dati, ris):
    fig, ax = _figura(len(dati))
    for j, nome in enumerate(dati):
        x, y, sx, sy = dati[nome]
        r = ris[nome]
        xx = np.linspace(min(0, x.min()), x.max() * 1.05, 200)

        ax[0, j].errorbar(x, y, xerr=sx, yerr=sy, fmt="o", ms=4, capsize=2, label="dati")
        ax[0, j].plot(xx, r["m"] * xx + r["q"], label=(
            f"fit: m={r['m']:.4g}±{r['sm']:.1g}\n"
            rf"$\chi^2$/ndof={r['chi2r']:.2f}, p={r['p']:.2f}"))
        ax[0, j].set_title(nome)
        ax[0, j].set_ylabel("Vout [V]")
        ax[0, j].legend()
        ax[0, j].grid(alpha=.3)

        ax[1, j].axhline(0, color="k", lw=.8)
        ax[1, j].axhspan(-1, 1, color="gray", alpha=.2)
        ax[1, j].plot(x, r["pull"], "o")
        ax[1, j].set_xlabel("Vin [V]")
        ax[1, j].set_ylabel("residui / σ_eff")
        ax[1, j].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(OUT_FIT_PNG, dpi=200)
    plt.show()


def grafici_sim(dati, ris, sims, out):
    fig, ax = _figura(len(dati))
    for j, nome in enumerate(dati):
        x, y, sx, sy = dati[nome]
        ysim, c = sims[nome], out[nome]
        i = np.argsort(x)
        xx = np.linspace(0, x.max() * 1.05, 400)

        ax[0, j].errorbar(x, y, xerr=sx, yerr=sy, fmt="o", ms=4, capsize=2, label="dati")
        ax[0, j].plot(xx, ris[nome]["m"] * xx + ris[nome]["q"], "--", lw=1, label="fit ODR")
        ax[0, j].plot(x[i], ysim[i], "-s", ms=3,
                      label=rf"LTspice ($\chi^2$/ndof={c['chi2r']:.2f}, p={c['p']:.2f})")
        ax[0, j].set_title(nome)
        ax[0, j].set_ylabel("|Vout| pp [V]")
        ax[0, j].legend(fontsize=8)
        ax[0, j].grid(alpha=.3)

        ax[1, j].errorbar(x, c["res"], yerr=c["sig"], fmt="o", ms=4, capsize=2)
        ax[1, j].axhline(0, color="k", lw=.8)
        ax[1, j].set_xlabel("Vin pp [V]")
        ax[1, j].set_ylabel("dati − sim [V]")
        ax[1, j].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(OUT_SIM_PNG, dpi=200)
    plt.show()


# ==================================================================
# 6. ANALISI COMPLETA
#    Schema unico: calcolo -> report -> grafici, per ogni blocco.
# ==================================================================
def main():
    # --- calcolo ---
    letti = {nome: leggi(p, VOUT_MAX) for nome, p in FILES.items()}
    dati = {nome: v[:4] for nome, v in letti.items()}      # x, y, sx, sy
    sims = {nome: v[4] for nome, v in letti.items()}       # Vout simulato
    ris = {nome: fit_odr(*d) for nome, d in dati.items()}
    att = valori_attesi()
    der = grandezze_derivate(ris)

    if CONFRONTO_SPICE:
        out = {nome: confronto_sim(*dati[nome], sims[nome]) for nome in dati}

    # --- report su file ---
    with open(OUT_TXT, "w", encoding="utf-8") as f:
        report_fit(f, ris)
        if CONFRONTO_SPICE:
            report_confronto_sim(f, out)
        report_attesi(f, der, att)
        report_derivate(f, der, att)

    # --- grafici ---
    if CONFRONTO_SPICE:
        grafici_sim(dati, ris, sims, out)
    grafici_fit(dati, ris)


if __name__ == "__main__":
    main()