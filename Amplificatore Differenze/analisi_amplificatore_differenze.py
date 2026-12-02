import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import odr
from scipy.stats import chi2, norm

# ==================================================================
# CONFIGURAZIONE
# ==================================================================
DIR = "Amplificatore Differenze/"

FILES = {
    "A1 (invertente)":     DIR + "Data/invertente.tsv",
    "A2 (non invertente)": DIR + "Data/non_invertente.tsv",
    "AC (modo comune)":    DIR + "Data/comune.tsv",
}
SIM_FILES = {
    "A1 (invertente)":     DIR + "Sim/sim_A1.txt",
    "A2 (non invertente)": DIR + "Sim/sim_A2.txt",
    "AC (modo comune)":    DIR + "Sim/sim_AC.txt",
}

OUT_TXT = DIR + "risultati_amplificatore_differenze.txt"
OUT_FIT_PNG = DIR + "fit_amplificatore_differenze.png"
OUT_SIM_PNG = "confronto_spice.png"

# resistenze [kOhm] e incertezze
# Incertezze del multimetro METRIX MTX 3292: sigma = (perc/100)*L + n*D
# Resistenze
#   range 10 kOhm : 0.07% L + 8D, D = 0.1 Ohm
#   range 100 kOhm: 0.07% L + 8D, D = 1 Ohm

# R1 = 6.8 kOhm (range 10 kOhm)  -> L = 6800 Ohm
sR1_ohm = 0.07/100 * 6800 + 8 * 0.1      # = 4.76 + 0.8   = 5.56 Ohm
R1, sR1 = 6.8, sR1_ohm / 1000            # = 6.8 ± 0.00556 kOhm

# Rf = 26.8 kOhm (range 100 kOhm) -> L = 26800 Ohm
sRf_ohm = 0.07/100 * 26800 + 8 * 1.0     # = 18.76 + 8    = 26.76 Ohm
Rf, sRf = 26.8, sRf_ohm / 1000           # = 26.8 ± 0.02676 kOhm

# R3 = 6.8 kOhm (range 10 kOhm)  -> L = 6800 Ohm
sR3_ohm = 0.07/100 * 6800 + 8 * 0.1      # = 4.76 + 0.8   = 5.56 Ohm
R3, sR3 = 6.8, sR3_ohm / 1000            # = 6.8 ± 0.00556 kOhm

# R4 = 26.7 kOhm (range 100 kOhm) -> L = 26700 Ohm
sR4_ohm = 0.07/100 * 26700 + 8 * 1.0     # = 18.69 + 8    = 26.69 Ohm
R4, sR4 = 26.7, sR4_ohm / 1000           # = 26.7 ± 0.02669 kOhm

VOUT_MAX = 15          # soglia di saturazione [V]
ALPHA = 0.05           # livello di significatività dei test
CONFRONTO_SPICE = False  # True per includere il confronto con LTspice


# ==================================================================
# 1. LETTURA DATI
# ==================================================================
def leggi(path, vout_max=None):
    """Legge un file di misure e restituisce x, y, sx, sy (incertezze strumentali)."""
    df = pd.read_csv(path, sep="\t", decimal=",")
    if vout_max is not None:
        df = df[df["Vout[V]"].abs() <= vout_max]
    x = df["Vin[V]"].to_numpy()
    y = df["Vout[V]"].to_numpy()
    sx = np.sqrt((0.04 * df["Vin/div"].to_numpy())**2 + (0.012 * x)**2)
    sy = np.sqrt((0.04 * df["Vout/div"].to_numpy())**2 + (0.012 * y)**2)
    return x, y, sx, sy


def carica_sim(path):
    """Legge l'export di LTspice e restituisce S(Vpp_in) = |Vout(Vpp/2) - Vout(-Vpp/2)|."""
    df = pd.read_csv(path, sep="\t")
    v = df.iloc[:, 0].to_numpy(float)
    vo = df.iloc[:, 1].to_numpy(float)
    i = np.argsort(v)
    v, vo = v[i], vo[i]

    def S(vpp):
        vpp = np.asarray(vpp, float)
        return np.abs(np.interp(vpp / 2, v, vo) - np.interp(-vpp / 2, v, vo))
    return S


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


def confronto_sim(x, y, sx, sy, S):
    """Confronto dati - simulazione (nessun parametro libero, ndof = N)."""
    h = 1e-4 * max(x.max(), 1e-9)
    slope = (S(x + h) - S(x - h)) / (2 * h)
    sig = np.sqrt(sy**2 + (slope * sx)**2)
    res = y - S(x)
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
        S, c = sims[nome], out[nome]
        xx = np.linspace(0, x.max() * 1.05, 400)

        ax[0, j].errorbar(x, y, xerr=sx, yerr=sy, fmt="o", ms=4, capsize=2, label="dati")
        ax[0, j].plot(xx, ris[nome]["m"] * xx + ris[nome]["q"], "--", lw=1, label="fit ODR")
        ax[0, j].plot(xx, S(xx), label=rf"LTspice ($\chi^2$/ndof={c['chi2r']:.2f}, p={c['p']:.2f})")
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
    dati = {nome: leggi(p, VOUT_MAX) for nome, p in FILES.items()}
    ris = {nome: fit_odr(*d) for nome, d in dati.items()}
    att = valori_attesi()
    der = grandezze_derivate(ris)

    if CONFRONTO_SPICE:
        sims = {nome: carica_sim(p) for nome, p in SIM_FILES.items()}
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
