import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import odr
from scipy.stats import chi2, norm

# ------------------------------------------------------------------
# CONFIGURAZIONE (da completare con i tuoi valori misurati col multimetro)
# ------------------------------------------------------------------
FILES = {
    "A1 (invertente)":     "Amplificatore Differenze/Data/invertente.tsv",
    "A2 (non invertente)": "Amplificatore Differenze/Data/non_invertente.tsv",
    "AC (modo comune)":    "Amplificatore Differenze/Data/comune.tsv",
}
# resistenze [kOhm] e incertezze: SOSTITUISCI
R1, sR1 = 6.8, 0.05
Rf, sRf = 26.8, 0.2
R3, sR3 = 6.8, 0.05
R4, sR4 = 26.7, 0.2


VOUT_MAX = 15  # es. 13 per escludere punti vicini alla saturazione


# ------------------------------------------------------------------
# LETTURA DATI E INCERTEZZE STRUMENTALI
# ------------------------------------------------------------------
def leggi(path, vout_max=None):
    df = pd.read_csv(path, sep="\t", decimal=",")
    if vout_max is not None:
        df = df[df["Vout[V]"].abs() <= vout_max]
    x = df["Vin[V]"].to_numpy()
    y = df["Vout[V]"].to_numpy()
    sx = np.sqrt((0.04 * df["Vin/div"].to_numpy())**2 + (0.012 * x)**2)
    sy = np.sqrt((0.04 * df["Vout/div"].to_numpy())**2 + (0.012 * y)**2)
    return x, y, sx, sy


# ------------------------------------------------------------------
# FIT ODR
# ------------------------------------------------------------------
def fit_odr(x, y, sx, sy):
    m0, q0 = np.polyfit(x, y, 1)
    modello = odr.Model(lambda b, x: b[0] * x + b[1])
    out = odr.ODR(odr.RealData(x, y, sx=sx, sy=sy), modello, beta0=[m0, q0]).run()

    ndof = len(x) - 2
    cov = out.cov_beta                       # NON scalata
    scala = max(1.0, np.sqrt(out.res_var))   # scala solo se chi2_rid > 1
    s = np.sqrt(np.diag(cov)) * scala
    m, q = out.beta

    seff = np.sqrt(sy**2 + (m * sx)**2)
    return dict(
        m=m, q=q, sm=s[0], sq=s[1],
        rho=cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1]),
        chi2=out.sum_square, ndof=ndof,
        chi2r=out.sum_square / ndof,
        p=chi2.sf(out.sum_square, ndof),
        pull=(y - (m * x + q)) / seff,
        info=out.info,
    )


# ------------------------------------------------------------------
# UTILITÀ STATISTICHE
# ------------------------------------------------------------------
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
        vp[i] += h; vm[i] -= h
        var += ((f(vp) - f(vm)) / (2 * h) * s[i])**2
    return f(v), np.sqrt(var)

def riga_test(nome, t, p, soglia=0.05):
    esito = "compatibili" if p > soglia else "NON compatibili"
    print(f"  {nome}: t = {t:.2f}, p = {p:.3f} -> {esito} (alpha = {soglia})")


# ------------------------------------------------------------------
# GRAFICI
# ------------------------------------------------------------------
def grafici(dati, risultati):
    n = len(dati)
    fig, ax = plt.subplots(2, n, figsize=(5 * n, 6),
                           gridspec_kw={"height_ratios": [3, 1]}, squeeze=False)
    for j, nome in enumerate(dati):
        x, y, sx, sy = dati[nome]
        r = risultati[nome]
        xx = np.linspace(min(0, x.min()), x.max() * 1.05, 200)
        ax[0, j].errorbar(x, y, xerr=sx, yerr=sy, fmt="o", ms=4, capsize=2, label="dati")
        ax[0, j].plot(xx, r["m"] * xx + r["q"], label=(
            f"fit: m={r['m']:.4g}±{r['sm']:.1g}\n"
            rf"$\chi^2$/ndof={r['chi2r']:.2f}, p={r['p']:.2f}"))
        ax[0, j].set_title(nome); ax[0, j].set_ylabel("Vout [V]")
        ax[0, j].legend(); ax[0, j].grid(alpha=.3)

        ax[1, j].axhline(0, color="k", lw=.8)
        ax[1, j].axhspan(-1, 1, color="gray", alpha=.2)
        ax[1, j].plot(x, r["pull"], "o")
        ax[1, j].set_xlabel("Vin [V]"); ax[1, j].set_ylabel("residui / σ_eff")
        ax[1, j].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig("fit_amplificatore_differenze.png", dpi=200)
    plt.show()


# ------------------------------------------------------------------
# ANALISI COMPLETA
# ------------------------------------------------------------------
def main():
    dati = {nome: leggi(p, VOUT_MAX) for nome, p in FILES.items()}
    ris = {nome: fit_odr(*d) for nome, d in dati.items()}

    # --- fit: bontà e intercetta ---
    print("=== FIT ===")
    for nome, r in ris.items():
        print(f"{nome}: m = {r['m']:.4g} ± {r['sm']:.2g}, q = {r['q']:.3g} ± {r['sq']:.2g} V, "
              f"rho = {r['rho']:.2f}")
        print(f"  chi2/ndof = {r['chi2']:.2f}/{r['ndof']} = {r['chi2r']:.2f}, p = {r['p']:.3f}"
              f"  (ODR info = {r['info']})")
        t, p = compat(r["q"], r["sq"], 0.0, 0.0)
        riga_test("intercetta vs 0", t, p)

    k1, k2, kc = ris.values()
    A1, sA1 = abs(k1["m"]), k1["sm"]
    A2, sA2 = abs(k2["m"]), k2["sm"]

    # --- valori attesi dalle resistenze ---
    A1_att, sA1_att = propaga(lambda v: v[1] / v[0], [R1, Rf], [sR1, sRf])
    A2_att, sA2_att = propaga(lambda v: v[3] / (v[2] + v[3]) * (1 + v[1] / v[0]),
                              [R1, Rf, R3, R4], [sR1, sRf, sR3, sR4])
    AD_att, sAD_att = propaga(
        lambda v: 0.5 * (v[1] / v[0] + v[3] / (v[2] + v[3]) * (1 + v[1] / v[0])),
        [R1, Rf, R3, R4], [sR1, sRf, sR3, sR4])

    print("\n=== COMPATIBILITÀ CON I VALORI ATTESI ===")
    print(f"|A1| = {A1:.4g} ± {sA1:.2g}   atteso {A1_att:.4g} ± {sA1_att:.2g}")
    riga_test("A1 vs atteso", *compat(A1, sA1, A1_att, sA1_att))
    print(f"|A2| = {A2:.4g} ± {sA2:.2g}   atteso {A2_att:.4g} ± {sA2_att:.2g}")
    riga_test("A2 vs atteso", *compat(A2, sA2, A2_att, sA2_att))
    riga_test("|A1| vs |A2|", *compat(A1, sA1, A2, sA2))

    # --- AD, AC, CMRR ---
    AD = 0.5 * (A1 + A2)
    sAD = 0.5 * np.hypot(sA1, sA2)
    AC, sAC = abs(kc["m"]), kc["sm"]

    print("\n=== GRANDEZZE DERIVATE ===")
    print(f"AD = (|A1|+|A2|)/2 = {AD:.4g} ± {sAD:.2g}   atteso {AD_att:.4g} ± {sAD_att:.2g}")
    riga_test("AD vs atteso", *compat(AD, sAD, AD_att, sAD_att))
    print(f"AC = {kc['m']:.3g} ± {sAC:.2g}")
    riga_test("AC vs 0", *compat(kc["m"], sAC, 0.0, 0.0))

    if abs(kc["m"]) > 2 * sAC:
        r = AD / AC
        sr = r * np.hypot(sAD / AD, sAC / AC)
        db, sdb = 20 * np.log10(r), 20 / np.log(10) * sr / r
        print(f"CMRR = {r:.3g} ± {sr:.2g}  ->  {db:.1f} ± {sdb:.1f} dB")
    else:
        lim = AD / (AC + 2 * sAC)
        print("AC compatibile con 0: la misura dà solo un limite inferiore.")
        print(f"CMRR > {lim:.3g}  ->  > {20 * np.log10(lim):.1f} dB (circa 95%)")

    grafici(dati, ris)


if __name__ == "__main__":
    main()