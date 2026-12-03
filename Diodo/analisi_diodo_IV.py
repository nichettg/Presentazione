import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import odr
from scipy.stats import chi2, norm

from incertezze_sperimentali import sigma_agilent, sigma_metrix

# ==================================================================
# CONFIGURAZIONE
# ==================================================================
DIR = "Diodo/"
FILE = DIR + "Data/IV.tsv"
SIM_FILE = DIR + "Sim/sim_IV.txt"      # export LTspice: colonne V(D) [V], I(D) [A]
OUT_TXT = DIR + "risultati_diodo_IV.txt"
OUT_FIT_PNG = DIR + "fit_diodo_IV.png"
OUT_SIM_PNG = DIR + "confronto_spice_diodo.png"

ALPHA = 0.05
CONFRONTO_SPICE = False     # True per includere il confronto con LTspice
SIM_PARAMETRI_LIBERI = 0    # 0 se la simulazione usa parametri NON ricavati dai dati
                            # (es. libreria); 2 se usa n e Is del fit

# --- fisica -------------------------------------------------------
KB_Q = 8.617333262e-2       # k_B/q  [mV/K]
T, sT = 295.0, 3.0          # temperatura [K] e sua incertezza (DA SOSTITUIRE se misurata)
I0 = 1.0                    # unita' di riferimento per ln(I): 1 uA
# voltmetro Agilent U1232A (Tab. 3.1: Zin = 11.18 MOhm sui range 600 mV e 6 V)
R_VOLT, sR_VOLT = 11.18, 1.1   # [MOhm], incertezza assunta 10%

# Strumenti usati (dal logbook): tensione -> Agilent, corrente -> Metrix.
# Le incertezze si calcolano con incertezze_strumenti.py (nessuna costante qui).

# riferimento (modello SPICE standard 1N4148 di LTspice)
N_RIF, IS_RIF = 1.752, 2.52e-9


# ==================================================================
# 1. LETTURA DATI
# ==================================================================
def leggi(path, correggi_voltmetro=False):
    df = pd.read_csv(path, sep="\t", decimal=",")
    V = df["VD (mV)"].to_numpy(float)
    fsV = df["fondo scala (mV)"].to_numpy(float)
    I = df["ID (uA)"].to_numpy(float)
    fsI = df["fondo scala (uA)"].to_numpy(float)

    # incertezze strumentali (unita': mV e uA)
    sV = np.array([sigma_agilent(v, fs, "tensione", 1e-3) for v, fs in zip(V, fsV)])
    sI = np.array([sigma_metrix(i, fs, "corrente", 1e-6) for i, fs in zip(I, fsI)])

    if correggi_voltmetro:
        # l'amperometro vede ID + V/R_volt (voltmetro in parallelo al diodo)
        c = V / R_VOLT * 1e-3                       # mV/MOhm = 1e-3 uA
        sc = c * sR_VOLT / R_VOLT
        I = I - c
        sI = np.hypot(sI, sc)
    return dict(V=V, I=I, sV=sV, sI=sI)


def carica_sim(path):
    """Export LTspice (tab): V [V], I [A]  ->  ln(I/uA) in funzione di V [mV]."""
    df = pd.read_csv(path, sep="\t")
    v = df.iloc[:, 0].to_numpy(float) * 1e3
    i = df.iloc[:, 1].to_numpy(float) * 1e6
    ok = i > 0
    v, lni = v[ok], np.log(i[ok] / I0)
    o = np.argsort(v)
    v, lni = v[o], lni[o]
    return lambda x: np.interp(x, v, lni)


# ==================================================================
# 2. UTILITA' STATISTICHE
# ==================================================================
def compat(a, sa, b, sb):
    t = abs(a - b) / np.hypot(sa, sb)
    return t, 2 * norm.sf(t)


def _esito(p):
    return "compatibili" if p > ALPHA else "NON compatibili"


def VT():
    return KB_Q * T, KB_Q * sT            # [mV]


# ==================================================================
# 3. FIT
# ==================================================================
def fit_exp(d):
    """Modello A: ln(I/I0) = m V + q   (m = 1/(n VT), q = ln(Is/I0)). ODR, ndof = N-2."""
    x, y = d["V"], np.log(d["I"] / I0)
    sx, sy = d["sV"], d["sI"] / d["I"]
    m0, q0 = np.polyfit(x, y, 1)
    out = odr.ODR(odr.RealData(x, y, sx=sx, sy=sy),
                  odr.Model(lambda b, x: b[0] * x + b[1]), beta0=[m0, q0]).run()
    m, q = out.beta
    ndof = len(x) - 2
    scala = max(1.0, np.sqrt(out.res_var))
    cov = out.cov_beta * scala**2
    sm, sq = np.sqrt(np.diag(cov))
    rho = cov[0, 1] / (sm * sq)

    vt, svt = VT()
    n = 1 / (m * vt)
    sn = n * np.sqrt((sm / m)**2 + (svt / vt)**2)
    Is = I0 * np.exp(q) * 1e-6                     # [A]
    sIs = Is * sq
    seff = np.sqrt(sy**2 + (m * sx)**2)
    pull = (y - (m * x + q)) / seff
    c2 = out.sum_square
    return dict(nome="A: Shockley (n, Is)", m=m, sm=sm, q=q, sq=sq, rho=rho, n=n, sn=sn,
                Is=Is, sIs=sIs, Rs=None, sRs=None, pull=pull, chi2=c2, ndof=ndof,
                chi2r=c2 / ndof, p=chi2.sf(c2, ndof), scala=scala,
                modello=lambda V: m * V + q)           # ln(I/I0)


def fit_rs(d):
    """Modello B: V = a ln(I/I0) + b + Rs I  (a = n VT). ODR con x = I, y = V, ndof = N-3."""
    I, V, sI, sV = d["I"], d["V"], d["sI"], d["sV"]
    A = np.c_[np.log(I / I0), np.ones_like(I), I]
    b0 = np.linalg.lstsq(A, V, rcond=None)[0]
    f = lambda b, x: b[0] * np.log(x / I0) + b[1] + b[2] * x
    out = odr.ODR(odr.RealData(I, V, sx=sI, sy=sV), odr.Model(f), beta0=b0).run()
    a, b, Rs = out.beta
    ndof = len(I) - 3
    scala = max(1.0, np.sqrt(out.res_var))
    cov = out.cov_beta * scala**2
    sa, sb, sRs = np.sqrt(np.diag(cov))

    vt, svt = VT()
    n = a / vt
    sn = n * np.sqrt((sa / a)**2 + (svt / vt)**2)
    g = -b / a                                      # ln(Is/I0)
    dg = np.array([b / a**2, -1 / a, 0.0])
    sg = np.sqrt(dg @ cov @ dg)
    Is = I0 * np.exp(g) * 1e-6
    sIs = Is * sg
    seff = np.sqrt(sV**2 + ((a / I + Rs) * sI)**2)
    pull = -(V - f(out.beta, I)) / seff   # segno come in A: >0 = corrente dati sopra il modello
    c2 = out.sum_square
    return dict(nome="B: Shockley + Rs", n=n, sn=sn, Is=Is, sIs=sIs,
                Rs=Rs * 1e3, sRs=sRs * 1e3, pull=pull, chi2=c2, ndof=ndof,
                chi2r=c2 / ndof, p=chi2.sf(c2, ndof), scala=scala,
                I_of_V=lambda Vv: _inverti(Vv, out.beta))


def _inverti(Vv, beta):
    """ln(I/I0) per ogni V del modello B (inversione numerica, monotono)."""
    a, b, Rs = beta
    Vv = np.atleast_1d(Vv)
    g = np.linspace(-6, 12, 4000)                   # ln(I/I0)
    Vg = a * g + b + Rs * np.exp(g)
    return np.interp(Vv, Vg, g)


def confronto_sim(d, lnI_sim):
    x, y = d["V"], np.log(d["I"] / I0)
    sx, sy = d["sV"], d["sI"] / d["I"]
    h = 0.5
    slope = (lnI_sim(x + h) - lnI_sim(x - h)) / (2 * h)
    sig = np.sqrt(sy**2 + (slope * sx)**2)
    res = y - lnI_sim(x)
    ndof = len(x) - SIM_PARAMETRI_LIBERI
    c2 = float(np.sum((res / sig)**2))
    return dict(res=res, sig=sig, pull=res / sig, chi2=c2, ndof=ndof,
                chi2r=c2 / ndof, p=chi2.sf(c2, ndof))


# ==================================================================
# 4. REPORT
# ==================================================================
def report(f, nome_set, d, A, B, c=None):
    print(f"\n########  {nome_set}  ########", file=f)
    print(f"VT = {VT()[0]:.3f} ± {VT()[1]:.3f} mV (T = {T:.0f} ± {sT:.0f} K)", file=f)
    print("\nVD [mV]   sVD     ID [uA]    sID      sI/I [%]", file=f)
    for v, sv, i, si in zip(d["V"], d["sV"], d["I"], d["sI"]):
        print(f"{v:7.1f}  {sv:5.2f}  {i:9.3f}  {si:8.3f}  {100*si/i:6.2f}", file=f)

    for r in (A, B):
        print(f"\n--- Modello {r['nome']} ---", file=f)
        if "m" in r:
            print(f"m = {r['m']:.5f} ± {r['sm']:.5f} 1/mV, q = {r['q']:.3f} ± {r['sq']:.3f}, "
                  f"rho(m,q) = {r['rho']:.3f}", file=f)
        print(f"n  = {r['n']:.3f} ± {r['sn']:.3f}", file=f)
        print(f"Is = {r['Is']*1e9:.3f} ± {r['sIs']*1e9:.3f} nA", file=f)
        if r["Rs"] is not None:
            print(f"Rs = {r['Rs']:.2f} ± {r['sRs']:.2f} Ohm", file=f)
        print(f"chi2/ndof = {r['chi2']:.2f}/{r['ndof']} = {r['chi2r']:.2f}, p = {r['p']:.3f}"
              f"  (errori scalati x{r['scala']:.2f})", file=f)
        print(f"pull = {np.array2string(r['pull'], precision=2)}", file=f)
        for nm, val, s, ref in [("n vs 1 (ideale)", r["n"], r["sn"], 1.0),
                                ("n vs 2", r["n"], r["sn"], 2.0),
                                ("n vs n_SPICE(1N4148)", r["n"], r["sn"], N_RIF)]:
            t, p = compat(val, s, ref, 0.0)
            print(f"  {nm}: t = {t:.2f}, p = {p:.3f} -> {_esito(p)}", file=f)
        t, p = compat(np.log(r["Is"]), r["sIs"] / r["Is"], np.log(IS_RIF), 0.0)
        print(f"  ln(Is) vs ln(Is_SPICE): t = {t:.2f}, p = {p:.3f} -> {_esito(p)}", file=f)

    t, p = compat(A["n"], A["sn"], B["n"], B["sn"])
    print(f"\nA vs B: n compatibili? t = {t:.2f}, p = {p:.3f}", file=f)
    dchi = A["chi2"] - B["chi2"]
    print(f"Delta chi2 (A-B) = {dchi:.2f}, 1 dof aggiuntivo -> p = {chi2.sf(max(dchi,0),1):.3f}"
          " (p piccolo => Rs migliora significativamente il fit)", file=f)
    if c:
        print(f"\nConfronto con LTspice: chi2/ndof = {c['chi2']:.2f}/{c['ndof']} = "
              f"{c['chi2r']:.2f}, p = {c['p']:.3f}", file=f)


# ==================================================================
# 5. GRAFICI
# ==================================================================
def grafici_fit(d, A, B, sim=None, c=None):
    fig, ax = plt.subplots(2, 1, figsize=(7, 7), gridspec_kw={"height_ratios": [3, 1]},
                           sharex=True)
    V = np.linspace(d["V"].min() * 0.9, d["V"].max() * 1.03, 400)
    ax[0].errorbar(d["V"], d["I"], xerr=d["sV"], yerr=d["sI"], fmt="o", ms=4,
                   capsize=2, label="dati")
    ax[0].plot(V, I0 * np.exp(A["modello"](V)), label=
               f"A: n={A['n']:.2f}±{A['sn']:.2f}, Is={A['Is']*1e9:.2f}±{A['sIs']*1e9:.2f} nA\n"
               rf"$\chi^2$/ndof={A['chi2r']:.2f}, p={A['p']:.2f}")
    ax[0].plot(V, I0 * np.exp(B["I_of_V"](V)), "--", label=
               f"B: n={B['n']:.2f}±{B['sn']:.2f}, Rs={B['Rs']:.1f}±{B['sRs']:.1f} Ω\n"
               rf"$\chi^2$/ndof={B['chi2r']:.2f}, p={B['p']:.2f}")
    if sim:
        ax[0].plot(V, I0 * np.exp(sim(V)), ":", color="k", label="LTspice")
    ax[0].set_yscale("log")
    ax[0].set_ylabel(r"$I_D$ [µA]")
    ax[0].legend(fontsize=8)
    ax[0].grid(alpha=.3, which="both")

    ax[1].axhspan(-1, 1, color="gray", alpha=.2)
    ax[1].axhline(0, color="k", lw=.8)
    ax[1].plot(d["V"], A["pull"], "o", label="A")
    ax[1].plot(d["V"], B["pull"], "s", mfc="none", label="B")
    ax[1].set_xlabel(r"$V_D$ [mV]")
    ax[1].set_ylabel("residui / σ_eff")
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(OUT_FIT_PNG, dpi=200)


def grafico_sim(d, sim, c):
    fig, ax = plt.subplots(2, 1, figsize=(7, 7), gridspec_kw={"height_ratios": [3, 1]},
                           sharex=True)
    V = np.linspace(d["V"].min() * 0.9, d["V"].max() * 1.03, 400)
    ax[0].errorbar(d["V"], d["I"], xerr=d["sV"], yerr=d["sI"], fmt="o", ms=4, capsize=2,
                   label="dati")
    ax[0].plot(V, I0 * np.exp(sim(V)), label=
               rf"LTspice ($\chi^2$/ndof={c['chi2r']:.2f}, p={c['p']:.2f})")
    ax[0].set_yscale("log")
    ax[0].set_ylabel(r"$I_D$ [µA]")
    ax[0].legend()
    ax[0].grid(alpha=.3, which="both")
    ax[1].errorbar(d["V"], c["res"], yerr=c["sig"], fmt="o", ms=4, capsize=2)
    ax[1].axhline(0, color="k", lw=.8)
    ax[1].set_xlabel(r"$V_D$ [mV]")
    ax[1].set_ylabel(r"$\ln(I_{dati}/I_{sim})$")
    ax[1].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(OUT_SIM_PNG, dpi=200)


# ==================================================================
# 6. MAIN
# ==================================================================
def main():
    d_raw = leggi(FILE, False)
    d_cor = leggi(FILE, True)
    sim = carica_sim(SIM_FILE) if CONFRONTO_SPICE else None

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        for nome, d in [("DATI GREZZI", d_raw),
                        ("CORRETTI per corrente nel voltmetro", d_cor)]:
            A, B = fit_exp(d), fit_rs(d)
            c = confronto_sim(d, sim) if sim else None
            report(f, nome, d, A, B, c)
            if d is d_raw:                       # grafici sui dati grezzi
                grafici_fit(d, A, B, sim, c)
                if sim:
                    grafico_sim(d, sim, c)
    plt.show()


if __name__ == "__main__":
    main()