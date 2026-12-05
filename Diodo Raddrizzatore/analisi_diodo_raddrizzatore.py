import csv
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar
from scipy.signal import savgol_filter
from scipy.stats import chi2, norm, ttest_1samp, kstest

# Funzioni della dispensa (file incertezze_sperimentali.py nella stessa cartella)
from incertezze_sperimentali import sigma_osc_tensione, sigma_osc_tempo, sigma_metrix

# ==================================================================
# CONFIGURAZIONE
# ==================================================================
DIR = "Diodo Raddrizzatore/"          # cartella di lavoro (modificare)

# modo = "dc": si confronta Vout assoluta | "ac": Vout - media su periodi interi
# tipo = "von" | "ripple" (decide le grandezze derivate)
DATASETS = {
    "Von (raddrizzatore semplice)": dict(
        ch1=DIR + "Data/Von_CH1.csv", ch2=DIR + "Data/Von_CH2.csv",
        sim=DIR + "Sim/sim_Von.txt", modo="dc", tipo="von"),
    "Ripple (C1 + RL, 50 Hz)": dict(
        ch1=DIR + "Data/ripple_CH1.csv", ch2=DIR + "Data/ripple_CH2.csv",
        sim=DIR + "Sim/sim_ripple.txt", modo="ac", tipo="ripple"),
}

# Letture del logbook fatte sullo scope: (nome, valore [V], V/div, chiave della grandezza simulata)
# Sono letture di una grandezza gia' "pp" o "single": un'unica lettura -> sigma_osc_tensione(valore, V/div)
LOGBOOK = {
    "Von (raddrizzatore semplice)": [
        ("Von (cursori, logbook)", 0.480, 2.0, "Von"),
        ("Vout_pp (logbook)",      4.72,  2.0, "Vout_pp"),
    ],
    "Ripple (C1 + RL, 50 Hz)": [
        ("Ripple pp (logbook)",    0.352, 0.05, "Ripple_pp"),
    ],
}

# DC letto col multimetro: (valore [V], fondo scala [V]) -> sigma_metrix(valore, fondo_scala, "tensione")
DC_MULTIMETRO = {"Ripple (C1 + RL, 50 Hz)": (3.86, 10)}

# Componenti misurati col multimetro: nome -> (valore, fondo scala, tipo, unita' SI dei numeri)
# (stessi fondo scala del logbook; R1, RL in kOhm, C1 in uF)
COMPONENTI = {"Ripple (C1 + RL, 50 Hz)": dict(
    R1=(68.04, 100, "resistenza", 1e3),
    RL=(5.5278, 10, "resistenza", 1e3),
    C1=(43, 100, "capacita", 1e-6))}

# Incertezza sul tempo per il termine (dV/dt)*sigma_t:
#   "campionamento": sigma_t = dt/sqrt(12)           (consigliato: l'offset temporale e' gia' fittato)
#   "dispensa":      sigma_t = sigma_osc_tempo(s/div) (errore di lettura con cursori, molto piu' grande)
SIGMA_T = "campionamento"

ALPHA = 0.05
F_NOMINALE = 50.0               # Hz, punto di partenza dei fit
FRAZ_PICCO = 0.97               # Von: campioni con Vin >= c + FRAZ_PICCO*A
SMOOTH_S = 0.5e-3               # finestra di smoothing per il ripple [s]
DECIM = 10                      # passo di decimazione per i test "quasi indipendenti"
OUT_TXT = DIR + "risultati_confronto_scope_spice.txt"
OUT_PNG = DIR + "confronto_scope_spice_{}.png"

trapz = getattr(np, "trapezoid", None) or np.trapz


# ==================================================================
# 1. INCERTEZZE (wrapper attorno alle funzioni della dispensa)
# ==================================================================
def sigma_v(v, vdiv):
    """sigma_osc_tensione estesa ad array: una lettura per elemento, stessa scala V/div."""
    v = np.asarray(v, float)
    out = np.vectorize(lambda x: sigma_osc_tensione(x, vdiv), otypes=[float])(v)
    return out if out.ndim else float(out)


def sigma_pp(pp, vdiv):
    """Una grandezza picco-picco e' trattata come UNA lettura (come nel logbook)."""
    return sigma_osc_tensione(pp, vdiv)


def sigma_tempo(d):
    if SIGMA_T == "dispensa":
        return sigma_osc_tempo(d["tdiv"])
    return d["dt"] / np.sqrt(12)


def sigma_rel_ripple(nome):
    """Incertezza relativa sul ripple simulato dovuta a R1, RL, C1 (multimetro).
    Stima del primo ordine: ripple ~ 1/(f * Reff * C1), Reff = R1 || RL."""
    c = COMPONENTI.get(nome)
    if not c:
        return None, {}
    x = {k: v[0] for k, v in c.items()}
    s = {k: sigma_metrix(*v) for k, v in c.items()}      # nelle unita' di input (kOhm, uF)
    R1, RL = x["R1"], x["RL"]
    Reff = R1 * RL / (R1 + RL)
    sReff = np.hypot(s["R1"] * (RL / (R1 + RL))**2, s["RL"] * (R1 / (R1 + RL))**2)
    rel = np.hypot(s["C1"] / x["C1"], sReff / Reff)
    return rel, dict(x=x, s=s, Reff=Reff, sReff=sReff)


# ==================================================================
# 2. LETTURA DATI
# ==================================================================
def leggi_scope(path):
    """File Tektronix: metadati in col. 0-1, dati (tempo, V) in col. 3-4."""
    meta, t, v = {}, [], []
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        for r in csv.reader(fh):
            if len(r) >= 2 and r[0].strip():
                meta[r[0].strip()] = r[1].strip()
            if len(r) >= 5:
                try:
                    t.append(float(r[3]))
                    v.append(float(r[4]))
                except ValueError:
                    pass
    return np.array(t), np.array(v), float(meta["Vertical Scale"]), meta


def leggi_coppia(p1, p2):
    t1, v1, d1, m1 = leggi_scope(p1)
    t2, v2, d2, _ = leggi_scope(p2)
    if len(t1) != len(t2) or not np.allclose(t1, t2):
        v2 = np.interp(t1, t2, v2)          # asse tempi diverso: riporto CH2 su CH1
    return dict(t=t1, vin=v1, vout=v2, vdiv_in=d1, vdiv_out=d2,
                dt=float(m1.get("Sample Interval", np.median(np.diff(t1)))),
                tdiv=float(m1.get("Horizontal Scale", 5e-3)))


def fit_seno(t, v, f0, rel=0.05):
    """v = A sin(2 pi f t + phi) + c; f ottimizzata, il resto e' lineare."""
    def lsq(f):
        w = 2 * np.pi * f
        M = np.column_stack([np.sin(w * t), np.cos(w * t), np.ones_like(t)])
        c = np.linalg.lstsq(M, v, rcond=None)[0]
        return c, np.sum((v - M @ c)**2)
    r = minimize_scalar(lambda f: lsq(f)[1], bounds=(f0 * (1 - rel), f0 * (1 + rel)),
                        method="bounded", options={"xatol": 1e-7})
    (a, b, c0), _ = lsq(r.x)
    return dict(f=r.x, A=np.hypot(a, b), phi=np.arctan2(b, a), c=c0)


class Sim:
    """Export LTspice (time, V(in), V(out)): usa l'ultimo periodo, che si assume a regime."""

    def __init__(self, path, f0):
        df = pd.read_csv(path, sep=r"\s+").dropna(axis=1, how="all")
        self.t = df.iloc[:, 0].to_numpy(float)
        cols = df.iloc[:, 1:3].to_numpy(float)
        i_in = int(np.argmin(cols.min(axis=0)))      # Vin e' la colonna che va sotto zero
        self.vin, self.vout = cols[:, i_in], cols[:, 1 - i_in]
        self.nomi = (df.columns[1 + i_in], df.columns[2 - i_in])

        t_end, T0 = self.t[-1], 1 / f0
        n = int(min(3, t_end // T0))
        if n < 1:
            raise ValueError("simulazione piu' corta di un periodo")
        m = self.t >= t_end - n * T0
        self.fit = fit_seno(self.t[m], self.vin[m], f0)
        self.T = 1 / self.fit["f"]
        self.base = t_end - self.T                   # finestra di riferimento: ultimo periodo

        u = np.linspace(self.base, t_end, 4001)
        vo = np.interp(u, self.t, self.vout)
        self.vout_media = trapz(vo, u) / self.T
        self.vout_pp = vo.max() - vo.min()
        self.dt_max = np.max(np.diff(self.t[m]))
        if t_end >= 2 * self.T:                      # controllo del regime
            u2 = np.linspace(self.base - self.T, self.base, 4001)
            m2 = trapz(np.interp(u2, self.t, self.vout), u2) / self.T
            self.deriva_dc = self.vout_media - m2
        else:
            self.deriva_dc = np.nan

    def su_scope(self, t_sc, tau):
        ts = self.base + np.mod(t_sc + tau - self.base, self.T)
        return np.interp(ts, self.t, self.vin), np.interp(ts, self.t, self.vout)


# ==================================================================
# 3. UTILITA' STATISTICHE
# ==================================================================
def compat(a, sa, b, sb):
    t = abs(a - b) / np.hypot(sa, sb)
    return t, 2 * norm.sf(t)


def esito(p):
    return "compatibili" if p > ALPHA else "NON compatibili"


def test_runs(res):
    """Test dei segni (Wald-Wolfowitz): residui casuali <-> molti cambi di segno."""
    s = np.sign(res)
    s = s[s != 0]
    n1, n2 = np.sum(s > 0), np.sum(s < 0)
    if n1 == 0 or n2 == 0:
        return np.nan, 0.0
    R = 1 + np.sum(s[1:] != s[:-1])
    n = n1 + n2
    mu = 2 * n1 * n2 / n + 1
    var = 2 * n1 * n2 * (2 * n1 * n2 - n) / (n**2 * (n - 1))
    z = (R - mu) / np.sqrt(var)
    return z, 2 * norm.sf(abs(z))


def bonta(pull, nfit):
    out = {}
    for k in (1, DECIM):
        p = pull[::k]
        c2, nd = float(np.sum(p**2)), len(p) - nfit
        out[k] = dict(n=len(p), chi2=c2, ndof=nd, chi2r=c2 / nd, p=chi2.sf(c2, nd))
    pd_ = pull[::DECIM]
    out["media"] = float(np.mean(pull))
    out["t_media"] = ttest_1samp(pd_, 0.0)
    out["ks"] = kstest(pd_, "norm")
    out["runs"] = test_runs(pd_ * 1.0)
    return out


# ==================================================================
# 4. CALCOLO
# ==================================================================
def confronta(nome, cfg):
    d = leggi_coppia(cfg["ch1"], cfg["ch2"])
    t, vin, vout = d["t"], d["vin"], d["vout"]
    fs = fit_seno(t, vin, F_NOMINALE)
    sim = Sim(cfg["sim"], fs["f"])
    sig_t = sigma_tempo(d)

    # zero dei segnali: DC -> assoluto; AC -> togliere la media su periodi interi
    if cfg["modo"] == "ac":
        n_int = max(1, int((t[-1] - t[0]) // sim.T))
        sel = t < t[0] + n_int * sim.T
        vout_c = vout - vout[sel].mean()
        sim_dc = sim.vout_media
    else:
        vout_c, sim_dc = vout, 0.0

    # incertezze di lettura (non dipendono da tau): una per campione
    sv_o = sigma_v(vout_c, d["vdiv_out"])
    sv_i = sigma_v(vin, d["vdiv_in"])

    def serie(tau):
        si, so = sim.su_scope(t, tau)
        so = so - sim_dc
        sg_o = np.sqrt(sv_o**2 + (np.gradient(so, t) * sig_t)**2)
        sg_i = np.sqrt(sv_i**2 + (np.gradient(si, t) * sig_t)**2)
        return si, so, sg_i, sg_o

    def chi_tau(tau):
        _, so, _, sg_o = serie(tau)
        return np.sum(((vout_c - so) / sg_o)**2)

    # allineamento: fase del fondamentale di Vin, poi raffinato col chi2 di Vout
    tau0 = (fs["phi"] - sim.fit["phi"]) / (2 * np.pi * sim.fit["f"])
    r = minimize_scalar(chi_tau, bounds=(tau0 - sim.T / 40, tau0 + sim.T / 40),
                        method="bounded", options={"xatol": 1e-8})
    tau = r.x
    si, so, sg_i, sg_o = serie(tau)

    res_o, res_i = vout_c - so, vin - si
    ris = dict(nome=nome, cfg=cfg, d=d, fs=fs, sim=sim, tau=tau, tau0=tau0, sig_t=sig_t,
               vout_c=vout_c, si=si, so=so, sg_i=sg_i, sg_o=sg_o, res_o=res_o, res_i=res_i,
               b_out=bonta(res_o / sg_o, 1), b_in=bonta(res_i / sg_i, 1), der=[])

    if cfg["tipo"] == "von":      # solo conduzione: in interdizione Vout = 0 e i pull sono banalmente ~0
        ris["cond"] = so > 0.1
        ris["b_cond"] = bonta((res_o / sg_o)[ris["cond"]], 1)

    # ---- grandezze derivate -------------------------------------
    # tuple: (nome, valore scope, sigma scope, valore sim, sigma sim, chiave)
    der = ris["der"]
    vo_sim_abs = so + sim_dc                                # Vout simulata sulla griglia dello scope
    if cfg["tipo"] == "von":
        m = vin >= fs["c"] + FRAZ_PICCO * fs["A"]
        vd_sc, vd_si = vin[m] - vout[m], si[m] - vo_sim_abs[m]
        # Von = Vin - Vout: due letture su due canali -> sigma in quadratura
        s_von = np.hypot(sigma_v(vin[m].mean(), d["vdiv_in"]), sigma_v(vout[m].mean(), d["vdiv_out"]))
        ris["von_std"] = float(np.std(vd_sc, ddof=1)) if m.sum() > 1 else np.nan
        ris["mask_picco"] = m
        pp_sc, pp_si = np.ptp(vout), np.ptp(vo_sim_abs)
        der += [("Von = Vin - Vout al picco", np.median(vd_sc), s_von, np.median(vd_si), 0.0, "Von"),
                ("Vout al picco", vout[m].mean(), sigma_v(vout[m].mean(), d["vdiv_out"]),
                 vo_sim_abs[m].mean(), 0.0, None),
                ("Vout_pp", pp_sc, sigma_pp(pp_sc, d["vdiv_out"]), pp_si, 0.0, "Vout_pp"),
                ("Ampiezza Vin (fit seno)", fs["A"], sigma_v(fs["A"], d["vdiv_in"]),
                 sim.fit["A"], 0.0, None)]
        ris["val"] = {"Von": (np.median(vd_si), 0.0), "Vout_pp": (pp_si, 0.0)}
    else:
        w = int(round(SMOOTH_S / d["dt"])) | 1
        lisc = savgol_filter(vout_c, max(w, 5), 2)
        pp_raw, pp_lis, pp_sim_g = np.ptp(vout_c), np.ptp(lisc), np.ptp(so)
        rel, comp = sigma_rel_ripple(nome)
        s_sim = pp_sim_g * rel if rel is not None else 0.0
        ris["comp"], ris["rel_sim"], ris["s_sim"] = comp, rel, s_sim
        der += [("Ripple pp (grezzo, scope)", pp_raw, sigma_pp(pp_raw, d["vdiv_out"]), pp_sim_g, s_sim, "Ripple_pp"),
                ("Ripple pp (smussato, scope)", pp_lis, sigma_pp(pp_lis, d["vdiv_out"]), pp_sim_g, s_sim, None),
                ("Ripple pp sim (ultimo periodo, risoluzione piena)", pp_raw,
                 sigma_pp(pp_raw, d["vdiv_out"]), sim.vout_pp, s_sim, None),
                ("Ampiezza Vin (fit seno)", fs["A"], sigma_v(fs["A"], d["vdiv_in"]),
                 sim.fit["A"], 0.0, None)]
        ris["lisc"] = lisc
        ris["val"] = {"Ripple_pp": (pp_sim_g, s_sim)}

    # ---- valori del logbook: una lettura sullo scope -> sigma_osc_tensione --------
    ris["log"] = []
    for nm, v, vd, chiave in LOGBOOK.get(nome, []):
        ris["log"].append((nm, v, sigma_osc_tensione(v, vd), *ris["val"][chiave]))
    return ris


# ==================================================================
# 5. REPORT (solo su file)
# ==================================================================
def report(f, ris):
    nome, d, fs, sim = ris["nome"], ris["d"], ris["fs"], ris["sim"]
    print(f"\n{'=' * 70}\n{nome}\n{'=' * 70}", file=f)
    print(f"Scope: N = {len(d['t'])}, dt = {d['dt']*1e6:.1f} us, V/div CH1 = {d['vdiv_in']:g}, "
          f"CH2 = {d['vdiv_out']:g}, s/div = {d['tdiv']:g}; modo = {ris['cfg']['modo']}", file=f)
    print(f"Fit sinusoide su Vin scope: f = {fs['f']:.4f} Hz, A = {fs['A']:.4f} V, offset = {fs['c']:+.4f} V", file=f)
    print(f"Fit sinusoide su Vin sim  : f = {sim.fit['f']:.4f} Hz, A = {sim.fit['A']:.4f} V "
          f"(colonne sim: Vin = {sim.nomi[0]}, Vout = {sim.nomi[1]})", file=f)
    print(f"Sfasamento temporale scope->sim: tau = {ris['tau']*1e3:.4f} ms "
          f"(stima iniziale dalla fase: {ris['tau0']*1e3:.4f} ms; 1 parametro libero nei chi2)", file=f)
    if np.isfinite(sim.deriva_dc):
        print(f"Controllo regime sim: variazione della media di Vout tra ultimi due periodi = "
              f"{sim.deriva_dc*1e3:+.3f} mV", file=f)
    if sim.dt_max > sim.T / 200:
        print(f"ATTENZIONE: passo massimo della sim = {sim.dt_max*1e6:.0f} us, grosso per interpolare "
              f"linearmente (T/200 = {sim.T/200*1e6:.0f} us): impostare Maximum Timestep in .tran", file=f)

    print("\n--- Incertezze usate (funzioni di incertezze_sperimentali.py) ---", file=f)
    for lab, vd, A in (("CH1 (Vin) ", d["vdiv_in"], fs["A"]), ("CH2 (Vout)", d["vdiv_out"], np.ptp(ris["vout_c"]) / 2)):
        print(f"sigma_osc_tensione {lab}: a 0 V = {sigma_osc_tensione(0, vd)*1e3:.2f} mV "
              f"(solo lettura, 0.04*{vd:g} V/div); a {A:.3g} V = {sigma_osc_tensione(A, vd)*1e3:.2f} mV", file=f)
    modo_t = "sigma_osc_tempo(s/div) = 0.04 s/div" if SIGMA_T == "dispensa" else "dt/sqrt(12) (quantizzazione del campionamento)"
    print(f"sigma_t = {ris['sig_t']*1e6:.2f} us  [{modo_t}]", file=f)
    if "comp" in ris and ris["comp"]:
        c = ris["comp"]
        print("Componenti (sigma_metrix): " + "; ".join(
            f"{k} = {c['x'][k]:g} ± {c['s'][k]:.3g}" for k in c["x"]) +
            f" (kOhm, kOhm, uF); Reff = {c['Reff']:.4g} ± {c['sReff']:.2g} kOhm", file=f)
        print(f"  incertezza relativa sul ripple simulato (ripple ~ 1/(f Reff C1), 1o ordine): "
              f"{ris['rel_sim']*100:.2f} %", file=f)

    print("\n--- Bonta' del confronto punto a punto (nessun parametro del modello libero tranne tau) ---", file=f)
    blocchi = [("Vout", ris["b_out"]), ("Vin ", ris["b_in"])]
    if "b_cond" in ris:
        blocchi.insert(1, ("Vout (solo conduzione, Vout_sim > 0.1 V)", ris["b_cond"]))
    for lab, b in blocchi:
        for k in (1, DECIM):
            x = b[k]
            tag = "tutti i punti" if k == 1 else f"1 punto ogni {k}"
            print(f"{lab} [{tag}, N={x['n']}]: chi2/ndof = {x['chi2']:.1f}/{x['ndof']} = {x['chi2r']:.2f}, "
                  f"p = {x['p']:.3g}", file=f)
        t_m, ks, rn = b["t_media"], b["ks"], b["runs"]
        print(f"      pull medio = {b['media']:+.2f} (t-test su media, decimato: p = {t_m.pvalue:.3g}); "
              f"KS pull vs N(0,1): p = {ks.pvalue:.3g}; test dei segni: z = {rn[0]:.1f}, p = {rn[1]:.3g}", file=f)
    print("  Nota: i campioni (sovracampionati e quantizzati) non sono indipendenti, quindi i p-value dei chi2 "
          "con tutti i punti sono solo indicativi; la versione decimata e' piu' affidabile.", file=f)

    print("\n--- Grandezze derivate: scope vs LTspice ---", file=f)
    for nm, a, sa, b, sb, _ in ris["der"]:
        t, p = compat(a, sa, b, sb)
        extra = f" ± {sb:.2g}" if sb else ""
        print(f"{nm}: scope = {a:.4g} ± {sa:.2g} V, sim = {b:.4g}{extra} V -> t = {t:.2f}, p = {p:.3f} ({esito(p)})", file=f)
    if "von_std" in ris:
        print(f"  (dispersione dei campioni attorno al picco: std = {ris['von_std']*1e3:.1f} mV)", file=f)

    if ris["log"]:
        print("\n--- Valori del logbook vs LTspice ---", file=f)
        for nm, v, s, vs, ss in ris["log"]:
            t, p = compat(v, s, vs, ss)
            print(f"{nm}: {v:.4g} ± {s:.2g} V, sim = {vs:.4g} V -> t = {t:.2f}, p = {p:.3f} ({esito(p)})", file=f)
    dc = DC_MULTIMETRO.get(nome)
    if dc:
        v, fs_dc = dc
        s = sigma_metrix(v, fs_dc, "tensione")
        t, p = compat(v, s, sim.vout_media, 0.0)
        print(f"\nDC multimetro (logbook) = {v:.3f} ± {s:.2g} V, DC simulata (media ultimo periodo) = "
              f"{sim.vout_media:.3f} V -> t = {t:.2f}, p = {p:.3g} ({esito(p)})", file=f)
        print("  (sigma della sim non inclusa: dipende da parametri del diodo e da Rgen non propagati)", file=f)


# ==================================================================
# 6. GRAFICI
# ==================================================================
def grafici(ris):
    nome, d, cfg = ris["nome"], ris["d"], ris["cfg"]
    t_ms = d["t"] * 1e3
    fig, ax = plt.subplots(2, 2, figsize=(13, 7), gridspec_kw={"height_ratios": [3, 1.5]})

    ax[0, 0].plot(t_ms, d["vin"], ".", ms=2, alpha=.6, label="scope CH1")
    ax[0, 0].plot(t_ms, ris["si"], "-", lw=1.2, label="LTspice")
    ax[0, 0].set_ylabel("Vin [V]")
    etich = "Vout [V]" if cfg["modo"] == "dc" else "Vout - media [V]"
    ax[0, 1].plot(t_ms, ris["vout_c"], ".", ms=2, alpha=.5, label="scope CH2")
    if "lisc" in ris:
        ax[0, 1].plot(t_ms, ris["lisc"], "-", lw=1, color="k", label="scope smussato")
    ax[0, 1].plot(t_ms, ris["so"], "-", lw=1.4, label="LTspice")
    ax[0, 1].set_ylabel(etich)
    for a in ax[0]:
        a.legend(fontsize=8)
        a.grid(alpha=.3)
    ax[0, 0].set_title(nome + " - ingresso")
    ax[0, 1].set_title("uscita")

    for j, (res, sg, lab) in enumerate(((ris["res_i"], ris["sg_i"], "Vin"),
                                        (ris["res_o"], ris["sg_o"], "Vout"))):
        ax[1, j].fill_between(t_ms, -sg, sg, color="gray", alpha=.25, label=r"$\pm\sigma$")
        ax[1, j].plot(t_ms, res, ".", ms=2)
        ax[1, j].axhline(0, color="k", lw=.8)
        ax[1, j].set_xlabel("t [ms]")
        ax[1, j].set_ylabel(f"{lab}: dati - sim [V]")
        ax[1, j].legend(fontsize=8)
        ax[1, j].grid(alpha=.3)

    fig.tight_layout()
    chiave = "Von" if cfg["tipo"] == "von" else "ripple"
    fig.savefig(OUT_PNG.format(chiave), dpi=200)
    plt.show()


# ==================================================================
# 7. MAIN
# ==================================================================
def main():
    tutti = []
    for nome, cfg in DATASETS.items():
        mancanti = [p for p in (cfg["ch1"], cfg["ch2"], cfg["sim"]) if not os.path.exists(p)]
        if mancanti:
            print(f"[{nome}] saltato, file mancanti: {mancanti}")
            continue
        tutti.append(confronta(nome, cfg))
    with open(OUT_TXT, "w", encoding="utf-8") as f:
        for ris in tutti:
            report(f, ris)
    print(f"Report scritto su: {OUT_TXT}")
    for ris in tutti:
        grafici(ris)


if __name__ == "__main__":
    main()