"""
Incertezze degli strumenti di laboratorio (dispensa, cap. 3 e 4).

Funzioni (ognuna restituisce UN numero, nella stessa unita' dell'input):
    sigma_agilent(lettura, fondo_scala, tipo, unita)
    sigma_metrix(lettura, fondo_scala, tipo, unita)
    sigma_osc_tensione(lettura, volt_per_div)
    sigma_osc_tempo(tempo_per_div)

tipo = "tensione", "corrente", "resistenza" oppure "capacita"
unita = quanto vale 1 unita' dei tuoi numeri in unita' SI (solo multimetri)
        mV -> 1e-3,  uA -> 1e-6,  kOhm -> 1e3,  uF -> 1e-6,  V/A/Ohm -> 1

Per una colonna intera usa una list comprehension, ad esempio:
    sI = [sigma_metrix(l, fs, "corrente", 1e-6) for l, fs in zip(I, fsI)]
"""
from math import sqrt, hypot

# ---------------------------------------------------------------
# TABELLE MULTIMETRI
# ogni riga: (fondo scala, risoluzione, % della lettura, n digit)   [unita' SI]
# risoluzione None -> uso fondo_scala/1000 (non e' scritta nella dispensa)
# ---------------------------------------------------------------
AGILENT = {   # U1232A
    "tensione":   [(0.6, 1e-4, 0.5, 2), (6, 1e-3, 0.5, 2), (60, 1e-2, 0.5, 2), (600, 1e-1, 0.5, 2)],
    "corrente":   [(60e-6, 1e-8, 1, 2), (600e-6, 1e-7, 1, 2), (6, 1e-3, 1, 3), (10, 1e-2, 1, 3)],
    "resistenza": [(600, 0.1, 0.9, 3), (6e3, 1, 0.9, 3), (60e3, 10, 0.9, 3),
                   (600e3, 100, 0.9, 3), (6e6, 1e3, 0.9, 3), (60e6, 1e4, 1.5, 3)],
    "capacita":   [(1e-6, None, 1.9, 2), (1e-5, None, 1.9, 2), (1e-4, None, 1.9, 2),
                   (1e-3, None, 1.9, 2), (1e-2, None, 1.9, 2)],
}

METRIX = {    # MTX 3292
    "tensione":   [(0.1, 1e-6, 0.1, 30), (1, 1e-5, 0.05, 8), (10, 1e-4, 0.03, 8),
                   (100, 1e-3, 0.03, 8), (1000, 1e-2, 0.035, 8)],
    "corrente":   [(1e-3, 1e-8, 0.1, 15), (1e-2, 1e-7, 0.1, 15), (1e-1, 1e-6, 0.08, 8),
                   (1, 1e-5, 0.15, 8), (10, 1e-4, 0.5, 15)],
    "resistenza": [(1e3, 1e-2, 0.1, 8), (10e3, 0.1, 0.07, 8), (100e3, 1, 0.07, 8),
                   (1e6, 10, 0.1, 8), (10e6, 100, 1, 80), (100e6, 1e3, 3, 80)],
    "capacita":   [(1e-9, 1e-12, 2.5, 15), (10e-9, 10e-12, 1, 8), (100e-9, 0.1e-9, 1, 8),
                   (1e-6, 1e-9, 1, 10), (10e-6, 0.01e-6, 1, 10), (100e-6, 0.1e-6, 1, 10),
                   (1e-3, 1e-6, 1, 15), (10e-3, 10e-6, 1.5, 15)],
}
# Alcune righe della dispensa erano illeggibili e le ho ricostruite: controllale sul manuale
# (Metrix: tensione 10 V e 100 V; corrente, tutte le accuratezze; resistenza 1 kOhm e 1 MOhm.
#  Agilent: corrente, solo i range 60 uA, 600 uA, 6 A, 10 A).


# ---------------------------------------------------------------
# MULTIMETRI
# ---------------------------------------------------------------
def _multimetro(tabella, lettura, fondo_scala, tipo, unita):
    L = abs(lettura) * unita              # lettura in unita' SI
    fs = fondo_scala * unita              # fondo scala in unita' SI

    for fs_tab, D, perc, n_digit in tabella[tipo]:   # cerco la riga del fondo scala
        if abs(fs_tab - fs) < 1e-6 * fs_tab:
            break
    else:
        raise ValueError(f"fondo scala {fs} (in unita' SI) non trovato per '{tipo}'")

    if D is None:
        D = fs / 1000

    errore_percentuale = perc / 100 * L   # contributo "% della lettura"
    errore_digit = n_digit * D            # contributo "n digit"
    errore_max = hypot(errore_percentuale, errore_digit)   # somma quadratica
    sigma = errore_max / sqrt(3)          # pdf piatta: sigma = errore massimo / radice di 3
    return sigma / unita                  # torno all'unita' dell'input


def sigma_agilent(lettura, fondo_scala, tipo, unita=1):
    return _multimetro(AGILENT, lettura, fondo_scala, tipo, unita)


def sigma_metrix(lettura, fondo_scala, tipo, unita=1):
    return _multimetro(METRIX, lettura, fondo_scala, tipo, unita)


# ---------------------------------------------------------------
# OSCILLOSCOPIO  (pdf triangolare, come da dispensa)
# ---------------------------------------------------------------
def sigma_osc_tensione(lettura, volt_per_div):
    """lettura e volt_per_div nella stessa unita' (es. entrambi in V o entrambi in mV)."""
    sigma_lettura = 1/10 * 1/sqrt(3) * volt_per_div       # 1/10 di divisione (cursori + rumore)
    sigma_guadagno = 0.03 * 1/sqrt(3) * abs(lettura)     # 3% della lettura
    return hypot(sigma_lettura, sigma_guadagno)


def sigma_osc_tempo(tempo_per_div):
    """Solo l'errore di lettura: il guadagno orizzontale e' trascurabile (0.01%)."""
    return 0.04 * tempo_per_div


if __name__ == "__main__":
    # esempi della dispensa (4.1): 150 mV a 500 mV/div  e  140 mV a 20 mV/div
    print(sigma_osc_tensione(150, 500))      # ~20 mV
    print(sigma_osc_tensione(140, 20))       # ~1.9 mV
    print(sigma_osc_tempo(50e-6))            # 2 us
    # multimetri
    print(sigma_agilent(585.0, 600, "tensione", 1e-3))     # mV
    print(sigma_metrix(525.93, 1000, "corrente", 1e-6))    # uA
