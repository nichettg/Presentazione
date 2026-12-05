# Analisi della curva I-V del diodo 1N4148

Script: `analisi_diodo_IV.py` (usa `incertezze_sperimentali.py`)
Esperienza: Quinta giornata, punto 1 della scheda (curva I-V e parametri caratteristici $I_S$ e $n$ del diodo).

---

## 1. Cosa fa lo script, in una riga

Legge le coppie $(V_D, I_D)$ misurate con i multimetri, assegna a ogni punto un'incertezza strumentale, e ricava $n$ e $I_S$ con **due modelli** (Shockley semplice, e Shockley con resistenza serie $R_s$). Poi:

1. confronta i due modelli (bontà dei fit, $\Delta\chi^2$);
2. confronta $n$ e $I_S$ con valori di riferimento (1, 2, modello standard LTspice);
3. confronta i dati con la simulazione LTspice;
4. ripete tutto sui dati **grezzi** e sui dati **corretti** per la corrente assorbita dal voltmetro.

Produce un file `.txt` (tutti i numeri) e due grafici `.png`.

---

## 2. Teoria di riferimento

### Equazione del diodo

Per una giunzione p-n in polarizzazione diretta (equazione di Shockley):

$$I_D = I_S\left(e^{\,V_D/(n V_T)} - 1\right), \qquad V_T = \frac{k_B T}{q}$$

- $I_S$: corrente di saturazione inversa (dipende fortemente da $T$ e dal materiale).
- $n$: fattore di idealità, tra 1 (corrente di diffusione pura) e 2 (corrente di ricombinazione nella zona di svuotamento). Nei diodi reali è un valore **effettivo**, perché ricombinazione e diffusione pesano in modo diverso a seconda della corrente.
- $V_T = k_BT/q \approx 25.25$ mV a $T = 293$ K.

Per $V_D \gg V_T$ (qui $V_D \sim 0.4$–$0.7$ V, quindi $e^{V_D/V_T}\gg 1$) il "$-1$" è trascurabile:

$$\ln\frac{I_D}{I_0} = \frac{1}{n V_T}\,V_D + \ln\frac{I_S}{I_0}$$

($I_0 = 1\ \mu$A è solo un'unità di riferimento, per avere un logaritmo di un numero adimensionale). Quindi in scala semilogaritmica la curva è una **retta** con

$$m = \frac{1}{n V_T}, \qquad q = \ln\frac{I_S}{I_0}$$

Regola pratica per controllare i dati: la corrente aumenta di una decade ogni $n V_T\ln 10 \approx 58\,n$ mV. Con $n\approx 1.75$ sono circa 100 mV per decade, e quindi tra 1 µA e 10 mA (4 decadi) ci si aspetta una variazione di $V_D$ dell'ordine di 400 mV.

### Resistenza serie

Un diodo reale ha una resistenza serie $R_s$ (contatti, semiconduttore neutro). La tensione misurata ai morsetti è $V = V_{giunzione} + R_s I$, quindi

$$V = n V_T \ln\frac{I}{I_S} + R_s I$$

Alle correnti alte (qualche mA) il termine $R_s I$ non è più trascurabile e la curva si "piega" rispetto alla retta in scala semilogaritmica.

### Effetto degli strumenti (voltmetro in parallelo)

Il voltmetro non ha resistenza infinita. Se è collegato direttamente ai capi del diodo, l'amperometro (in serie) misura

$$I_{misurata} = I_D + \frac{V_D}{R_{volt}}$$

Per l'Agilent U1232A sui range 600 mV e 6 V, $R_{volt} \approx 11.18\ \mathrm{M\Omega}$. A $V_D = 0.5$ V il termine vale circa $0.045\ \mu$A: sul punto a 1 µA è un effetto del ~4–5%, non trascurabile rispetto alle incertezze.

---

## 3. Dati in ingresso

File `Diodo IV/Data/IV.tsv` (tab, virgola decimale) con colonne:

| colonna | significato |
|---|---|
| `VD (mV)` | tensione ai capi del diodo (Agilent U1232A) |
| `fondo scala (mV)` | range usato sul voltmetro |
| `ID (uA)` | corrente (Metrix MTX 3292) |
| `fondo scala (uA)` | range usato sull'amperometro |

I fondi scala servono perché le incertezze dei multimetri dipendono dal range. Il file di simulazione `Sim/sim_IV.txt` è un export di LTspice (vedi sezione 8).

---

## 4. Incertezze

### 4.1 Multimetri — `sigma_agilent`, `sigma_metrix`

Dal manuale, errore massimo = "% della lettura + $n$ digit" (con $D$ risoluzione del range):

$$e_{max} = \sqrt{\left(\frac{p}{100}L\right)^2 + (nD)^2}, \qquad \sigma = \frac{e_{max}}{\sqrt{3}}$$

La somma è in quadratura (contributi indipendenti) e la divisione per $\sqrt{3}$ assume distribuzione uniforme nell'intervallo $[-e_{max},+e_{max}]$.

Ordine di grandezza: a $V_D = 500$ mV sul range 600 mV, $p = 0.5\%$ dà 2.5 mV e 2 digit ($D = 0.1$ mV) dà 0.2 mV, quindi $\sigma_V \approx 1.5$ mV. Per le correnti basse il termine "digit" può diventare dominante, per questo il `.txt` stampa anche $\sigma_I/I$ in percentuale.

### 4.2 Trasformazione al logaritmo

Il fit A lavora su $y = \ln(I/I_0)$. Per propagazione:

$$\sigma_y = \frac{\sigma_I}{I}$$

mentre $\sigma_x = \sigma_{V}$ resta quella del voltmetro.

### 4.3 Temperatura

$T = 293 \pm 3$ K (nel codice: valore **assunto**, con la scritta "DA SOSTITUIRE se misurata"). Da qui $V_T = 25.25 \pm 0.26$ mV (1% circa), e la sua incertezza entra in $n$.

### 4.4 Correzione per il voltmetro

Se `correggi_voltmetro=True`:

$$I = I_{misurata} - \frac{V}{R_{volt}}, \qquad \sigma_c = c\,\frac{\sigma_{R}}{R_{volt}}, \qquad \sigma_I^{new} = \sqrt{\sigma_I^2 + \sigma_c^2}$$

con $c = V/R_{volt}$ e $\sigma_R/R = 10\%$ (assunto dal codice, non da manuale). Attenzione alle unità: mV/MΩ = $10^{-3}$ µA, ed è il fattore `1e-3` nel codice.

Nota: questa correzione è valida solo se nel circuito il voltmetro sta **direttamente ai capi del diodo** e l'amperometro sta fuori da quel nodo. Controllate nel logbook dove avevate collegato gli strumenti.

---

## 5. Fit

Entrambi i fit sono ODR (Orthogonal Distance Regression), che tiene conto delle incertezze su entrambe le variabili.

**Perché ODR?** Qui è particolarmente importante. Con $m = 1/(nV_T)\approx 0.023\ \mathrm{mV}^{-1}$ e $\sigma_V\sim 1.5$ mV, il contributo $m\,\sigma_V$ all'incertezza efficace è dell'ordine del 3%, spesso più grande di $\sigma_I/I$. Ignorare $\sigma_x$ sottostimerebbe le incertezze e falserebbe il $\chi^2$.

### Modello A — Shockley semplice (`fit_exp`)

$$y = mx + q, \quad x = V_D,\ y = \ln(I/I_0), \quad \mathrm{ndof} = N-2$$

Parametri derivati:

$$n = \frac{1}{m V_T}, \qquad \frac{\sigma_n}{n} = \sqrt{\left(\frac{\sigma_m}{m}\right)^2 + \left(\frac{\sigma_{V_T}}{V_T}\right)^2}, \qquad I_S = I_0\,e^{q}, \qquad \sigma_{I_S} = I_S\,\sigma_q$$

### Modello B — Shockley con $R_s$ (`fit_rs`)

$$V = a\ln\frac{I}{I_0} + b + R_s I, \qquad a = nV_T,\quad b = -a\ln\frac{I_S}{I_0}, \qquad \mathrm{ndof} = N-3$$

Qui i ruoli sono scambiati: $x = I$, $y = V$, perché $R_s I$ è lineare in $I$ ed esplicito. Poi:

$$n = \frac{a}{V_T}, \qquad \ln\frac{I_S}{I_0} = -\frac{b}{a}$$

L'incertezza su $I_S$ usa la **matrice di covarianza completa** (propagazione con gradiente $\nabla g = (b/a^2,\,-1/a,\,0)$, $\sigma_g^2 = \nabla g^T\,\mathrm{Cov}\,\nabla g$), perché $a$ e $b$ sono fortemente correlati. $R_s$ è in mV/µA = kΩ e il codice lo converte in Ω.

La varianza efficace è $\sigma_{eff}^2 = \sigma_V^2 + \left(\frac{a}{I}+R_s\right)^2\sigma_I^2$, dove $\frac{dV}{dI} = \frac{a}{I} + R_s$ è la pendenza del modello.

### Bontà e scalatura delle incertezze

Per entrambi:

$$\chi^2 = \sum_i \text{pull}_i^2\ \ (\text{ODR: }\texttt{sum\_square}), \qquad p = P(\chi^2_{\mathrm{ndof}} \ge \chi^2_{oss})$$

Se $\chi^2_{rid} > 1$ la covarianza viene moltiplicata per $\chi^2_{rid}$ (cioè le $\sigma$ dei parametri per $\sqrt{\chi^2_{rid}}$); se $\le 1$ non si scala (scelta conservativa). Il fattore di scala è stampato nel `.txt` ("errori scalati xN").

**Convenzione dei pull:** in entrambi i modelli un pull $>0$ significa "corrente dei dati sopra il modello" (per B il segno è invertito apposta).

### Confronto A vs B

$$\Delta\chi^2 = \chi^2_A - \chi^2_B, \qquad p = P(\chi^2_1 \ge \Delta\chi^2)$$

$B$ ha un parametro in più ($R_s$); un $p$ piccolo dice che aggiungere $R_s$ migliora **significativamente** il fit. Va letto come indicazione, non come test rigoroso (i due fit hanno parametrizzazione e pesi diversi, vedi limiti).

---

## 6. Test di compatibilità

$$t = \frac{|a-b|}{\sqrt{\sigma_a^2+\sigma_b^2}}, \qquad p = 2[1-\Phi(t)], \qquad \text{compatibili se } p > \alpha = 0.05$$

Per ciascun modello:

- $n$ vs 1 (diodo ideale, solo diffusione);
- $n$ vs 2 (solo ricombinazione);
- $n$ vs 1.752 (modello standard LTspice del 1N4148);
- $\ln I_S$ vs $\ln(2.52\ \mathrm{nA})$ (idem). Si confronta il logaritmo perché $I_S$ può variare di ordini di grandezza e l'errore è relativo;
- $n$ del modello A vs $n$ del modello B.

---

## 7. Dati grezzi e dati corretti

Il `.txt` contiene **due blocchi completi** (tabella dati, fit A, fit B, test, confronto SPICE): uno sui dati grezzi, uno sui dati corretti per la corrente del voltmetro. Il confronto fra i due mostra quanto la non idealità dello strumento sposta $n$ e $I_S$.

Attenzione: **i grafici `.png` sono fatti solo sui dati grezzi** (`if d is d_raw` in `main`).

---

## 8. Confronto con LTspice (`confronto_sim`)

`carica_sim` legge l'export di LTspice usando le colonne di indice **1** (tensione del diodo, V) e **2** (corrente, A), cioè presume tre colonne con la prima probabilmente la tensione spazzolata dalla sorgente. Converte in mV e µA, scarta le correnti non positive e costruisce $\ln(I_{sim}/I_0)$ per interpolazione in funzione di $V$.

Poi, sui punti misurati:

$$\text{res}_i = \ln\frac{I_i}{I_0} - \ln\frac{I^{sim}(V_i)}{I_0}, \qquad \sigma_i^2 = \sigma_{y,i}^2 + \left(\frac{d\ln I^{sim}}{dV}\right)^2\sigma_{x,i}^2$$

(la pendenza della simulazione è una derivata numerica con passo 0.5 mV). Il residuo è $\ln(I_{dati}/I_{sim})$, cioè uno scarto **relativo**.

$\chi^2 = \sum(\text{res}_i/\sigma_i)^2$ con $\mathrm{ndof} = N - \texttt{SIM\_PARAMETRI\_LIBERI}$:

- `0` se la simulazione usa i parametri della libreria (non ricavati dai dati): $\mathrm{ndof} = N$;
- `2` se nella simulazione avete inserito $n$ e $I_S$ ricavati dal fit (due parametri sono stati adattati ai dati).

Controllate che il valore impostato corrisponda a ciò che avete davvero simulato.

---

## 9. Output

| file | contenuto |
|---|---|
| `IV.txt` | per i due set (grezzo/corretto): $V_T$, tabella dati con $\sigma_I/I$, risultati di A e B ($n$, $I_S$, $R_s$, $\chi^2$, pull, test), $\Delta\chi^2$, confronto LTspice |
| `IV.png` | $I_D$ vs $V_D$ in scala semilog, con fit A, fit B, simulazione; sotto i pull di A e B |
| `IV_spice.png` | dati vs LTspice e sotto i residui $\ln(I_{dati}/I_{sim})$ con barre d'errore |

## 10. Come eseguirlo

```bash
pip install numpy pandas matplotlib scipy
python analisi_diodo_IV.py
```

Servono `incertezze_sperimentali.py` nella stessa cartella e `Diodo IV/Data/IV.tsv` (più `Diodo IV/Sim/sim_IV.txt` se `CONFRONTO_SPICE = True`).

---

# Recap per la presentazione

## Struttura suggerita

1. **Teoria**: equazione di Shockley, linearizzazione semilog, significato di $n$, $I_S$ e $R_s$.
2. **Setup di misura**: circuito, dove stanno voltmetro e amperometro, e perché questo conta (corrente nel voltmetro).
3. **Incertezze**: strumenti, formule, $\sigma_I/I$ sul logaritmo, $V_T$.
4. **Fit**: `IV.png` con A e B, pull a confronto.
5. **Tabella risultati**: $n$, $I_S$, $R_s$ con $\chi^2$/ndof e p, per grezzi e corretti.
6. **Confronto con riferimenti e con LTspice**: `IV_spice.png`.
7. **Conclusioni**: quale modello descrive meglio i dati, valore di $n$ e cosa significa fisicamente.

## Tabelle da ricavare dal `.txt`

- **Dati**: $V_D$, $\sigma_V$, $I_D$, $\sigma_I$, $\sigma_I/I$ (%). Solo i primi 8 punti o simili, il resto nel backup.
- **Parametri**: per A e B, $n$, $I_S$ (in nA), $R_s$ (solo B), $\chi^2/\mathrm{ndof}$, $p$.
- **Compatibilità**: $t$ e $p$ per $n$ vs 1, 2, 1.752 e per $\ln I_S$ vs LTspice.
- **Confronto grezzi/corretti**: due colonne affiancate di $n$ e $I_S$.

Arrotondate sempre il valore in base all'incertezza (1–2 cifre significative sull'errore).

## Messaggi chiave da dire

- La retta in scala semilog è il modo standard per linearizzare Shockley, e la pendenza dà $n V_T$.
- Gli errori sulle tensioni pesano più di quelli sulle correnti: da qui l'ODR.
- $V_T$ dipende dalla temperatura, che qui non è stata misurata: l'incertezza di $n$ ha un limite inferiore di circa l'1%.
- Se il modello B ha un $\chi^2$ migliore e un $R_s$ positivo e ragionevole (frazioni di ohm o pochi ohm), l'effetto della resistenza serie è reale alle correnti alte.
- I valori LTspice (1.752, 2.52 nA) sono quelli di una libreria **generica**: il vostro diodo è un singolo esemplare, quindi una non-compatibilità non è un fallimento della misura.

---

# Possibili domande dell'orale

**Perché mettere $\ln I$ in funzione di $V$?**
Perché Shockley diventa una retta, che si fitta in modo semplice e di cui si leggono direttamente pendenza e intercetta, anche con correnti che coprono quattro decadi.

**Perché $\sigma_y = \sigma_I/I$?**
Propagazione sul logaritmo: $\frac{d\ln I}{dI}=\frac{1}{I}$.

**Perché ODR?**
Perché $V_D$ ha un'incertezza che, moltiplicata per la pendenza $1/(nV_T)$, è confrontabile o maggiore di $\sigma_I/I$. Un fit che trattasse $V$ come esatto sottostimerebbe l'errore sui parametri.

**Perché dividete per $\sqrt{3}$ e sommate in quadratura?**
Il costruttore dà un errore massimo: con distribuzione uniforme $\sigma=e_{max}/\sqrt{3}$. Contributi indipendenti (% lettura e digit) si sommano in quadratura.

**Cosa corregge la correzione del voltmetro e quanto pesa?**
La corrente $V/R_{volt}$ che passa nel voltmetro e che l'amperometro conta come corrente del diodo. Pesa a basse correnti (circa 4–5% a 1 µA) e quasi nulla a 10 mA. Va fatta solo se la topologia è quella giusta.

**Da dove viene il 10% su $R_{volt}$?**
È una scelta ragionevole ma **assunta**, non un valore del manuale: il manuale dà $R_{volt}$ nominale.

**Che valori di $n$ vi aspettate?**
Tra 1 e 2. Un valore intermedio significa che diffusione e ricombinazione contribuiscono entrambe. Il modello LTspice del 1N4148 usa 1.752.

**Perché $I_S$ ha un'incertezza così grande?**
Perché si ottiene estrapolando la retta fino a $V=0$, lontano dai dati (0.4–0.7 V), ed è un'esponenziale: piccoli errori su $n$ e sulla pendenza si amplificano. Inoltre $n$ e $I_S$ sono fortemente correlati (nel fit B lo si tiene conto con la covarianza completa).

**A cosa serve il modello con $R_s$?**
A correnti alte la caduta $R_sI$ sposta la curva rispetto alla retta: il fit A lo "assorbe" in un $n$ falsato, mentre B lo separa.

**Come si decide tra A e B?**
Confrontando $\chi^2$, pull e $\Delta\chi^2$ con 1 grado di libertà. Se $R_s$ ha senso fisico (positivo, qualche ohm) e i pull alle correnti alte migliorano, B è preferibile.

**Perché ndof = $N-2$ per A, $N-3$ per B, $N$ o $N-2$ con la simulazione?**
Parametri liberi del fit: 2 e 3. Con la simulazione, nessun parametro se viene dalla libreria, due se usa $n$ e $I_S$ del vostro fit.

**Cosa significa un pull medio diverso da zero?**
Uno scostamento sistematico del modello rispetto ai dati, non una fluttuazione casuale.

**Perché le incertezze dei parametri vengono scalate solo se $\chi^2_{rid}>1$?**
Scelta conservativa: se il fit è "troppo buono" non si restringono le barre; se è "troppo cattivo" le si allarga.

---

# Limiti e punti deboli da conoscere

- **Temperatura non misurata.** $T=293\pm3$ K è un valore assunto nel codice. Cambiare $T$ cambia $n$ (come $1/T$) e, più ancora, $I_S$.
- **$R_{volt}$ e il suo 10%.** Valori assunti, non misurati.
- **Tabella dei range Metrix per la corrente.** Nel file `incertezze_sperimentali.py` c'è la nota che alcune righe della dispensa erano illeggibili e sono state ricostruite: controllatele sul manuale prima di presentare i numeri.
- **Grafici sui dati grezzi.** Il confronto con LTspice, che simula solo la corrente del diodo, avrebbe più senso sui dati corretti: se volete grafici corretti cambiate `d is d_raw` in `d is d_cor` in `main`, oppure mostrate entrambi.
- **$\Delta\chi^2$ approssimato.** I due fit usano variabili e pesi diversi ($\ln I$ vs $V$ per A, $V$ vs $I$ per B), quindi i due $\chi^2$ non sono strettamente confrontabili; si usa come indicazione.
- **$R_s$ non testato contro 0.** Nel codice non c'è un test su $R_s$: se esce negativo o compatibile con 0 il modello B non aggiunge fisica (e l'inversione numerica `_inverti` presuppone una funzione monotona).
- **Errori dei multimetri indipendenti.** Stesso strumento e stesso range implicano una parte sistematica comune, trattata invece come indipendente.
- **Intervallo di validità.** Si trascura il "$-1$" di Shockley (ok per $V\gg V_T$) e non si considera il riscaldamento del diodo.
- **Dettaglio del codice.** Un commento nel file cita ancora `incertezze_strumenti.py`: il modulo realmente importato è `incertezze_sperimentali.py`.