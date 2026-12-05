# Analisi dell'amplificatore delle differenze

Script: `analisi_amplificatore_differenze.py` (usa `incertezze_sperimentali.py`)
Esperienza: Giornata 2, punto 4 della scheda (amplificatore delle differenze, $A_1$, $A_2$, $A_D$, $A_C$, CMRR).

---

## 1. Cosa fa lo script, in una riga

Legge le misure fatte all'oscilloscopio, assegna a ogni punto un'incertezza strumentale, fa tre fit lineari (ODR) delle curve Vin–Vout, e poi:

1. verifica la bontà dei fit ($\chi^2$, p-value, residui normalizzati);
2. confronta i guadagni misurati con quelli attesi dai valori delle resistenze;
3. ricava $A_D$, $A_C$ e CMRR con le loro incertezze;
4. confronta i dati con la simulazione LTspice.

Produce un file `.txt` (tutti i numeri) e due grafici `.png`.

---

## 2. Teoria di riferimento

### Il circuito

Lo stadio è un amplificatore operazionale con $R_1$, $R_f$ sul ramo invertente (ingresso $V_1$) e il partitore $R_3$, $R_4$ sul ramo non invertente (ingresso $V_2$). Per sovrapposizione:

$$V_{out} = A_1 V_1 + A_2 V_2$$

$$A_1 = -\frac{R_f}{R_1}, \qquad A_2 = \frac{R_4}{R_3+R_4}\left(1+\frac{R_f}{R_1}\right)$$

Riscrivendo in modo differenziale/di modo comune:

$$V_{out} = A_D (V_2 - V_1) + A_C\,\frac{V_1+V_2}{2}$$

$$A_D = \frac{A_2 - A_1}{2} = \frac{|A_1|+|A_2|}{2}, \qquad A_C = A_1 + A_2$$

$$\mathrm{CMRR} = \left|\frac{A_D}{A_C}\right| \quad\Rightarrow\quad \mathrm{CMRR_{dB}} = 20\log_{10}\left|\frac{A_D}{A_C}\right|$$

Se $R_4/R_3 = R_f/R_1$ allora $A_2 = |A_1|$ e $A_C = 0$: il circuito è perfettamente bilanciato. Nella realtà il bilanciamento è limitato dalla tolleranza delle resistenze (e, in seconda battuta, dal CMRR dell'operazionale).

### Nel nostro caso

Valori misurati col Metrix MTX 3292 (dal file): $R_1 = R_3 = 6.8\ \mathrm{k\Omega}$, $R_f = 26.8\ \mathrm{k\Omega}$, $R_4 = 26.7\ \mathrm{k\Omega}$. Dai valori nominali:

- $|A_1| = R_f/R_1 \approx 3.941$
- $A_2 \approx 3.938$
- $A_D \approx 3.94$ (incertezza dell'ordine di $2\cdot10^{-3}$, cioè ~0.05%)

I rapporti $R_f/R_1 = 3.941$ e $R_4/R_3 = 3.927$ differiscono di circa lo 0.4%, quindi dalle sole resistenze ci si aspetta $A_C \approx A_1 + A_2 \approx -3\cdot 10^{-3}$, cioè un CMRR "da resistenze" di circa $1.3\cdot10^3$ (≈ 62 dB). Questo è un buon ordine di grandezza da confrontare con ciò che esce dal fit di `comune.tsv`.

---

## 3. Dati in ingresso

Tre file `.tsv` (separatore tab, virgola decimale) in `Amplificatore Differenze/Data/`:

| file | misura | cosa si mette in ingresso |
|---|---|---|
| `invertente.tsv` | $A_1$ | segnale su $V_1$, $V_2$ a massa |
| `non_invertente.tsv` | $A_2$ | segnale su $V_2$, $V_1$ a massa |
| `comune.tsv` | $A_C$ | stesso segnale su $V_1$ e $V_2$ |

Colonne: `Vin[V]`, `Vin/div`, `Vout[V]`, `Vout/div`, `LTspice[V]`.

- `Vin` e `Vout` sono le ampiezze picco-picco lette all'oscilloscopio.
- `Vin/div`, `Vout/div` sono le scale verticali usate: servono per l'incertezza.
- `LTspice[V]` è il $V_{out}$ simulato in corrispondenza di quel $V_{in}$.
- Vengono scartati i punti con $|V_{out}| > 15$ V (`VOUT_MAX`), come filtro di sicurezza contro i punti saturati.

---

## 4. Incertezze

### 4.1 Idea generale

Ogni strumento ha un errore massimo $a$ (da manuale). Per passare a una deviazione standard serve fare un'ipotesi sulla distribuzione di probabilità dell'errore entro $[-a, +a]$:

- distribuzione **uniforme** (ogni valore ugualmente probabile): $\sigma = a/\sqrt{3}$
- distribuzione **triangolare** (valori centrali più probabili): $\sigma = a/\sqrt{6}$

Contributi indipendenti si sommano **in quadratura**.

### 4.2 Resistenze (multimetro Metrix MTX 3292) — `sigma_metrix`

L'accuratezza dichiarata è "% della lettura + $n$ digit", con $D$ risoluzione del fondo scala. Lo script usa:

$$e_{max} = \sqrt{\left(\frac{p}{100}\,L\right)^2 + (n\,D)^2}, \qquad \sigma = \frac{e_{max}}{\sqrt{3}}$$

dove $L$ è la lettura. Per questo serve passare anche il **fondo scala** usato (annotato nel logbook): $D$ e $p$ dipendono dal range.

Esempio, $R_1 = 6.8\ \mathrm{k\Omega}$ sul range 10 kΩ ($p = 0.07$, $n = 8$, $D = 0.1\ \Omega$):
$e_{max} = \sqrt{4.76^2 + 0.8^2} \approx 4.83\ \Omega$, quindi $\sigma \approx 2.8\ \Omega$ (circa $4\cdot10^{-4}$ in relativo).

### 4.3 Tensioni (oscilloscopio) — `sigma_osc_tensione`

Due contributi in quadratura:

$$\sigma_V = \sqrt{\left(0.04\cdot \frac{V}{\mathrm{div}}\right)^2 + \left(0.012\cdot |L|\right)^2}$$

- **Lettura**: ci si fida di circa 1/10 di divisione (cursori + rumore). Con pdf triangolare $0.1/\sqrt{6} \approx 0.04$ div.
- **Guadagno verticale**: accuratezza del 3% sulla lettura. Con pdf triangolare $0.03/\sqrt{6} \approx 0.012$.

Verifica con l'esempio della dispensa: 150 mV a 500 mV/div → $\sigma \approx 20$ mV.

Questa $\sigma$ viene calcolata **sia per Vin sia per Vout** (`sx` e `sy`): le barre di errore sono quindi su entrambi gli assi.

### 4.4 Propagazione — `propaga`

Per grandezze derivate (es. $A_2$ attesa dalle quattro resistenze) si usa la propagazione per incertezze indipendenti:

$$\sigma_f^2 = \sum_i \left(\frac{\partial f}{\partial x_i}\right)^2 \sigma_i^2$$

con derivate calcolate **numericamente** (differenze centrali, passo $10^{-6}$ relativo): evita di derivare a mano formule come $A_2$.

---

## 5. Fit: ODR (`fit_odr`)

Modello: $V_{out} = m\,V_{in} + q$.

**Perché ODR e non i minimi quadrati classici?** Perché anche $V_{in}$ è una misura con incertezza non trascurabile (letta all'oscilloscopio), mentre i minimi quadrati standard assumono l'asse $x$ esatto. L'ODR (Orthogonal Distance Regression) tiene conto di $\sigma_x$ e $\sigma_y$ insieme. Per una retta equivale a usare la **varianza efficace**:

$$\sigma_{eff}^2 = \sigma_y^2 + m^2\sigma_x^2$$

**Bontà del fit.** Si calcolano:

$$\chi^2 = \sum_i \frac{(y_i - m x_i - q)^2}{\sigma_{eff,i}^2}, \qquad \mathrm{ndof} = N-2, \qquad p = P(\chi^2_{\mathrm{ndof}} \ge \chi^2_{oss})$$

e i **pull** $\;(y_i - m x_i - q)/\sigma_{eff,i}$, che sono i residui normalizzati mostrati nel pannello inferiore dei grafici (banda grigia = ±1).

**Incertezza sui parametri.** Dalla matrice di covarianza dell'ODR, con questa regola:

- se $\chi^2_{rid} > 1$ le incertezze vengono moltiplicate per $\sqrt{\chi^2_{rid}}$ (le $\sigma$ dei punti erano probabilmente sottostimate, oppure il modello è imperfetto);
- se $\chi^2_{rid} \le 1$ **non** si scala (scelta conservativa: non si rimpiccioliscono le barre d'errore).

Viene riportato anche il coefficiente di correlazione $\rho$ tra $m$ e $q$.

**Test sull'intercetta**: $q$ viene confrontata con 0 (un amplificatore ideale passa per l'origine; un $q$ significativo indica offset).

---

## 6. Test di compatibilità (`compat`)

Per due valori $a \pm \sigma_a$, $b \pm \sigma_b$:

$$t = \frac{|a-b|}{\sqrt{\sigma_a^2+\sigma_b^2}}, \qquad p = 2\,[1-\Phi(t)]$$

con $\Phi$ la gaussiana standard. "Compatibili" se $p > \alpha = 0.05$ (cioè circa $t < 2$).

Test eseguiti:

- $|A_1|$ misurato vs atteso, $|A_2|$ misurato vs atteso;
- $|A_1|$ vs $|A_2|$ (sono uguali? dovrebbero, se il circuito è bilanciato);
- $A_D$ misurato vs atteso;
- $A_C$ vs 0;
- intercetta vs 0 (per ciascun fit).

---

## 7. Grandezze derivate e CMRR (`grandezze_derivate`)

$$A_D = \frac{|A_1|+|A_2|}{2}, \qquad \sigma_{A_D} = \frac{1}{2}\sqrt{\sigma_{A_1}^2+\sigma_{A_2}^2}$$

(le due misure sono indipendenti, quindi quadratura). $A_C$ è la pendenza del fit di `comune.tsv`.

**CMRR, due casi:**

1. Se $|A_C| > 2\sigma_{A_C}$ (cioè $A_C$ è distinguibile da 0) si misura il CMRR:

$$r = \frac{A_D}{|A_C|},\quad \frac{\sigma_r}{r} = \sqrt{\left(\frac{\sigma_{A_D}}{A_D}\right)^2+\left(\frac{\sigma_{A_C}}{A_C}\right)^2},\quad \mathrm{CMRR_{dB}} = 20\log_{10} r,\quad \sigma_{dB} = \frac{20}{\ln 10}\frac{\sigma_r}{r}$$

2. Altrimenti $A_C$ è compatibile con 0 e il rapporto $A_D/A_C$ non ha senso (si dividerebbe per qualcosa compatibile con zero). Si dà solo un **limite inferiore**, usando il valore massimo plausibile di $|A_C|$ a circa 2σ:

$$\mathrm{CMRR} > \frac{A_D}{|A_C| + 2\sigma_{A_C}}$$

---

## 8. Confronto con LTspice (`confronto_sim`)

Attivo con `CONFRONTO_SPICE = True`. La colonna `LTspice[V]` dà il $V_{out}$ simulato **negli stessi $V_{in}$ misurati**. Poi:

$$\text{res}_i = y_i - y^{sim}_i, \qquad \sigma_i^2 = \sigma_{y,i}^2 + \left(\frac{dV^{sim}_{out}}{dV_{in}}\right)^2\sigma_{x,i}^2$$

La pendenza della simulazione è calcolata numericamente sui punti (`pendenza_sim`). Poi $\chi^2 = \sum (\text{res}_i/\sigma_i)^2$ con $\mathrm{ndof} = N$, **senza sottrarre 2**, perché la simulazione non ha parametri liberi aggiustati sui dati. Viene riportato anche il **pull medio**: se è sistematicamente diverso da 0, c'è uno scostamento sistematico dati–simulazione, non solo fluttuazione.

---

## 9. Output

| file | contenuto |
|---|---|
| `risultati_amplificatore_differenze.txt` | fit (m, q, ρ, χ², p), confronto con LTspice, compatibilità con gli attesi, grandezze derivate, CMRR |
| `fit_amplificatore_differenze.png` | 3 pannelli (A1, A2, AC): dati con barre di errore + retta ODR, sotto i pull |
| `confronto_spice.png` | dati + fit + curva LTspice, sotto residui dati − sim con barre di errore |

## 10. Come eseguirlo

```bash
pip install numpy pandas matplotlib scipy
python analisi_amplificatore_differenze.py
```

Deve stare nella stessa cartella di `incertezze_sperimentali.py`, con la cartella `Amplificatore Differenze/Data/` contenente i tre `.tsv`.

---

# Recap per la presentazione

## Struttura suggerita (per tre persone)

1. **Circuito e teoria**: schema, $A_1$, $A_2$, $A_D$, $A_C$, CMRR, valori attesi dalle resistenze.
2. **Dati e incertezze**: come sono state assegnate (strumenti, formule, pdf).
3. **Fit**: i tre grafici (`fit_amplificatore_differenze.png`) con residui.
4. **Tabella risultati**: misurato vs atteso, con $t$ e $p$.
5. **CMRR**: valore o limite inferiore, e commento sul perché.
6. **LTspice**: `confronto_spice.png`, χ² e pull medio.
7. **Conclusioni**: cosa torna, cosa no, e perché.

## Tabelle da ricavare dal `.txt`

- **Tabella fit**: per ogni misura $m \pm \sigma_m$, $q \pm \sigma_q$, $\chi^2/\mathrm{ndof}$, $p$.
- **Tabella guadagni**: $|A_1|$, $|A_2|$, $A_D$, $A_C$ con valore atteso, $t$, esito.
- **Riga CMRR**: valore ± incertezza in dB, oppure "> X dB".
- **Tabella LTspice**: $\chi^2/\mathrm{ndof}$, $p$, pull medio per le tre misure.

Nota pratica: nel `.txt` i valori hanno un numero fisso di cifre significative. In slide arrotondate il valore **in base all'incertezza** (incertezza a 1–2 cifre significative, valore con lo stesso numero di decimali), non copiando le cifre così come escono.

## Messaggi chiave da dire

- Le incertezze **non sono inventate**: vengono dal manuale degli strumenti, con regole esplicite (somma in quadratura, divisione per $\sqrt{3}$ o $\sqrt{6}$ a seconda della pdf).
- Si fa un fit ODR perché **anche Vin ha incertezza**.
- Il confronto con il valore atteso è un test statistico quantitativo ($t$, $p$), non un "più o meno uguale".
- Per il CMRR bisogna dire onestamente se si è **misurato** o se si ha solo un **limite**, e perché.
- Il CMRR del montaggio è limitato soprattutto dall'**appaiamento delle resistenze** (qui ~0.4% di differenza tra i due rapporti), non dall'operazionale.

---

# Possibili domande dell'orale (e come rispondere)

**Come avete calcolato l'incertezza sulle resistenze?**
Dal manuale del Metrix: errore massimo = $\sqrt{(p\%\cdot L)^2+(nD)^2}$ in funzione del fondo scala; poi $\sigma = e_{max}/\sqrt{3}$ assumendo distribuzione uniforme.

**Perché dividete per $\sqrt{3}$?**
L'errore dichiarato dal costruttore è un massimo, non una deviazione standard. Se tutti i valori in $[-a,a]$ sono ugualmente probabili, la deviazione standard è $a/\sqrt{3}$.

**E per l'oscilloscopio perché $\sqrt{6}$ (0.04 e 0.012)?**
Distribuzione triangolare: si assume che gli errori piccoli siano più probabili di quelli al limite. $0.1\text{ div}/\sqrt{6}\approx 0.04$ div per la lettura, $3\%/\sqrt{6}\approx 1.2\%$ per il guadagno verticale.

**Perché sommate gli errori in quadratura?**
Perché i contributi (lettura, guadagno, % e digit) sono indipendenti; la somma lineare sarebbe un caso peggiore troppo pessimistico.

**Perché un fit ODR?**
Perché Vin è una misura all'oscilloscopio con la sua incertezza. Il fit ai minimi quadrati classico la ignorerebbe e sottostimerebbe l'incertezza della pendenza.

**Cosa significa $\chi^2/\mathrm{ndof}$ e il p-value?**
$\chi^2/\mathrm{ndof}\approx 1$ significa che gli scarti dalla retta sono compatibili con le incertezze assegnate. Il p-value è la probabilità di ottenere un $\chi^2$ almeno così grande se il modello e le incertezze fossero corretti. Un p molto basso: modello sbagliato o incertezze sottostimate. Un $\chi^2_{rid}\ll 1$: incertezze probabilmente sovrastimate.

**Perché scalate le incertezze dei parametri solo se $\chi^2_{rid}>1$?**
Scelta conservativa: se il fit è "troppo buono" non si restringono le barre d'errore; se è "troppo cattivo" le si allarga.

**Cos'è un pull?**
Il residuo diviso per la sua incertezza efficace. Se il modello è giusto sono circa gaussiani di media 0 e σ=1: circa il 68% dei punti nella banda ±1.

**Perché confrontate l'intercetta con zero?**
Un'amplificazione ideale è proporzionale: $V_{out}=A\,V_{in}$. $q\ne 0$ significativo indicherebbe un offset (dell'operazionale o dell'oscilloscopio).

**Come avete ottenuto $A_D$ e la sua incertezza?**
Come media di $|A_1|$ e $|A_2|$, misurati in due fit indipendenti, quindi incertezza $\tfrac12\sqrt{\sigma_1^2+\sigma_2^2}$.

**Come avete misurato $A_C$, e perché il CMRR è un limite?**
Segnale identico su entrambi gli ingressi, pendenza di $V_{out}$ vs $V_{in}$. Se $A_C$ è compatibile con 0 non si può dividere $A_D/A_C$: si dà un limite inferiore usando $|A_C|+2\sigma_{A_C}$ (circa 95% di confidenza). Se invece $A_C$ è significativamente diverso da 0, si dà il valore con la sua incertezza.

**Da cosa è limitato il CMRR in questo circuito?**
Dall'accoppiamento tra i rapporti $R_f/R_1$ e $R_4/R_3$. Con le resistenze misurate la differenza è ~0.4%, che dà $|A_C|\sim 3\cdot10^{-3}$ e quindi un CMRR dell'ordine di 60 dB; il CMRR intrinseco dell'operazionale (nell'ordine di 80–100 dB da datasheet, da verificare) è migliore.

**Come avete confrontato con LTspice? Perché ndof = N?**
Si valuta la simulazione negli stessi $V_{in}$ misurati e si calcola il $\chi^2$ dei residui. Nessun parametro è stato adattato ai dati, quindi non si sottraggono gradi di libertà.

**Come entra l'incertezza di Vin nel confronto con la simulazione?**
Propagata attraverso la pendenza della curva simulata: $\sigma^2=\sigma_y^2+(dV^{sim}/dV_{in})^2\sigma_x^2$.

**Perché scartate i punti con $|V_{out}|>15$ V?**
Sono filtrati perché vicino a saturazione la risposta non è più lineare e un fit lineare non è appropriato. (Controllate nei vostri dati se qualche punto in saturazione è effettivamente presente e se la soglia è adeguata per il TL082 alimentato a ±15 V.)

---

# Limiti e punti deboli da conoscere (meglio dirli voi che farveli scoprire)

- **Errori sistematici trattati come casuali.** Il 3% di guadagno verticale dell'oscilloscopio è per sua natura un errore sistematico (comune a tutti i punti presi con lo stesso canale e la stessa scala), ma nel fit viene trattato come indipendente punto per punto. Questo tende a sottostimare l'effetto reale sulla pendenza.
- **Incertezze delle resistenze indipendenti.** Le quattro resistenze sono state misurate con lo stesso multimetro: un'eventuale componente sistematica comune non è modellizzata.
- **Incertezza della simulazione assente.** Nel confronto con LTspice la simulazione è trattata come esatta: nessuna incertezza sui valori dei componenti usati nel modello. Ricordatevi quali valori avete messo in LTspice (nominali o misurati) e quale modello di operazionale avete usato.
- **Soglia $\alpha=0.05$.** Con molti test, circa 1 su 20 fallisce per puro caso anche se tutto è corretto: non va letto come un "no" assoluto.
- **Vpp e doppia lettura.** Una misura picco-picco richiede due letture con i cursori, ma l'incertezza di lettura è conteggiata una volta sola, come da dispensa. Se vi viene chiesto, è una convenzione.
- **Cifre significative nel `.txt`.** Non coincidono sempre con quelle corrette per la presentazione: arrotondate sempre rispetto all'incertezza.

---

*Nota sulla versione dello script:* una versione precedente calcolava le incertezze delle resistenze con la somma lineare $0.07\%\,L + 8D$ senza divisione per $\sqrt{3}$. La versione attuale usa `incertezze_sperimentali.py`, coerente con la dispensa (somma in quadratura e $\sigma = e_{max}/\sqrt{3}$). Se i numeri sui vostri grafici arrivano da una versione vecchia, rigenerateli.