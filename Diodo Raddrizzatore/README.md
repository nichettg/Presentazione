# Confronto oscilloscopio vs LTspice: raddrizzatore a semionda

Script: `analisi_raddrizzatore.py` (rinominare come nel vostro file; usa `incertezze_sperimentali.py`)
Esperienza: Quinta giornata, punto 2 della scheda (raddrizzatore a semionda semplice, e con carico RC).

---

## 1. Cosa fa lo script, in una riga

Prende le forme d'onda salvate dall'oscilloscopio (ingresso e uscita) e le sovrappone punto per punto alla simulazione LTspice, con le incertezze strumentali su ogni campione. A differenza degli altri script **non c'è un fit con parametri liberi**: l'unico parametro adattato è lo sfasamento temporale $\tau$ tra scope e simulazione. Poi:

1. valuta la bontà del confronto ($\chi^2$, pull, test statistici);
2. confronta grandezze derivate (tensione di accensione $V_{ON}$, picco-picco, ripple) tra scope e simulazione;
3. confronta con le letture di logbook e con il valore DC del multimetro.

Due dataset: **Von** (raddrizzatore semplice, confronto in valore assoluto) e **Ripple** (con $C_1$ e $R_L$, 50 Hz, confronto sulla sola parte alternata).

---

## 2. Teoria di riferimento

### Raddrizzatore a semionda semplice

Il diodo conduce solo quando $V_{in}$ supera la tensione di accensione $V_{ON}$. Al picco

$$V_{out}^{max} = V_{in}^{max} - V_{ON}$$

e in interdizione $V_{out}\approx 0$. $V_{ON}$ non è una costante: dalla caratteristica di Shockley $V_D = nV_T\ln(I/I_S)$ dipende (logaritmicamente) dalla corrente. Per un 1N4148 con correnti di decine di µA ci si aspetta circa 0.4–0.5 V (il logbook riporta 0.480 V). Collegamento utile con l'esperienza del diodo.

Con carico resistivo, trascurando $V_{ON}$, il valor medio dell'uscita è circa $A/\pi$ ($A$ = ampiezza).

### Con condensatore: ripple

Un condensatore $C_1$ in parallelo al carico si carica vicino al picco (diodo in conduzione) e si scarica esponenzialmente attraverso la resistenza di carico quando il diodo è interdetto:

$$V(t) = V_{max}\,e^{-t/(R_{eff}C_1)}, \qquad R_{eff} = R_1 \parallel R_L$$

Se $T/(R_{eff}C_1)\ll 1$ (con $T = 1/f$ periodo dell'onda):

$$\Delta V_{pp}\approx \frac{V_{max}}{f\,R_{eff}\,C_1} = \frac{I}{f\,C_1}, \qquad V_{DC}\approx V_{max}-\frac{\Delta V_{pp}}{2}$$

Il ripple **cala** aumentando $f$, $C_1$ o $R_{eff}$ (cioè con meno corrente di carico): è l'andamento qualitativo chiesto dalla scheda.

### Nel nostro caso (dataset Ripple)

Con $R_1 = 68.04\ \mathrm{k\Omega}$, $R_L = 5.5278\ \mathrm{k\Omega}$, $C_1 = 43\ \mu$F:

$$R_{eff}\approx 5.11\ \mathrm{k\Omega}, \qquad R_{eff}C_1 \approx 0.22\ \mathrm{s}, \qquad \frac{T}{R_{eff}C_1}\approx 0.09\ \ (f = 50\ \mathrm{Hz})$$

Con $V_{DC} = 3.86$ V (dal multimetro) si ottiene $\Delta V_{pp}\approx 0.35$ V, in ottimo accordo con il ripple del logbook (0.352 V). Sono conti miei dai valori nel codice, un controllo di coerenza prima di guardare il `.txt`.

---

## 3. Dati in ingresso

Per ciascun dataset:

- `*_CH1.csv`: ingresso, `*_CH2.csv`: uscita (export Tektronix TBS 1102B dalla chiavetta);
- `Sim/sim_*.txt`: export LTspice a colonne separate da spazi (tempo, $V_{in}$, $V_{out}$).

Lettura dei CSV (`leggi_scope`): i metadati (Vertical Scale, Sample Interval, Horizontal Scale) stanno nelle colonne 0–1, i dati (tempo, tensione) nelle colonne 3–4. Se gli assi dei tempi di CH1 e CH2 differiscono, CH2 viene interpolato sull'asse di CH1.

Se un dataset ha file mancanti viene saltato con un messaggio.

---

## 4. Incertezze

### 4.1 Tensione per ogni campione — `sigma_v`

Stessa formula dell'oscilloscopio degli altri script, con la scala V/div del canale:

$$\sigma_V = \sqrt{\left(0.04\cdot\frac{V}{\mathrm{div}}\right)^2 + (0.012\,|V|)^2}$$

(lettura: 0.1 div con pdf triangolare, $0.1/\sqrt6$; guadagno verticale: 3%, $0.03/\sqrt6$). Viene calcolata per **ogni campione** usando il suo valore.

### 4.2 Tempo — `sigma_tempo`

Due opzioni (`SIGMA_T`):

- `"campionamento"` (default): $\sigma_t = \Delta t/\sqrt{12}$, cioè la quantizzazione dell'istante di campionamento (distribuzione uniforme su un intervallo $\Delta t$, quindi $\Delta t/\sqrt{12}$);
- `"dispensa"`: $\sigma_t = 0.04\cdot$ s/div, errore di lettura con i cursori, molto più grande.

La scelta di default si giustifica perché lo sfasamento temporale **non è letto con i cursori ma fittato** ($\tau$), quindi resta solo l'incertezza di campionamento.

### 4.3 Incertezza totale per punto

L'incertezza sul tempo si traduce in incertezza sulla tensione attraverso la pendenza del segnale:

$$\sigma_{eff}^2 = \sigma_V^2 + \left(\frac{dV^{sim}}{dt}\,\sigma_t\right)^2$$

La derivata è calcolata sulla curva simulata (liscia) sulla griglia dello scope. Vale per entrambi i canali. Il termine temporale conta soprattutto sui fronti ripidi (accensione del diodo).

### 4.4 Componenti e incertezza sul ripple simulato — `sigma_rel_ripple`

$R_1$, $R_L$, $C_1$ sono misurati col Metrix (`sigma_metrix`: somma in quadratura di % lettura e digit, poi $/\sqrt{3}$). Da lì l'incertezza relativa del ripple simulato, al primo ordine con $\Delta V\propto 1/(f R_{eff}C_1)$:

$$\sigma_{R_{eff}} = \sqrt{\left(\sigma_{R_1}\frac{R_L^2}{(R_1+R_L)^2}\right)^2 + \left(\sigma_{R_L}\frac{R_1^2}{(R_1+R_L)^2}\right)^2}, \qquad \frac{\sigma_{\Delta V}}{\Delta V}=\sqrt{\left(\frac{\sigma_{C_1}}{C_1}\right)^2+\left(\frac{\sigma_{R_{eff}}}{R_{eff}}\right)^2}$$

Con i numeri del file le resistenze pesano circa 0.04% e il condensatore circa 1.5%: il termine dominante è $C_1$ (il `.txt` stampa il valore esatto).

---

## 5. Metodo di confronto

### 5.1 Fit del seno sull'ingresso — `fit_seno`

$$v(t) = A\sin(2\pi f t+\varphi)+c$$

Per una data $f$ il resto è lineare ($a\sin + b\cos + c$, con $A=\sqrt{a^2+b^2}$ e $\varphi=\mathrm{atan2}(b,a)$): la frequenza viene ottimizzata (entro ±5% da 50 Hz), gli altri parametri con minimi quadrati. Si usa per ricavare frequenza, ampiezza, offset e fase di $V_{in}$ sia dello scope sia della simulazione.

### 5.2 La simulazione (`Sim`)

- Vin è la colonna che va sotto zero (euristica), Vout l'altra.
- Si prende l'**ultimo periodo**, assumendo che la simulazione sia a regime. Si calcolano media DC e picco-picco di Vout su quel periodo.
- Controllo di regime: differenza tra la media degli ultimi due periodi (`deriva_dc`).
- Avviso se il passo di simulazione è troppo grosso per interpolare linearmente ($>T/200$): in tal caso impostare *Maximum Timestep* in `.tran`.
- La simulazione viene "ripiegata" periodicamente sulla base dei tempi dello scope (`su_scope`).

### 5.3 Zero dei segnali

- Modo `dc` (Von): si confronta Vout in valore assoluto.
- Modo `ac` (Ripple): dallo scope si toglie la media su un numero intero di periodi, dalla simulazione la media dell'ultimo periodo. Si confronta quindi solo la forma del ripple; il livello DC si confronta a parte col multimetro.

### 5.4 Allineamento temporale

Stima iniziale dalla differenza di fase:

$$\tau_0 = \frac{\varphi_{scope}-\varphi_{sim}}{2\pi f}$$

poi raffinata minimizzando il $\chi^2$ di $V_{out}$ in $\tau_0\pm T/40$. Quel $\tau$ è l'**unico parametro libero**: per questo $\mathrm{ndof}=N-1$.

---

## 6. Bontà del confronto

I **pull** sono $(V^{scope}-V^{sim})/\sigma_{eff}$ (dati − simulazione). Per Vout e per Vin, sia con tutti i punti sia con 1 punto ogni `DECIM`=10, si calcolano:

- $\chi^2/\mathrm{ndof}$ e p-value;
- pull medio e t-test sulla media (decimato): la media è compatibile con 0? Un pull medio $\ne 0$ indica scostamento sistematico;
- test di Kolmogorov-Smirnov dei pull vs $N(0,1)$ (la distribuzione è gaussiana standard?);
- test dei segni (runs, Wald–Wolfowitz): $z=(R-\mu)/\sigma$, con $R$ numero di serie di residui dello stesso segno. Pochi cambi di segno = residui strutturati (sistematici), non rumore.

**Perché decimare.** I campioni dello scope sono sovracampionati e quantizzati, quindi **non indipendenti**: il $\chi^2$ con tutti i punti ha p-value solo indicativi, quello decimato è più affidabile.

**Solo per Von:** si ripete il confronto sul solo tratto di **conduzione** (Vout simulata $>0.1$ V). In interdizione Vout $\approx 0$ in entrambi e i pull sono banalmente piccoli, diluendo il $\chi^2$.

---

## 7. Grandezze derivate (scope vs simulazione)

Confronto con `compat`:

$$t=\frac{|a-b|}{\sqrt{\sigma_a^2+\sigma_b^2}}, \qquad p=2[1-\Phi(t)], \qquad \text{compatibili se } p>0.05$$

**Dataset Von**

- $V_{ON} = V_{in}-V_{out}$ al picco, sui campioni con $V_{in}\ge c+0.97A$ (zona del picco, `FRAZ_PICCO`), mediana dei campioni. $\sigma$: due letture su due canali, in quadratura. Si stampa anche la dispersione dei campioni.
- $V_{out}$ al picco;
- $V_{out}$ picco-picco (una sola lettura);
- ampiezza di $V_{in}$ dal fit.

**Dataset Ripple**

- ripple picco-picco **grezzo** (`ptp` dello scope): il rumore lo gonfia;
- ripple picco-picco **smussato** (Savitzky–Golay, finestra 0.5 ms, polinomio di grado 2): riduce il rumore ma può arrotondare il picco, quindi è un po' sottostimato;
- ripple picco-picco simulato a piena risoluzione;
- ampiezza di $V_{in}$ dal fit.

Per il ripple la simulazione ha l'incertezza $\sigma_{\Delta V}$ del paragrafo 4.4; per tutte le altre grandezze la simulazione è trattata come esatta.

**Valori del logbook vs simulazione.** Ogni lettura fatta sullo scope (cursori) ha $\sigma$ da `sigma_osc_tensione(valore, V/div)`. Attenzione alla scala: con 2 V/div la lettura di $V_{ON}$ (0.480 V) ha $\sigma\approx 80$ mV e quella di $V_{out,pp}$ (4.72 V) circa 100 mV; il ripple (0.352 V a 50 mV/div) ha $\sigma\approx 5$ mV. Le prime due sono dunque confronti molto poco selettivi.

**DC col multimetro (Ripple).** 3.86 V sul range 10 V del Metrix, $\sigma\approx 0.8$ mV, vs media DC simulata. La simulazione non ha incertezza associata (nel codice è scritto che dipende da parametri del diodo e da $R_{gen}$ non propagati), quindi $t$ è enorme anche per scostamenti di pochi mV: interpretare con prudenza (vedi limiti).

---

## 8. Output

| file | contenuto |
|---|---|
| `risultati_confronto_scope_spice.txt` | per ogni dataset: parametri scope (N, dt, V/div), fit seno scope e sim, $\tau$, controllo di regime, avvisi, incertezze usate, bontà (Vout, Vin, conduzione), derivate scope vs sim, logbook, DC multimetro |
| `confronto_scope_spice_Von.png`, `confronto_scope_spice_ripple.png` | 2×2: sopra Vin e Vout (scope + LTspice, nel ripple anche lo scope smussato); sotto i residui dati − sim con banda $\pm\sigma_{eff}$ |

## 9. Come eseguirlo

```bash
pip install numpy pandas matplotlib scipy
python analisi_raddrizzatore.py
```

Servono `incertezze_sperimentali.py`, la cartella `Diodo Raddrizzatore/` con `Data/` (4 CSV) e `Sim/` (2 file LTspice). Il parametro `DIR` in cima va adattato.

**Consiglio sulla simulazione del ripple.** Le costanti di tempo in gioco sono $R_{eff}C_1\approx 0.22$ s: per arrivare a regime la simulazione deve durare molte volte tanto (dell'ordine di un secondo o più). Il `deriva_dc` stampato nel `.txt` serve proprio a verificarlo.

---

# Recap per la presentazione

## Struttura suggerita

1. **Teoria**: conduzione, $V_{ON}$, ripple $\propto 1/(fR_{eff}C)$.
2. **Setup**: circuito, strumenti, come sono stati acquisiti i segnali.
3. **Von**: `confronto_scope_spice_Von.png`, $V_{ON}$ scope vs sim.
4. **Ripple**: `confronto_scope_spice_ripple.png`, ripple, DC, dipendenza da $f$ e $R_L$ se avete i dati.
5. **Incertezze**: come sono assegnate (per campione, tempo, componenti).
6. **Tabella**: scope vs sim con $t$ e $p$.
7. **Conclusioni**: dove la simulazione descrive bene i dati, dove no e perché.

## Tabelle dal `.txt`

- **Grandezze derivate**: nome, scope ± σ, sim (± σ), $t$, $p$, esito.
- **Bontà**: $\chi^2/\mathrm{ndof}$ (decimato), pull medio, p del test dei segni per Vin e Vout.
- **Logbook e DC**: valori e confronto con la sim.

Arrotondate i valori in base all'incertezza.

## Messaggi chiave da dire

- Qui la simulazione non è "fittata": si confrontano dati e modello senza parametri liberi (solo $\tau$ per l'allineamento), quindi un buon accordo è una vera verifica del modello del diodo.
- L'incertezza è per punto e include la pendenza del segnale moltiplicata per l'incertezza temporale.
- I campioni non sono indipendenti: per questo si guarda il $\chi^2$ decimato e si usa anche il test dei segni.
- Il DC e il ripple dipendono dal modello del diodo e dall'impedenza del generatore: scostamenti piccoli possono venire da lì, non da errori di misura.

---

# Possibili domande dell'orale

**Perché confrontate punto per punto con la simulazione invece di fare un fit?**
Il modello è già dato dalla simulazione (nessun parametro da stimare). Si verifica che i dati ne siano compatibili entro le incertezze: l'unico parametro libero è lo sfasamento temporale.

**Come avete calcolato l'incertezza di ogni punto?**
Tensione: $\sqrt{(0.04\,\mathrm{V/div})^2+(0.012V)^2}$. Più un termine dovuto al tempo, $(dV/dt)\,\sigma_t$, in quadratura, con $\sigma_t=\Delta t/\sqrt{12}$.

**Perché $\sigma_t=\Delta t/\sqrt{12}$ e non l'errore di lettura sul tempo?**
Perché l'offset temporale non è letto ma fittato; resta solo la granularità del campionamento, che con distribuzione uniforme su $\Delta t$ dà $\Delta t/\sqrt{12}$.

**Perché il $\chi^2$ con tutti i punti non basta?**
I punti sono sovracampionati e quantizzati, quindi correlati: il $\chi^2$ "gonfia" i gradi di libertà. Con la decimazione ci si avvicina all'indipendenza.

**Cosa dice il test dei segni?**
Se i residui fossero rumore, il segno cambierebbe spesso. Pochi cambi indicano un errore sistematico (di modello o di calibrazione) nascosto da barre d'errore larghe.

**Perché nel ripple togliete la media?**
Per confrontare la forma e l'ampiezza del ripple indipendentemente dal livello DC, che dipende da parametri di modello (diodo, $R_{gen}$); il DC si confronta separatamente col multimetro.

**Perché per Von usate solo la zona di conduzione per il $\chi^2$?**
In interdizione Vout è circa 0 sia nei dati sia nel modello, e quei punti abbassano artificialmente il $\chi^2$ senza dire nulla sul diodo.

**Come entra il valore di $C_1$ nell'incertezza della simulazione?**
Misurato col Metrix e propagato al primo ordine su $\Delta V\propto 1/(fR_{eff}C_1)$. È il contributo dominante (circa 1.5%).

**Perché il ripple smussato e quello grezzo sono diversi?**
Il rumore sullo scope gonfia il picco-picco grezzo, mentre lo smussamento lo riduce ma può arrotondare il picco. La verità sta in mezzo: ecco perché si mostrano entrambi.

**Come dipende il ripple da $f$ e da $R_L$?**
Come $1/(fR_{eff}C_1)$: cala all'aumentare di $f$ (1 kHz invece di 50 Hz) e di $R_{eff}$.

**Perché $V_{ON}$ non è 0.7 V?**
Perché dipende dalla corrente (Shockley): a decine di µA un 1N4148 sta intorno a 0.4–0.5 V. I 0.7 V valgono per correnti dell'ordine del mA.

---

# Limiti e punti deboli da conoscere

- **Simulazione senza incertezza** (tranne il ripple, per le componenti). Non sono propagate le incertezze su parametri del diodo, impedenza del generatore ($R_{gen}$) e temperatura. Il confronto DC col multimetro ($\sigma\approx 1$ mV) è dunque severissimo: una "non compatibilità" va letta come differenza di modello, non come errore dello strumento. Controllate quali parametri del diodo (libreria o misurati) e quale $R_{gen}$ avete usato in LTspice.
- **Punti non indipendenti.** I p-value con tutti i punti sono indicativi; anche con la decimazione (1 ogni 10) la correlazione può restare.
- **$\tau$ fittato sugli stessi dati** che poi si giudicano (1 parametro libero, già conteggiato nei gradi di libertà).
- **Letture di logbook poco selettive** quando fatte a 2 V/div ($\sigma\approx 0.08$ V).
- **Regime della simulazione.** Se la simulazione è troppo corta rispetto a $R_{eff}C_1\approx 0.22$ s, DC e ripple simulati non sono a regime: guardate `deriva_dc` e l'avviso sul passo massimo.
- **Individuazione di Vin nella simulazione** per euristica (colonna che va sotto zero): fallirebbe con un offset DC sul segnale.
- **Tabella Metrix per la tensione.** Nel file delle incertezze è annotato che alcune righe (range 10 V e 100 V) sono state ricostruite da una dispensa illeggibile: il range 10 V è quello usato per il DC, verificatelo sul manuale.
- **Errori dello scope trattati come indipendenti tra campioni.** In realtà l'errore di guadagno (1.2%) è sistematico per un'intera acquisizione.