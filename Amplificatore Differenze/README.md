* Misurando i $V_{pp}$ perdi il segno, quindi lo script usa i moduli. Con questa convenzione $A_D=(|A_1|+|A_2|)/2$. $A_C$ lo ricavi direttamente dal fit del modo comune, non da $A_1+A_2$, che richiederebbe i segni.

* Intercetta compatibile con 0. Se il test dà $p<0.05$ per $q$, c'è un offset (opamp o baseline dell'oscilloscopio). Se è significativo, va commentato.

* I grafici sotto ai plot sono i residui, in forma normalizzata :

$$p_i=\frac{y_i-(m x_i+q)}{\sigma_{\text{eff},i}},\qquad \sigma_{\text{eff},i}^2=\sigma_{y,i}^2+m^2\sigma_{x,i}^2.$$

Ogni punto è lo scarto dalla retta misurato in unità della sua incertezza, e la fascia grigia è $\pm1$. La loro somma dei quadrati è, in pratica, il $\chi^2$.