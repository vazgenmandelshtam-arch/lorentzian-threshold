# V13.2 / V13.3 — Полная таблица бюджета ошибок (`error_budget.md`)

Точка сшивания: $U = p^{-1/2}$, $z_m = pU = p^{1/2}$, $x = U^{-2} = p$, $y = p^2 U^2 = p$, $t = \log U = -\frac{1}{2}L$, где $L = \log p < 0$ при малых $p \in (0, p_g]$. Норма данных Коши:
$$\bm y_I = U^{-1/2}\begin{pmatrix}\phi_\sigma(U,p)\\ U\phi'_\sigma(U,p)\end{pmatrix}, \qquad \bm y_O = U^{-1/2}\begin{pmatrix}p^{-1/2}f(pU,p)\\ U p^{1/2} f_z(pU,p)\end{pmatrix} = z_m^{-1/2}\begin{pmatrix}f(z_m,p)\\ z_m f_z(z_m,p)\end{pmatrix}.$$

## 1. Аналитический бюджет ошибок для $\bm y_I$ и $\bm y_O$

| Источник ошибки | Область / слагаемое | Степень $p$ | Степень логарифма | Вес для производной | Оценка в нормированных данных в точке сшивания |
|---|---|---|---|---|---|
| **Внутр. перенос Коши** ($[0,2]$) | $R_{I,0}^{(4)}(2,p)$ по Гронуоллу | $p^8$ | $1$ | $\|F_\tau\|_{I,U}\le N_g$ | $\mathcal O_{g,\sigma}(p^8)$ |
| **Внутр. остаток Неймана** ($[2,U]$) | $(I-p^2\mathcal K_I)^{-1}(p^8\mathcal K_I\phi_{3,\sigma})$ | $p^4$ | $1$ | норма $\|\cdot\|_{I,U}$ ($u^{-1/2}|u\partial_u|$) | $\mathcal O_{g,\sigma}(p^4)$ |
| **Внутр. хвост $\phi_{0,\sigma}$** | $\sum_{k\ge 4} r_{\tau,k} U^{-2k}$ | $p^4$ | $1$ | $U\partial_U(x^k)=-2k x^k$ | $\mathcal O_{g,\sigma}(p^4)$ |
| **Внутр. хвост $p^2\phi_{1,\sigma}$** | $(3,1)$ и хвосты $\int_U^\infty u^{-5}\dots$ | $p^4$ | $1+|\log p|$ | $\mathscr D(x^3 y t)=\mathcal O(p^4)$ | $\mathcal O_{g,\sigma}(p^4(1+|\log p|))$ |
| **Внутр. $p^4\phi_{2,\sigma}$: в T1** | $(2,2)$: $\frac12 c_\tau^2 \log^2 U + \dots$ | $p^4$ | $(1+|\log p|)^2$ | $\mathscr D(\log^2 U)=2\log U$ | $\mathcal O_{g,\sigma}(p^4(1+|\log p|)^2)$ |
| **Внутр. $p^4\phi_{2,\sigma}$: в T2 ($P^{(4,\text{match})}$)** | Остаток после вынесения $\frac12 c_\tau^2 t^2 x^2 y^2$: $(C_{22,1,\tau}^{\rm loc}+c_\tau D_{\sigma,\tau}^I)t + D_{2,\sigma,\tau}^I$ | $p^4$ | $1+|\log p|$ | $\mathscr D(t)=1$ | $\mathcal O_{g,\sigma}(p^4(1+|\log p|))$ |
| **Внутр. хвост $p^6\phi_{3,\sigma}$** | $(1,3)$: $p^6 U^4 \log U$; от $(2,2)$ $\log^2 U$: $p^6 U^2 \log^2 U$ | $p^4$ (и $p^5$) | $1+|\log p|$ (на $p^4$); $(1+|\log p|)^2$ на $p^5$ | $\mathscr D(x y^3 t)=\mathcal O(p^4(1+|\log p|))$ | $\mathcal O_{g,\sigma}(p^4(1+|\log p|))$ |
| **Внешн. остаток Вольтерра** ($[z_m,\infty)$) | $R_O^{(4)} = f - \sum_{j=0}^3 p^{2j} f_j$ | $p^4$ | $1$ | норма $\|\cdot\|_*$ ($z^{-1/2}|z\partial_z|$) | $\mathcal O_g(p^4)$ |
| **Внешн. хвосты $f_0, p^2 f_1$** | $(0,4)$ в $f_0$ ($z^8$); $(1,3)$ в $p^2 f_1$ ($p^2 z^4\log z$) | $p^4$ | $1+|\log p|$ | $z\partial_z$ сохраняет степень | $\mathcal O_g(p^4(1+|\log p|))$ |
| **Внешн. $p^4 f_2$: в T1** | $\frac12 c_\tau^2 (t+L)^2 p^4$ | $p^4$ | $(1+|\log p|)^2$ | $z\partial_z$ снижает $\log^2$ до $\log$ | $\mathcal O_g(p^4(1+|\log p|)^2)$ |
| **Внешн. $p^4 f_2$: в T2 ($P^{(4,\text{match})} + \text{exp}$)** | $\frac12 c_\tau^2 (t+L)^2$ поглощено $(1+p^2 D_\tau^O)\exp(c_\tau L x y)P^{(4,\text{match})}$; остаётся $(C_{22,1,\tau}^{\rm loc} L + \mathcal O(1+\log p))p^4$ и $(3,2)$ $p^4 z^{-2}\log^2 z_m = \frac14 p^5 L^2$ | $p^4$ (и $p^5$) | $1+|\log p|$ на $p^4$ ($L^2$ лишь на $p^5$) | $z\partial_z(C_{22,1,\tau}^{\rm loc} L) = 0$ | $\mathcal O_g(p^4(1+|\log p|))$ |
| **Внешн. хвост $p^6 f_3$** | $(3,1)$ $p^6 z_m^{-4}(1+|\log z_m|)=\mathcal O(p^4(1+|L|))$; от $(3,2)$ $p^6 z_m^{-2}\log^2 z_m = \frac14 p^5 L^2 \ll p^4$ | $p^4$ (и $p^5$) | $1+|\log p|$ (на $p^4$) | $z\partial_z$ сохраняет масштаб | $\mathcal O_g(p^4(1+|\log p|))$ |

## 2. Перенос ошибки через матрицу сшивания, фазу и $p \mapsto p_0$

| Шаг | Величина / оценка | Результат в T1 | Результат в T2 / T3 |
|---|---|---|---|
| **Обращение матрицы сшивания** | $\|M - M_0\|_\infty \le C_g p$, $\det M_0 = 2\mathrm{i}s$, $\|M_0^{-1}\|_\infty = \frac{1+\sqrt g}{2s}$ | $\|(M^{(3)})^{-1}\|_\infty \le \frac{1+\sqrt g}{s}$ | $\|(M^{(4,\text{match})})^{-1}\|_\infty \le \frac{1+\sqrt g}{s}$ |
| **Ошибки амплитуд $\bm\delta_I, \bm\delta_O$** | $\bm\delta_I = M^{-1}\bm\varepsilon_I$, $\bm\delta_O = M^{-1}\bm\varepsilon_O$ | $\mathcal O_{g,\sigma}(p^4(1+\|L\|)^2)$ | $\mathcal O_{g,\sigma}(p^4(1+\|L\|))$ |
| **Билинейность детерминанта** | $\det(\bm a_I,\bm a_O) = -\det(\bm a_I,\bm\delta_O) - \det(\bm\delta_I,\bm a_O) - \det(\bm\delta_I,\bm\delta_O)$ | $\mathcal O_{g,\sigma}(p^4(1+\|L\|)^2)$ | $\mathcal O_{g,\sigma}(p^4(1+\|L\|))$ |
| **Отделение $\|Z(p)\|$ от нуля** | $\|Z(p)\| = \|\mathcal A_\sigma\|\|C_-\|(1 + \mathcal O_g(p^2(1+\|L\|)))$ | $\ge \frac12\|\mathcal A_\sigma\|\|C_-\| > 0$ ($p<p_g$) | $\ge \frac12\|\mathcal A_\sigma\|\|C_-\| > 0$ ($p<p_g$) |
| **Перенос на $\arg Z(p) - k_n\pi$** | $\|\theta\| \le \frac{\pi}{2}\|\sin\theta\|$ при $\|\theta\|\le\pi/2$ | $\mathcal O_{g,\sigma}(p^4(1+\|L\|)^2)$ | $\mathcal O_{g,\sigma}(p^4(1+\|L\|))$ |
| **Неявное $R_p$ при точном $p$** | $\frac{1}{2}c_+^2 L^2$ в $Z_{\text{exp}}$ (и $Z_{\text{lin}}$) сокращается тождественно в $\arg Z(p)$ | $\mathcal O_{g,\sigma}(p^4(1+\|L\|)^2)$ | **$\mathcal O_{g,\sigma}(p^4(1+\|L\|))$ (T2)** |
| **Переход $p \mapsto p_0$ ($\delta = \log(p/p_0)$)** | $p^2 L + \frac{B_\sigma}{A}p^2 = p_0^2(A L_0+B_\sigma) + 2A^2 p_0^4 L_0^2 + (A^2+4AB_\sigma+c_{\text{imp},1})p_0^4 L_0 + \dots$ | $\mathcal O_{g,\sigma}(p_0^4(1+\|L_0\|)^2)$ (T1) | **$2A(g)^2 p_0^4 L_0^2 + \mathcal O_{g,\sigma}(p_0^4(1+\|L_0\|))$ (T3)** |
