# V13.1 — Алгебра, знаки и полная рекурсия до степени 4

## 1. Исправление знаков V10–V12

### 1.1 Локальное двухмасштабное уравнение

Исходное уравнение Шрёдингера:
$$\psi''(u) + \left[\frac{g}{1+u^2} - p^2\right]\psi(u) = 0, \qquad g = \frac{1}{4} + s^2 > \frac{1}{4},\quad \alpha_\tau = \frac{1}{2} + q,\quad q = \tau\mathrm{i}s\ (\tau=\pm 1).$$
При замене переменных $x = u^{-2}$, $y = p^2 u^2$, $t = \log u$, $\psi(u) = u^{\alpha_\tau} F_\tau(x,y,t)$ оператор Эйлера $\mathscr{D} = -2x\partial_x + 2y\partial_y + \partial_t$ совпадает с $u\partial_u$, так что
$$u^2\psi''(u) = u^{\alpha_\tau}\big(\mathscr{D}^2 + 2q\mathscr{D} - g\big)F_\tau.$$
Умножая уравнение Шрёдингера на $u^{2-\alpha_\tau}$ и используя $\frac{gu^2}{1+u^2} = \frac{g}{1+x}$, $p^2 u^2 = y$:
$$\big(\mathscr{D}^2 + 2q\mathscr{D}\big)F_\tau + \left(\frac{g}{1+x} - g - y\right)F_\tau = 0,$$
откуда перенос потенциального члена в правую часть **меняет знак** по сравнению с ошибочной записью V11 (`iopjournal-template.tex`, строки 130 и 139):
$$\mathscr{L}_\tau F_\tau = \left(g - \frac{g}{1+x} + y\right)F_\tau = \left(\frac{gx}{1+x} + y\right)F_\tau = \left(\sum_{m=1}^{\infty} (-1)^{m-1} g x^m + y\right)F_\tau, \qquad \mathscr{L}_\tau := \mathscr{D}^2 + 2q\mathscr{D}.$$

### 1.2 Знак внешнего оператора Вольтерры

Для $L_B = \partial_z^2 + \frac{g}{z^2} - 1$, $f_0 = \sqrt{z}K_{\mathrm{i}s}(z)$, $h_0 = \sqrt{z}I_{\mathrm{i}s}(z)$ с вронскианом $W(f_0,h_0) = f_0 h_0' - f_0' h_0 = 1$ и ядром Грина $G_O(z,t) = f_0(z)h_0(t) - h_0(z)f_0(t)$ имеем $G_O(z,z)=0$ и $\partial_z G_O(z,t)\big|_{t=z} = -W(f_0,h_0) = -1$. Поэтому для
$$(T_p v)(z) := -\int_z^\infty G_O(z,t)\Delta_p(t)v(t)\,dt, \qquad \Delta_p(t) = \frac{g}{t^2+p^2} - \frac{g}{t^2} = -\frac{gp^2}{t^2(t^2+p^2)},$$
дифференцирование даёт $L_B(T_p v)(z) = -\Delta_p(z)v(z)$, т.е. уравнение $L_B f = -\Delta_p f$ при $f/f_0\to 1$ ($z\to\infty$) эквивалентно $f = f_0 + T_p f$. В V11 строка 207 содержала знак «$-$» перед интегралом, а строка 209 определяла $T_p$ со знаком «$+$» (несогласованное определение $T_p$).

---

## 2. Явная рекурсия до полной степени $j+k \le 4$

Разложение $F_\tau(x,y,t) = \sum_{j,k\ge 0} P_{jk,\tau}(t) x^j y^k$ с соглашением $P_{r,s,\tau}\equiv 0$ при $r<0$ или $s<0$ и нормировкой $P_{00,\tau}=1$ даёт:
$$\big[(\partial_t + 2(k-j))^2 + 2q(\partial_t + 2(k-j))\big]P_{jk,\tau}(t) = \sum_{m=1}^{j} (-1)^{m-1} g P_{j-m,k,\tau}(t) + P_{j,k-1,\tau}(t).$$

- **Спектр нерезонансного оператора при постоянной $t$-степени:** $\lambda_{jk,\tau} = 4(k-j)(k-j+q)$. При $q=\tau\mathrm{i}s\neq 0$ и $j+k \le 4$: $\lambda_{jk,\tau}=0 \iff j=k$, т.е. резонанс возникает **только** на диагоналях $(0,0)$, $(1,1)$ и $(2,2)$, а на степени 3 резонансов нет.
- **Свобода выбора однородных постоянных:** при $j=k\in\{1,2\}$ уравнение $P_{jj,\tau}'' + 2q P_{jj,\tau}' = \mathrm{RHS}_{jj}$ имеет одномерное ядро постоянных (второе линейно независимое решение $e^{-2qt}$ переносит амплитуду в противоположную ветвь $u^{\alpha_{-\tau}}$ и фиксируется граничной/асимптотической связью). Выделяя константы $D_\tau^{(1)} = P_{11,\tau}(0)$ и $D_\tau^{(2)} = P_{22,\tau}(0)$, все полиномы $P_{jk,\tau}(t)$ при $j+k\le 4$ удовлетворяют точной мультипликативной структуре:
  $$F_\tau^{(4)}(x,y,t; D_\tau^{(1)}, D_\tau^{(2)}) \equiv \big(1 + D_\tau^{(1)} xy + D_\tau^{(2)} x^2 y^2\big)\, F_{\tau,0}^{(4)}(x,y,t) \pmod{\text{deg}\ge 5}.$$

### Ключевые замкнутые коэффициенты (проверены в `recurrence_degree4.py`)
- Степень 1: $a_\tau = P_{10,\tau} = \frac{g}{4(1-q)}$, $b_\tau = P_{01,\tau} = \frac{1}{4(1+q)}$.
- Степень 2: $d_\tau = P_{20,\tau} = \frac{g(a_\tau-1)}{8(2-q)}$, $e_\tau = P_{02,\tau} = \frac{b_\tau}{8(2+q)}$, $P_{11,\tau}(t) = c_\tau t + D_\tau^{(1)}$, где
  $$c_\tau = \frac{a_\tau + g b_\tau}{2q} = -\frac{\tau\mathrm{i}g}{4s(1+s^2)}.$$
- Степень 3 (нет $t^2$, нет нового резонанса):
  - $f_{30,\tau} = \frac{g(d_\tau - a_\tau + 1)}{12(3-q)}$, $f_{03,\tau} = \frac{e_\tau}{12(3+q)}$,
  - $P_{21,\tau}(t) = \alpha_{21,\tau} t + \beta_{21,\tau} + a_\tau D_\tau^{(1)}$, где $\alpha_{21,\tau} = a_\tau c_\tau$, $\beta_{21,\tau} = \frac{d_\tau - g b_\tau - 2(-2+q)\alpha_{21,\tau}}{4(1-q)}$,
  - $P_{12,\tau}(t) = \alpha_{12,\tau} t + \beta_{12,\tau} + b_\tau D_\tau^{(1)}$, где $\alpha_{12,\tau} = b_\tau c_\tau$, $\beta_{12,\tau} = \frac{g e_\tau - 2(2+q)\alpha_{12,\tau}}{4(1+q)}$.
- Степень 4 (все 5 мономов):
  - $P_{40,\tau}, P_{04,\tau}$ не зависят от $t$ и $D_\tau^{(m)}$;
  - $P_{31,\tau}(t) = \alpha_{31,\tau} t + \beta_{31,\tau}(D_\tau^{(1)})$ с $\alpha_{31,\tau} = d_\tau c_\tau$ (нет $t^2$);
  - $P_{13,\tau}(t) = \alpha_{13,\tau} t + \beta_{13,\tau}(D_\tau^{(1)})$ с $\alpha_{13,\tau} = e_\tau c_\tau$ (нет $t^2$);
  - $P_{22,\tau}(t) = C_{22,2,\tau} t^2 + \big(C_{22,1,\tau}^{(0)} + c_\tau D_\tau^{(1)}\big) t + D_\tau^{(2)}$, где
    $$C_{22,2,\tau} = \frac{g\alpha_{12,\tau} + \alpha_{21,\tau}}{4q} = \frac{1}{2}c_\tau^2 = -\frac{g^2}{32 s^2 (1+s^2)^2} \in \mathbb{R}$$
    (вещественно и не зависит от $\tau$).

### Различие между степенью по $(x,y)$ и порядком по $p$ при $U = p^{-1/2}$
При сшивке $U = p^{-1/2}$ имеем $x = U^{-2} = p$, $y = p^2 U^2 = p$, $t = \log U = -\frac{1}{2}\log p$, так что каждый моном $x^j y^k t^\ell$ имеет порядок $p^{j+k} |\log p|^\ell$. Напротив, по внешним переменным $z = p u$ сдвиг $\log z = t + \log p$ вносит степени $L = \log p$, порождая при сшивке смешанные вклады $p^{j+k} (\log p)^m (\log U)^{\ell-m}$.

---

## 3. Исправление фазового условия V11

При $a_{I,\tau}, a_{O,\tau}$ полагаем $Z(p) := a_{I,-}(p)\, a_{O,+}(p)$ и $Z_0(p) := \mathcal{A}_{\sigma,-}(s)\, C_+(s)\, p^{\mathrm{i}s}$. Тогда $\det(\bm a_I,\bm a_O) = Z(p) - \overline{Z(p)} = 2\mathrm{i}\,|Z(p)|\,\sin(\arg Z(p))$.
Используя входную ведущую теорему Ишханяна (2026) — $p_{n,\sigma}/p_{n,\sigma}^{(0)} \to 1$ при $n\to\infty$ с фиксированной непрерывной ветвью $\theta_\sigma(s) = \arg(\Gamma(\mathrm{i}s)/\mathcal{A}_{\sigma,-}(s))$ ($\theta_0(0^+)=0$, $\theta_1(0^+)=-\pi$):
1. Поскольку $C_+ = \overline{C_-} = \frac{1}{2}\overline{\Gamma(\mathrm{i}s)}2^{-\mathrm{i}s}$, выполнено точное тождество
   $$\arg(\mathcal{A}_{\sigma,-}(s)C_+(s)) \equiv -\theta_\sigma(s) - s\log 2 \pmod{2\pi},$$
   и в точке $p_0 = 2\exp\big(\frac{\theta_\sigma(s)-\pi n}{s}\big)$ ведущая фаза равна $\arg Z_0(p_0) \equiv k_n \pi$ с целым индексом $k_n = -n$ (исправление опечатки $k_n = -\pi n$ в строке 249 V11).
2. На точных собственных значениях $p_*$ при выборе непрерывной ветви аргумента отношения $\arg(Z(p_*)/Z_0(p_*))$ вблизи $0$:
   $$\arg Z(p_*) - k_n\pi = s\log\frac{p_*}{p_0} + \arg\frac{Z(p_*)}{Z_0(p_*)},$$
   и оценка $|\sin(\arg Z(p_*))| \le C_{g,\sigma} p_*^4 (1+|L|)$ (с учётом $|\theta| \le \frac{\pi}{2}|\sin\theta|$ при $|\theta|\le\pi/2$ и $|Z(p_*)| \ge \frac{1}{2}|\mathcal{A}_\sigma||C_-| > 0$) даёт непосредственно $\arg Z(p_*) - k_n\pi = \mathcal{O}_{g,\sigma}(p_*^4(1+|L|))$ (исправление ошибочной строки 251 V11, вычитавшей $\arg(\mathcal{A}_{\sigma,-}C_+) + s\log p_*$).
