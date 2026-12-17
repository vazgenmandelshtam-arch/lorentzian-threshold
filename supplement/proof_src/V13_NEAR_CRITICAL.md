# V13.5 — Околокритический предел $s \downarrow 0$ ($g = \frac{1}{4} + s^2$)

**Статус:** Аналитически доказано для обеих чётностей $\sigma \in \{0,1\}$ и подтверждено численно (`data/near_critical.csv`, невязка сходится к $0$ как $\mathcal{O}(s^2)$, неопределённость квадратуры $\le 5.4\times 10^{-27}$ на всей сетке $s \in [10^{-5}, 0.2]$). Равномерность по $s\downarrow 0$ для спектральной теоремы T1–T3 остаётся **OPEN** (не доказана; основная спектральная теорема формулируется при фиксированном $g > 1/4$).

---

## 1. Теорема о пределе нормированного интеграла

**Утверждение.** Для $\sigma \in \{0,1\}$ при $g = \frac{1}{4} + s^2$, $s \to 0^+$:
$$\lim_{s\downarrow 0} \frac{\mathcal{I}_\sigma(s^2 + \tfrac{1}{4})}{|\mathcal{A}_\sigma(s)|^2} = \frac{3}{4}\log 2 - \frac{3}{8} + (-1)^{\sigma+1}\frac{\pi}{8}.$$

### Аналитическое доказательство

Разложение интеграла с конечной частью при фиксированном $s > 0$ имеет вид
$$\frac{\mathcal{I}_\sigma(g)}{|\mathcal{A}_\sigma(s)|^2} = \frac{1}{|\mathcal{A}_\sigma(s)|^2}\int_0^1 \phi_{0,\sigma}(u;s)^2\,du - \frac{\Pi_\sigma(1;s)}{|\mathcal{A}_\sigma(s)|^2} + \int_1^\infty \frac{\phi_{0,\sigma}(u;s)^2 - S_\sigma(u;s)}{|\mathcal{A}_\sigma(s)|^2}\,du.$$

1. **Асимптотика коэффициента связи $\mathcal{A}_\sigma(s)$ при $s\downarrow 0$.**  
   Из точного определения
   $$\mathcal{A}_\sigma(s) = \frac{\Gamma(\sigma+\tfrac{1}{2})\,\Gamma(-\mathrm{i}s)}{\Gamma(a_1 - \mathrm{i}s/2)\,\Gamma(a_2 - \mathrm{i}s/2)}, \qquad a_1 = \frac{\sigma-\tfrac{1}{2}}{2},\quad a_2 = \frac{\sigma+\tfrac{3}{2}}{2},$$
   имеем $|\mathcal{A}_\sigma(s)|^2 \asymp s^{-2} \to +\infty$. Используя $\Gamma(-\mathrm{i}s)/\Gamma(\mathrm{i}s) = -\Gamma(1-\mathrm{i}s)/\Gamma(1+\mathrm{i}s) = -\exp(2\mathrm{i}\gamma_E s + \mathcal{O}(s^3))$ и вещественность $\Gamma(z)$ при $z\in\mathbb{R}\setminus\mathbb{Z}_{\le 0}$ ($\frac{\Gamma(a_j+\mathrm{i}s/2)}{\Gamma(a_j-\mathrm{i}s/2)} = \exp(\mathrm{i}s\Psi(a_j) + \mathcal{O}(s^3))$):
   $$\frac{\mathcal{A}_\sigma(s)^2}{|\mathcal{A}_\sigma(s)|^2} = \frac{\mathcal{A}_\sigma(s)}{\overline{\mathcal{A}_\sigma(s)}} = -\exp\!\big(\mathrm{i}s c_\sigma + \mathcal{O}(s^3)\big), \qquad c_\sigma := 2\gamma_E + \Psi(a_1) + \Psi(a_2).$$
   Из $\Psi(z+1)=\Psi(z)+\frac{1}{z}$, формулы отражения $\Psi(\frac{3}{4})-\Psi(\frac{1}{4})=\pi\cot(\frac{\pi}{4})=\pi$ и формулы удвоения $\Psi(\frac{1}{4})+\Psi(\frac{3}{4}) = 2\Psi(\frac{1}{2})-2\log 2 = -2\gamma_E - 6\log 2$:
   - для $\sigma=0$ ($a_1=-\frac{1}{4}, a_2=\frac{3}{4}$): $\Psi(-\frac{1}{4}) = \Psi(\frac{3}{4})+4$, $\Psi(\frac{3}{4}) = -\gamma_E - 3\log 2 + \frac{\pi}{2} \implies c_0 = 4 - 6\log 2 + \pi$;
   - для $\sigma=1$ ($a_1=\frac{1}{4}, a_2=\frac{5}{4}$): $\Psi(\frac{5}{4}) = \Psi(\frac{1}{4})+4$, $\Psi(\frac{1}{4}) = -\gamma_E - 3\log 2 - \frac{\pi}{2} \implies c_1 = 4 - 6\log 2 - \pi$.
   Таким образом, $c_\sigma = 4 - 6\log 2 + (-1)^\sigma \pi$.

2. **Точный вклад $-\Pi_\sigma(1;s)/|\mathcal{A}_\sigma(s)|^2$.**  
   При $g = \frac{1}{4} + s^2$ и $a_- = \frac{g}{4(1+\mathrm{i}s)} = \frac{1}{16}(1 - \mathrm{i}s + \mathcal{O}(s^2))$:
   $$\frac{1}{2-2\mathrm{i}s} + \frac{2a_-}{-2\mathrm{i}s} = \frac{1}{2} + \frac{\mathrm{i}}{16 s} + \frac{1}{16} + \mathcal{O}(s).$$
   Умножая на $2\mathcal{A}_\sigma^2/|\mathcal{A}_\sigma|^2 = -2(1+\mathrm{i}s c_\sigma + \mathcal{O}(s^2))$ и беря действительную часть (сингулярный член $-\frac{\mathrm{i}}{8s}$ чисто мнимый и сокращается тождественно), находим:
   $$\frac{\Pi_\sigma(1;s)}{|\mathcal{A}_\sigma(s)|^2} = 1 + 2\Re\!\left[-(1+\mathrm{i}s c_\sigma)\left(\frac{1}{2}+\frac{\mathrm{i}}{16s}+\frac{1}{16}\right)+\mathcal{O}(s)\right] = -\frac{1}{8} + \frac{c_\sigma}{8} + \mathcal{O}(s) = \frac{3}{8} - \frac{3}{4}\log 2 + (-1)^\sigma\frac{\pi}{8} + \mathcal{O}(s).$$
   Следовательно, $-\Pi_\sigma(1;s)/|\mathcal{A}_\sigma(s)|^2 \to \frac{3}{4}\log 2 - \frac{3}{8} + (-1)^{\sigma+1}\frac{\pi}{8}$.

3. **Обращение в нуль компактного интеграла $\int_0^1$.**  
   На $[0,1]$ решение $\phi_{0,\sigma}(u;s)$ аналитически зависит от $g=\frac{1}{4}+s^2$ (слияние показателей $\frac{1}{2}\pm\mathrm{i}s$ происходит только при $u\to\infty$), поэтому $\int_0^1 \phi_{0,\sigma}(u;s)^2\,du = \mathcal{O}(1)$ и после деления на $|\mathcal{A}_\sigma(s)|^2 \asymp s^{-2}$ даёт $\mathcal{O}(s^2)\to 0$.

4. **Равномерная мажоранта и обоснование перестановки пределов на $[1,\infty)$.**  
   В области $s\log u = \mathcal{O}(1)$ сами величины $\phi_{0,\sigma}^2$ и $S_\sigma$ имеют логарифмический рост, однако их нормированная **разность** контролируется равномерно. Пусть $\psi_-(u;s)$ — точное решение Йоста нулевой энергии при $u\ge 1$, удовлетворяющее
   $$\tilde\psi(u;s) := u^{-1/2+\mathrm{i}s}\psi_-(u;s) = 1 + \int_u^\infty v e^{-\mathrm{i}s\log(v/u)}\frac{\sin(s\log(v/u))}{s}\frac{g}{v^2(1+v^2)}\tilde\psi(v;s)\,dv.$$
   Так как $\left|\frac{\sin(s\log(v/u))}{s}\right| \le \log\frac{v}{u}$ **равномерно по всем $s>0$** при $1\le u\le v$, интегральный оператор мажорируется равномерным ядром $\frac{g\log(v/u)}{v^3}$ с $L^1$-нормой $\frac{g}{4u^2}$. Выделяя первую итерацию на $\frac{g}{v^4}$, получаем
   $$\tilde\psi(u;s) = 1 + a_-(s) u^{-2} + r(u;s), \qquad |r(u;s)| \le C u^{-4}\quad\text{равномерно по } u\ge 1,\ s\in(0,1],$$
   причём для каждого фиксированного $u\ge 1$ выполнено $\psi_-(u;s)\to\psi_-(u;0)\in\mathbb{R}$ при $s\downarrow 0$.  
   Из $\phi_{0,\sigma}(u;s) = 2\Re(\mathcal{A}_\sigma(s)\psi_-(u;s))$ вычитание $S_\sigma(u;s)/|\mathcal{A}_\sigma(s)|^2$ тождественно сокращает все вклады порядка $u$ и $u^{-1}$ при каждом $s>0$, оставляя лишь равномерно интегрируемый остаток:
   $$\left|\frac{\phi_{0,\sigma}(u;s)^2 - S_\sigma(u;s)}{|\mathcal{A}_\sigma(s)|^2}\right| \le C u^{-3} \in L^1([1,\infty)), \qquad \forall s\in(0,1],\ u\ge 1.$$
   В то же время поточечно при фиксированном $u\ge 1$ из $\mathcal{A}_\sigma^2/|\mathcal{A}_\sigma|^2 \to -1$ и вещественности $\psi_-(u;0), a_\pm(0)=\frac{1}{16}$ оба члена $\phi_{0,\sigma}^2/|\mathcal{A}_\sigma|^2$ и $S_\sigma/|\mathcal{A}_\sigma|^2$ стремятся к нулю ($-2\psi_-(u;0)^2 + 2\psi_-(u;0)^2 = 0$). По теореме Лебега о мажорируемой сходимости интеграл по $[1,\infty)$ стремится к $0$. $\square$

---

## 2. Поведение $A(g)$ и $B_\sigma(g)$ при $s\downarrow 0$

- $A(g) = \frac{1/4 + s^2}{4s^2(1+s^2)} = \frac{1}{16 s^2} + \frac{3}{16(1+s^2)} = \frac{1}{16 s^2} + \frac{3}{16} + \mathcal{O}(s^2)$.
- $\Re\Psi(-1+\mathrm{i}s) = 1 - \gamma_E + \mathcal{O}(s^2)$ (так как $\Psi(-1+z) = \Psi(1+z) - \frac{1}{z} - \frac{1}{z-1}$).
- Так как $\mathcal{I}_\sigma/|\mathcal{A}_\sigma|^2$ имеет конечный предел $L_\sigma = \frac{3}{4}\log 2 - \frac{3}{8} + (-1)^{\sigma+1}\frac{\pi}{8}$, из определения $B_\sigma(g)$ сразу следует асимптотика с **ненулевым ведущим коэффициентом**:
  $$\lim_{s\downarrow 0} s^2 B_\sigma(s^2+\tfrac{1}{4}) = -\frac{1}{4}\left[L_\sigma + \frac{1}{4}\left(\log 2 - \frac{1}{2} + 1 - \gamma_E\right) - \frac{1}{4}\right] = -\frac{1}{4}\left[\log 2 - \frac{1}{2} - \frac{\gamma_E}{4} + (-1)^{\sigma+1}\frac{\pi}{8}\right],$$
  что численно составляет $+0.0859639543$ ($\sigma=0$) и $-0.1103855865$ ($\sigma=1$).

---

## 3. Численная проверка (`near_critical_check.py`, `data/near_critical.csv`)

Квадратура `gauss-legendre` (`tmax=14`, `dps=45..60`) против `tanh-sinh` (`tmax=16`, `dps=60..75`):

| $s$ | $\sigma$ | $\mathcal{I}_\sigma/|\mathcal{A}_\sigma|^2$ | Разность с пределом | Разность $/ s^2$ | Неопределённость | $s^2 B_\sigma(g)$ |
|---|---|---|---|---|---|---|
| $0.2$ | $0$ | $-0.1660891827$ | $+8.175\times 10^{-2}$ | $2.04374$ | $1.69\times 10^{-27}$ | $+0.06505574$ |
| $0.2$ | $1$ | $+0.5615199008$ | $+2.396\times 10^{-2}$ | $0.59901$ | $1.17\times 10^{-30}$ | $-0.11684653$ |
| $0.1$ | $0$ | $-0.2266775048$ | $+2.116\times 10^{-2}$ | $2.11612$ | $4.97\times 10^{-27}$ | $+0.08061966$ |
| $0.1$ | $1$ | $+0.5437181055$ | $+6.159\times 10^{-3}$ | $0.61586$ | $5.41\times 10^{-27}$ | $-0.11197924$ |
| $0.05$ | $0$ | $-0.2425013286$ | $+5.337\times 10^{-3}$ | $2.13495$ | $1.89\times 10^{-27}$ | $+0.08462038$ |
| $0.05$ | $1$ | $+0.5391100443$ | $+1.551\times 10^{-3}$ | $0.62023$ | $2.70\times 10^{-27}$ | $-0.11078247$ |
| $0.025$ | $0$ | $-0.2465013827$ | $+1.337\times 10^{-3}$ | $2.13970$ | $5.20\times 10^{-28}$ | $+0.08562759$ |
| $0.025$ | $1$ | $+0.5379478000$ | $+3.883\times 10^{-4}$ | $0.62133$ | $7.91\times 10^{-28}$ | $-0.11048471$ |
| $0.0125$ | $0$ | $-0.2475041817$ | $+3.345\times 10^{-4}$ | $2.14089$ | $1.33\times 10^{-28}$ | $+0.08587983$ |
| $0.0125$ | $1$ | $+0.5376565935$ | $+9.713\times 10^{-5}$ | $0.62161$ | $2.06\times 10^{-28}$ | $-0.11041036$ |
| $10^{-5}$ | $0$ | $-0.2478386961$ | $+2.141\times 10^{-10}$ | $2.14129$ | $8.59\times 10^{-35}$ | $+0.08596395$ |
| $10^{-5}$ | $1$ | $+0.5375594672$ | $+6.217\times 10^{-11}$ | $0.62170$ | $1.33\times 10^{-34}$ | $-0.11038559$ |

---

## 4. Статус равномерной асимптотики по $s \downarrow 0$ (`OPEN`)

Малость величины $p_0\sqrt{|\log p_0|}/s$ является необходимым масштабным условием ($A p_0^2 |\log p_0| \sim \frac{p_0^2 |\log p_0|}{16s^2} \ll 1$ требует $p_0\sqrt{|\log p_0|} \ll s$), но **не доказывает** равномерности остатка $\mathcal{O}(s^{-4}p_0^4\log^2 p_0)$ в T1–T3: в оценках Volterra $\|p^2\mathcal{K}_I\|_{I,U}\le \frac{N_g^2}{2s}p$ и при обращении $M^{(3)}(p)$ ($\|(M^{(3)})^{-1}\|_\infty \le \frac{1+\sqrt{g}}{s}$) присутствуют дополнительные факторы $s^{-1}$ (включая зависимость $\theta_\sigma(s)$ и порога $p < p_g$), которые не проконтролированы равномерно при $s\downarrow 0$. Поэтому все спектральные теоремы V13 сформулированы строго при **фиксированном $g > 1/4$**, а неподтверждённое заявление о равномерной области применимости должно быть исключено из будущей статьи.
