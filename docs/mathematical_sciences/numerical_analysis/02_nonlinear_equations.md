# Chapter 2: Solutions of Equations in One Variable（单变量方程求根）

!!! abstract
    Numerical Analysis | 第二章课堂整合笔记

    参考：`NA02_Ch2_B.ppt`、`NA03_Ch2_B(2).ppt`、Burden & Faires Ch 2。

## 0 本章研究的基本问题

- **基本问题**：给定一元连续函数 $f(x)$，求满足 **$f(p) = 0$** 的实根 $p$（通常无法写出求根公式，如 $x - \cos x = 0$ 或五次以上代数方程）。
- **核心矛盾**：**可靠性 vs. 收敛速度**——保证收敛的方法往往慢，飞快的方法往往对初值挑剔且怕导数为零或遇重根。
- **本章路线**：二分法（稳但慢） → 不动点迭代（统一分析收敛充要条件） → 牛顿法/割线法（利用导数或差商加速到二阶/超线性，再解决重根退化） → Aitken/Steffensen（给慢收敛序列“挂涡轮”）。

---

## 1 二分法 (Bisection Method)

设 $f \in C[a, b]$ 且 $f(a)f(b) < 0$。每次取中点 $p_n = a_n + \dfrac{b_n - a_n}{2}$（避免 $(a+b)/2$ 溢出或丢精度），保留函数值异号的一半区间：

![二分法区间折半收敛示意](assets/02/bisection_method.svg)

*图 2.1　二分法在异号区间 $[a_1, b_1]$ 上逐次折半逼近根 $p^*$*

* **误差界与最少迭代步数**：

$$
\lvert p_n - p \rvert \le \frac{b - a}{2^n} < \varepsilon \implies n > \log_2 \frac{b - a}{\varepsilon}
$$

* **优缺点**：100% 保证收敛，但速度慢（线性阶 $\approx 1/2$），且无法求偶数重根。

---

## 2 不动点迭代 (Fixed-Point Iteration)

将 $f(x) = 0$ 改写为等价形式 $x = g(x)$，构造迭代 $p_{n+1} = g(p_n)$。

* **存在唯一性与收敛定理（Theorem 2.3）**：若 $g \in C[a,b]$ 且
  1. **自映射**：对所有 $x \in [a,b]$，有 $g(x) \in [a,b]$；
  2. **压缩映射**：存在常数 $0 < k < 1$，使对所有 $x \in (a,b)$ 有 $\lvert g'(x)\rvert \le k < 1$；

  则 $g$ 在 $[a,b]$ 上存在**唯一不动点 $p$**，且对任意初值 $p_0 \in [a,b]$ 序列均收敛，并满足先验/后验误差界：

$$
\lvert p_n - p \rvert \le k^n \max\{p_0 - a, b - p_0\}, \qquad \lvert p_n - p \rvert \le \frac{k^n}{1 - k}\lvert p_1 - p_0\rvert
$$

![不动点迭代蛛网图收敛与发散对比](assets/02/fixed_point_cobweb.svg)

*图 2.2　不动点迭代：$\lvert g'(x)\rvert < 1$ 时向不动点收缩（左），$\lvert g'(x)\rvert > 1$ 时发散（右）*

!!! tip "期末高频考点：判断收敛区间与构造收敛格式"
    做题时一定要**同时验证两条**：① $g([a,b]) \subseteq [a,b]$；② $\max_{[a,b]} \lvert g'(x)\rvert < 1$。若原式发散，常用反函数法或松弛改写 $x = x - c f(x)$，选 $c$ 使 $1 - c f'(p) \approx 0$。

---

## 3 牛顿法、割线法与重根改进

### 3.1 牛顿-拉夫逊法 (Newton's Method)

由 $f(p) = 0$ 在 $p_{n}$ 处一阶泰勒展开得切线迭代公式：

$$
p_{n+1} = p_n - \frac{f(p_n)}{f'(p_n)} \qquad (f'(p_n) \neq 0)
$$

![牛顿法切线迭代几何示意](assets/02/newton_method.svg)

*图 2.3　牛顿法每次用当前点切线与 $x$ 轴交点作为下一近似根*

* **单根处二阶收敛**（$\lvert e_{n+1}\rvert \approx \dfrac{\lvert f''(p)\rvert}{2\lvert f'(p)\rvert}\lvert e_n\rvert^2$），有效数字每步大约翻倍！
* **失败情形**：初值离根过远、$f'(p_n) = 0$、或陷入循环振荡。

### 3.2 割线法 (Secant) 与试位法 (False Position)

当 $f'(x)$ 难以求解时，用差商代替导数得**割线法**（超线性收敛，阶 $\alpha = \dfrac{1+\sqrt{5}}{2} \approx 1.618$）：

$$
p_{n+1} = p_n - \frac{f(p_n)(p_n - p_{n-1})}{f(p_n) - f(p_{n-1})}
$$

**试位法**在此基础上强制维持两端点异号（收敛可靠但降为线性阶）。

### 3.3 收敛阶与重根修正

若 $\lim_{n\to\infty}\dfrac{\lvert p_{n+1}-p\rvert}{\lvert p_n-p\rvert^\alpha} = \lambda > 0$，称序列具有 **$\alpha$ 阶收敛**（$\alpha=1$ 线性，$\alpha=2$ 二次，$\alpha=1.618$ 超线性）。

当 $p$ 为 **$m$ 重根**（$f(p)=f'(p)=\dots=f^{(m-1)}(p)=0, \; f^{(m)}(p)\neq 0$）时，标准牛顿法退化为**线性收敛**！有两种恢复二阶收敛的办法：

1. **已知重数 $m$**：$p_{n+1} = p_n - m\dfrac{f(p_n)}{f'(p_n)}$；
2. **未知重数 $m$**（令 $\mu(x) = \dfrac{f(x)}{f'(x)}$，化重根为单根！）：

$$
p_{n+1} = p_n - \frac{f(p_n)f'(p_n)}{[f'(p_n)]^2 - f(p_n)f''(p_n)}
$$

---

## 4 加速收敛：Aitken $\Delta^2$ 与 Steffensen 方法

对任意线性收敛序列 $\{p_n\}$，定义前向差分 $\Delta p_n = p_{n+1} - p_n$，**Aitken $\Delta^2$ 加速**序列为：

$$
\hat{p}_n = p_n - \frac{(p_{n+1} - p_n)^2}{p_{n+2} - 2p_{n+1} + p_n}
$$

将其套入不动点迭代中，每步计算 $p_0^{(k)}, \; p_1^{(k)} = g(p_0^{(k)}), \; p_2^{(k)} = g(p_1^{(k)})$，再用 Aitken 公式生成下一轮起点 $p_0^{(k+1)}$，即为 **Steffensen 方法**——**无需导数即可实现二阶收敛**！

## 5 课后作业与典型例题精解（Burden & Faires 第 7 版）

> 对应课件作业：`p.54 #13, 15`；`p.64 #3`；`p.65 #19`；`p.86 #11`（另附体现重根二阶收敛证明思路的 `§2.4 #8`）。

<details markdown="1">
<summary>§2.1 #13（作业）　二分法精度步数上界与求解 $x^3 - x - 1 = 0$</summary>

**题目**：用定理 2.1 求在 $[1,2]$ 上用二分法将 $x^3 - x - 1 = 0$ 逼近至精度 $10^{-4}$ 所需的迭代步数上界，并求出该近似根。

**解答**：
1. 端点检验：$f(1) = -1 < 0$，$f(2) = 5 > 0$，且 $f$ 连续，故区间内有根。
2. 由误差界 $\dfrac{b-a}{2^n} = \dfrac{1}{2^n} < 10^{-4} \implies 2^n > 10^4 \implies n > 4\log_2 10 \approx 13.2877$，故至少需要 **$n = 14$ 步**。
3. 执行 14 步二分（$p_1 = 1.5, \; p_2 = 1.25, \; p_3 = 1.375, \dots$），得 **$p_{14} \approx 1.32477$**（真根 $p^* \approx 1.324718$，误差 $\approx 5\times 10^{-5} < 10^{-4}$）。

</details>

<details markdown="1">
<summary>§2.1 #15（作业）　反例：$\lvert p_n - p_{n-1}\rvert \to 0$ 不能保证序列收敛</summary>

**题目**：设 $p_n = \sum_{k=1}^n \dfrac{1}{k}$。证明 $\{p_n\}$ 发散，尽管 $\lim_{n\to\infty}(p_n - p_{n-1}) = 0$。

**解答**：相邻项差 $p_n - p_{n-1} = \dfrac{1}{n} \to 0$；但按柯西分组（调和级数）：

$$
p_{2^m} = 1 + \frac{1}{2} + \left(\frac{1}{3}+\frac{1}{4}\right) + \dots + \sum_{k=2^{m-1}+1}^{2^m}\frac{1}{k} > 1 + \frac{m}{2} \xrightarrow{m\to\infty} +\infty
$$

故 $\{p_n\}$ 发散。*启示*：数值停机准则仅看 $\lvert p_n - p_{n-1}\rvert < \varepsilon$ 有潜在风险，最好同时检查 $\lvert f(p_n)\rvert$ 或限制最大迭代步数。

</details>

<details markdown="1">
<summary>§2.2 #3（作业）　求 $21^{1/3}$ 的四种不动点格式收敛速度排序</summary>

**题目**：从 $p_0 = 1$ 出发求 $21^{1/3} \approx 2.7589$，比较四种不动点格式：(a) $g_a(x)=\frac{20x+21/x^2}{21}$；(b) $g_b(x)=x-\frac{x^3-21}{3x^2}$；(c) $g_c(x)=x-\frac{x^4-21x}{x^2-21}$；(d) $g_d(x)=(21/x)^{1/2}$。

**解答**（在不动点 $p = 21^{1/3}$ 处比较导数 $\lvert g'(p)\rvert$——越小收敛越快，$0$ 为二阶以上！）：
- **(a)** $g_a'(x) = \frac{20}{21} - \frac{2}{x^3} \implies g_a'(p) = \frac{20}{21} - \frac{2}{21} = \frac{18}{21} \approx \mathbf{0.857}$（线性收敛，慢）；
- **(b)** 牛顿法：$g_b'(p) = \mathbf{0}$（**二阶收敛，最快！**）；
- **(c)** $g_c(p)=p$ 但 $g_c'(p) = 1 - \frac{3p^3}{p^2-21} \approx \mathbf{5.71}$（$\lvert g_c'(p)\rvert > 1$，**发散！**）；
- **(d)** $g_d'(x) = -\frac{1}{2}\sqrt{21}x^{-3/2} \implies g_d'(p) = \mathbf{-0.5}$（振荡线性收敛，比 (a) 快）。

**收敛排序**：**(b) > (d) > (a)**，而 **(c) 不收敛**。

</details>

<details markdown="1">
<summary>§2.2 #19（作业）　证明巴比伦开方迭代对任意 $x_0 > 0$ 收敛到 $\sqrt{2}$</summary>

**题目**：用不动点定理（Theorem 2.3）分析 $g(x) = \dfrac{1}{2}x + \dfrac{1}{x}$，说明对任意 $x_0 > 0$ 序列均收敛至 $\sqrt{2}$。

**解答**：
1. 对任意 $x_0 > 0$，由均值不等式得 $x_1 = \frac{x_0}{2} + \frac{1}{x_0} \ge 2\sqrt{\frac{1}{2}} = \sqrt{2}$。
2. 考察区间 $I = [\sqrt{2}, b]$（取任意 $b \ge x_1$）：
   - **自映射**：当 $x \ge \sqrt{2}$ 时，$g'(x) = \frac{1}{2} - \frac{1}{x^2} \ge 0$（单调递增），故 $\sqrt{2} = g(\sqrt{2}) \le g(x) \le g(b) = \frac{b}{2} + \frac{1}{b} \le b$（因 $b \ge \sqrt{2} \iff b/2 \ge 1/b$）！
   - **压缩映射**：在 $I$ 上 $0 \le g'(x) = \frac{1}{2} - \frac{1}{x^2} < \frac{1}{2} < 1$（取 $k = \frac{1}{2}$）！
3. 由 Theorem 2.3，$x_n \to \sqrt{2}$ 必对**所有 $x_0 > 0$** 成立（且 $g'(\sqrt{2}) = 0$，实为牛顿法二阶收敛）。

</details>

<details markdown="1">
<summary>§2.4 #11（作业）　三阶收敛不动点格式证明（$g'(p) = g''(p) = 0$）</summary>

**题目**：证明若 $f(p)=0, \; f'(p)\neq 0$，迭代格式

$$
g(x) = x - \frac{f(x)}{f'(x)} - \frac{f''(x)}{2f'(x)}\left[\frac{f(x)}{f'(x)}\right]^2
$$

满足 $g'(p) = g''(p) = 0$，从而具有三阶收敛（$\alpha = 3$）。

**证明**：令 $u(x) = \dfrac{f(x)}{f'(x)}$，则 $g(x) = x - u(x) - \dfrac{f''(x)}{2f'(x)}u(x)^2$。注意在根 $p$ 处 $u(p) = 0$，且：

$$
u'(x) = 1 - \frac{f(x)f''(x)}{[f'(x)]^2} \implies u'(p) = 1, \qquad u''(p) = -\frac{f'(p)f''(p)}{[f'(p)]^2} = -\frac{f''(p)}{f'(p)}
$$

对 $g(x)$ 求一阶、二阶导并代入 $x = p$（所有含 $u(p)$ 的项全归零！）：
- $g'(p) = 1 - u'(p) - 0 = 1 - 1 = \mathbf{0}$；
- $g''(p) = -u''(p) - \dfrac{f''(p)}{f'(p)}[u'(p)]^2 = -\left(-\dfrac{f''(p)}{f'(p)}\right) - \dfrac{f''(p)}{f'(p)} = \mathbf{0}$。

由泰勒展开 $p_{n+1} - p = g(p_n) - g(p) = \dfrac{g'''(\xi_n)}{6}(p_n - p)^3$，故为**三阶收敛**。

</details>

<details markdown="1">
<summary>拓展练习 §2.4 #8（未布置但极典型）　已知重数 $m$ 的修正牛顿法二阶收敛证明</summary>

**题目**：若 $p$ 是 $f$ 的 $m$ 重根，证明 $g(x) = x - m\dfrac{f(x)}{f'(x)}$ 满足 $g'(p) = 0$。

**证明**：写 $f(x) = (x - p)^m q(x)$（其中 $q(p) \neq 0$），则 $f'(x) = m(x-p)^{m-1}q(x) + (x-p)^m q'(x)$。代入化简：

$$
g(x) = x - \frac{m(x-p)q(x)}{mq(x) + (x-p)q'(x)} \implies g'(p) = 1 - \frac{mq(p)}{mq(p)} = \mathbf{0}
$$

故在 $m$ 重根附近恢复**二阶收敛**。

</details>
