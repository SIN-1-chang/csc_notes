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

## 5 课后作业题号（Burden & Faires 第 7 版 · 待补题解）

- `NA02_Ch2_B.ppt`：p.54 `#13, 15`；p.64 `#3`；p.65 `#19`
- `NA03_Ch2_B(2).ppt`：p.86 `#11`
