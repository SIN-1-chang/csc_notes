# Chapter 5: Initial-Value Problems for ODEs（常微分方程初值问题）

!!! abstract
    Numerical Analysis | 第五章课堂整合笔记

    参考：`NA12_Ch5_B.ppt`、`NA14_Ch5_B(3).ppt`、`NA15_Ch5_B.pptx`、Burden & Faires Ch 5。

## 0 本章研究的基本问题

- **基本问题**：已知微分方程 $y'(t) = f(t, y)$ 与初值 $y(a) = \alpha$，在无法求出解析通解时，如何在离散时间网格 $t_0 < t_1 < \dots < t_N$ 上一步步推算出近似解 $w_i \approx y(t_i)$？
- **核心矛盾**：**单步精度、计算量（$f$ 求值次数）与数值稳定性**三角权衡——高阶显式方法看似很准，但在**刚性方程**面前只要步长稍大，误差就会指数爆炸。
- **本章路线**：Lipschitz 适定性（确认问题本身值得算） → 欧拉/高阶 Taylor/Runge–Kutta（单步内采样多点斜率提精度） → Adams 多步法与预测-校正（复用历史斜率省计算量） → 绝对稳定域分析（用隐式方法驯服刚性方程）。

---

## 1 适定性与单步法：Euler、Taylor 与 Runge–Kutta

考虑初值问题 $y'(t) = f(t, y), \; a \le t \le b, \; y(a) = \alpha$。若 $f$ 对 $y$ 满足 **Lipschitz 条件** $\lvert f(t,y_1) - f(t,y_2)\rvert \le L\lvert y_1 - y_2\rvert$，则解存在、唯一且对初值稳定（**适定 well-posed**）。

![欧拉法与 RK 多斜率加权示意](assets/09/euler_vs_rk.svg)

*图 9.1　欧拉法仅用左端点切线斜率，而 Runge–Kutta 法通过多点斜率加权大幅降低局部截断误差*

| 方法 | 迭代公式（$w_{i+1} = w_i + h\Phi$） | 局部截断误差 $\tau_{i+1}$ | 全局误差阶 |
| :--- | :--- | :---: | :---: |
| **显式欧拉 (Forward Euler)** | $w_{i+1} = w_i + h f(t_i, w_i)$ | $O(h)$ | $O(h)$ |
| **隐式欧拉 (Backward Euler)** | $w_{i+1} = w_i + h f(t_{i+1}, w_{i+1})$ | $O(h)$ | $O(h)$ |
| **改进欧拉 (Heun / Trapezoidal)** | $w_{i+1} = w_i + \dfrac{h}{2}[f(t_i,w_i) + f(t_{i+1}, w_i + hf_i)]$ | $O(h^2)$ | $O(h^2)$ |
| **经典四阶 RK (RK4)** | $w_{i+1} = w_i + \dfrac{1}{6}(k_1 + 2k_2 + 2k_3 + k_4)$ | $O(h^4)$ | $O(h^4)$ |

其中 RK4 为：

$$
\begin{aligned}
k_1 &= h f(t_i, w_i), & k_2 &= h f(t_i + \tfrac{h}{2}, w_i + \tfrac{1}{2}k_1), \\
k_3 &= h f(t_i + \tfrac{h}{2}, w_i + \tfrac{1}{2}k_2), & k_4 &= h f(t_i + h, w_i + k_3).
\end{aligned}
$$

* **高阶 Taylor 法**：需手动对 $f(t, y)$ 求全导数 $f', f'', \dots$；RK 法通过多点函数求值匹配泰勒展开，**免求偏导**即可达同阶精度。
* **高阶 ODE 与方程组**：通过引入 $u_1 = y, \; u_2 = y', \dots, u_m = y^{(m-1)}$ 降阶为一阶矢量系统 $\vec{u}' = \vec{F}(t, \vec{u})$ 直接套用上述方法。

---

## 2 多步法与计算量对比 (Adams Multistep Methods)

* **显式 Adams–Bashforth（AB）**：仅利用前 $m$ 步已知值（无需解方程，每步仅新增 **1 次 $f$ 求值**！）。
  - 2 步 AB：$w_{i+1} = w_i + \dfrac{h}{2}[3f_i - f_{i-1}]$（$O(h^2)$）。
  - 4 步 AB：$w_{i+1} = w_i + \dfrac{h}{24}[55f_i - 59f_{i-1} + 37f_{i-2} - 9f_{i-3}]$（$O(h^4)$）。
* **隐式 Adams–Moulton（AM）**：含 $f_{i+1}$，常与 AB 搭配构成**预测-校正法（Predictor–Corrector）**。
  - 2 步 AM（梯形）：$w_{i+1} = w_i + \dfrac{h}{2}[f_{i+1} + f_i]$（$O(h^2)$）。
* **CC98 高频对比**：同为 4 阶精度，**RK4 每步需 4 次 $f$ 求值**（自启动）；**4 阶 AB 多步法启动后每步仅需 1 次 $f$ 求值**（效率约高 4 倍，但需要 RK4 启动！）。
* **待定系数法求最高阶**：将 $y(t_{i+1})$ 与各 $f(t_{i-k}, y(t_{i-k})) = y'(t_{i-k})$ 在 $t_i$ 处作泰勒展开，令低阶幂系数全为零即可反解待定权重。

---

## 3 稳定性、绝对稳定域与刚性方程 (Stability & Stiff ODEs)

用标准测试方程 **$y' = \lambda y$**（$\mathrm{Re}(\lambda) < 0$），记 **$H = \lambda h$**。将数值方法代入后写成误差递推 $e_{i+1} = Q(H) e_i$，满足 **$\lvert Q(H)\rvert < 1$** 的 $H$ 集合称为**绝对稳定域**。

![显式欧拉与隐式欧拉绝对稳定域](assets/09/stability_regions.svg)

*图 9.2　显式欧拉（仅左半圆 $\lvert 1+H\rvert < 1$）与隐式欧拉（覆盖整个左半复平面 $\lvert 1-H\rvert > 1$）绝对稳定域对比*

* **显式欧拉**：$w_{i+1} = (1 + H)w_i \implies$ 稳定条件 **$\lvert 1 + H\rvert < 1$**（对实负 $\lambda$ 要求 $-2 < \lambda h < 0$）。
* **隐式欧拉**：$w_{i+1} = \dfrac{1}{1 - H}w_i \implies$ 稳定条件 **$\lvert 1 - H\rvert > 1$**（**整个左半平面无条件稳定 / A-稳定！**）。
* **课件经典案例 `Discussion 35`**：$y' = -30y, \; y(0)=1, \; h=0.1 \implies H = -3$。
  - 显式欧拉：$1+H = -2 \implies 1, -2, 4, -8, 16, -32$（剧烈振荡爆炸！）；
  - 隐式欧拉：$\frac{1}{1-H} = \frac{1}{4} \implies 1, 0.25, 0.0625, 0.0156, \dots$（单调衰减逼近真解！）；
  - 改进欧拉：$1 + H + \frac{H^2}{2} = 2.5 \implies 1, 2.5, 6.25, 15.625, \dots$（同样发散！）。
* **刚性方程（Stiff System）**：特征值实部均为负且量级相差悬殊，显式方法受限于极小稳定步长，必须改用**隐式方法（如隐式欧拉、BDF）**。

## 4 课后作业与典型例题精解（Burden & Faires 第 7 版）

> 对应课件作业：`p.271 #5(a)(b)`；`p.301 #10`；`p.323 #5`；`p.334 #7`。

<details markdown="1">
<summary>§5.2 #5(a)(b)（作业）　显式欧拉法手算迭代与真解误差对比</summary>

- **(a)** $y' = te^{3t} - 2y,\; 0\le t\le 1,\; y(0)=0,\; h=0.5$：
  - $t_0 = 0,\; w_0 = 0$；
  - $t_1 = 0.5,\; w_1 = 0 + 0.5(0 - 0) = \mathbf{0}$；
  - $t_2 = 1.0,\; w_2 = 0 + 0.5(0.5 e^{1.5} - 0) \approx \mathbf{1.120422}$（真解 $y(1) = \frac{1}{5}e^3 - \frac{1}{25}e^3 + \frac{1}{25}e^{-2} \approx \mathbf{3.219099}$，误差大因 $h=0.5$ 太粗！）。
- **(b)** $y' = 1 + (t - y)^2,\; 2\le t\le 3,\; y(2)=1,\; h=0.5$：
  - $t_1 = 2.5,\; w_1 = 1 + 0.5[1 + (2-1)^2] = \mathbf{2.000000}$；
  - $t_2 = 3.0,\; w_2 = 2 + 0.5[1 + (2.5-2)^2] = \mathbf{2.625000}$（真解 $y(t)=t+\frac{1}{1-t} \implies y(3) = \mathbf{2.500000}$，误差 $0.125$）。

</details>

<details markdown="1">
<summary>§5.6 #10（作业）　待定系数泰勒展开推导 3 步 Adams–Bashforth 公式（期末母题！）</summary>

**题目**：确定常数 $a, b, c$ 使三步显式公式 $y(t_{i+1}) = y(t_i) + h[a f_i + b f_{i-1} + c f_{i-2}]$ 达到最高阶局部截断误差（即 3 阶精度）。

**推导**：将 $y(t_{i+1})$ 与 $f_{i-k} = y'(t_i - kh)$ 全部在 $t_i$ 处作泰勒展开：
- 左端：$y(t_i) + h y' + \frac{h^2}{2}y'' + \frac{h^3}{6}y''' + O(h^4)$；
- 右端：$y(t_i) + h(a+b+c)y' + h^2(-b-2c)y'' + h^3(\frac{b}{2}+2c)y''' + O(h^4)$。

对比 $h, h^2, h^3$ 系数得线性方程组：

$$
a + b + c = 1, \qquad -b - 2c = \frac{1}{2}, \qquad \frac{b}{2} + 2c = \frac{1}{6}
$$

解得 **$\mathbf{c = \frac{5}{12},\; b = -\frac{4}{3} = -\frac{16}{12},\; a = \frac{23}{12}}$**，即经典 3 步 AB 公式：

$$
w_{i+1} = w_i + \frac{h}{12}\big(23f_i - 16f_{i-1} + 5f_{i-2}\big)
$$

</details>

<details markdown="1">
<summary>§5.9 #5（作业）　二阶常微分方程与耦合系统降阶为一阶矢量系统</summary>

**一般方法（期末必会套路！）**：对 $n$ 阶 ODE 或耦合方程组，按每个未知函数的 $0, 1, \dots, m-1$ 阶导数依次引入新状态变量 $u_k$：
- 示例：二阶 ODE $y'' + p(t)y' + q(t)y = g(t)$ 令 $u_1 = y, \; u_2 = y'$，化为一阶系统：

$$
u_1' = u_2, \qquad u_2' = g(t) - q(t)u_1 - p(t)u_2
$$

- 降阶后即可直接对矢量 $\vec{u} = (u_1, u_2)^T$ 套用 RK4（每步计算向量 $\vec{k}_1, \vec{k}_2, \vec{k}_3, \vec{k}_4$），务必注意**所有分量须同步更新中间斜率**，不能算完 $u_1$ 再混用新值算 $u_2$！

</details>

<details markdown="1">
<summary>§5.10 #7（作业）　多步差分格式零稳定性（Root Condition）判定</summary>

**题目**：判断两步方法 $w_{i+1} = -4w_i + 5w_{i-1} + 2h[f(t_i,w_i) + 2f(t_{i-1},w_{i-1})]$ 的稳定性。

**解答**：写出特征多项式（令 $h \to 0$ 得差分递推 $w_{i+1} + 4w_i - 5w_{i-1} = 0$）：

$$
P(\lambda) = \lambda^2 + 4\lambda - 5 = (\lambda - 1)(\lambda + 5) = 0 \implies \lambda_1 = 1,\quad \lambda_2 = -5
$$

因存在根 **$\lvert\lambda_2\rvert = 5 > 1$**，不满足**根条件（Root Condition：所有根 $\lvert\lambda_i\rvert \le 1$，且模为 1 的根必为单根）**，故该方法**强不稳定（Unstable）**！即使它是一致的（相容的），误差也会按 $(-5)^i$ 指数爆炸。

</details>
