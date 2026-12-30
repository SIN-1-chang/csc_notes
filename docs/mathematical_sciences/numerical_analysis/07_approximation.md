# Chapter 8: Approximation Theory（逼近论与最小二乘法）

!!! abstract
    Numerical Analysis | 第八章课堂整合笔记

    参考：`NA08_Ch8_B.ppt`、`NA09_Ch8_B.ppt`、`NA10_Ch8_B.ppt`、Burden & Faires Ch 8。

## 0 本章研究的基本问题

- **基本问题**：数据带有**测量噪声**、或数据点极多，或者我们需要在**整个区间 $[a, b]$ 上**用低次多项式尽量贴近已知函数 $f(x)$——此时不要求严格穿过每个点，而是让**整体误差最小**。
- **核心矛盾**：如果仍用单项式基 $\{1, x, x^2, \dots\}$ 做连续最小二乘，会撞上极度病态的 Hilbert 矩阵；如果按 $L^2$ 平均误差逼近，边缘最大误差未必最小。
- **本章路线**：离散最小二乘（法方程与曲线线性化） → 正交多项式基（让法方程对角化、系数解耦直出，如 Legendre） → 切比雪夫多项式（实现 $[{-1},1]$ 上的**极小极大一致逼近**与幂级数降次）。

---

## 1 离散最小二乘逼近 (Discrete Least Squares)

给定 $m$ 个数据点 $(x_i, y_i)$，寻找 $n$ 次多项式 $P_n(x) = \sum_{k=0}^n a_k x^k$ 最小化垂直残差平方和 $E = \sum_{i=1}^m [y_i - P_n(x_i)]^2$：

![离散最小二乘垂直残差示意](assets/07/least_squares_fit.svg)

*图 7.1　离散最小二乘拟合最小化各数据点到拟合曲线的垂直残差平方和*

令 $\dfrac{\partial E}{\partial a_j} = 0$ 得**法方程（Normal Equations）**：

$$
\sum_{k=0}^{n} a_k \left(\sum_{i=1}^{m} x_i^{j+k}\right) = \sum_{i=1}^{m} y_i x_i^j, \qquad j = 0, 1, \dots, n
$$

* **非线性模型线性化**：
  - 指数模型 $y = b e^{ax} \implies \ln y = \ln b + ax$；
  - 幂函数模型 $y = b x^a \implies \ln y = \ln b + a\ln x$。

---

## 2 连续最小二乘与正交多项式 (Orthogonal Polynomials)

在 $[a, b]$ 上带非负权函数 $w(x)$ 定义内积 $\langle f, g\rangle = \int_a^b w(x) f(x) g(x)\,dx$。若用单项式基 $\{1, x, \dots, x^n\}$，法方程系数矩阵为病态的 **Hilbert 矩阵**！

**解决之道**：改用正交多项式基 $\{\phi_0, \phi_1, \dots, \phi_n\}$（$\langle\phi_i, \phi_j\rangle = 0, \; i\neq j$），最佳逼近系数**解耦直出**：

$$
a_k = \frac{\langle f, \phi_k\rangle}{\langle \phi_k, \phi_k\rangle} = \frac{\int_a^b w(x) f(x)\phi_k(x)\,dx}{\int_a^b w(x) [\phi_k(x)]^2\,dx}
$$

* **Gram–Schmidt 三项递推构造方法（Theorem 8.6，期末必会手算！）**：

$$
\phi_0(x) = 1, \qquad \phi_1(x) = x - B_1, \qquad \phi_k(x) = (x - B_k)\phi_{k-1}(x) - C_k\phi_{k-2}(x)
$$

  其中：

$$
B_k = \frac{\langle x\phi_{k-1}, \phi_{k-1}\rangle}{\langle\phi_{k-1}, \phi_{k-1}\rangle}, \qquad C_k = \frac{\langle x\phi_{k-1}, \phi_{k-2}\rangle}{\langle\phi_{k-2}, \phi_{k-2}\rangle} = \frac{\langle\phi_{k-1}, \phi_{k-1}\rangle}{\langle\phi_{k-2}, \phi_{k-2}\rangle}
$$

* **勒让德（Legendre）多项式**（$[-1, 1]$，$w(x) \equiv 1$）：$P_0=1, \; P_1=x, \; P_2=x^2 - \frac{1}{3}, \; P_3=x^3 - \frac{3}{5}x$（首一形式）。

---

## 3 切比雪夫多项式 (Chebyshev Polynomials)

定义在 $[-1, 1]$ 上、带权函数 $w(x) = \dfrac{1}{\sqrt{1 - x^2}}$：

$$
T_n(x) = \cos(n \arccos x), \qquad T_0(x)=1, \; T_1(x)=x, \; T_{n+1}(x) = 2xT_n(x) - T_{n-1}(x)
$$

![切比雪夫多项式 T1 T2 T3 等波纹振荡](assets/07/chebyshev_poly.svg)

*图 7.2　切比雪夫多项式 $T_1, T_2, T_3$ 在 $[-1, 1]$ 上的等波纹振荡与极值性质*

1. **零点（插值节点，消除龙格现象！）**：

$$
x_k = \cos\left(\frac{2k - 1}{2n}\pi\right), \qquad k = 1, 2, \dots, n
$$

   （如 $T_3(x)=4x^3-3x$ 零点为 $\pm\frac{\sqrt{3}}{2}, 0$，CC98 高频选择题！）
2. **极值点**：$\bar{x}_k = \cos(k\pi/n)$，$T_n(\bar{x}_k) = (-1)^k$。
3. **最小最大偏差定理（Minimax Property）**：首一切比雪夫多项式 $\tilde{T}_n(x) = 2^{1-n} T_n(x)$ 在所有 $n$ 次首一多项式中具有最小一致范数：

$$
\max_{x\in[-1,1]} \lvert \tilde{T}_n(x)\rvert = \frac{1}{2^{n-1}}
$$

4. **幂级数缩减（Economization of Power Series）**：用 $x^n = \tilde{T}_n(x) + (\text{低次项})$ 替换泰勒展开最高次项，并丢弃 $\tilde{T}_n(x)$，可在几乎不牺牲最大误差（仅增加 $\le 2^{1-n}$）的前提下降低多项式次数！

## 4 课后作业与典型例题精解（Burden & Faires 第 7 版）

> 对应课件作业：`p.494 #5`；`p.506 #3, 11`；`p.517 #3, 7, 9`。

<details markdown="1">
<summary>§8.1 #5（作业）　10 点数据的多项式与指数/幂函数最小二乘对比</summary>

**题目**：给定 10 组 $(x_i, y_i)$（$x$ 从 $4.0$ 到 $7.1$，$y$ 从 $102.56$ 到 $326.72$），分别拟合一次、二次、三次多项式及 $be^{ax}$、$bx^a$ 并计算总误差 $E = \sum(y_i - \hat{y}_i)^2$。

**解答**（Python / 计算器最小二乘验证）：

| 模型 | 拟合结果 | 残差平方和 $E$ |
| :--- | :--- | :---: |
| (a) 一次 $a_1x + a_0$ | $72.0845x - 194.1382$ | $329.0132$ |
| (b) 二次 $a_2x^2+a_1x+a_0$ | $6.6182x^2 - 1.1435x + 1.2356$ | **$0.0014$** |
| (c) 三次多项式 | $-0.0137x^3 + 6.8456x^2 - 2.3792x + 3.4291$ | **$0.0005$** |
| (d) 指数 $be^{ax}$ | $24.2588\,e^{0.3724x}$ | $417.6910$ |
| (e) 幂函数 $bx^a$ | $6.2390\,x^{2.0195}$ | **$0.0070$** |

*结论*：数据本质呈二次/幂次关系（$a \approx 2$），因此二次、三次和幂函数拟合误差极小，而线性与指数模型失真明显。

</details>

<details markdown="1">
<summary>§8.2 #3 & #11（作业）　正交多项式逼近与 Laguerre 多项式 Gram–Schmidt 构造</summary>

- **#3（$[0,1]$ 上 $w(x)\equiv 1$ 的二次正交多项式）**：首一基为 $\phi_0 = 1,\; \phi_1 = x - \frac{1}{2},\; \phi_2 = x^2 - x + \frac{1}{6}$。以 $f(x) = x^3$ 为例，直接由 $a_k = \langle f, \phi_k\rangle / \langle\phi_k, \phi_k\rangle$ 解耦得：

$$
P_2(x) = \frac{1}{4}\phi_0 + \frac{9}{5}\phi_1 + \frac{3}{2}\phi_2 = \frac{3}{2}x^2 - \frac{3}{5}x + \frac{1}{20}
$$

- **#11（构造 $(0,\infty)$ 上权 $w(x)=e^{-x}$ 的 Laguerre 多项式 $L_0, L_1, L_2, L_3$）**：
  利用伽马积分 $\int_0^\infty x^k e^{-x}dx = k!$ 与三项递推 $\phi_k = (x-B_k)\phi_{k-1} - C_k\phi_{k-2}$：
  - $L_0(x) = \mathbf{1}$；
  - $B_1 = \frac{1!}{0!} = 1 \implies L_1(x) = \mathbf{x - 1}$；
  - $B_2 = 3, \; C_2 = 1 \implies L_2(x) = \mathbf{x^2 - 4x + 2}$；
  - $B_3 = 5, \; C_3 = 4 \implies L_3(x) = \mathbf{x^3 - 9x^2 + 18x - 6}$。

</details>

<details markdown="1">
<summary>§8.3 #3, #7 & #9（作业）　切比雪夫零点、$\sin x$ 幂级数缩减与正交归一化证明</summary>

- **#3（$\tilde{T}_4$ 零点）**：$n=4$ 的切比雪夫节点为 $x_k = \cos\dfrac{(2k-1)\pi}{8}$（$k=1,2,3,4$），即 $\pm\cos(\pi/8) \approx \pm 0.9239$ 与 $\pm\cos(3\pi/8) \approx \pm 0.3827$，用以在 $[-1,1]$ 上构造 3 次插值可显著压低一致误差。
- **#7（用切比雪夫缩减将 $\sin x$ 的 6 次麦克劳林式降次，保持误差 $< 0.01$）**：
  $\sin x \approx x - \frac{1}{6}x^3 + \frac{1}{120}x^5$（在 $[-1,1]$ 上原截断误差 $\le \frac{1}{7!} \approx 2\times 10^{-4}$）。
  代入恒等式 $x^5 = \dfrac{1}{16}(T_5 + 5T_3 + 10T_1)$ 并丢弃 $\frac{1}{1920}T_5$（附加误差 $\le \frac{1}{1920} \approx 5.2\times 10^{-4} \ll 0.01$）：

$$
P_3(x) = x - \frac{1}{6}x^3 + \frac{5(4x^3 - 3x) + 10x}{1920} = \frac{383}{384}x - \frac{15}{96}x^3 \approx \mathbf{0.997396\,x - 0.156250\,x^3}
$$

  *(若继续丢弃 $T_3$，附加误差 $\approx \frac{15}{96}\cdot\frac{1}{4} \approx 0.039 > 0.01$，故止步于 3 次！)*
- **#9（证明 $\int_{-1}^{1}\dfrac{[T_n(x)]^2}{\sqrt{1-x^2}}dx = \dfrac{\pi}{2}$，$n\ge 1$）**：
  令 $x = \cos\theta$（$\theta \in [0, \pi]$，$dx = -\sin\theta\,d\theta$，$\sqrt{1-x^2}=\sin\theta$），积分瞬间化为：

$$
\int_0^\pi \cos^2(n\theta)\,d\theta = \int_0^\pi \frac{1 + \cos(2n\theta)}{2}\,d\theta = \mathbf{\frac{\pi}{2}}
$$

</details>
