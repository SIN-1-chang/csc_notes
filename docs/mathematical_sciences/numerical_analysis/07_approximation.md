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

<details markdown="1">
<summary>手算全流程示例：Gram–Schmidt 三项递推构造 Legendre 多项式并逼近 $e^x$</summary>

**问题**：在 $[-1, 1]$ 上取权函数 $w(x) \equiv 1$（内积 $\langle f, g \rangle = \int_{-1}^1 f(x)g(x)\,dx$）：

1. 用三项递推公式从零构造首一正交多项式 $\phi_0, \phi_1, \phi_2$；
2. 求出 $e^x$ 在 $\mathrm{span}\{\phi_0, \phi_1, \phi_2\}$ 上的连续最小二乘最佳二次逼近 $P_2^*(x)$，并在 $x = 0.5$ 处验证。

**第 1 步：构造首一正交基（感受奇偶对称如何砍掉一半积分！）**

1. **$\phi_0(x) = 1$**，$\langle \phi_0, \phi_0 \rangle = \int_{-1}^1 1\,dx = \mathbf{2}$。
2. **$\phi_1(x) = x - B_1$**：

$$
B_1 = \frac{\int_{-1}^1 x \cdot 1^2\,dx}{\int_{-1}^1 1^2\,dx} = \frac{0}{2} = 0 \implies \phi_1(x) = \mathbf{x}
$$

   范数平方：$\langle \phi_1, \phi_1 \rangle = \int_{-1}^1 x^2\,dx = \mathbf{\dfrac{2}{3}}$。

3. **$\phi_2(x) = (x - B_2)\phi_1(x) - C_2\phi_0(x)$**：

$$
B_2 = \frac{\int_{-1}^1 x \cdot x^2\,dx}{\langle \phi_1, \phi_1 \rangle} = \frac{0}{2/3} = 0, \qquad C_2 = \frac{\langle \phi_1, \phi_1 \rangle}{\langle \phi_0, \phi_0 \rangle} = \frac{2/3}{2} = \mathbf{\frac{1}{3}}
$$

   故得 $\phi_2(x) = \mathbf{x^2 - \dfrac{1}{3}}$。范数平方：

$$
\langle \phi_2, \phi_2 \rangle = \int_{-1}^1 \left(x^4 - \frac{2}{3}x^2 + \frac{1}{9}\right)dx = \frac{2}{5} - \frac{4}{9} + \frac{2}{9} = \mathbf{\frac{8}{45}}
$$

**第 2 步：利用正交性逐项独立求系数（无需解正规方程组！）**

因为 $\{\phi_k\}$ 相互正交，直接套 $a_k = \dfrac{\langle e^x, \phi_k \rangle}{\langle \phi_k, \phi_k \rangle}$。先用分部积分一次算出三个矩 $I_m = \int_{-1}^1 x^m e^x\,dx$：

* $I_0 = e - e^{-1} \approx 2.350402$
* $I_1 = \big[(x-1)e^x\big]_{-1}^1 = 2e^{-1} \approx 0.735759$
* $I_2 = \big[(x^2-2x+2)e^x\big]_{-1}^1 = e - 5e^{-1} \approx 0.878885$

代入公式得三个逼近系数：

* $a_0 = \dfrac{I_0}{2} = \dfrac{e - e^{-1}}{2} \approx \mathbf{1.17520}$
* $a_1 = \dfrac{I_1}{2/3} = 3e^{-1} \approx \mathbf{1.10364}$
* $a_2 = \dfrac{I_2 - \frac{1}{3}I_0}{8/45} = \dfrac{45}{8}\left(\dfrac{2}{3}e - \dfrac{14}{3}e^{-1}\right) = \dfrac{15}{4}(e - 7e^{-1}) \approx \mathbf{0.53672}$

**第 3 步：写出 $P_2^*(x)$ 并对比精度**

$$
P_2^*(x) = 1.17520 + 1.10364\,x + 0.53672\left(x^2 - \frac{1}{3}\right)
$$

在 $x = 0.5$ 处：$P_2^*(0.5) \approx \mathbf{1.682294}$，而精确值 $e^{0.5} \approx \mathbf{1.648721}$，误差仅 **`0.033572`**；全区间 $L^2$ 均方根误差低至 **`0.03795`**（远优于同次的麦克劳林多项式 $1+x+x^2/2$ 在端点 $x=\pm 1$ 处的偏差）。

</details>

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

**题目**：给定如下 10 组实验数据，分别求最小二乘 (a) 一次多项式、(b) 二次多项式、(c) 三次多项式、(d) 指数模型 $be^{ax}$、(e) 幂函数模型 $bx^a$，并计算各自总残差平方和 $E = \sum_{i=1}^{10}(y_i - \hat{y}_i)^2$：

| $x_i$ | `4.0` | `4.2` | `4.5` | `4.7` | `5.1` | `5.5` | `5.9` | `6.3` | `6.8` | `7.1` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $y_i$ | `102.56` | `113.18` | `130.11` | `142.05` | `167.53` | `195.14` | `224.87` | `256.73` | `299.50` | `326.72` |

**解题思路**：

- 多项式模型直接列正规方程组 $A^TA\vec{c} = A^T\vec{y}$；
- **指数模型** $y = be^{ax}$ 先两边取自然对数化线性：$\ln y = \ln b + a x$（拟合完记得把截距做 $e^{\text{截距}}$ 还原出 $b$！）；
- **幂函数模型** $y = bx^a$ 两边取对数化线性：$\ln y = \ln b + a \ln x$。

**详细解答**：

| 模型 | 拟合函数 | 残差平方和 $E = \sum(y_i-\hat{y}_i)^2$ |
| :--- | :--- | :---: |
| (a) 一次 $a_1x + a_0$ | $72.0845\,x - 194.1382$ | `329.0132` |
| (b) 二次 $a_2x^2+a_1x+a_0$ | $6.6182\,x^2 - 1.1435\,x + 1.2356$ | **`0.0014`** |
| (c) 三次多项式 | $-0.0137\,x^3 + 6.8456\,x^2 - 2.3792\,x + 3.4291$ | **`0.0005`** |
| (d) 指数 $be^{ax}$ | $24.2588\,e^{0.3724x}$ | `417.6910` |
| (e) 幂函数 $bx^a$ | $6.2390\,x^{2.0195}$ | **`0.0070`** |

> **易错提示**：计算 (d)(e) 的误差 $E$ 时，**必须用原始空间** $\sum(y_i - \hat{y}_i)^2$，而不能用对数空间 $\sum(\ln y_i - \ln \hat{y}_i)^2$，否则量纲不同无法与 (a)(b)(c) 公平对比！结论：数据呈明显二次增长（幂次 $a\approx 2.02$），二次/三次/幂函数均极贴合，一次与指数模型严重失真。

</details>

<details markdown="1">
<summary>§8.2 #3（作业）　区间 $[-1, 1]$ 上的线性连续最小二乘逼近（全部 6 小题）</summary>

**题目**：在区间 $[-1, 1]$（权函数 $w(x)\equiv 1$）上，分别求出下列函数的**线性**最小二乘逼近多项式 $P_1(x) = a_0 + a_1 x$：

- (a) $f(x) = x^2 - 2x + 3$　(b) $f(x) = x^3$　(c) $f(x) = \dfrac{1}{x+2}$
- (d) $f(x) = e^x$　(e) $f(x) = \frac{1}{2}\cos x + \frac{1}{3}\sin 2x$　(f) $f(x) = \ln(x+2)$

**解题思路**：在 $[-1, 1]$ 上 $\{1, x\}$ **天然正交**（$\int_{-1}^1 x\,dx = 0$），完全不必解方程组！两个系数直接独立求出：

$$
a_0 = \frac{\int_{-1}^1 f(x)\,dx}{\int_{-1}^1 1\,dx} = \frac{1}{2}\int_{-1}^1 f(x)\,dx, \qquad a_1 = \frac{\int_{-1}^1 x f(x)\,dx}{\int_{-1}^1 x^2\,dx} = \frac{3}{2}\int_{-1}^1 x f(x)\,dx
$$

**详细解答**：

- **(a)** $f(x) = x^2 - 2x + 3$：奇函数积分直接归零！
  - $a_0 = \frac{1}{2}\int_{-1}^1(x^2 + 3)\,dx = \frac{1}{3} + 3 = \dfrac{10}{3} \approx 3.333333$；
  - $a_1 = \frac{3}{2}\int_{-1}^1(-2x^2)\,dx = -2$。
  - 结果：**$P_1(x) = \dfrac{10}{3} - 2x$**。
- **(b)** $f(x) = x^3$（奇函数）：
  - $a_0 = 0$；$a_1 = \frac{3}{2}\int_{-1}^1 x^4\,dx = \frac{3}{2}\cdot\frac{2}{5} = \dfrac{3}{5} = 0.6$。
  - 结果：**$P_1(x) = \dfrac{3}{5}x$**。
- **(c)** $f(x) = \dfrac{1}{x+2}$：
  - $a_0 = \frac{1}{2}\ln\left.\!(x+2)\right|_{-1}^1 = \frac{1}{2}\ln 3 \approx 0.549306$；
  - $a_1 = \frac{3}{2}\int_{-1}^1\left(1 - \frac{2}{x+2}\right)dx = \frac{3}{2}(2 - 2\ln 3) = 3(1 - \ln 3) \approx -0.295837$。
  - 结果：**$P_1(x) \approx 0.549306 - 0.295837\,x$**。
- **(d)** $f(x) = e^x$：
  - $a_0 = \frac{1}{2}(e - e^{-1}) \approx 1.175201$；
  - $a_1 = \frac{3}{2}\big[(x-1)e^x\big]_{-1}^1 = 3e^{-1} \approx 1.103638$。
  - 结果：**$P_1(x) \approx 1.175201 + 1.103638\,x$**。
- **(e)** $f(x) = \frac{1}{2}\cos x + \frac{1}{3}\sin 2x$（利用奇偶性分离）：
  - $a_0 = \frac{1}{2}\int_{-1}^1 \frac{1}{2}\cos x\,dx = \frac{1}{2}\sin 1 \approx 0.420735$；
  - $a_1 = \frac{3}{2}\int_{-1}^1 \frac{1}{3}x\sin 2x\,dx = \frac{1}{2}\left[\frac{\sin 2x}{4} - \frac{x\cos 2x}{2}\right]_{-1}^1 = \frac{1}{4}\sin 2 - \frac{1}{2}\cos 2 \approx 0.435398$。
  - 结果：**$P_1(x) \approx 0.420735 + 0.435398\,x$**。
- **(f)** $f(x) = \ln(x+2)$：
  - $a_0 = \frac{1}{2}\big[(x+2)\ln(x+2) - x\big]_{-1}^1 = \frac{3}{2}\ln 3 - 1 \approx 0.647918$；
  - 换元 $u = x+2$（$u\in[1,3]$）：$\int_{-1}^1 x\ln(x+2)\,dx = \int_1^3 (u-2)\ln u\,du = 2 - \frac{3}{2}\ln 3 \implies a_1 = 3 - \frac{9}{4}\ln 3 \approx 0.528122$。
  - 结果：**$P_1(x) \approx 0.647918 + 0.528122\,x$**。

</details>

<details markdown="1">
<summary>§8.2 #11（作业）　Gram–Schmidt 三项递推构造 Laguerre 多项式 $L_0 \sim L_3$</summary>

**题目**：在区间 $(0, \infty)$ 上取权函数 $w(x) = e^{-x}$ 与初值 $L_0(x) \equiv 1$，使用 **Gram–Schmidt 正交化（三项递推）**构造首一 Laguerre 多项式 $L_1(x), L_2(x), L_3(x)$。

**解题思路**：牢记伽马积分公式 $\int_0^\infty x^k e^{-x}\,dx = k!$，所有内积瞬间化成阶乘加减！三项递推为：

$$
L_k(x) = (x - B_k)L_{k-1}(x) - C_k L_{k-2}(x), \qquad B_k = \frac{\langle x L_{k-1}, L_{k-1}\rangle}{\langle L_{k-1}, L_{k-1}\rangle}, \qquad C_k = \frac{\langle L_{k-1}, L_{k-1}\rangle}{\langle L_{k-2}, L_{k-2}\rangle}
$$

**详细解答**：

1. **$L_0(x) = 1$**：$\langle L_0, L_0\rangle = 0! = \mathbf{1}$。
2. **$L_1(x)$**：
   - $B_1 = \dfrac{\int_0^\infty x e^{-x}dx}{1} = \dfrac{1!}{1} = 1 \implies \mathbf{L_1(x) = x - 1}$；
   - $\langle L_1, L_1\rangle = \int_0^\infty (x^2 - 2x + 1)e^{-x}dx = 2! - 2(1!) + 0! = \mathbf{1}$。
3. **$L_2(x)$**：
   - $B_2 = \dfrac{\int_0^\infty x(x-1)^2 e^{-x}dx}{1} = 3! - 2(2!) + 1! = 6 - 4 + 1 = \mathbf{3}$；
   - $C_2 = \dfrac{\langle L_1, L_1\rangle}{\langle L_0, L_0\rangle} = \dfrac{1}{1} = \mathbf{1}$；
   - $L_2(x) = (x - 3)(x - 1) - 1 = \mathbf{x^2 - 4x + 2}$；
   - $\langle L_2, L_2\rangle = \int_0^\infty (x^2-4x+2)^2 e^{-x}dx = 4! - 8(3!) + 20(2!) - 16(1!) + 4(0!) = 24 - 48 + 40 - 16 + 4 = \mathbf{4} = (2!)^2$。
4. **$L_3(x)$**：
   - $B_3 = \dfrac{\int_0^\infty x(x^2-4x+2)^2 e^{-x}dx}{4} = \dfrac{5! - 8(4!) + 20(3!) - 16(2!) + 4(1!)}{4} = \dfrac{120 - 192 + 120 - 32 + 4}{4} = \dfrac{20}{4} = \mathbf{5}$；
   - $C_3 = \dfrac{\langle L_2, L_2\rangle}{\langle L_1, L_1\rangle} = \dfrac{4}{1} = \mathbf{4}$；
   - $L_3(x) = (x - 5)(x^2 - 4x + 2) - 4(x - 1) = x^3 - 9x^2 + 22x - 10 - 4x + 4 = \mathbf{x^3 - 9x^2 + 18x - 6}$。

*(漂亮规律：对首一 Laguerre 多项式，恒有 $B_k = 2k-1$，$C_k = (k-1)^2$，$\langle L_k, L_k\rangle = (k!)^2$！)*

</details>

<details markdown="1">
<summary>§8.3 #3（作业）　用 $\tilde{T}_4$ 零点构造 4 个函数的 3 次切比雪夫插值多项式</summary>

**题目**：在 $[-1, 1]$ 上，使用四次切比雪夫多项式 $\tilde{T}_4$ 的零点为下列函数构造 3 次插值多项式：

- (a) $f(x) = e^x$　(b) $f(x) = \sin x$　(c) $f(x) = \ln(x+2)$　(d) $f(x) = x^4$

**解题思路**：切比雪夫节点 $x_k = \cos\dfrac{(2k-1)\pi}{2n}$（此处 $n=4$）能使插值余项因子 $\prod(x-x_k)$ 的最大绝对值达到**最小**，从而压低全局一致误差。

**详细解答**：
先算出 $\tilde{T}_4(x) = x^4 - x^2 + \frac{1}{8}$ 的 4 个零点：

$$
x_1 = \cos\frac{\pi}{8} \approx 0.923880,\quad x_2 = \cos\frac{3\pi}{8} \approx 0.382683,\quad x_3 = -0.382683,\quad x_4 = -0.923880
$$

在这 4 个节点处求值并作 Lagrange/Newton 3 次插值，得：

- **(a) $e^x$**：$P_3(x) \approx \mathbf{0.175176\,x^3 + 0.542901\,x^2 + 0.998933\,x + 0.994615}$
- **(b) $\sin x$**：$P_3(x) \approx \mathbf{-0.158505\,x^3 + 0.998983\,x}$（奇函数，偶次项自动为 0！）
- **(c) $\ln(x+2)$**：$P_3(x) \approx \mathbf{0.049091\,x^3 - 0.143346\,x^2 + 0.499050\,x + 0.695490}$
- **(d) $x^4$**（**秒杀题！**）：由于这 4 个点都满足 $\tilde{T}_4(x_k) = x_k^4 - x_k^2 + \frac{1}{8} = 0$，即在这 4 个点上恒有 $x_k^4 = x_k^2 - \frac{1}{8}$！由插值多项式唯一性，无需任何计算直接得出：

$$
P_3(x) = \mathbf{x^2 - \frac{1}{8}}
$$

*(整个 $[-1, 1]$ 上的最大绝对误差恰好是 $\max|x^4 - P_3(x)| = \max|\tilde{T}_4(x)| = \frac{1}{8} = 0.125$！)*

</details>

<details markdown="1">
<summary>§8.3 #7 & #9（作业）　切比雪夫缩减降次与 $T_n$ 正交归一化证明</summary>

**题目**：

- **#7**：写出 $\sin x$ 在 $[-1,1]$ 上的 6 次麦克劳林多项式，并用切比雪夫缩减（Chebyshev Economization）在保持误差 $< 0.01$ 的前提下降低其次数。
- **#9**：证明对任意正整数 $n \ge 1$，切比雪夫多项式满足 $\int_{-1}^{1}\dfrac{[T_n(x)]^2}{\sqrt{1-x^2}}\,dx = \dfrac{\pi}{2}$。

**详细解答**：

**#7 详细步骤**：

1. $\sin x$ 的 6 次麦克劳林多项式（因 $x^6$ 项系数为 0，最高项为 $x^5$）：

$$
P_5(x) = x - \frac{1}{6}x^3 + \frac{1}{120}x^5
$$

   原截断误差在 $[-1, 1]$ 上满足 $\lvert \sin x - P_5(x)\rvert \le \dfrac{\max|\cos\xi|}{7!} = \dfrac{1}{5040} \approx \mathbf{0.000198}$。

2. 利用 $T_1 = x,\; T_3 = 4x^3 - 3x,\; T_5 = 16x^5 - 20x^3 + 5x$，反解出 $x^5 = \dfrac{1}{16}(T_5 + 5T_3 + 10T_1)$，代回并**丢弃 $\frac{1}{120}\cdot\frac{1}{16}T_5 = \frac{1}{1920}T_5$**：
   - 新增误差界：$\left\lvert\dfrac{1}{1920}T_5(x)\right\rvert \le \dfrac{1}{1920} \approx 0.000521$；
   - 总误差界：$0.000198 + 0.000521 = 0.000719 \ll 0.01$（安全！）。
   - 化简得 3 次逼近式：

$$
P_3(x) = x - \frac{1}{6}x^3 + \frac{5(4x^3 - 3x) + 10x}{1920} = \left(1 - \frac{5}{1920}\right)x + \left(-\frac{1}{6} + \frac{20}{1920}\right)x^3 = \mathbf{\frac{383}{384}x - \frac{5}{32}x^3}
$$

   （即 $P_3(x) \approx 0.997396\,x - 0.156250\,x^3$。）

3. **检查能否再降到 1 次**：因 $x^3 = \frac{1}{4}(T_3 + 3T_1)$，若丢弃 $-\frac{5}{32}\cdot\frac{1}{4}T_3 = -\frac{5}{128}T_3$，新增误差界为 $\frac{5}{128} \approx \mathbf{0.0391} > 0.01$，超标！故**最低只能降到 3 次** $P_3(x)$。

**#9 证明**：
利用定义 $T_n(x) = \cos(n\arccos x)$，作三角代换 $x = \cos\theta$（$\theta$ 从 $\pi$ 变到 $0$，$dx = -\sin\theta\,d\theta$，$\sqrt{1-x^2} = \sin\theta \ge 0$）：

$$
\int_{-1}^{1}\frac{[T_n(x)]^2}{\sqrt{1-x^2}}\,dx = \int_\pi^0 \frac{\cos^2(n\theta)}{\sin\theta}(-\sin\theta\,d\theta) = \int_0^\pi \cos^2(n\theta)\,d\theta = \int_0^\pi \frac{1 + \cos(2n\theta)}{2}\,d\theta = \left[\frac{\theta}{2} + \frac{\sin(2n\theta)}{4n}\right]_0^\pi = \mathbf{\frac{\pi}{2}}
$$

*(注：当 $n = 0$ 时，$T_0(x) \equiv 1$，积分值则为 $\pi$，写结论时要标清 $n \ge 1$。)*

</details>
