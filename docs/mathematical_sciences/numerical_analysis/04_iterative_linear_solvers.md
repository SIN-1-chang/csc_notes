# Chapter 7: Iterative Techniques in Matrix Algebra（线性方程组迭代解法）

!!! abstract
    Numerical Analysis | 第七章课堂整合笔记

    参考：`NA04_Ch7_B.ppt`、`NA05_Ch7_B(1).ppt`、`NA06_Ch7_B.ppt`、Burden & Faires Ch 7。

## 0 本章研究的基本问题

- **基本问题**：当方程组规模 $n$ 很大且矩阵 $A$ **稀疏**（大量零元素）时，直接法 $O(n^3)$ 开销和填充内存吃不消，如何从初值 $\vec{x}^{(0)}$ 出发构造序列 $\vec{x}^{(k)} \to \vec{x}$ 逐步逼近解？
- **核心矛盾**：迭代未必收敛，而且即使残差 $\vec{b}-A\tilde{\vec{x}}$ 很小，遇到“病态矩阵”时解的误差仍可能巨大。
- **本章路线**：引入范数与谱半径（建立衡量大小与收敛的工具） → 构造 Jacobi / Gauss–Seidel / SOR（越来越充分地利用新值与松弛加速） → 用条件数 $K(A)$ 与迭代改进评估和修复解的可靠性。

---

## 1 向量范数、矩阵范数与谱半径

### 1.1 常用向量与诱导矩阵范数

| 范数 | 向量范数 $\lVert \vec{x}\rVert$ | 诱导矩阵范数 $\lVert A\rVert = \max_{\lVert x\rVert=1}\lVert Ax\rVert$ |
| :--- | :---: | :---: |
| **$1$-范数** | $\sum_i \lvert x_i\rvert$ | **最大列和**：$\max_j \sum_i \lvert a_{ij}\rvert$ |
| **$\infty$-范数** | $\max_i \lvert x_i\rvert$ | **最大行和**：$\max_i \sum_j \lvert a_{ij}\rvert$ |
| **$2$-范数（谱范数）** | $\sqrt{\sum_i x_i^2}$ | $\sqrt{\rho(A^T A)}$（对对称阵为最大特征值绝对值） |

### 1.2 特征值与谱半径 (Spectral Radius)

定义矩阵 $A$ 的谱半径为：

$$
\rho(A) \equiv \max\{\lvert\lambda\rvert : \lambda \text{ 为 } A \text{ 的特征值}\}
$$

* 对**任意诱导矩阵范数**，恒有 **$\rho(A) \le \lVert A\rVert$**。
* 矩阵幂收敛充要条件（**Theorem 7.15**）：$\lim_{k\to\infty} A^k = O \iff \rho(A) < 1$。

---

## 2 Jacobi、Gauss–Seidel 与 SOR 迭代法

将 $A$ 拆分为 $A = D - L - U$（$D$ 为对角阵，$-L$ 为严格下三角，$-U$ 为严格上三角）：

![Jacobi 同步更新与 Gauss-Seidel 就地更新依赖对比](assets/04/jacobi_vs_gs.svg)

*图 4.1　Jacobi（同步使用上一轮旧值）与 Gauss–Seidel（就地复用本轮新值）依赖结构对比*

| 方法 | 分量形式（第 $k+1$ 步） | 矩阵迭代形式 $\vec{x}^{(k+1)} = T\vec{x}^{(k)} + \vec{c}$ |
| :--- | :--- | :--- |
| **Jacobi** | $x_i^{(k+1)} = \dfrac{1}{a_{ii}}\Big(b_i - \sum_{j\neq i} a_{ij}x_j^{(k)}\Big)$ | $T_J = D^{-1}(L + U), \quad \vec{c}_J = D^{-1}\vec{b}$ |
| **Gauss–Seidel (GS)** | $x_i^{(k+1)} = \dfrac{1}{a_{ii}}\Big(b_i - \sum_{j<i} a_{ij}x_j^{(k+1)} - \sum_{j>i} a_{ij}x_j^{(k)}\Big)$ | $T_G = (D-L)^{-1}U, \quad \vec{c}_G = (D-L)^{-1}\vec{b}$ |
| **SOR（松弛因子 $\omega$）** | $x_i^{(k+1)} = (1-\omega)x_i^{(k)} + \dfrac{\omega}{a_{ii}}\Big(b_i - \sum_{j<i} a_{ij}x_j^{(k+1)} - \sum_{j>i} a_{ij}x_j^{(k)}\Big)$ | $T_\omega = (D-\omega L)^{-1}[(1-\omega)D + \omega U]$ |

### 收敛性核心定理（期末必背！）

1. **充要条件**：一般迭代 $\vec{x}^{(k+1)} = T\vec{x}^{(k)} + \vec{c}$ 对任意初值收敛 $\iff$ **$\rho(T) < 1$**。
2. **充分条件 1**：若 $A$ **严格对角占优**，则 Jacobi 和 Gauss–Seidel 对任意初值均收敛。
3. **充分条件 2（Ostrowski–Reich 定理，`NA05_Ch7_B(1).ppt` S11）**：若 $A$ **对称正定（SPD）**，则 GS 收敛；且 **SOR 对任意初值当且仅当 $0 < \omega < 2$ 时收敛**（其中必要性来自 **Kahan 定理**：只要 $a_{ii} \neq 0$，必有 $\rho(T_\omega) \ge \lvert\omega - 1\rvert$，故收敛要求 $0 < \omega < 2$）。
4. **最优松弛因子**（对三对角 SPD 矩阵）：$\omega_{\text{opt}} = \dfrac{2}{1 + \sqrt{1 - [\rho(T_J)]^2}}$。
5. **误差界估计**：

$$
\lVert \vec{x}^{(k)} - \vec{x} \rVert \le \frac{\lVert T\rVert^k}{1 - \lVert T\rVert}\lVert \vec{x}^{(1)} - \vec{x}^{(0)}\rVert
$$

<details markdown="1">
<summary>手算全流程示例：Jacobi vs. Gauss–Seidel 四步对比表</summary>

**问题**：用初值 $\vec{x}^{(0)} = (0, 0, 0)^T$ 对严格对角占优方程组分别手算 4 步 Jacobi 与 Gauss–Seidel（精确解为 $\vec{x}^* = (1, 2, -1)^T$）：

$$
\begin{cases}
10x_1 - x_2 + 2x_3 = 6 \\
-x_1 + 11x_2 - x_3 = 22 \\
2x_1 - x_2 + 10x_3 = -10
\end{cases}
$$

**第 1 步：写出分量迭代式（考试先写这三行，拿过程分且不容易串行）**

* **Jacobi**（右侧全部使用**上一轮旧值** $(k)$）：

$$
x_1^{(k+1)} = \frac{6 + x_2^{(k)} - 2x_3^{(k)}}{10}, \quad x_2^{(k+1)} = \frac{22 + x_1^{(k)} + x_3^{(k)}}{11}, \quad x_3^{(k+1)} = \frac{-10 - 2x_1^{(k)} + x_2^{(k)}}{10}
$$

* **Gauss–Seidel**（一旦算出新的 $x_1^{(k+1)}, x_2^{(k+1)}$，**立刻代入下一行**）：

$$
x_1^{(k+1)} = \frac{6 + x_2^{(k)} - 2x_3^{(k)}}{10}, \quad x_2^{(k+1)} = \frac{22 + \mathbf{x_1^{(k+1)}} + x_3^{(k)}}{11}, \quad x_3^{(k+1)} = \frac{-10 - 2\mathbf{x_1^{(k+1)}} + \mathbf{x_2^{(k+1)}}}{10}
$$

**第 2 步：逐轮填表对比**

| $k$ | Jacobi $\vec{x}^{(k)}$ | Jacobi $\lVert e^{(k)}\rVert_\infty$ | Gauss–Seidel $\vec{x}^{(k)}$ | GS $\lVert e^{(k)}\rVert_\infty$ |
| :---: | :---: | :---: | :---: | :---: |
| $1$ | $(0.60000,\; 2.00000,\; -1.00000)$ | `$0.40000` | $(0.60000,\; 2.05455,\; -0.91455)$ | `$0.40000` |
| $2$ | $(1.00000,\; 1.96364,\; -0.92000)$ | `$0.08000` | $(0.98836,\; 2.00671,\; -0.99700)$ | `$0.01164` |
| $3$ | $(0.98036,\; 2.00727,\; -1.00364)$ | `$0.01964` | $(1.00007,\; 2.00028,\; -0.99999)$ | `$0.00028` |
| $4$ | $(1.00145,\; 1.99788,\; -0.99535)$ | `$0.00465` | $(1.00003,\; 2.00000,\; -1.00000)$ | `$0.00003` |

**直观规律**：第 1 步两者 $x_1^{(1)} = 0.60000$ 相同，但 GS 立刻用它更新 $x_2^{(1)} = (22+0.6+0)/11 = 2.05455$，再用新 $x_1,x_2$ 更新 $x_3^{(1)} = (-10-1.2+2.05455)/10 = -0.91455$；仅仅 4 步后，GS 误差已比 Jacobi 小一个多数量级（$10^{-4}$ vs $10^{-3}$），清晰体现了“就地更新”的加速效果。

</details>

---

## 3 条件数 (Condition Number) 与迭代改进

定义矩阵条件数：

$$
K(A) = \lVert A\rVert \cdot \lVert A^{-1}\rVert \ge 1
$$

* **病态性误差放大**：若 $\tilde{\vec{x}}$ 为近似解，残差 $\vec{r} = \vec{b} - A\tilde{\vec{x}}$，则：

$$
\frac{\lVert \vec{x} - \tilde{\vec{x}}\rVert}{\lVert \vec{x}\rVert} \le K(A)\frac{\lVert \vec{r}\rVert}{\lVert \vec{b}\rVert}
$$

  $K(A)$ 很大时（**病态矩阵 ill-conditioned**），即使残差 $\lVert\vec{r}\rVert$ 很小，解的相对误差仍可能巨大！若 $K(A) \approx 10^t$，双精度下大约损失 $t$ 位有效数字。

* **迭代改进（Iterative Refinement）**：计算高精度残差 $\vec{r} = \vec{b} - A\tilde{\vec{x}}$，用已有 $LU$ 分解解 $A\vec{y} = \vec{r}$，更新 $\tilde{\vec{x}} \leftarrow \tilde{\vec{x}} + \vec{y}$。

## 4 课后作业与典型例题精解（Burden & Faires 第 7 版）

> 对应课件作业：`Thm 7.7 (p.423)`；`p.429–430 #5(a), 7, 13`；`p.436 #3`；`p.453 #13`；`p.462–464 #1, 9`。

<details markdown="1">
<summary>§7.1 #5(a)（作业）　残差小是否等于误差小？（2×2 Hilbert 方程组）</summary>

**题目**：给定线性方程组及其精确解 $\vec{x}$ 与近似解 $\tilde{\vec{x}}$：

$$
\begin{cases}
\frac{1}{2}x_1 + \frac{1}{3}x_2 = \frac{1}{63} \\
\frac{1}{3}x_1 + \frac{1}{4}x_2 = \frac{1}{168}
\end{cases}, \qquad \vec{x} = \begin{pmatrix} 1/7 \\ -1/6 \end{pmatrix}, \qquad \tilde{\vec{x}} = \begin{pmatrix} 0.142 \\ -0.166 \end{pmatrix}
$$

计算真实误差 $\lVert \vec{x} - \tilde{\vec{x}}\rVert_\infty$ 与残差 $\lVert A\tilde{\vec{x}} - \vec{b}\rVert_\infty$，并结合条件数说明现象。

**解题思路**：直接逐分量做减法求无穷范数（最大绝对分量），重点体会病态矩阵下“残差 $\vec{r}$ 看似很小，真实误差 $\vec{e}$ 却大好几倍”。

**详细解答**：

1. **真实误差 $\lVert \vec{x} - \tilde{\vec{x}}\rVert_\infty$**：
   - $x_1 - \tilde{x}_1 = \frac{1}{7} - 0.142 = 0.1428571 - 0.142 = +0.0008571$；
   - $x_2 - \tilde{x}_2 = -\frac{1}{6} - (-0.166) = -0.1666667 + 0.166 = -0.0006667$。
   - 取最大绝对值：**$\lVert \vec{x} - \tilde{\vec{x}}\rVert_\infty = \mathbf{8.571 \times 10^{-4}}$**。

2. **残差 $\lVert A\tilde{\vec{x}} - \vec{b}\rVert_\infty$**：
   - 第 1 行：$\frac{1}{2}(0.142) + \frac{1}{3}(-0.166) - \frac{1}{63} = 0.071 - 0.0553333 - 0.0158730 = -0.0002063$；
   - 第 2 行：$\frac{1}{3}(0.142) + \frac{1}{4}(-0.166) - \frac{1}{168} = 0.0473333 - 0.0415 - 0.0059524 = -0.0001190$。
   - 取最大绝对值：**$\lVert A\tilde{\vec{x}} - \vec{b}\rVert_\infty = \mathbf{2.063 \times 10^{-4}}$**。

3. **误差放大现象分析**：残差只有 $2.06\times 10^{-4}$，但真实误差是它的 **4.15 倍**（因为这是 $2\times 2$ Hilbert 矩阵，$K_\infty(A) = 50$，由相对误差界 $\frac{\lVert e\rVert}{\lVert x\rVert} \le K(A)\frac{\lVert r\rVert}{\lVert b\rVert}$，病态时小残差绝不能当作高精度保证！）。

</details>

<details markdown="1">
<summary>§7.1 #7（作业）　反例证明 $\lVert A\rVert_M = \max_{i,j}\lvert a_{ij}\rvert$ 不是矩阵范数</summary>

**题目**：定义 $\lVert A\rVert_M = \max_{1\le i,j\le n}\lvert a_{ij}\rvert$。举反例证明它**不是**一个合法的矩阵范数。

**解题思路**：它满足正定性、齐次性与三角不等式，唯独容易违背第四条公理——**次可乘性** $\lVert AB\rVert \le \lVert A\rVert \lVert B\rVert$。

**详细解答**：
取 $2\times 2$ 全 1 矩阵：

$$
A = B = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix} \implies AB = \begin{pmatrix} 2 & 2 \\ 2 & 2 \end{pmatrix}
$$

计算各自最大元素绝对值：

$$
\lVert A\rVert_M = 1, \qquad \lVert B\rVert_M = 1, \qquad \lVert AB\rVert_M = 2
$$

显然 $\lVert AB\rVert_M = 2 > 1 = \lVert A\rVert_M \lVert B\rVert_M$，违背次可乘性，故 $\lVert\cdot\rVert_M$ 不是矩阵范数。*(注：若改为 $\sqrt{n}\max|a_{ij}|$ 或 $n\max|a_{ij}|$ 则可满足次可乘性。)*

</details>

<details markdown="1">
<summary>§7.1 #13（作业）　证明诱导范数满足全部矩阵范数公理</summary>

**题目**：证明若 $\lVert\cdot\rVert$ 是 $\mathbb{R}^n$ 上的向量范数，则由此诱导出的

$$
\lVert A\rVert = \max_{\lVert\vec{x}\rVert = 1} \lVert A\vec{x}\rVert
$$

确实定义了一个矩阵范数（同时满足正定性、齐次性、三角不等式与次可乘性）。

**解题思路**：逐一验证 4 条公理，核心武器是向量范数的对应性质以及 $\lVert A\vec{x}\rVert \le \lVert A\rVert\lVert\vec{x}\rVert$（对任意 $\vec{x}\in\mathbb{R}^n$ 成立）。

**详细证明**：

1. **非负性与正定性**：显然 $\lVert A\rVert \ge 0$。若 $\lVert A\rVert = 0$，则对任意 $\vec{x}\neq\vec{0}$，有 $\lVert A(\vec{x}/\lVert\vec{x}\rVert)\rVert = 0 \implies A\vec{x}=\vec{0}$，依次取标准基向量 $\vec{e}_j$ 得每一列全零，即 $A = O$；反之 $A=O \implies \lVert A\rVert=0$。
2. **齐次性**：对任意实数 $\alpha$：

$$
\lVert \alpha A\rVert = \max_{\lVert x\rVert=1}\lVert \alpha Ax\rVert = \max_{\lVert x\rVert=1}\lvert\alpha\rvert\lVert Ax\rVert = \lvert\alpha\rvert \lVert A\rVert
$$

3. **三角不等式**：对任意 $\lVert\vec{x}\rVert=1$，由向量三角不等式 $\lVert(A+B)\vec{x}\rVert \le \lVert A\vec{x}\rVert + \lVert B\vec{x}\rVert \le \lVert A\rVert + \lVert B\rVert$；对左端关于单位球面取最大值即得 $\lVert A+B\rVert \le \lVert A\rVert + \lVert B\rVert$。
4. **次可乘性**：对任意 $\lVert\vec{x}\rVert=1$，先应用相容不等式于 $A(B\vec{x})$，再应用于 $B\vec{x}$：

$$
\lVert AB\vec{x}\rVert \le \lVert A\rVert \lVert B\vec{x}\rVert \le \lVert A\rVert \lVert B\rVert \lVert\vec{x}\rVert = \lVert A\rVert \lVert B\rVert
$$

   对左端取最大值即得 $\lVert AB\rVert \le \lVert A\rVert \lVert B\rVert$。证毕！

</details>

<details markdown="1">
<summary>§7.2 #3（作业）　判断 8 个矩阵是否满足 $\lim_{k\to\infty} A^k = O$（谱半径检验）</summary>

**题目**：判断下列 8 个矩阵是否为**收敛矩阵**（即是否满足 $\lim_{k\to\infty} A^k = O$）：

- (a) $\begin{pmatrix}2&-1\\-1&2\end{pmatrix}$　(b) $\begin{pmatrix}0&1\\1&1\end{pmatrix}$　(c) $\begin{pmatrix}0&1/2\\1/2&0\end{pmatrix}$　(d) $\begin{pmatrix}1&1\\-2&-2\end{pmatrix}$
- (e) $\begin{pmatrix}2&1&0\\1&2&0\\0&0&3\end{pmatrix}$　(f) $\begin{pmatrix}-1&2&0\\0&3&4\\0&0&7\end{pmatrix}$　(g) $\begin{pmatrix}2&1&1\\2&3&2\\1&1&2\end{pmatrix}$　(h) $\begin{pmatrix}3&2&-1\\1&-2&3\\2&0&4\end{pmatrix}$

**解题思路**：由核心定理，**$A$ 收敛 $\iff \rho(A) = \max_i\lvert\lambda_i\rvert < 1$**（注意必须是**严格**小于 1！）。

**详细解答**：逐个求特征值（例如 (e) 为分块对角阵，(f) 为上三角阵可直接读对角元，(g)(h) 计算 $\det(A-\lambda I)=0$）：

| 小题 | 特征值 $\lambda_i$ | 谱半径 $\rho(A)$ | 是否收敛？ |
| :---: | :---: | :---: | :---: |
| (a) | $3,\; 1$ | $3.000$ | 否 |
| (b) | $\frac{1+\sqrt{5}}{2}\approx 1.618,\; \frac{1-\sqrt{5}}{2}\approx -0.618$ | $1.618$ | 否 |
| **(c)** | **$+0.5,\; -0.5$** | **`0.500`** | **是（唯一收敛！）** |
| (d) | $0,\; -1$ | $1.000$ | 否（$\rho=1$ 不严格 $<1$） |
| (e) | $3,\; 3,\; 1$ | $3.000$ | 否 |
| (f) | $-1,\; 3,\; 7$（上三角阵直接读对角） | $7.000$ | 否 |
| (g) | $5,\; 1,\; 1$（特征方程 $(\lambda-5)(\lambda-1)^2=0$） | $5.000$ | 否 |
| (h) | $4,\; 3,\; -2$（检验迹 $3-2+4=5=4+3-2$） | $4.000$ | 否 |

*(快速排除技巧：因为 $\operatorname{tr}(A) = \sum_{i=1}^n \lambda_i$，只要 $\lvert\operatorname{tr}(A)\rvert \ge n$，必然至少有一个特征值模 $\ge 1$，立刻可判不收敛——本题 (a)(e)(f)(g)(h) 全部能一眼秒杀！)*

</details>

<details markdown="1">
<summary>§7.3 #13（作业）　Kahan 定理证明：SOR 收敛必要条件 $0 < \omega < 2$</summary>

**题目**：证明对任意满足 $a_{ii}\neq 0$（$i=1,\dots,n$）的矩阵 $A$，SOR 迭代矩阵

$$
T_\omega = (D - \omega L)^{-1}\big[(1-\omega)D + \omega U\big]
$$

必满足 $\rho(T_\omega) \ge \lvert\omega - 1\rvert$，从而说明 **SOR 仅当 $0 < \omega < 2$ 时才可能收敛**。

**解题思路**：利用“**特征值之积 = 行列式**”与“三角阵行列式 = 对角元之积”两句基本结论，三行即可秒杀。

**详细证明**：
注意到在矩阵分解 $A = D - L - U$ 中，$L$ 为严格下三角阵，$U$ 为严格上三角阵。因此：

- $D - \omega L$ 是下三角阵，主对角元为 $a_{11}, \dots, a_{nn}$，故 $\det(D - \omega L) = \prod_{i=1}^n a_{ii} \neq 0$；
- $(1-\omega)D + \omega U$ 是上三角阵，主对角元为 $(1-\omega)a_{11}, \dots, (1-\omega)a_{nn}$，故 $\det[(1-\omega)D + \omega U] = (1-\omega)^n \prod_{i=1}^n a_{ii}$。

由此计算 $T_\omega$ 的行列式（即全体特征值之积）：

$$
\prod_{i=1}^{n} \lambda_i = \det(T_\omega) = \frac{\det[(1-\omega)D + \omega U]}{\det(D - \omega L)} = \frac{(1-\omega)^n \prod_{i=1}^n a_{ii}}{\prod_{i=1}^n a_{ii}} = (1 - \omega)^n
$$

两边取模，再应用 $\lvert\lambda_i\rvert \le \rho(T_\omega)$：

$$
[\rho(T_\omega)]^n \ge \prod_{i=1}^{n}\lvert\lambda_i\rvert = \lvert 1 - \omega\rvert^n \implies \rho(T_\omega) \ge \lvert\omega - 1\rvert
$$

故若 SOR 收敛（$\rho(T_\omega) < 1$），必有 $\lvert\omega - 1\rvert < 1 \iff \mathbf{0 < \omega < 2}$。

</details>

<details markdown="1">
<summary>§7.4 #1（作业）　计算 6 个矩阵的无穷范数条件数 $K_\infty(A)$</summary>

**题目**：计算下列各矩阵关于无穷范数的条件数 $K_\infty(A) = \lVert A\rVert_\infty \cdot \lVert A^{-1}\rVert_\infty$：
(a) $\begin{pmatrix}1/2&1/3\\1/3&1/4\end{pmatrix}$；(b) $\begin{pmatrix}3.9&1.6\\6.8&2.9\end{pmatrix}$；(c) $\begin{pmatrix}1&2\\1.00001&2\end{pmatrix}$；(d) $\begin{pmatrix}1.003&58.09\\5.550&321.8\end{pmatrix}$；(e) $\begin{pmatrix}1&-1&-1\\0&1&-1\\0&0&-1\end{pmatrix}$；(f) $\begin{pmatrix}0.04&0.01&-0.01\\0.2&0.5&-0.2\\1&2&4\end{pmatrix}$。

**解题思路**：$\lVert A\rVert_\infty$ 是**最大绝对行和**；对 $2\times 2$ 阵直接用 $A^{-1} = \frac{1}{ad-bc}\begin{pmatrix}d&-b\\-c&a\end{pmatrix}$ 手算（可直观看到行列式极小时 $K_\infty$ 爆炸！）。

**详细解答**：

| 小题 | $\lVert A\rVert_\infty$ | $\lVert A^{-1}\rVert_\infty$ | $K_\infty(A)$ | 性态 |
| :---: | :---: | :---: | :---: | :---: |
| (a) | $\frac{1}{2}+\frac{1}{3} = 0.8333$ | $60$（因 $A^{-1}=\begin{pmatrix}18&-24\\-24&36\end{pmatrix}$） | **`50.0`** | 略病态 |
| (b) | $6.8+2.9 = 9.7$ | $24.88$（$\det=0.43$） | **`241.4`** | 病态 |
| (c) | $3.00001$ | $2.00001\times 10^5$（$\det=-2\times 10^{-5}$） | **`6.00×10^5`** | **极度病态** |
| (d) | $5.55+321.8 = 327.35$ | $1038$（$\det=0.366$） | **`3.40×10^5`** | **极度病态** |
| (e) | $3$ | $4$（因 $A^{-1}=\begin{pmatrix}1&1&-2\\0&1&-1\\0&0&-1\end{pmatrix}$） | **`12.0`** | 良态 |
| (f) | $1+2+4 = 7$ | $28.31$ | **`198.2`** | 中度病态 |

</details>

<details markdown="1">
<summary>§7.4 #9（作业）　3×3 Hilbert 矩阵 4 位舍入求逆演示（病态击穿）</summary>

**题目**：使用 **4 位十进制四舍五入算术**计算 $3\times 3$ Hilbert 矩阵 $H^{(3)}$ 的逆矩阵 $H^{-1}$，然后再用同样的 4 位算术计算 $\hat{H} = (H^{-1})^{-1}$，并求出误差 $\lVert H - \hat{H}\rVert_\infty$。

**解题思路**：把原矩阵中的 $\frac{1}{3}\to 0.3333$ 后做带部分主元的 Gauss–Jordan 求逆（全程每一步运算保留 4 位有效数字），再把结果反求一次逆，直接对比精确 Hilbert 阵。

**详细解答**：

1. **精确参考**：

$$
H = \begin{pmatrix} 1 & 1/2 & 1/3 \\ 1/2 & 1/3 & 1/4 \\ 1/3 & 1/4 & 1/5 \end{pmatrix}, \qquad H^{-1}_{\text{exact}} = \begin{pmatrix} 9 & -36 & 30 \\ -36 & 192 & -180 \\ 30 & -180 & 180 \end{pmatrix}
$$

   精确条件数高达 $K_\infty(H^{(3)}) = \lVert H\rVert_\infty \lVert H^{-1}\rVert_\infty = \frac{11}{6} \times 408 = \mathbf{748}$！

2. **4 位四舍五入执行两次求逆**：
   - 初始舍入：$H_4 = \begin{pmatrix} 1 & 0.5 & 0.3333 \\ 0.5 & 0.3333 & 0.25 \\ 0.3333 & 0.25 & 0.2 \end{pmatrix}$；
   - 第一次 4 位 Gauss–Jordan 求逆得：

$$
H^{-1}_4 = \begin{pmatrix} 9.177 & -36.98 & 30.94 \\ -36.98 & 197.4 & -185.2 \\ 30.94 & -185.2 & 185.0 \end{pmatrix}
$$

     （仅一次求逆，最大元素已从 `192` 漂移到 **`197.4`**，相对误差近 **3%**！）

   - 对 $H^{-1}_4$ 再做一次 4 位求逆得：

$$
\hat{H} = \begin{pmatrix} 0.9889 & 0.4920 & 0.3268 \\ 0.4918 & 0.3274 & 0.2453 \\ 0.3268 & 0.2453 & 0.1962 \end{pmatrix}
$$

3. **误差计算**：第 1 行误差最大：

$$
\lvert 1 - 0.9889\rvert + \lvert 0.5 - 0.4920\rvert + \lvert 0.33333 - 0.3268\rvert = 0.0111 + 0.0080 + 0.00653 = \mathbf{0.0256}
$$

   即 **$\lVert H - \hat{H}\rVert_\infty \approx 0.0256$**（因为 $K_\infty(H^{(3)})=748 \approx 10^{2.87}$，4 位有效数字被吃掉将近 **3 位**，只剩 1~2 位可信！）。

</details>
