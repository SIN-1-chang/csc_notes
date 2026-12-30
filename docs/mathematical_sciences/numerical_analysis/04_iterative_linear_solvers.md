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
3. **充分条件 2**：若 $A$ **对称正定（SPD）**，则 GS 收敛；且 **SOR 当且仅当 $0 < \omega < 2$ 时收敛**（Kahan 定理给出了一般矩阵 SOR 收敛的必要条件 $0 < \omega < 2$）。
4. **最优松弛因子**（对三对角 SPD 矩阵）：$\omega_{\text{opt}} = \dfrac{2}{1 + \sqrt{1 - [\rho(T_J)]^2}}$。
5. **误差界估计**：

$$
\lVert \vec{x}^{(k)} - \vec{x} \rVert \le \frac{\lVert T\rVert^k}{1 - \lVert T\rVert}\lVert \vec{x}^{(1)} - \vec{x}^{(0)}\rVert
$$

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
<summary>§7.1 #5(a), #7, #13（作业）　范数计算、非矩阵范数反例与诱导范数性质</summary>

- **#5(a)（矩阵 $1$ 与 $\infty$ 范数对比）**：以课件典型方阵为例，计算时牢记**$\lVert A\rVert_\infty$ 取最大绝对行和**、**$\lVert A\rVert_1$ 取最大绝对列和**。
- **#7（证明 $\lVert A\rVert = \max_{i,j}\lvert a_{ij}\rvert$ 不是矩阵范数）**：只需找到一对矩阵违背**次可乘性** $\lVert AB\rVert \le \lVert A\rVert \lVert B\rVert$！取 $A = B = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$，则 $\lVert A\rVert = \lVert B\rVert = 1$，但 $AB = \begin{pmatrix} 2 & 2 \\ 2 & 2 \end{pmatrix} \implies \lVert AB\rVert = 2 > 1 \cdot 1 = 1$，矛盾！
- **#13（诱导范数证明）**：对任意向量范数，定义 $\lVert A\rVert = \max_{\lVert x\rVert=1}\lVert Ax\rVert$，可直接由向量范数的正定性、齐次性、三角不等式验证前三公理；次可乘性由 $\lVert ABx\rVert \le \lVert A\rVert\lVert Bx\rVert \le \lVert A\rVert\lVert B\rVert\lVert x\rVert$ 立得。

</details>

<details markdown="1">
<summary>§7.2 #3（作业）　判断 8 个矩阵是否满足 $\lim_{k\to\infty} A^k = O$（谱半径检验）</summary>

**判据**：$\lim_{k\to\infty} A^k = O \iff \rho(A) < 1$（仅需计算最大模特征值！）：

| 小题 | 特征值 | 谱半径 $\rho(A)$ | 是否收敛？ |
| :--- | :---: | :---: | :---: |
| (a) $\begin{pmatrix}2&-1\\-1&2\end{pmatrix}$ | $3, 1$ | $3$ | 否 |
| (b) $\begin{pmatrix}0&1\\1&1\end{pmatrix}$ | $\frac{1\pm\sqrt{5}}{2}$ | $\approx 1.618$ | 否 |
| (c) $\begin{pmatrix}0&1/2\\1/2&0\end{pmatrix}$ | $\pm 0.5$ | **$0.5$** | **是** |
| (d) $\begin{pmatrix}1&1\\-2&-2\end{pmatrix}$ | $0, -1$ | $1$ | 否（须**严格** $<1$！） |
| (e)–(h) | 最大模依次为 $3, 7, 5, 4$ | $3, 7, 5, 4$ | 均否 |

</details>

<details markdown="1">
<summary>§7.3 #13（作业）　Kahan 定理证明：SOR 收敛必要条件 $0 < \omega < 2$</summary>

**题目**：证明对任意非零对角元矩阵 $A$，SOR 迭代矩阵 $T_\omega = (D - \omega L)^{-1}[(1-\omega)D + \omega U]$ 必满足 $\rho(T_\omega) \ge \lvert\omega - 1\rvert$，故收敛**必有 $0 < \omega < 2$**。

**证明**（3 行经典行列式法！）：
矩阵特征值之积等于其行列式。注意到 $(D - \omega L)$ 为下三角阵、$[(1-\omega)D + \omega U]$ 为上三角阵：

$$
\prod_{i=1}^{n} \lambda_i = \det(T_\omega) = \frac{\det[(1-\omega)D + \omega U]}{\det(D - \omega L)} = \frac{(1-\omega)^n \prod a_{ii}}{\prod a_{ii}} = (1 - \omega)^n
$$

两边取模并利用 $\lvert\lambda_i\rvert \le \rho(T_\omega)$ 得：

$$
[\rho(T_\omega)]^n \ge \prod_{i=1}^{n}\lvert\lambda_i\rvert = \lvert 1 - \omega\rvert^n \implies \rho(T_\omega) \ge \lvert \omega - 1\rvert
$$

因此若 SOR 收敛（$\rho(T_\omega) < 1$），必有 $\lvert\omega - 1\rvert < 1 \iff \mathbf{0 < \omega < 2}$。

</details>

<details markdown="1">
<summary>§7.4 #1 & #9（作业）　无穷范数条件数 $K_\infty(A)$ 计算与 Hilbert 病态矩阵</summary>

- **#1**（计算 $K_\infty(A) = \lVert A\rVert_\infty \lVert A^{-1}\rVert_\infty$）：

| 小题 | $\lVert A\rVert_\infty$ | $\lVert A^{-1}\rVert_\infty$ | $K_\infty(A)$ | 性态 |
| :--- | :---: | :---: | :---: | :---: |
| (a) 2×2 Hilbert $\begin{pmatrix}1/2&1/3\\1/3&1/4\end{pmatrix}$ | $0.8333$ | $60$ | **$50$** | 略病态 |
| (b) $\begin{pmatrix}3.9&1.6\\6.8&2.9\end{pmatrix}$ | $9.7$ | $24.88$ | **$\approx 241.4$** | 病态 |
| (c) $\begin{pmatrix}1&2\\1.00001&2\end{pmatrix}$ | $3.00001$ | $2\times 10^5$ | **$\approx 6\times 10^5$** | **极度病态** |
| (d) $\begin{pmatrix}1.003&58.09\\5.550&321.8\end{pmatrix}$ | $327.35$ | $1038$ | **$\approx 3.40\times 10^5$** | **极度病态** |
| (e) $\begin{pmatrix}1&-1&-1\\0&1&-1\\0&0&-1\end{pmatrix}$ | $3$ | $4$ | **$12$** | 良态 |
| (f) $\begin{pmatrix}0.04&0.01&-0.01\\0.2&0.5&-0.2\\1&2&4\end{pmatrix}$ | $7$ | $28.31$ | **$\approx 198.2$** | 中度病态 |

- **#9（3×3 Hilbert 矩阵 4 位舍入求逆）**：$H^{(3)}$ 的精确条件数已高达 **$K_\infty(H^{(3)}) = 748$**（$4$ 阶更是 $28{,}375$！），在 4 位舍入算术下计算 $\hat{H} = (H^{-1})^{-1}$ 会损失约 3 位有效数字，产生显著的 $\lVert H - \hat{H}\rVert_\infty$ 偏差，直观演示了**病态矩阵即使无算法 bug 也会被舍入误差击穿**。

</details>
