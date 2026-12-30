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

## 4 课后作业题号（Burden & Faires 第 7 版 · 待补题解）

- `NA04_Ch7_B.ppt`：阅读证明 Theorem 7.7 (p.423)；p.429–430 `#5(a), 7, 13`
- `NA05_Ch7_B(1).ppt`：p.436 `#3`；p.453 `#13`
- `NA06_Ch7_B.ppt`：p.462–464 `#1, 9`
