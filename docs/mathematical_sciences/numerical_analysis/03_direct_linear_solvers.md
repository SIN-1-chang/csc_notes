# Chapter 6: Direct Methods for Solving Linear Systems（线性方程组直接解法）

!!! abstract
    Numerical Analysis | 第六章课堂整合笔记

    参考：`NA03_Ch6_AB(1).ppt`、`NA04_Ch6_B.ppt`、Burden & Faires Ch 6。

## 0 本章研究的基本问题

- **基本问题**：给定 $n \times n$ 非奇异矩阵 $A$ 与右端向量 $\vec{b}$，在**有限步算术运算内**精确（忽略舍入误差）求出方程组 **$A\vec{x} = \vec{b}$** 的解。
- **核心矛盾**：直接按克拉默法则开销为 $O(n!)$ 毫无实用价值；而朴素高斯消去遇到零主元或极小主元时，舍入误差会急剧放大，且多右端项时会重复消元。
- **本章路线**：高斯消去 + 主元交换（把矩阵变上三角并控误差） → $LU$ 分解（把消元结果存下来，多右端项只需 $O(n^2)$） → 利用特殊结构降耗/保稳定（严格对角占优、对称正定 Cholesky、三对角追赶法 $O(n)$）。

---

## 1 高斯消去法与主元策略 (Gaussian Elimination & Pivoting)

求解 $A\vec{x} = \vec{b}$（$n\times n$）时，前向消元将增广矩阵 $[A\mid \vec{b}]$ 化为上三角（耗时 $\approx \dfrac{2}{3}n^3$ 次浮点运算），回代求解（耗时 $\approx n^2$）。

为避免主元为零或极小主元导致舍入误差爆炸，必须使用**主元交换（Pivoting）**：

| 策略 | 选主元规则 | 特点 |
| :--- | :--- | :--- |
| **部分/列主元 (Partial)** | 在当前列 $k \le i \le n$ 中选 $\lvert a_{ik}\rvert$ 最大者换到第 $k$ 行 | 工程标配，开销极小 |
| **按比例列主元 (Scaled Partial)** | 预计算每行尺度 $s_i = \max_j \lvert a_{ij}\rvert$，选 $\lvert a_{ik}\rvert / s_i$ 最大行 | 消除不同行量级差异 |
| **全主元 (Complete)** | 在右下角子阵中选全局最大元，同时换行与换列 | 最稳健但开销最大，需记录未知数置换 |

---

## 2 矩阵三角分解：$A = LU$ 与 $PA = LU$

![LU 分解矩阵块结构示意](assets/03/lu_decomposition.svg)

*图 3.1　矩阵三角分解 $A = LU$（$L$ 为单位下三角矩阵，$U$ 为上三角矩阵）*

分解完成后，对多个右端项 $\vec{b}$ 求解 $A\vec{x} = \vec{b}$ 只需两次 $O(n^2)$ 三角回代：

$$
L\vec{y} = \vec{b} \quad (\text{前代}), \qquad U\vec{x} = \vec{y} \quad (\text{回代})
$$

* **Doolittle 分解**：$l_{ii} = 1$（高斯消去法的乘子 $m_{ik} = a_{ik}^{(k)}/a_{kk}^{(k)}$ 直接存入 $L$ 的下三角，无需额外计算！）。
* **Crout 分解**：$u_{ii} = 1$。
* **存在唯一性**：若 $A$ 的所有 $1, \dots, n-1$ 阶顺序主子式非零，则无行交换 $LU$ 分解存在且唯一；若需要行交换，则存在置换矩阵 $P$ 使 $PA = LU$。

---

## 3 特殊矩阵分解：严格对角占优、对称正定与三对角

### 3.1 严格对角占优矩阵 (Strictly Diagonally Dominant)

若对每一行 $i = 1, \dots, n$ 均有：

$$
\lvert a_{ii} \rvert > \sum_{j=1,\, j\neq i}^{n} \lvert a_{ij} \rvert
$$

则 $A$ 必**非奇异**，且无需换行交换的高斯消去法稳定可解（同时也是第 7 章 Jacobi / Gauss–Seidel 收敛的充分条件）。

### 3.2 对称正定矩阵 (SPD) 与 Cholesky 分解

对称矩阵 $A = A^T$ 若对任意非零 $\vec{x}$ 满足 $\vec{x}^T A\vec{x} > 0$，称对称正定（等价于所有顺序主子式 $> 0$，或所有特征值 $> 0$）。此时存在唯一的**下三角矩阵 $L$**（对角元 $> 0$）满足：

$$
A = LL^T \qquad (\text{Cholesky 分解，运算量仅约普通 LU 的一半})
$$

逐列/逐行计算公式：

$$
l_{ii} = \sqrt{a_{ii} - \sum_{k=1}^{i-1} l_{ik}^2}, \qquad l_{ji} = \frac{1}{l_{ii}}\left(a_{ji} - \sum_{k=1}^{i-1} l_{jk} l_{ik}\right) \quad (j > i)
$$

*(亦有避免开方的 $LDL^T$ 分解，$D$ 为对角阵、$L$ 为单位下三角。)*

### 3.3 三对角矩阵（Thomas 追赶法）

仅主对角与上下次对角非零的三对角方程组（如三次样条与有限差分！），可利用 Crout 分解在 **$O(n)$** 时间内求解（只需 $5n-4$ 次乘除），无需存储零元素。

## 4 课后作业与典型例题精解（Burden & Faires 第 7 版）

> 对应课件作业：`p.357–358 #8, 11`；`p.397 #7`；`p.401–402` 证明；`p.412 #17`（另附 Cholesky/SPD 判定思路与 `#16` 对比）。

<details markdown="1">
<summary>§6.1 #8 & #11（作业）　Gauss–Jordan 消去法与精确运算量对比</summary>

**题目**：
- **#8**：用 Gauss–Jordan 法（把主元上方和下方元素**同时**消成 0，最后每行直接除以主元）求解给定线性方程组，并对比高斯消去法。
- **#11**：证明 Gauss–Jordan 法求解 $n\times n$ 方程组需要 **$\dfrac{n^3}{2} + n^2 - \dfrac{n}{2}$** 次乘除和 **$\dfrac{n^3}{2} - \dfrac{n}{2}$** 次加减（约为高斯消去法 $\approx \frac{1}{3}n^3$ 的 **1.5 倍**！）。

**#11 证明核心**：第 $i$ 步（$i = 1, \dots, n$）需消去**其余 $n-1$ 行**的第 $i$ 列元素，每行从第 $i+1$ 列到第 $n+1$ 列共 $(n + 1 - i)$ 个位置（另加 $n-1$ 次求乘子）：
- 乘除总次数（含最后 $n$ 次除以对角主元）：

$$
\sum_{i=1}^{n} (n-1)\big[1 + (n+1-i)\big] + n = (n-1)\sum_{i=1}^{n}(n+2-i) + n = (n-1)\frac{n(n+3)}{2} + n = \frac{n^3}{2} + n^2 - \frac{n}{2}
$$

- 加减总次数：

$$
\sum_{i=1}^{n}(n-1)(n+1-i) = (n-1)\frac{n(n+1)}{2} = \frac{n^3}{2} - \frac{n}{2}
$$

*启示*：实际解方程组**优先用高斯消去 / $LU$ 分解**，Gauss–Jordan 仅适合同时求逆矩阵 $[A \mid I] \to [I \mid A^{-1}]$。

</details>

<details markdown="1">
<summary>§6.5 #7（作业）　$LU$ 分解与前代 $L\vec{y} = \vec{b}$ 浮点运算量证明</summary>

**题目**：证明在 Doolittle $LU$ 分解中（设 $l_{ii} = 1$），分解阶段需 $\frac{1}{3}n^3 - \frac{1}{3}n$ 次乘除与 $\frac{1}{3}n^3 - \frac{1}{2}n^2 + \frac{1}{6}n$ 次加减；求解 $L\vec{y} = \vec{b}$ 需 $\frac{1}{2}n^2 - \frac{1}{2}n$ 次乘除与加减。

**证明**：
1. **分解阶段**（第 $i$ 步，$i = 1,\dots,n-1$，对 $j = i+1,\dots,n$ 消元，只更新系数矩阵 $A$，不更新 $\vec{b}$）：
   - 计算乘子 $m_{ji} = a_{ji}/a_{ii}$：$(n-i)$ 次除法；
   - 更新第 $j$ 行 $k = i+1,\dots,n$：$(n-i)$ 次乘法与 $(n-i)$ 次减法；
   - 合计乘除：$\sum_{i=1}^{n-1}\big[(n-i) + (n-i)^2\big] = \frac{(n-1)n}{2} + \frac{(n-1)n(2n-1)}{6} = \mathbf{\dfrac{1}{3}n^3 - \dfrac{1}{3}n}$；
   - 合计加减：$\sum_{i=1}^{n-1}(n-i)^2 = \mathbf{\dfrac{1}{3}n^3 - \dfrac{1}{2}n^2 + \dfrac{1}{6}n}$。
2. **前代阶段**（$y_i = b_i - \sum_{j=1}^{i-1} l_{ij}y_j$，因 $l_{ii} = 1$ 无需除法）：
   - 对每个 $i = 2,\dots,n$ 需 $(i-1)$ 次乘法和 $(i-1)$ 次减法；
   - 合计各 $\sum_{i=2}^{n}(i-1) = \mathbf{\dfrac{1}{2}n^2 - \dfrac{1}{2}n}$。

</details>

<details markdown="1">
<summary>§6.6 #17（作业）　含参矩阵奇异、严格对角占优、对称与正定参数判定</summary>

**题目**：给定矩阵

$$
A = \begin{pmatrix} \alpha & 1 & 0 \\ \beta & 2 & 1 \\ 0 & 1 & 2 \end{pmatrix}
$$

求使 $A$ 满足以下性质的 $\alpha, \beta$：(a) 奇异；(b) 严格对角占优；(c) 对称；(d) 对称正定。

**解答**：
- **(a) 奇异（$\det A = 0$）**：按第一行展开 $\det A = \alpha(4 - 1) - 1(2\beta - 0) = 3\alpha - 2\beta = 0 \implies \mathbf{\beta = \dfrac{3}{2}\alpha}$（即 $3\alpha = 2\beta$）。
- **(b) 严格对角占优**：逐行检验：
  - 第 1 行：$\lvert\alpha\rvert > \lvert 1\rvert + 0 \implies \lvert\alpha\rvert > 1$；
  - 第 2 行：$\lvert 2\rvert > \lvert\beta\rvert + \lvert 1\rvert \implies \lvert\beta\rvert < 1$；
  - 第 3 行：$\lvert 2\rvert > 0 + \lvert 1\rvert = 1$（恒成立）。
  - 故条件为 **$\lvert\alpha\rvert > 1$ 且 $\lvert\beta\rvert < 1$**。
- **(c) 对称（$A = A^T$）**：唯一非对称对为 $(1,2)$ 与 $(2,1)$，故 **$\beta = 1$**（$\alpha$ 任意）。
- **(d) 正定（对称 + 顺序主子式全 $> 0$）**：
  - 由对称性必有 **$\beta = 1$**；
  - 1 阶主子式：$\Delta_1 = \alpha > 0$；
  - 2 阶主子式：$\Delta_2 = 2\alpha - 1 > 0 \implies \alpha > \frac{1}{2}$；
  - 3 阶主子式：$\Delta_3 = 3\alpha - 2 > 0 \implies \alpha > \frac{2}{3}$。
  - 取交集得 **$\beta = 1$ 且 $\alpha > \dfrac{2}{3}$**。

</details>
