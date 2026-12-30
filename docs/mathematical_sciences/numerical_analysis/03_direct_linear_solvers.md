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

<details markdown="1">
<summary>手算全流程示例：Doolittle $LU$ 分解 + 前代 + 回代完整 $3\times 3$ 流程</summary>

**问题**：用 Doolittle $LU$ 分解（$l_{ii}=1$）求解方程组 $A\vec{x}=\vec{b}$：

$$
A = \begin{bmatrix} 2 & 1 & 1 \\ 4 & 3 & 3 \\ 8 & 7 & 9 \end{bmatrix}, \qquad \vec{b} = \begin{bmatrix} 4 \\ 10 \\ 24 \end{bmatrix}
$$

**第 1 步：高斯消去同时记录乘子 $m_{ik}$**

* **消去第 1 列**（主元 $a_{11}=2$）：
  - 乘子 $l_{21} = m_{21} = \dfrac{4}{2} = \mathbf{2}$，$R_2 \leftarrow R_2 - 2R_1 \implies [0,\; 1,\; 1]$
  - 乘子 $l_{31} = m_{31} = \dfrac{8}{2} = \mathbf{4}$，$R_3 \leftarrow R_3 - 4R_1 \implies [0,\; 3,\; 5]$
  - 当前矩阵：$\begin{bmatrix} 2 & 1 & 1 \\ 0 & 1 & 1 \\ 0 & 3 & 5 \end{bmatrix}$

* **消去第 2 列**（主元 $a_{22}^{(2)}=1$）：
  - 乘子 $l_{32} = m_{32} = \dfrac{3}{1} = \mathbf{3}$，$R_3 \leftarrow R_3 - 3R_2 \implies [0,\; 0,\; 2]$

**第 2 步：写出 $L$ 与 $U$（强烈建议心算验算 $LU=A$）**

$$
L = \begin{bmatrix} 1 & 0 & 0 \\ \mathbf{2} & 1 & 0 \\ \mathbf{4} & \mathbf{3} & 1 \end{bmatrix}, \qquad U = \begin{bmatrix} 2 & 1 & 1 \\ 0 & 1 & 1 \\ 0 & 0 & 2 \end{bmatrix}
$$

快速验算：$L_{3,:}\cdot U_{:,3} = 4(1) + 3(1) + 1(2) = 9 = a_{33}$，正确！

**第 3 步：前代求解 $L\vec{y} = \vec{b}$（从上往下）**

* $y_1 = 4$
* $2y_1 + y_2 = 10 \implies y_2 = 10 - 8 = 2$
* $4y_1 + 3y_2 + y_3 = 24 \implies y_3 = 24 - 16 - 6 = 2$

得 $\vec{y} = [4,\; 2,\; 2]^T$。

**第 4 步：回代求解 $U\vec{x} = \vec{y}$（从下往上）**

* $2x_3 = 2 \implies x_3 = 1$
* $x_2 + x_3 = 2 \implies x_2 = 2 - 1 = 1$
* $2x_1 + x_2 + x_3 = 4 \implies x_1 = \dfrac{4 - 1 - 1}{2} = 1$

最终解 $\vec{x} = [1,\; 1,\; 1]^T$。若考题紧接着要求解**同一个 $A$ 的另一个右端项 $\vec{b}'$**，无需重做第 1–2 步，直接重做第 3–4 步即可！

</details>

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

> 对应课件作业：`p.357–358 #8, 11`；`p.397 #7`；`p.412 #17`。

<details markdown="1">
<summary>§6.1 #8（作业）　写出 Gauss–Jordan 消去法的规范伪代码算法</summary>

**题目**：Gauss–Jordan 消去法是对标准高斯消去法的改造：在第 $i$ 步中，不仅消去主元**下方**行 $E_{i+1}, \dots, E_n$ 的 $x_i$ 系数，同时消去主元**上方**行 $E_1, \dots, E_{i-1}$ 的 $x_i$ 系数，最终将增广矩阵 $[A \mid \mathbf{b}]$ 化为对角矩阵，直接由 $x_i = a_{i,n+1}^{(i)} / a_{ii}^{(i)}$ 得出解（免去回代）。**请仿照教材 Algorithm 6.1 的格式构造 Gauss–Jordan 算法。**

**解题思路**：把 Algorithm 6.1 的内层循环 `for j = i+1 to n` 改为 `for j = 1 to n (j != i)`，并在最后把回代阶段替换为一行对角除法即可！

**详细算法（伪代码）**：

- **输入**：方程阶数 $n$；增广矩阵 $A = [a_{ij}]$（$1 \le i \le n,\; 1 \le j \le n+1$）。
- **输出**：解向量 $(x_1, \dots, x_n)$，或提示“无唯一解”。

```text
Step 1  For i = 1, ..., n do Steps 2-4:
Step 2      Let p be the smallest integer with i <= p <= n and a[p][i] != 0.
            If no integer p can be found, then OUTPUT("no unique solution exists"); STOP.
Step 3      If p != i then perform row swap (E_p <-> E_i).
Step 4      For j = 1, ..., n do:            // 同时消去上方 (j < i) 和下方 (j > i)
                If j != i then:
                    Set m_ji = a[j][i] / a[i][i]
                    Perform (E_j - m_ji * E_i) -> E_j
Step 5  For i = 1, ..., n do:                // 免回代，直接除以主元
            Set x[i] = a[i][n+1] / a[i][i]
Step 6  OUTPUT(x[1], ..., x[n]); STOP.
```

> **易错点**：
> 1. Step 4 必须跳过 `j == i`，否则会把当前主元行自己减成全零！
> 2. 实际编码时，更新行 `E_j` 的列循环只需从 `k = i+1` 到 `n+1`（或把 `a[j][i]` 直接置 0），可以避免无意义的零减零运算。

</details>

<details markdown="1">
<summary>§6.1 #11（作业）　Gauss–Jordan 精确运算量证明与高斯消去法数值对比表</summary>

**题目**：

- (a) 证明 Gauss–Jordan 法求解 $n \times n$ 线性方程组需要 $\dfrac{n^3}{2} + n^2 - \dfrac{n}{2}$ 次乘除法和 $\dfrac{n^3}{2} - \dfrac{n}{2}$ 次加减法；
- (b) 列出 $n = 3, 10, 50, 100$ 时 Gauss–Jordan 与高斯消去法（Algorithm 6.1）的运算次数对比表，说明哪种方法计算量更少。

**解题思路**：把每一步需要更新的**行数**与**列数**数清楚，利用求和公式 $\sum_{i=1}^n i = \frac{n(n+1)}{2}$ 即可一次证出。

**详细解答**：

**(a) 精确计数证明**：
在第 $i$ 步消元（$i = 1, \dots, n$）中：

- 需要消去**除第 $i$ 行外的其余 $n-1$ 行**的第 $i$ 列元素；
- 对每一行 $j \neq i$：
  - 先做 **1 次除法**计算乘子 $m_{ji} = a_{ji}/a_{ii}$；
  - 对列 $k = i+1, \dots, n+1$（共 **$n + 1 - i$** 列），各做 **1 次乘法与 1 次减法**。
- 最后 Step 5 求出 $x_i = a_{i,n+1}/a_{ii}$，共需 **$n$ 次除法**。

因此：

- **乘除法总数**：

$$
\begin{aligned}
\text{M/D} &= \sum_{i=1}^{n} (n-1)\big[1 + (n + 1 - i)\big] + n = (n-1)\sum_{i=1}^{n}(n + 2 - i) + n \\
&= (n-1)\left[n(n+2) - \frac{n(n+1)}{2}\right] + n = (n-1)\frac{n(n+3)}{2} + n \\
&= \frac{n(n^2 + 2n - 3) + 2n}{2} = \mathbf{\frac{n^3}{2} + n^2 - \frac{n}{2}}
\end{aligned}
$$

- **加减法总数**：

$$
\text{A/S} = \sum_{i=1}^{n}(n-1)(n + 1 - i) = (n-1)\frac{n(n+1)}{2} = \mathbf{\frac{n^3}{2} - \frac{n}{2}}
$$

**(b) 对比表**（标准高斯消去法 Algorithm 6.1：乘除 $\frac{n^3}{3}+n^2-\frac{n}{3}$，加减 $\frac{n^3}{3}+\frac{n^2}{2}-\frac{5n}{6}$）：

| $n$ | GJ 乘除 | 高斯消去 乘除 | GJ 加减 | 高斯消去 加减 |
| :---: | :---: | :---: | :---: | :---: |
| $3$ | `21` | `17` | `12` | `11` |
| $10$ | `595` | `430` | `495` | `375` |
| $50$ | `64,975` | `44,150` | `62,475` | `42,875` |
| $100$ | `509,950` | `343,300` | `499,950` | `338,250` |

> **结论**：**高斯消去法显著更省计算量**——当 $n$ 较大时，Gauss–Jordan 的计算量约为高斯消去法的 **1.5 倍**（$\frac{1}{2}n^3$ vs. $\frac{1}{3}n^3$），因此求解方程组优先用高斯消去 / $LU$ 分解，Gauss–Jordan 仅适合同时求逆矩阵 $[A\mid I]\to[I\mid A^{-1}]$。

</details>

<details markdown="1">
<summary>§6.5 #7（作业）　Doolittle $LU$ 分解与前代 $L\vec{y} = \vec{b}$ 运算量证明</summary>

**题目**：证明在对 $n \times n$ 矩阵做 Doolittle $LU$ 分解（约定对角元 $l_{ii} = 1$）时：

- (a) 分解阶段需要 $\dfrac{1}{3}n^3 - \dfrac{1}{3}n$ 次乘除法和 $\dfrac{1}{3}n^3 - \dfrac{1}{2}n^2 + \dfrac{1}{6}n$ 次加减法；
- (b) 前代求解 $L\vec{y} = \vec{b}$ 需要 $\dfrac{1}{2}n^2 - \dfrac{1}{2}n$ 次乘除法和同等次数的加减法。

**解题思路**：与高斯消去法唯一区别是**分解阶段不触碰右端向量 $\vec{b}$**，故每行只需更新到第 $n$ 列（而不是 $n+1$ 列）。

**详细解答**：

1. **分解阶段**（外层 $i = 1, \dots, n-1$，内层消去行 $j = i+1, \dots, n$，共 $(n-i)$ 行）：
   - 求乘子 $l_{ji} = a_{ji}^{(i)}/a_{ii}^{(i)}$：每行 1 次除法 $\implies (n-i)$ 次；
   - 更新列 $k = i+1, \dots, n$（共 $(n-i)$ 列）：每项 1 次乘法 + 1 次减法 $\implies (n-i)^2$ 次。
   - 令 $m = n - i$（随 $i$ 从 $1$ 到 $n-1$，$m$ 从 $n-1$ 遍历到 $1$）：
     - 乘除总数：

$$
\sum_{m=1}^{n-1}(m + m^2) = \frac{(n-1)n}{2} + \frac{(n-1)n(2n-1)}{6} = \frac{(n-1)n(2n+2)}{6} = \frac{n(n^2-1)}{3} = \mathbf{\frac{1}{3}n^3 - \frac{1}{3}n}
$$

     - 加减总数：

$$
\sum_{m=1}^{n-1} m^2 = \frac{(n-1)n(2n-1)}{6} = \frac{2n^3 - 3n^2 + n}{6} = \mathbf{\frac{1}{3}n^3 - \frac{1}{2}n^2 + \frac{1}{6}n}
$$

2. **前代求解 $L\vec{y} = \vec{b}$**（利用 $l_{ii}=1$，公式为 $y_1 = b_1$，$y_i = b_i - \sum_{j=1}^{i-1} l_{ij}y_j$）：
   - $i = 1$：0 次运算；
   - $i = 2, \dots, n$：无需除法，各做 $(i-1)$ 次乘法和 $(i-1)$ 次减法；
   - 合计乘法 = 合计减法 = $\sum_{i=2}^n (i-1) = \mathbf{\dfrac{1}{2}n^2 - \dfrac{1}{2}n}$。

</details>

<details markdown="1">
<summary>§6.6 #17（作业）　含参矩阵奇异、严格对角占优、对称与正定参数判定</summary>

**题目**：给定矩阵

$$
A = \begin{pmatrix} \alpha & 1 & 0 \\ \beta & 2 & 1 \\ 0 & 1 & 2 \end{pmatrix}
$$

分别求使 $A$ 满足下列性质的所有实数 $\alpha, \beta$ 条件：

- (a) 奇异（不可逆）；
- (b) 严格对角占优；
- (c) 对称；
- (d) 对称正定。

**解题思路**：严格套用四个判定准则——$\det A=0$、每行 $|a_{ii}| > \sum_{j\neq i}|a_{ij}|$、$a_{ij}=a_{ji}$、对称阵 Sylvester 准则（所有顺序主子式 $> 0$）。

**详细解答**：

- **(a) 奇异（$\det A = 0$）**：按第 1 行展开行列式：

$$
\det A = \alpha \begin{vmatrix} 2 & 1 \\ 1 & 2 \end{vmatrix} - 1 \begin{vmatrix} \beta & 1 \\ 0 & 2 \end{vmatrix} = \alpha(4-1) - 1(2\beta-0) = 3\alpha - 2\beta
$$

  令 $\det A = 0 \implies \mathbf{3\alpha = 2\beta}$（即 $\beta = \dfrac{3}{2}\alpha$）。

- **(b) 严格对角占优**：逐行检查主元绝对值是否**严格大于**同行非对角元绝对值之和：
  - 第 1 行：$\lvert\alpha\rvert > \lvert 1\rvert + \lvert 0\rvert \implies \lvert\alpha\rvert > 1$；
  - 第 2 行：$\lvert 2\rvert > \lvert\beta\rvert + \lvert 1\rvert \implies \lvert\beta\rvert < 1$；
  - 第 3 行：$\lvert 2\rvert > \lvert 0\rvert + \lvert 1\rvert = 1$（恒成立）。
  - 综合得：**$\lvert\alpha\rvert > 1$ 且 $\lvert\beta\rvert < 1$**。

- **(c) 对称（$A = A^T$）**：对比 $(i,j)$ 与 $(j,i)$：$(1,3)=(3,1)=0$，$(2,3)=(3,2)=1$，仅需 $(1,2)=(2,1)$，即 **$\beta = 1$**（$\alpha \in \mathbb{R}$ 任意）。

- **(d) 对称正定（SPD）**：
  1. 先满足对称性：$\mathbf{\beta = 1}$；
  2. 再检验全部 3 个顺序主子式严格为正：
     - $\Delta_1 = \alpha > 0 \implies \alpha > 0$；
     - $\Delta_2 = \begin{vmatrix}\alpha & 1 \\ 1 & 2\end{vmatrix} = 2\alpha - 1 > 0 \implies \alpha > \dfrac{1}{2}$；
     - $\Delta_3 = \det A = 3\alpha - 2(1) = 3\alpha - 2 > 0 \implies \alpha > \dfrac{2}{3}$。
  3. 三者取交集得：**$\beta = 1$ 且 $\alpha > \dfrac{2}{3}$**。

> **易错提醒**：正定判定必须取所有顺序主子式 $>0$ 的交集；本题中若 $\alpha = 0.6$，$\Delta_1, \Delta_2 > 0$ 但 $\Delta_3 = -0.2 < 0$，仍然不是正定阵！

</details>
