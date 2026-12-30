# Chapter 9: Approximating Eigenvalues（特征值与特征向量近似）

!!! abstract
    Numerical Analysis | 第九章课堂整合笔记

    参考：`NA06_Ch9_B.ppt`、Burden & Faires Ch 9（§9.2 幂法与反幂法 + 盖尔圆盘定理）。

## 0 本章研究的基本问题

- **基本问题**：给定 $n \times n$ 矩阵 $A$，求满足 **$A\vec{v} = \lambda\vec{v}$** 的特征值 $\lambda$ 与特征向量 $\vec{v}$（例如判断矩阵谱半径、迭代法是否收敛、主成分分析等）。
- **核心矛盾**：按定义展开特征多项式 $\det(A - \lambda I) = 0$ 再求根，当 $n \ge 5$ 时没有根式解，且多项式系数微扰对根极其敏感。
- **本章路线**：盖尔圆盘定理（不解方程先圈出特征值大致范围） → 归一化幂法（反复乘矩阵自动放大模最大特征值） → 位移与降阶/正交化（加快收敛并挖出 $\lambda_2$） → 反幂法（通过 $(A-qI)^{-1}$ 精准狙击任意指定数值 $q$ 附近的特征值）。

---

## 1 盖尔圆盘定理 (Gershgorin Circle Theorem)

对 $n\times n$ 矩阵 $A$，定义第 $i$ 个圆盘（以对角元 $a_{ii}$ 为圆心、该行其余元素绝对值之和为半径）：

$$
R_i = \left\{ z \in \mathbb{C} : \lvert z - a_{ii}\rvert \le \sum_{j=1,\,j\neq i}^{n} \lvert a_{ij}\rvert \right\}
$$

则 **$A$ 的所有特征值都落在 $\bigcup_{i=1}^n R_i$ 中**；且若某 $k$ 个圆盘的并集与其他圆盘互不相交，则该并集内恰有 $k$ 个特征值（计重数）。

![盖尔圆盘定理复平面示意](assets/05/gershgorin_disks.svg)

*图 5.1　复平面上的盖尔圆盘：所有特征值必落在各圆盘并集内*

---

## 2 幂法 (The Power Method)

假设 $A$ 可对角化且具有唯一**主特征值（模最大）**：$\lvert\lambda_1\rvert > \lvert\lambda_2\rvert \ge \dots \ge \lvert\lambda_n\rvert$。

### 2.1 归一化幂法迭代

任取初始非零向量 $\vec{x}^{(0)}$（要求其在 $\vec{v}_1$ 方向有非零分量），重复：

1. 计算 $\vec{y}^{(k)} = A\vec{x}^{(k-1)}$；
2. 取最大模分量索引 $p_k$（使 $\lvert y_{p_k}^{(k)}\rvert = \lVert\vec{y}^{(k)}\rVert_\infty$）；
3. 特征值近似：$\mu^{(k)} = y_{p_k}^{(k)} / x_{p_k}^{(k-1)}$；归一化：$\vec{x}^{(k)} = \vec{y}^{(k)} / y_{p_k}^{(k)}$。

* **收敛速率**：由比率 **$\lvert \lambda_2 / \lambda_1\rvert$** 决定（比值越小越快）。
* **失效情形**：若 $\lambda_1 = -\lambda_2$（一对等模异号特征值），或初始向量恰与主特征向量正交（$\alpha_1 = 0$），幂法不收敛。可用 **Aitken $\Delta^2$** 加速 $\mu^{(k)}$。
* **对称阵加速**：对实对称矩阵 $A$，可用 **Rayleigh 商** $\mu^{(k)} = \dfrac{(\vec{x}^{(k)})^T A \vec{x}^{(k)}}{(\vec{x}^{(k)})^T \vec{x}^{(k)}}$ 获得二阶特征值精度！

### 2.2 期末高频：位移加速与求模第二大特征值

1. **位移幂法（Shift）**：矩阵 $A - pI$ 的特征值为 $\lambda_i - p$。当已知 $\lambda_1 > \lambda_2 \ge \dots \ge \lambda_n$ 时，课件 `NA06_Ch9_B.ppt` S6 指出**最优位移**为：

$$
p = \frac{\lambda_2 + \lambda_n}{2}
$$

   可将最慢的次主导比值压到最小！
2. **求模第二大特征值 $\lambda_2$（降阶 / 正交化 / Deflation）**：
   - 若已知主特征值 $\lambda_1$ 与主特征向量 $\vec{v}_1$，可通过构造**降阶矩阵（Wielandt deflation）**消除 $\lambda_1$，或每次在幂法迭代中将当前向量**正交投影到 $\vec{v}_1^\perp$**（对称阵直接 $\vec{y} \leftarrow \vec{y} - \frac{\vec{v}_1^T\vec{y}}{\vec{v}_1^T\vec{v}_1}\vec{v}_1$），再运行幂法即可收敛到 $\lambda_2$！

---

## 3 反幂法 (Inverse Power Method)

若已知某个特征值 $\lambda_i$ 最靠近指定常数 $q$（即 $\lvert\lambda_i - q\rvert \ll \lvert\lambda_j - q\rvert$，$j\neq i$），则 $(A - qI)^{-1}$ 的主特征值恰为 $\dfrac{1}{\lambda_i - q}$。

每次不显式求逆，而是**预分解 $PA - PqI = LU$**，迭代解线性方程组：

$$
(A - qI)\vec{y}^{(k)} = \vec{x}^{(k-1)}, \qquad \mu^{(k)} = \frac{y_{p_k}^{(k)}}{x_{p_k}^{(k-1)}} \implies \lambda_i \approx q + \frac{1}{\mu^{(k)}}
$$

* 取 $q = 0$ 即求**模最小特征值**；若 $q$ 每步更新为当前 Rayleigh 商，即得**三次收敛的 Rayleigh 商迭代**。

## 4 课后作业说明

- `NA06_Ch9_B.ppt` 未单独列出书面作业题号；建议重点掌握：归一化幂法手算 2–3 步、反幂法求靠近 $q$ 的特征值、降阶/正交化求 $\lambda_2$、以及 CC98 提到的 Aitken 加速与最优位移。
