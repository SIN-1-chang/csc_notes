# Chapter 3: Interpolation and Polynomial Approximation（插值与多项式逼近）

!!! abstract
    Numerical Analysis | 第三章课堂整合笔记

    参考：`NA06_Ch3_B.ppt`、`NA07_Ch3_AB.ppt`、`NA08_Ch3_B.ppt`、Burden & Faires Ch 3。

## 1 拉格朗日插值 (Lagrange Polynomial) 与余项

给定 $n+1$ 个互异节点 $x_0, x_1, \dots, x_n$ 及函数值 $f(x_k)$，存在**唯一**不超过 $n$ 次的多项式 $P_n(x)$ 满足 $P_n(x_k) = f(x_k)$：

$$
P_n(x) = \sum_{k=0}^{n} f(x_k) L_{n,k}(x), \qquad L_{n,k}(x) = \prod_{i=0,\,i\neq k}^{n} \frac{x - x_i}{x_k - x_i}
$$

* **截断误差（插值余项，Theorem 3.3）**：若 $f \in C^{n+1}[a,b]$，则对任意 $x \in [a,b]$ 存在 $\xi(x) \in (a,b)$ 使：

$$
f(x) - P_n(x) = \frac{f^{(n+1)}(\xi(x))}{(n+1)!} \prod_{i=0}^{n} (x - x_i)
$$

* **龙格现象（Runge Phenomenon）**：等距节点高次插值并非次数越高越好！如经典 $f(x) = \dfrac{1}{1+25x^2}$ 在 $[-1,1]$ 上边缘会出现剧烈振荡——解决办法是改用**切比雪夫节点**或**分段三次样条**。

![龙格现象对比](assets/06/runge_phenomenon.svg)

*图 6.1　等距节点 10 次拉格朗日插值在区间边缘出现显著龙格振荡*

---

## 2 Neville 迭代插值与牛顿均差 (Divided Differences)

### 2.1 Neville 算法

无需显式展开多项式系数，逐阶递推单点 $x$ 处的插值值 $Q_{i,j}$：

$$
Q_{i,j} = \frac{(x - x_{i-j})Q_{i,j-1} - (x - x_i)Q_{i-1,j-1}}{x_i - x_{i-j}}, \qquad Q_{i,0} = f(x_i)
$$

### 2.2 牛顿均差表与核心性质

定义 $k$ 阶均差：

$$
f[x_i] = f(x_i), \qquad f[x_i, \dots, x_{i+k}] = \frac{f[x_{i+1}, \dots, x_{i+k}] - f[x_i, \dots, x_{i+k-1}]}{x_{i+k} - x_i}
$$

* **牛顿插值多项式**（增删节点无需重算已有项！）：

$$
P_n(x) = f[x_0] + \sum_{k=1}^{n} f[x_0, \dots, x_k]\prod_{i=0}^{k-1}(x - x_i)
$$

* **高频性质**：① 均差对节点顺序**对称**；② 若 $f \in C^k[a,b]$，存在 $\xi$ 使 $f[x_0,\dots,x_k] = \dfrac{f^{(k)}(\xi)}{k!}$；③ 等距节点 $x_i = x_0 + ih$ 时，$f[x_0,\dots,x_k] = \dfrac{\Delta^k f(x_0)}{k! h^k}$。

---

## 3 Hermite 插值（同时匹配函数值与一阶导数）

给定 $n+1$ 个节点处的 $f(x_i)$ 与 $f'(x_i)$，存在唯一次数 $\le 2n+1$ 的插值多项式 $H_{2n+1}(x)$。

* **实用手算法（重节点均差表）**：将每个节点写两遍 $z_{2i} = z_{2i+1} = x_i$，约定 $f[z_{2i}, z_{2i+1}] = f'(x_i)$，其余按普通均差公式填表即可直接读出牛顿型 $H_{2n+1}(x)$！
* **误差余项**：$f(x) - H_{2n+1}(x) = \dfrac{f^{(2n+2)}(\xi)}{(2n+2)!}\prod_{i=0}^{n}(x - x_i)^2$。

---

## 4 三次样条插值 (Cubic Spline Interpolation)

为避免高次振荡，在每个子区间 $[x_j, x_{j+1}]$ 上用三次多项式 $S_j(x) = a_j + b_j(x-x_j) + c_j(x-x_j)^2 + d_j(x-x_j)^3$ 分段拟合，满足 $4n$ 个条件：

1. **插值条件**：$S_j(x_j) = f(x_j)$，$S_j(x_{j+1}) = f(x_{j+1})$（$2n$ 个）；
2. **内节点 $C^2$ 光滑**：$S_j'(x_{j+1}) = S_{j+1}'(x_{j+1})$，$S_j''(x_{j+1}) = S_{j+1}''(x_{j+1})$（$2n-2$ 个）；
3. **两个端点边界条件**：

![分段三次样条连续性与自然边界](assets/06/cubic_spline.svg)

*图 6.2　分段三次样条节点 $C^2$ 连续与自然边界 $S''(x_0) = S''(x_n) = 0$*

!!! danger "CC98 高危勘误：自然三次样条边界条件！"
    老版某速查表（QSC）曾把自然样条误印为一阶导为零（`topic/5504400`）。牢记正确定义：

    - **自然样条（Natural / Free）**：**$S''(x_0) = S''(x_n) = 0$**（两端曲率为零！）；
    - **夹持样条（Clamped）**：$S'(x_0) = f'(x_0)$，$S'(x_n) = f'(x_n)$（两端切线斜率已知）。

**实用关系（记 $h_j = x_{j+1} - x_j$）**：
- $a_j = f(x_j)$；$b_j = \dfrac{a_{j+1}-a_j}{h_j} - \dfrac{h_j}{3}(2c_j + c_{j+1})$；$d_j = \dfrac{c_{j+1}-c_j}{3h_j}$；
- 内节点 $c_j$ 满足**严格对角占优三对角方程组**（保证唯一解，可用追赶法 $O(n)$ 解出）：

$$
h_{j-1}c_{j-1} + 2(h_{j-1}+h_j)c_j + h_j c_{j+1} = \frac{3}{h_j}(a_{j+1}-a_j) - \frac{3}{h_{j-1}}(a_j - a_{j-1})
$$

  （自然边界下直接取 $c_0 = c_n = 0$！）

## 5 课后作业题号（Burden & Faires 第 7 版 · 待补题解）

- `NA07_Ch3_AB.ppt`：p.119 `#5`；p.120 `#17`；p.131 `#5(a)(b)`；p.132 `#13`
- `NA08_Ch3_B.ppt`：p.140 `#7`；p.153–154 `#9, 17`
