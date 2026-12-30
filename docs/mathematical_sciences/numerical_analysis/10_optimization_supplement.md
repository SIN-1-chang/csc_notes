# 选讲专题：数值优化基础（许威威拓展课件）

!!! abstract
    Numerical Analysis | 优化专题拓展笔记（选读 / 期末参考）

    参考：`Newton_BFGS_v2(3).pptx`、`Linear Programming.pptx`、`Chapter 12 Theory of Constrained Optimization.pptx`。

## 0 本章研究的基本问题

- **基本问题**：在许威威老师研究的图形学/物理仿真与机器学习中，许多任务最终都归结为在无约束或给定等式/不等式约束下，寻找目标函数 $f(\vec{x})$ 的**全局或局部最小值点 $\vec{x}^*$**。
- **核心矛盾**：高维问题中直接计算并求逆 Hessian 矩阵代价极高（$O(n^3)$）；加上约束条件后，最优点通常不再满足“无约束梯度为零 $\nabla f = \vec{0}$”。
- **本章路线**：无约束下用牛顿法与 BFGS 拟牛顿低秩更新替代求逆 → 约束优化引入拉格朗日乘子与 KKT 一阶必要条件 → 线性规划利用凸多面体几何在顶点上寻找全局最优解。

---

## 1 无约束优化：牛顿法与 BFGS 拟牛顿法

求 $\min_{\vec{x}} f(\vec{x})$ 等价于寻找驻点 $\nabla f(\vec{x}) = \vec{0}$。

1. **多维牛顿法**：在 $\vec{x}_k$ 处做二阶泰勒展开并令梯度为零：

$$
\vec{x}_{k+1} = \vec{x}_k - H_f(\vec{x}_k)^{-1}\nabla f(\vec{x}_k)
$$

   其中 $H_f$ 为 **Hessian 矩阵**（$[H_f]_{ij} = \frac{\partial^2 f}{\partial x_i\partial x_j}$）。局部二阶收敛，但每次计算并求逆 $H_f$ 开销为 $O(n^3)$，且 $H_f$ 非正定时可能走向鞍点或极大值。

2. **拟牛顿法（Quasi-Newton / BFGS）**：用正定矩阵 $B_k \approx H_k$（或其逆 $D_k \approx H_k^{-1}$）通过**割线条件** $B_{k+1}\vec{s}_k = \vec{y}_k$（$\vec{s}_k = \vec{x}_{k+1}-\vec{x}_k, \; \vec{y}_k = \nabla f_{k+1} - \nabla f_k$）做**低秩更新（rank-2 update）**，无需显式计算二阶导即可达到超线性收敛。

记 $\vec{s}_k = \vec{x}_{k+1}-\vec{x}_k$，$\vec{y}_k = \nabla f_{k+1} - \nabla f_k$，并记 $\rho_k = \dfrac{1}{\vec{y}_k^T\vec{s}_k}$（要求线搜索满足 **Wolfe 条件** 以保证曲率条件 $\vec{s}_k^T\vec{y}_k > 0$，从而维持正定性）。许威威课件 `Newton_BFGS_v2(3).pptx` S13–S17 给出了完整的秩-2 更新公式：

   - **DFP 更新**（先在 Hessian 近似 $B_k$ 上极小化加权 Frobenius 范数，再由 Sherman–Morrison–Woodbury 求逆得到 $H_k = B_k^{-1}$）：

$$
H_{k+1}^{\text{DFP}} = H_k - \frac{H_k\vec{y}_k\vec{y}_k^T H_k}{\vec{y}_k^T H_k \vec{y}_k} + \frac{\vec{s}_k\vec{s}_k^T}{\vec{y}_k^T \vec{s}_k}
$$

   - **BFGS 逆 Hessian 更新**（直接对 $H_k \approx H_f^{-1}$ 施加割线条件 $H_{k+1}\vec{y}_k = \vec{s}_k$）：

$$
H_{k+1}^{\text{BFGS}} = \left(I - \rho_k \vec{s}_k\vec{y}_k^T\right) H_k \left(I - \rho_k \vec{y}_k\vec{s}_k^T\right) + \rho_k \vec{s}_k\vec{s}_k^T
$$

   - **Sherman–Morrison–Woodbury（低秩求逆引理）**：当可逆矩阵 $A$ 经秩-1 或秩-$p$ 更新为 $\tilde{A} = A + UV^T$（$U, V \in \mathbb{R}^{n\times p}$）时：

$$
(A + \vec{a}\vec{b}^T)^{-1} = A^{-1} - \frac{A^{-1}\vec{a}\vec{b}^T A^{-1}}{1 + \vec{b}^T A^{-1}\vec{a}}, \qquad (A + UV^T)^{-1} = A^{-1} - A^{-1}U\big(I + V^T A^{-1}U\big)^{-1}V^T A^{-1}
$$

---

## 2 约束优化理论与 KKT 条件

标准问题：

$$
\min_{\vec{x}\in\mathbb{R}^n} f(\vec{x}) \quad \text{s.t.} \quad c_i(\vec{x}) = 0 \; (i\in\mathcal{E}), \quad c_i(\vec{x}) \ge 0 \; (i\in\mathcal{I})
$$

构造拉格朗日函数 $\mathcal{L}(\vec{x}, \vec{\lambda}) = f(\vec{x}) - \sum_{i\in\mathcal{E}\cup\mathcal{I}} \lambda_i c_i(\vec{x})$。在局部极小点 $\vec{x}^*$（满足约束规范条件）处必满足 **KKT 一阶必要条件**：

1. **驻点条件**：$\nabla_x \mathcal{L}(\vec{x}^*, \vec{\lambda}^*) = \vec{0} \iff \nabla f(\vec{x}^*) = \sum \lambda_i^* \nabla c_i(\vec{x}^*)$；
2. **原始可行性**：$c_i(\vec{x}^*) = 0 \; (i\in\mathcal{E})$，$c_i(\vec{x}^*) \ge 0 \; (i\in\mathcal{I})$；
3. **对偶可行性**：$\lambda_i^* \ge 0 \; (i\in\mathcal{I})$；
4. **互补松弛性**：$\lambda_i^* c_i(\vec{x}^*) = 0 \; (i\in\mathcal{I})$。

---

## 3 线性规划标准型与单纯形法 (Linear Programming)

* **标准型**：$\min \vec{c}^T \vec{x} \quad \text{s.t.} \quad A\vec{x} = \vec{b}, \; \vec{x} \ge \vec{0}$。
* **可行域几何**：可行域 $\Omega$ 为**凸多面体**；若 LP 有界且可行，最优解必在**基本可行解（顶点 BFS）**处取得。
* **KKT 充分性**：对标准 LP，满足 $A^T\vec{\lambda} + \vec{s} = \vec{c}, \; A\vec{x} = \vec{b}, \; \vec{x}\ge \vec{0}, \; \vec{s}\ge \vec{0}, \; x_i s_i = 0$ 的解**必为全局最优解**。
