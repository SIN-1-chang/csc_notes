# 选讲专题：数值优化基础（许威威拓展课件）

!!! abstract
    Numerical Analysis | 优化专题拓展笔记（选读 / 期末参考）

    参考：`Newton_BFGS_v2(3).pptx`、`Linear Programming.pptx`、`Chapter 12 Theory of Constrained Optimization.pptx`。

## 1 无约束优化：牛顿法与 BFGS 拟牛顿法

求 $\min_{\vec{x}} f(\vec{x})$ 等价于寻找驻点 $\nabla f(\vec{x}) = \vec{0}$。

1. **多维牛顿法**：在 $\vec{x}_k$ 处做二阶泰勒展开并令梯度为零：

$$
\vec{x}_{k+1} = \vec{x}_k - H_f(\vec{x}_k)^{-1}\nabla f(\vec{x}_k)
$$

   其中 $H_f$ 为 **Hessian 矩阵**（$[H_f]_{ij} = \frac{\partial^2 f}{\partial x_i\partial x_j}$）。局部二阶收敛，但每次计算并求逆 $H_f$ 开销为 $O(n^3)$，且 $H_f$ 非正定时可能走向鞍点或极大值。
2. **拟牛顿法（Quasi-Newton / BFGS）**：用正定矩阵 $B_k \approx H_k$（或其逆 $D_k \approx H_k^{-1}$）通过**割线条件** $B_{k+1}\vec{s}_k = \vec{y}_k$（$\vec{s}_k = \vec{x}_{k+1}-\vec{x}_k, \; \vec{y}_k = \nabla f_{k+1} - \nabla f_k$）做**低秩更新（rank-2 update）**，无需显式计算二阶导即可达到超线性收敛。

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
