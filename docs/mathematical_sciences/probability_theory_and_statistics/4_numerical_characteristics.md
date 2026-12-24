# Chapter 4: Numerical Characteristics of Random Variables（随机变量的数字特征）

!!! abstract
    Probability and Mathematical Statistics | 第四章课堂复习笔记
    
    参考：
    
    - 课堂课件 Chapter 4: *Numerical Characteristics of Random Variables*（浙大·黄炜）

## 1 数学期望与条件期望 (Mathematical Expectation)

### 1.1 数学期望的定义与存在性条件

**数学期望**（Mathematical Expectation，简称**期望**或**均值 Mean**，记作 $E(X)$）用于刻画随机变量取值的平均水平（历史起源于 17 世纪帕斯卡与费马讨论的“分赌本问题”）。

* **离散型随机变量**：设 $X$ 的分布律为 $P(X = x_k) = p_k \ (k = 1, 2, \dots)$。若无穷级数**绝对收敛**（$\sum_{k=1}^{+\infty} |x_k| p_k < +\infty$），则定义
  $$
  E(X) = \sum_{k=1}^{+\infty} x_k p_k
  $$
* **连续型随机变量**：设 $X$ 的概率密度函数为 $f(x)$。若广义积分**绝对收敛**（$\int_{-\infty}^{+\infty} |x| f(x)\,dx < +\infty$），则定义
  $$
  E(X) = \int_{-\infty}^{+\infty} x f(x)\,dx
  $$
* **一般分布的尾积分/求和公式（补充参考）**：
  * 对任意分布函数 $F(x)$：$E(X) = \int_0^{+\infty} [1 - F(x)]\,dx - \int_{-\infty}^0 F(x)\,dx$；
  * 当 $X$ 为非负随机变量（$P(X \ge 0) = 1$）时：$E(X) = \int_0^{+\infty} [1 - F(x)]\,dx$；
  * 当 $X$ 取非负整数值时：$E(X) = \sum_{k=1}^{+\infty} P(X \ge k)$。

!!! warning "易错辨析：并非所有随机变量都存在数学期望！"
    数学期望存在的充要条件是级数或积分**绝对收敛**（即 $E(|X|) < +\infty$）：
    1. **离散反例**：若 $P\left(X = (-1)^{k+1}\frac{3^k}{k}\right) = \frac{2}{3^k} \ (k = 1, 2, \dots)$，虽然交错级数 $\sum \frac{2(-1)^{k+1}}{k}$ 条件收敛，但 $\sum |x_k|p_k = \sum_{k=1}^{+\infty} \frac{2}{k} = +\infty$ 发散，故 **$E(X)$ 不存在**；
    2. **连续反例（柯西分布 Cauchy Distribution）**：若 $f(x) = \frac{1}{\pi(1 + x^2)} \ (x \in \mathbb{R})$，由于 $\int_{-\infty}^{+\infty} \frac{|x|}{\pi(1+x^2)}\,dx = +\infty$，故**柯西分布不存在数学期望**。

### 1.2 随机变量函数的数学期望（LOTUS 定理）

在实际计算 $E[g(X)]$ 或 $E[h(X, Y)]$ 时，**不需要先求出新随机变量 $Y = g(X)$ 或 $Z = h(X, Y)$ 的分布律或概率密度**，只需直接利用原变量的分布加权求和/积分即可（要求右侧级数或积分绝对收敛）：

| 维度 | 离散型公式 | 连续型公式 |
| :--- | :--- | :--- |
| **一元函数 $Y = g(X)$** | $E[g(X)] = \displaystyle\sum_{k=1}^{+\infty} g(x_k) p_k$ | $E[g(X)] = \displaystyle\int_{-\infty}^{+\infty} g(x) f(x)\,dx$ |
| **二元函数 $Z = h(X, Y)$** | $E[h(X, Y)] = \displaystyle\sum_{i=1}^{+\infty}\sum_{j=1}^{+\infty} h(x_i, y_j) p_{ij}$ | $E[h(X, Y)] = \displaystyle\int_{-\infty}^{+\infty}\int_{-\infty}^{+\infty} h(x, y) f(x, y)\,dxdy$ |

### 1.3 数学期望的四大性质与“示性变量分解法”

1. **常数期望**：$E(C) = C$（$C$ 为常数）；
2. **齐次性**：$E(CX) = C \cdot E(X)$；
3. **线性可加性（无需任何独立性假设！）**：对任意随机变量 $X_1, \dots, X_n$ 及任意实常数 $c_0, c_1, \dots, c_n$：
   $$
   E(X + Y) = E(X) + E(Y) \implies E\left(c_0 + \sum_{i=1}^n c_i X_i\right) = c_0 + \sum_{i=1}^n c_i E(X_i)
   $$
4. **独立乘积可拆性（要求相互独立）**：若 $X_1, \dots, X_n$ **相互独立**，则
   $$
   E(XY) = E(X)E(Y) \implies E\left(\prod_{i=1}^n X_i\right) = \prod_{i=1}^n E(X_i)
   $$

!!! tip "高频解题大招：0-1 示性随机变量分解法（不要求独立性！）"
    当所求随机变量 $X$ 是“满足某种条件的事件总个数”时，可将 $X$ 拆解为若干个 $0\text{-}1$ 示性随机变量之和 $X = \sum_{i=1}^n Y_i$（其中 $Y_i = 1$ 表示第 $i$ 个事件发生，否则为 $0$），利用 $E(Y_i) = P(Y_i = 1)$ 和期望的线性可加性（**即使各 $Y_i$ 之间不独立也完全成立！**）瞬间秒杀：
    * **班车停站次数（课件 Ex 26）**：20 位旅客等可能地独立选择 10 个车站下车，有旅客下车才停车，求平均停车次数 $E(X)$。
      设 $Y_i \in \{0, 1\}$ 表示第 $i$ 站是否有人下车（$i = 1, \dots, 10$），则 $E(Y_i) = 1 - P(\text{第 } i \text{ 站无人下车}) = 1 - 0.9^{20}$。虽然各站是否停车**不独立**（$X$ 不服从二项分布），但仍有 $E(X) = \sum_{i=1}^{10} E(Y_i) = 10(1 - 0.9^{20}) \approx 8.784$ 次。
    * **随机配对问题（课件 Ex 27）**：$n$ 位同学每人准备一件礼物随机抽取，设 $Y_i = 1$ 表示第 $i$ 人拿到自己礼物（$P(Y_i = 1) = 1/n$），则总配对数的期望恒为 $E(X) = \sum_{i=1}^n \frac{1}{n} = 1$（与人数 $n$ 无关！）。

### 1.4 条件数学期望与全期望公式 (Total Expectation Formula)

给定 $\{X = x\}$ 时 $Y$ 的条件期望定义为：$E(Y \mid X = x) = \sum_j y_j P(Y = y_j \mid X = x)$（离散型）或 $\int_{-\infty}^{+\infty} y f_{Y|X}(y \mid x)\,dy$（连续型）。

**定理 1.1（全期望公式 Total Expectation Formula）**：若 $E(Y)$ 存在，则

$$
E(Y) = E\big[E(Y \mid X)\big] = \begin{cases}
\displaystyle\sum_{i} E(Y \mid X = x_i) P(X = x_i), & X \text{ 为离散型}, \\[8pt]
\displaystyle\int_{-\infty}^{+\infty} E(Y \mid X = x) f_X(x)\,dx, & X \text{ 为连续型}.
\end{cases}
$$

* **经典递归应用（迷宫逃生问题，课件 Ex 29）**：迷宫入口有 4 个门：门 1 走 5 分钟逃出；门 2、3、4 分别走 10、20、30 分钟后回到原点。每次等可能随机选门，求走出迷宫的平均时间 $E(T)$。
  由全期望公式按第一次选门分类：$E(T) = \frac{1}{4}\big[5 + (10 + E(T)) + (20 + E(T)) + (30 + E(T))\big] \implies E(T) = 65\text{ 分钟}$。

---

## 2 方差与变异系数 (Variance and Coefficient of Variation)

### 2.1 方差的定义、计算公式与性质

**定义 2.1（方差 Variance 与标准差 Standard Deviation）**：
设 $X$ 的期望 $E(X)$ 存在，若 $E\{[X - E(X)]^2\}$ 存在，则称其为 $X$ 的**方差**，记为 $Var(X)$ 或 $D(X)$：

$$
Var(X) = D(X) = E\big\{[X - E(X)]^2\big\}
$$

称 $\sigma(X) = SD(X) = \sqrt{Var(X)}$ 为 $X$ 的**标准差**（或均方差，与 $X$ 具有相同物理量纲）。方差与标准差越小，说明随机变量取值越集中在均值附近，稳定性越好。

**定理 2.1（方差的常用计算公式）**：

$$
Var(X) = E(X^2) - \big[E(X)\big]^2 \iff E(X^2) = Var(X) + \big[E(X)\big]^2
$$

**方差的四大基本性质**：
1. **常数方差为零**：$Var(C) = 0$（反之，**$Var(X) = 0 \iff P(X = C) = 1$**，其中 $C = E(X)$）；
2. **平方倍增与平移不变性**：$Var(aX + b) = a^2 Var(X)$（注意常数项 $b$ 对方差无影响，系数 $a$ 出来要**平方**！）；
3. **和与差的方差公式**：
   $$
   Var(X \pm Y) = Var(X) + Var(Y) \pm 2Cov(X, Y)
   $$
   **特别地，当 $X$ 与 $Y$ 相互独立（或不相关）时**，无论加号还是减号，方差都是**相加**：
   $$
   Var(X + Y) = Var(X) + Var(Y), \qquad Var(X - Y) = Var(X) + Var(Y)
   $$
   推广至 $n$ 个**相互独立**随机变量的线性组合：
   $$
   Var\left(c_0 + \sum_{i=1}^n c_i X_i\right) = \sum_{i=1}^n c_i^2 Var(X_i)
   $$
4. **标准化变换（Standardization）**：若 $E(X) = \mu, \ Var(X) = \sigma^2 > 0$，则标准化变量 $X^* = \dfrac{X - \mu}{\sigma}$ 恒满足 $E(X^*) = 0, \ Var(X^*) = 1$。

**定义 2.2（变异系数 Coefficient of Variation）**：当 $E(X) = \mu \neq 0$ 时，定义无量纲指标 $C_v(X) = \dfrac{\sqrt{Var(X)}}{E(X)} = \dfrac{\sigma}{\mu}$，用于消除量纲与均值量级差异后比较不同总体的相对波动程度。

### 2.2 常见概率分布的期望与方差速查表

| 分布名称与记号 | 分布律或概率密度函数 $f(x)$ | 数学期望 $E(X)$ | 方差 $Var(X)$ | 记忆要点 / 阶乘矩特征 |
| :--- | :--- | :---: | :---: | :--- |
| **0-1 分布** $B(1, p)$ | $P(X=k) = p^k(1-p)^{1-k}, \ k=0,1$ | $p$ | $p(1 - p)$ | 基础示性变量 |
| **二项分布** $B(n, p)$ | $P(X=k) = C_n^k p^k(1-p)^{n-k}, \ k=0,\dots,n$ | $np$ | $np(1 - p)$ | $n$ 个独立 $B(1,p)$ 之和 |
| **泊松分布** $P(\lambda)$ | $P(X=k) = \dfrac{\lambda^k e^{-\lambda}}{k!}, \ k=0,1,\dots$ | $\lambda$ | $\lambda$ | **期望与方差相等**；<br>$E[X(X-1)\cdots(X-m)] = \lambda^{m+1}$ |
| **几何分布** $Geom(p)$ | $P(X=k) = p(1-p)^{k-1}, \ k=1,2,\dots$ | $\dfrac{1}{p}$ | $\dfrac{1 - p}{p^2}$ | 首次成功试验次数 |
| **均匀分布** $U(a, b)$ | $f(x) = \dfrac{1}{b-a} \ (a < x < b)$ | $\dfrac{a + b}{2}$ | $\dfrac{(b - a)^2}{12}$ | 期望为区间中点 |
| **指数分布** $E(\lambda)$ | $f(x) = \lambda e^{-\lambda x} \ (x > 0)$ | $\dfrac{1}{\lambda}$ | $\dfrac{1}{\lambda^2}$ | 方差等于期望的平方 |
| **正态分布** $N(\mu, \sigma^2)$ | $f(x) = \dfrac{1}{\sqrt{2\pi}\sigma}e^{-\frac{(x-\mu)^2}{2\sigma^2}}$ | $\mu$ | $\sigma^2$ | 位置参数 $\mu$，尺度参数 $\sigma^2$ |

---

## 3 协方差与相关系数 (Covariance and Correlation Coefficient)

### 3.1 协方差 (Covariance) 的定义与双线性运算性质

**定义 3.1（协方差 Covariance）**：对于期望存在的二维随机变量 $(X, Y)$，定义其**协方差**为

$$
Cov(X, Y) = E\big\{[X - E(X)][Y - E(Y)]\big\}
$$

**定理 3.1（协方差的常用计算公式）**：

$$
Cov(X, Y) = E(XY) - E(X)E(Y)
$$

**协方差的核心运算性质（双线性性 Bilinearity）**：
1. **对称性**：$Cov(X, Y) = Cov(Y, X)$；
2. **自协方差即方差**：$Cov(X, X) = Var(X)$；
3. **常数因子提取与平移不变性**：$Cov(aX + c, \ bY + d) = ab \cdot Cov(X, Y)$（加减常数不改变协方差）；
4. **分配律**：$Cov(X_1 + X_2, \ Y) = Cov(X_1, Y) + Cov(X_2, Y)$；
5. **通用线性组合协方差公式（高频计算公式）**：
   $$
   Cov(aX + bY, \ cX + dY) = ac\,Var(X) + bd\,Var(Y) + (ad + bc)Cov(X, Y)
   $$
6. **多元和的方差**：$Var\left(\sum_{i=1}^n X_i\right) = \sum_{i=1}^n Var(X_i) + 2\sum_{1 \le i < j \le n} Cov(X_i, X_j)$。

### 3.2 相关系数 (Correlation Coefficient) 及其几何/回归意义

**定义 3.2（相关系数 Correlation Coefficient）**：当 $Var(X) > 0, \ Var(Y) > 0$ 时，定义无量纲数字特征

$$
\rho_{XY} = \frac{Cov(X, Y)}{\sqrt{Var(X)}\sqrt{Var(Y)}} = Cov(X^*, Y^*)
$$

为 $X$ 与 $Y$ 的**相关系数**（有时简记为 $\rho$），其中 $X^*, Y^*$ 分别为 $X, Y$ 的标准化变量。当 $\rho_{XY} > 0$ 时称正相关；当 $\rho_{XY} < 0$ 时称负相关。

**定理 3.2（相关系数的两大核心性质 — 柯西-施瓦茨不等式与最佳线性预测）**：
1. **有界性**：$|\rho_{XY}| \le 1 \iff [Cov(X, Y)]^2 \le Var(X)Var(Y)$；
2. **线性相关性充要条件**：
   $$
   |\rho_{XY}| = 1 \iff \exists \text{常数 } a, b \ (b \neq 0), \text{ 使得 } P(Y = a + bX) = 1
   $$
   其中 $\rho_{XY} = +1 \iff b > 0$（完全正线性相关）；$\rho_{XY} = -1 \iff b < 0$（完全负线性相关）。

<details markdown="1">
<summary>点击展开：用均方误差最小化（最佳线性预测）证明 $|\rho_{XY}| \le 1$ 及等号条件（课件 Slides 91–92）</summary>

考虑用 $X$ 的线性函数 $a + bX$ 去近似预测 $Y$，以均方误差 $e(a, b) = E\big\{[Y - (a + bX)]^2\big\}$ 衡量预测误差。
分别对 $a$ 和 $b$ 求偏导数令其为零：

$$
\begin{cases}
\dfrac{\partial e}{\partial a} = 2a + 2b E(X) - 2E(Y) = 0, \\[6pt]
\dfrac{\partial e}{\partial b} = 2a E(X) + 2b E(X^2) - 2E(XY) = 0,
\end{cases}
\implies \begin{cases}
b_0 = \dfrac{Cov(X, Y)}{Var(X)}, \\[6pt]
a_0 = E(Y) - b_0 E(X).
\end{cases}
$$

将 $(a_0, b_0)$ 代回均方误差函数，得到最小均方误差为：

$$
\min_{a, b} e(a, b) = e(a_0, b_0) = Var(Y - b_0 X) = Var(Y) - \frac{[Cov(X, Y)]^2}{Var(X)} = \big(1 - \rho_{XY}^2\big)Var(Y) \ge 0
$$

由于 $Var(Y) > 0$，立即得 $1 - \rho_{XY}^2 \ge 0 \implies |\rho_{XY}| \le 1$。且 $|\rho_{XY}| = 1 \iff e(a_0, b_0) = 0 \iff Var(Y - a_0 - b_0 X) = 0$ 且 $E(Y - a_0 - b_0 X) = 0 \iff P(Y = a_0 + b_0 X) = 1$。

</details>

### 3.3 独立性与不相关性的辩证关系（核心必考考点！）

**定义 3.3（不相关 Uncorrelated）**：当 $\rho_{XY} = 0$ 时，称 $X$ 与 $Y$ **不相关**（或零相关），其四个等价充要条件为：

$$
\rho_{XY} = 0 \iff Cov(X, Y) = 0 \iff E(XY) = E(X)E(Y) \iff Var(X \pm Y) = Var(X) + Var(Y)
$$

!!! danger "核心概念辨析：独立（Independence）vs. 不相关（Uncorrelatedness）"
    * **关系口诀**：**独立 $\implies$ 不相关；不相关 $\not\implies$ 独立！**（相关系数 $\rho_{XY}$ 只能刻画两个变量之间的**线性**关联程度，无法捕捉二次函数、圆周等非线性依赖关系）。
    * **三大经典“不相关但不独立”反例（课件 Ex 41, 42, 44）**：
      1. **对称分布的偶次幂（Ex 41）**：设 $X$ 取 $-1, 0, 1$ 的概率分别为 $1/4, 1/2, 1/4$，令 $Y = X^2$。易算得 $E(X) = 0, \ E(XY) = E(X^3) = 0 \implies Cov(X, Y) = 0$（不相关），但 $Y = X^2$ 显然不独立（$P(X=-1, Y=0) = 0 \neq P(X=-1)P(Y=0) = 1/8$）。
      2. **菱形对称分布（Ex 42）**：$X, Y$ 联合分布律仅在 $(0, 1), (0, -1), (1, 0), (-1, 0)$ 四个点上各取概率 $1/4$（满足 $P(|X| = |Y|) = 0$）。此时 $E(X) = E(Y) = 0$ 且 $XY \equiv 0 \implies Cov(X, Y) = 0$（不相关），但 $P(X=1, Y=1) = 0 \neq \frac{1}{4}\times\frac{1}{4}$（不独立）。
      3. **同方差独立变量的和与差（Ex 44）**：设 $X, Y$ 独立同分布（方差存在），令 $U = X - Y, \ V = X + Y$。则 $Cov(U, V) = Cov(X-Y, X+Y) = Var(X) - Var(Y) = 0$，故 **$U$ 与 $V$ 一定不相关**；但若 $X, Y \sim B(1, 0.5)$，则 $P(U=1, V=0) = 0 \neq P(U=1)P(V=0) = 0.25 \times 0.25$，故 **$U$ 与 $V$ 不一定独立**（当且仅当 $X, Y$ 为正态变量时，$U$ 与 $V$ 才独立！）。
    * **二维正态分布的特殊等价性（Ex 43）**：若 $(X, Y) \sim N(\mu_1, \mu_2; \sigma_1^2, \sigma_2^2; \rho)$，则相关系数 $\rho_{XY} = \rho$，且**$X$ 与 $Y$ 相互独立 $\iff X$ 与 $Y$ 不相关（$\rho = 0$）**！

---

## 4 矩、分位数与多维正态分布特征 (Moments, Quantiles & Multivariate Normal)

### 4.1 矩 (Moments)、分位数 (Quantiles) 与众数 (Mode)

1. **各阶矩的定义**：
   * $X$ 的 **$k$ 阶原点矩**：$\mu_k = E(X^k) \ (k = 1, 2, \dots)$（一阶原点矩 $\mu_1 = E(X)$）；
   * $X$ 的 **$k$ 阶中心矩**：$\nu_k = E\big\{[X - E(X)]^k\big\} \ (k = 2, 3, \dots)$（二阶中心矩 $\nu_2 = Var(X)$）；
   * $X, Y$ 的 **$k + l$ 阶混合原点矩** $E(X^k Y^l)$ 与 **$k + l$ 阶混合中心矩** $E\big\{[X - E(X)]^k [Y - E(Y)]^l\big\}$（$1 + 1$ 阶混合中心矩即 $Cov(X, Y)$）。
2. **上（侧）$\alpha$ 分位数（Upper $\alpha$ Quantile）**：
   对于连续型随机变量 $X$ 及给定的 $\alpha \in (0, 1)$，满足右侧尾部面积为 $\alpha$ 的实数 $x_\alpha$ 称为上 $\alpha$ 分位数：
   $$
   P(X > x_\alpha) = 1 - F(x_\alpha) = \int_{x_\alpha}^{+\infty} f(x)\,dx = \alpha
   $$
   * 当 $\alpha = 1/2$ 时，$x_{1/2}$ 称为**中位数**（Median）；
   * **标准正态分布 $N(0, 1)$ 的对称分位数性质**：$z_{1/2} = 0$，且 **$z_{1 - \alpha} = -z_\alpha$**（例如 $z_{0.025} = 1.96, \ z_{0.975} = -1.96$）。
3. **众数（Mode）**：随机变量最可能取到的数值（离散型为概率最大的取值，连续型为密度函数的峰值点）。

### 4.2 多维随机变量的数字特征与 $n$ 维正态分布四大性质

设 $n$ 维随机向量 $\mathbf{X} = (X_1, X_2, \dots, X_n)^T$：
* **数学期望向量**：$E(\mathbf{X}) = \big(E(X_1), E(X_2), \dots, E(X_n)\big)^T = \boldsymbol{\mu}$；
* **协方差矩阵（Covariance Matrix）**：$\Sigma = \big(Cov(X_i, X_j)\big)_{n \times n} = E\big[(\mathbf{X} - \boldsymbol{\mu})(\mathbf{X} - \boldsymbol{\mu})^T\big]$（主对角线为各分量方差 $Var(X_i)$，非对角线为协方差 $Cov(X_i, X_j)$，是**对称非负定矩阵**）；
* **线性变换性质（Lemma 1）**：若 $\mathbf{Y} = A\mathbf{X} + \mathbf{b}$，则 $E(\mathbf{Y}) = A E(\mathbf{X}) + \mathbf{b}$，且 **$Var(\mathbf{Y}) = A \Sigma A^T$**。

**$n$ 维正态分布 $\mathbf{X} \sim N(\boldsymbol{\mu}, \Sigma)$ 的四大核心性质（Slide 113，高频考点）**：
1. **边际正态性**：$n$ 维正态向量的任意 $k$ 维子向量 $(X_{i_1}, \dots, X_{i_k})^T \ (1 \le k \le n)$ 仍服从 $k$ 维正态分布（特别地，每个分量 $X_i$ 都是一维正态变量）。反之，若 $X_1, \dots, X_n$ 是一维正态变量且**相互独立**，则 $(X_1, \dots, X_n)^T$ 必服从 $n$ 维正态分布；
2. **线性组合刻画**：$(X_1, \dots, X_n)^T$ 服从 $n$ 维正态分布 $\iff$ 对任意不全为零的常数 $l_1, \dots, l_n$，线性组合 $l_1 X_1 + \dots + l_n X_n$ 均服从一维正态分布；
3. **线性变换不变性**：若 $\mathbf{X}$ 服从 $n$ 维正态分布，且 $Y_1, \dots, Y_k$ 是 $X_1, \dots, X_n$ 的线性函数，则 $(Y_1, \dots, Y_k)^T$ 服从 $k$ 维正态分布；
4. **独立与不相关等价性**：对于 $n$ 维正态向量，**$X_1, \dots, X_n$ 相互独立 $\iff X_1, \dots, X_n$ 两两不相关 $\iff$ 协方差矩阵 $\Sigma$ 为对角矩阵**。

---

## 5 第四章核心例题与复习思考题精解

<details markdown="1">
<summary>Example 4.1 & 4.2: Optimal Production Decision & Bivariate Normal Linear Combinations（季节性商品最优产量决策与二维正态线性组合计算）</summary>

**题目汇总：**
* **Ex 4.1（课件 Ex 22 极值决策问题）**：某应时商品在销售季的销量 $X \sim U(5, 10)$（单位：吨）。每售出 1 吨盈利 $2$ 万元；若季末未能售完造成积压，每吨净亏损 $0.5$ 万元。厂家需提前决定本季产量 $a \ (5 \le a \le 10)$ 吨，问生产多少吨可使期望利润最大？
* **Ex 4.2（课件 Ex 45 & 46 二维正态综合计算）**：
  1. 设 $(X, Y) \sim N(0, 1; \ 1, 4; \ -1/2)$，求 $Var(2X - Y)$、$P(2X > Y)$ 以及 $(Z_1, Z_2) = (X + Y, X - Y)$ 的联合分布；
  2. 设 $(X, Y) \sim N(1, 2; \ 1, 4; \ 1/3)$，求 $Var(2X - Y)$、$E(XY)$ 及 $P(3Y > 4 + 2X)$。

---

**详细解答：**

**1. 报童模型最优产量决策（Ex 4.1）**：
设利润为 $Y = g(X, a)$：当销量 $X \ge a$ 时全部售完，利润 $Y = 2a$；当 $X < a$ 时售出 $X$ 吨、积压 $a - X$ 吨，利润 $Y = 2X - 0.5(a - X) = 2.5X - 0.5a$。
计算期望利润函数 $E(Y)$：

$$
E(Y) = \int_5^{10} g(x, a) \frac{1}{5}\,dx = \int_5^a \frac{2.5x - 0.5a}{5}\,dx + \int_a^{10} \frac{2a}{5}\,dx = -\frac{a^2}{4} + \frac{9a}{2} - \frac{25}{4}
$$

对 $a$ 求导：$\dfrac{d E(Y)}{da} = -\dfrac{a}{2} + \dfrac{9}{2} = 0 \implies a = 9$，且二阶导数 $-\frac{1}{2} < 0$，故在本季生产 **$9$ 吨**时期望利润最大。

---

**2. 二维正态分布线性组合的计算通法（Ex 4.2，小测必考计算题）**：
* **第 (1) 题**：已知 $\mu_1 = 0, \mu_2 = 1, \sigma_1 = 1, \sigma_2 = 2, \rho = -1/2$。
  1. 先算协方差：$Cov(X, Y) = \rho \sigma_1 \sigma_2 = \left(-\frac{1}{2}\right) \times 1 \times 2 = -1$；
  2. 计算 $Var(2X - Y)$：
     $$
     Var(2X - Y) = 4Var(X) + Var(Y) - 4Cov(X, Y) = 4(1) + 4 - 4(-1) = 12
     $$
  3. 计算 $P(2X > Y)$：由正态线性组合性质，$2X - Y \sim N(2\mu_1 - \mu_2, 12) = N(-1, 12)$，标准化得：
     $$
     P(2X > Y) = P(2X - Y > 0) = 1 - \Phi\left(\frac{0 - (-1)}{\sqrt{12}}\right) = 1 - \Phi\left(\frac{1}{2\sqrt{3}}\right)
     $$
  4. 求 $(Z_1, Z_2) = (X + Y, X - Y)$ 的分布：由线性变换不变性，$(Z_1, Z_2)$ 仍服从二维正态分布：
     * $E(Z_1) = 0 + 1 = 1, \quad E(Z_2) = 0 - 1 = -1$；
     * $Var(Z_1) = 1 + 4 + 2(-1) = 3, \quad Var(Z_2) = 1 + 4 - 2(-1) = 7$；
     * $Cov(Z_1, Z_2) = Cov(X + Y, X - Y) = Var(X) - Var(Y) = 1 - 4 = -3 \implies \rho_{Z_1 Z_2} = \dfrac{-3}{\sqrt{3}\sqrt{7}} = -\sqrt{\dfrac{3}{7}}$；
     * 故 $(Z_1, Z_2) \sim N\left(1, -1; \ 3, 7; \ -\sqrt{\dfrac{3}{7}}\right)$。
* **第 (2) 题**：已知 $\mu_1 = 1, \mu_2 = 2, \sigma_1 = 1, \sigma_2 = 2, \rho = 1/3$。
  * $Cov(X, Y) = \frac{1}{3} \times 1 \times 2 = \frac{2}{3}$；
  * $Var(2X - Y) = 4(1) + 4 - 4\left(\frac{2}{3}\right) = \frac{16}{3}$；
  * $E(XY) = Cov(X, Y) + E(X)E(Y) = \frac{2}{3} + 1 \times 2 = \frac{8}{3}$；
  * 令 $\xi = 3Y - 2X$，则 $E(\xi) = 3(2) - 2(1) = 4$，故 $P(3Y > 4 + 2X) = P(\xi > 4) = 1 - \Phi(0) = 0.5$。

</details>

<details markdown="1">
<summary>Review Q&A: 课件第四章末尾 10 道经典概念辨析与易错陷阱全解（Slides 120–122）</summary>

1. **Q2: 设有一批数据 $x_1, \dots, x_n$，均值 $\bar{x} = \frac{1}{n}\sum_{i=1}^n x_i$，则 $\sum_{i=1}^n (x_i - \bar{x}) = 0$ 对吗？**
   **对**。展开即得 $\sum_{i=1}^n x_i - n\bar{x} = n\bar{x} - n\bar{x} = 0$。
2. **Q3: 已知 $f(x) = \frac{3(2x - x^2)}{4} \ (0 < x < 2)$，求 $E(X)$ 时写成 $E(X) = \begin{cases} 1, & 0 < x < 2 \\ 0, & \text{其他} \end{cases}$ 对吗？**
   **错（经典概念错误）**！随机变量的数学期望 $E(X) = \int_{-\infty}^{+\infty} xf(x)\,dx = 1$ 是一个**确定的常数**，而不是随 $x$ 变化的分段函数！
3. **Q5: 设 $X \sim N(\mu, \sigma^2)$，用 $E(X^2) = E(X \cdot X) = E(X) \cdot E(X) = \mu^2$ 对吗？**
   **错**！$E(XY) = E(X)E(Y)$ 要求 $X$ 与 $Y$ 相互独立，而 $X$ 与自身 $X$ 完全线性相关（不独立），正确公式为 $E(X^2) = Var(X) + [E(X)]^2 = \sigma^2 + \mu^2$。
4. **Q6: 已知 $Var(X) = 6, \ Var(Y) = 7$，有人算出 $Var(X - Y) = Var(X) - Var(Y) = 6 - 7 = -1 < 0$，错在哪里？**
   **错**！即使 $X, Y$ 独立，也有 $Var(X - Y) = Var(X) + (-1)^2 Var(Y) = Var(X) + Var(Y)$（是加号不是减号）；若不独立，正确公式为 $Var(X - Y) = Var(X) + Var(Y) - 2Cov(X, Y)$。
5. **Q9: 设 $X \sim U(1, 3)$，则 $E(1/X) = 1 / E(X) = 1/2$ 对吗？**
   **错**！期望算子与非线性函数不可交换（仅线性函数满足 $E(aX+b) = aE(X)+b$）。正确算法为 $E(1/X) = \int_1^3 \frac{1}{x} \cdot \frac{1}{2}\,dx = \frac{1}{2}\ln 3 \neq \frac{1}{2}$。
6. **Q10（极高频概念辨析题）: 每袋水泥重量独立服从 $N(50, 2.5^2)$，随机抽取 100 袋的总重量 $Y$ 应记为 $Y = \sum_{i=1}^{100} X_i$ 还是 $Y = 100X$？**
   **第一种 $Y = \sum_{i=1}^{100} X_i$ 正确**！
   * 100 袋水泥是 **100 个独立同分布的随机变量之和**，因此 $Y = \sum_{i=1}^{100} X_i \sim N(100 \times 50, \ 100 \times 2.5^2) = N(5000, 625)$（标准差为 $25$ 斤）；
   * 而 $100X$ 的物理含义是“**只随机抽取 1 袋水泥，然后直接把它的重量数值乘以 100**”，其方差被放大了 $100^2 = 10000$ 倍（$Var(100X) = 10000 \times 2.5^2$），严重违背题意。
   * **延伸四问（Slide 122 底部）**：设 $Y = \sum_{i=1}^{100} X_i$，则：
     (i) $Var(X_1 - X_2) = Var(X_1) + Var(X_2) = 2 \times 2.5^2 = 12.5$；
     (ii) $Cov(Y, X_1) = Cov\left(\sum_{i=1}^{100} X_i, X_1\right) = Var(X_1) = 2.5^2$，故相关系数 $\rho_{Y, X_1} = \dfrac{2.5^2}{\sqrt{100\times 2.5^2}\cdot 2.5} = \dfrac{1}{10} = 0.1$；
     (iii) 因 $Y$ 服从对称正态分布，故 $P(Y > E(Y)) = 0.5$；
     (iv) 因 $Y$ 为连续型随机变量，单点概率 $P(Y = E(Y)) = 0$。

</details>