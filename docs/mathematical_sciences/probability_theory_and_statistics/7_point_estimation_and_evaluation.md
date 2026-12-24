# Chapter 7 (§7.1–§7.2): Point Estimation & Evaluating Estimators（点估计与估计量评价标准）

!!! abstract
    Probability and Mathematical Statistics | 第七章（7.1–7.2 小测核心范围）课堂复习笔记
    
    参考：
    
    - 课堂课件 Chapter 7: *Estimation* (§7.1 *Point Estimation*, §7.2 *Methods of Evaluating Estimators*)（浙大·黄炜）

## 1 点估计的两大构造方法 (Methods of Finding Point Estimators)

### 1.1 点估计的基本概念

设总体 $X \sim F(x; \theta)$，分布形式已知但参数向量 $\theta = (\theta_1, \theta_2, \dots, \theta_k) \in \Theta$ 未知。根据简单随机样本 $X = (X_1, X_2, \dots, X_n)$ 构造不含任何未知参数的统计量

$$
\hat{\theta}_i = \hat{\theta}_i(X_1, X_2, \dots, X_n), \qquad i = 1, 2, \dots, k
$$

作为 $\theta_i$ 的**点估计量**（Point Estimator，是一个随机变量）；当代入具体样本观察值 $x = (x_1, \dots, x_n)$ 后得到的具体数值 $\hat{\theta}_i(x_1, \dots, x_n)$ 称为**点估计值**（Point Estimate）。

### 1.2 矩估计法 (Method of Moments, MM)

* **核心思想**：用样本矩去替换相应的总体矩（理论依据为**辛钦大数定律** $A_k = \frac{1}{n}\sum_{i=1}^n X_i^k \xrightarrow{P} \mu_k = E(X^k)$ 及依概率收敛的连续函数保持性）。
* **标准求解三步法**：
  1. **列总体矩方程**：设待估未知参数有 $k$ 个（$\theta_1, \dots, \theta_k$），计算总体的前 $k$ 阶原点矩 $\mu_\nu = E(X^\nu) = h_\nu(\theta_1, \dots, \theta_k) \ (\nu = 1, 2, \dots, k)$（有时也可用二阶中心矩 $\nu_2 = Var(X)$ 替代 $\mu_2$）；
  2. **反解未知参数**：从上述 $k$ 个方程组成的联立方程组中，将待估参数反解为总体矩的函数：
     $$
     \theta_i = g_i(\mu_1, \mu_2, \dots, \mu_k), \qquad i = 1, 2, \dots, k
     $$
  3. **样本矩代换**：用对应的样本 $k$ 阶原点矩 $A_\nu = \frac{1}{n}\sum_{i=1}^n X_i^\nu$（其中 $A_1 = \bar{X}$）替换总体矩 $\mu_\nu$（或用 $B_2 = \frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2$ 替换 $\nu_2$），即得矩估计量：
     $$
     \hat{\theta}_i = g_i(A_1, A_2, \dots, A_k), \qquad i = 1, 2, \dots, k
     $$

!!! note "矩估计法的三大重要特征（课件 Slides 21–23）"
    1. **不唯一性**：同一未知参数使用不同阶数的矩（如同时使用一阶矩、二阶原点矩或二阶中心矩）可能得到不同的矩估计量。例如对于 $X \sim N(1, \sigma^2)$（$\mu = 1$ 已知，$\sigma^2$ 未知），利用 $\mu_2 = \sigma^2 + 1$ 可得 $\hat{\sigma}_1^2 = A_2 - 1 = \frac{1}{n}\sum_{i=1}^n X_i^2 - 1$；利用 $\nu_2 = Var(X) = \sigma^2$ 则可得 $\hat{\sigma}_2^2 = B_2 = \frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2$。
    2. **不依赖具体分布形式**：只要总体各阶矩存在，矩估计仅通过总体矩与参数的函数关系求解，无需完整密度表达式。
    3. **一阶矩无法显式反解时的处理（课件 Ex 6）**：当单个参数 $p$ 无法从一阶矩 $\mu_1(p)$ 显式解出时（如对数级分布 $\mu_1 = -\frac{p}{(1-p)\ln(1-p)}$），可继续写出二阶矩 $\mu_2(p)$，通过两式相除消去超越函数（如 $\frac{\mu_1}{\mu_2} = 1 - p$）从而显式解出 $\hat{p} = 1 - \frac{A_1}{A_2}$。

### 1.3 极大似然估计法 (Maximum Likelihood Estimation, MLE)

* **核心思想**：在参数空间 $\Theta$ 中寻找一个参数值 $\hat{\theta}$，使得**当前已经观测到的这组样本 $x = (x_1, \dots, x_n)$ 出现的联合概率（或联合概率密度）达到最大**（用“最像真值”的参数值去估计 $\theta$）。
* **似然函数（Likelihood Function）构造**：
  * 若总体为离散型，分布律为 $P(X = x) = f(x; \theta)$，则似然函数为：$L(\theta) = L(\theta; x_1, \dots, x_n) = \prod_{i=1}^n f(x_i; \theta), \ \theta \in \Theta$；
  * 若总体为连续型，概率密度为 $f(x; \theta)$，则似然函数为：$L(\theta) = L(\theta; x_1, \dots, x_n) = \prod_{i=1}^n f(x_i; \theta), \ \theta \in \Theta$。

**求极大似然估计的两大核心方法（必考题型分类！）**：

| 求解路径 | 适用条件 | 标准操作步骤 |
| :--- | :--- | :--- |
| **1. 微分求导法**<br>（Calculus Method） | 似然函数 $L(\theta)$ 的非零支撑集**不依赖于未知参数 $\theta$**，且 $L(\theta)$ 关于 $\theta_i$ 可微 | 1. 写出似然函数 $L(\theta) = \prod_{i=1}^n f(x_i; \theta)$ 并取自然对数得**对数似然函数**：<br>$$\ln L(\theta) = \sum_{i=1}^n \ln f(x_i; \theta)$$<br>2. 令偏导数为零，列出**对数似然方程（组）**：<br>$$\frac{\partial \ln L(\theta)}{\partial \theta_i} = 0, \qquad i = 1, 2, \dots, k$$<br>3. 解出驻点并检验为极大值点，将小写 $x_i$ 换为大写 $X_i$ 得 $\hat{\theta}_{\text{MLE}}$。 |
| **2. 定义法 / 边界单调法**<br>（Boundary Monotonicity） | 分布的非零取值范围（支撑集）**含有未知参数 $\theta$**（如 $U(0, \theta)$、$U(a, b)$、平移指数分布 $x \ge \mu$），导数恒不为零 | 1. 严格写出使 $L(\theta) > 0$ 的约束条件（如 $0 \le x_i \le \theta, \forall i \iff \theta \ge \max_{1 \le i \le n} x_i = x_{(n)}$）；<br>2. 分析 $L(\theta)$ 在该约束区间上的**单调性**（例如 $L(\theta) = \theta^{-n}$ 关于 $\theta$ 单调递减，故在左端点边界 $x_{(n)}$ 处取得最大值），直接从定义得出 $\hat{\theta}_{\text{MLE}} = X_{(n)}$。 |

**定理 1.1（极大似然估计的不变原则 Invariance Principle of MLE，课件 Slide 36 & Slide 54）**：
设 $\hat{\theta}$ 是未知参数 $\theta$ 的极大似然估计量，$g(\theta)$ 是 $\theta$ 的连续函数（不要求单调或一对一！），则 **$g(\theta)$ 的极大似然估计量就是 $g(\hat{\theta})$**。
* *典型应用*：对于正态总体 $N(\mu, \sigma^2)$，已知 $\hat{\mu}_{\text{MLE}} = \bar{X}, \ \hat{\sigma}^2_{\text{MLE}} = \frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2 = B_2$，则参数 $p = P(X > 1) = 1 - \Phi\left(\frac{1 - \mu}{\sigma}\right)$ 的极大似然估计量直接为 $1 - \Phi\left(\frac{1 - \bar{X}}{\sqrt{B_2}}\right)$。

### 1.4 常见分布的矩估计量与极大似然估计量对照表（课件 Table 1 汇总）

| 总体分布与未知参数 | 矩估计量（MM Estimator） | 极大似然估计量（MLE） | 是否一致 |
| :--- | :---: | :---: | :---: |
| **两点分布** $B(1, p)$（$p$ 未知） | $\hat{p} = \bar{X}$ | $\hat{p}_{\text{MLE}} = \bar{X}$ | 一致 |
| **泊松分布** $P(\lambda)$（$\lambda$ 未知） | $\hat{\lambda} = \bar{X}$ | $\hat{\lambda}_{\text{MLE}} = \bar{X}$ | 一致 |
| **指数分布** $E(\lambda)$（$\lambda$ 未知） | $\hat{\lambda} = \dfrac{1}{\bar{X}}$ | $\hat{\lambda}_{\text{MLE}} = \dfrac{1}{\bar{X}}$ | 一致 |
| **正态分布** $N(\mu, \sigma^2)$（$\mu, \sigma^2$ 均未知） | $\hat{\mu} = \bar{X}, \quad \hat{\sigma}^2 = B_2 = \dfrac{1}{n}\displaystyle\sum_{i=1}^n (X_i - \bar{X})^2$ | $\hat{\mu}_{\text{MLE}} = \bar{X}, \quad \hat{\sigma}^2_{\text{MLE}} = B_2 = \dfrac{1}{n}\displaystyle\sum_{i=1}^n (X_i - \bar{X})^2$ | 一致<br>*（注意 $\hat{\sigma}^2$ 分母为 $n$）* |
| **幂函数密度** $f(x) = \sqrt{\theta}x^{\sqrt{\theta}-1} \ (0<x<1)$ | $\hat{\theta} = \left(\dfrac{\bar{X}}{1 - \bar{X}}\right)^2$ | $\hat{\theta}_{\text{MLE}} = \dfrac{n^2}{\left(\displaystyle\sum_{i=1}^n \ln X_i\right)^2}$ | 不同 |
| **均匀分布** $U[0, \theta]$（$\theta > 0$ 未知） | $\hat{\theta} = 2\bar{X}$ | $\hat{\theta}_{\text{MLE}} = X_{(n)} = \max\{X_1, \dots, X_n\}$ | 不同 |
| **均匀分布** $U[a, b]$（$a, b$ 均未知） | $\hat{a} = \bar{X} - \sqrt{3 B_2}, \quad \hat{b} = \bar{X} + \sqrt{3 B_2}$ | $\hat{a}_{\text{MLE}} = X_{(1)}, \quad \hat{b}_{\text{MLE}} = X_{(n)}$ | 不同 |
| **平移指数分布** $f(x) = \frac{1}{\theta}e^{-\frac{x-\mu}{\theta}} \ (x \ge \mu)$ | $\hat{\theta} = \sqrt{B_2}, \quad \hat{\mu} = \bar{X} - \sqrt{B_2}$ | $\hat{\mu}_{\text{MLE}} = X_{(1)}, \quad \hat{\theta}_{\text{MLE}} = \bar{X} - X_{(1)}$ | 不同 |

---

## 2 点估计的四个评价标准 (Methods of Evaluating Estimators)

当不同估计方法给出不同的估计量时，数理统计使用以下**四个核心评价准则**来衡量估计量的优劣：

### 2.1 无偏性准则 (Unbiasedness)

* **定义 2.1（无偏估计量 Unbiased Estimator）**：若参数 $\theta$ 的估计量 $\hat{\theta} = \hat{\theta}(X)$ 的数学期望存在，且对参数空间中的**所有** $\theta \in \Theta$ 恒有
  $$
  E(\hat{\theta}) = \theta, \qquad \forall \theta \in \Theta
  $$
  则称 $\hat{\theta}$ 是 $\theta$ 的一个**无偏估计量**（统计意义：在大量重复抽样下，估计值的平均恰好等于参数真值，没有系统误差）。
* **有偏估计与渐近无偏**：若 $E(\hat{\theta}) \neq \theta$，称 $|E(\hat{\theta}) - \theta|$ 为**偏差**（Bias）；若 $\lim_{n \to +\infty} E(\hat{\theta}_n) = \theta$，则称 $\hat{\theta}_n$ 为**渐近无偏估计量**（Asymptotic unbiased estimator）。
  * *典型结论*：对任意二阶矩存在的总体，**样本均值 $\bar{X}$ 是 $\mu$ 的无偏估计，样本方差 $S^2 = \frac{1}{n-1}\sum(X_i - \bar{X})^2$ 是 $\sigma^2$ 的无偏估计**；而样本二阶中心矩 $B_2 = \frac{n-1}{n}S^2$ 因 $E(B_2) = \frac{n-1}{n}\sigma^2 \neq \sigma^2$ 是**有偏估计**（但它是**渐近无偏**的）。
* **命题 2.1（线性纠偏方法，课件 Slide 64）**：若某有偏估计量 $\hat{\theta}$ 满足 $E(\hat{\theta}) = a\theta + b$（其中 $a \neq 0, b$ 为已知常数），则构造 $\hat{\theta}^* = \dfrac{1}{a}(\hat{\theta} - b)$ 即为 $\theta$ 的无偏估计量。

### 2.2 有效性准则 (Efficiency)

* **定义 2.2（有效性 Efficiency）**：设 $\hat{\theta}_1$ 和 $\hat{\theta}_2$ 都是未知参数 $\theta$ 的**无偏估计量**（前提必须先满足无偏！）。若对所有 $\theta \in \Theta$ 均有
  $$
  Var(\hat{\theta}_1) \le Var(\hat{\theta}_2), \qquad \forall \theta \in \Theta
  $$
  且至少存在一个 $\theta \in \Theta$ 使严格不等号成立，则称 **$\hat{\theta}_1$ 比 $\hat{\theta}_2$ 更有效**（方差越小的无偏估计量，取值越集中在真值附近）。

### 2.3 均方误差准则 (Mean Squared Error, MSE)

当需要在**有偏估计量**与**无偏估计量**之间（或两个有偏估计量之间）做比较时，有效性准则不再适用，需同时兼顾方差与偏差，引入**均方误差（MSE）**：

* **定义 2.3（均方误差 MSE）**：设 $\hat{\theta}$ 是 $\theta$ 的估计量（二阶矩存在），定义其均方误差为
  $$
  Mse(\hat{\theta}) = E\big[(\hat{\theta} - \theta)^2\big]
  $$
* **定理 2.1（均方误差的方差-偏差分解式，Bias-Variance Decomposition，课件 Slide 71）**：
  $$
  Mse(\hat{\theta}) = Var(\hat{\theta}) + \big[E(\hat{\theta}) - \theta\big]^2 = \text{方差} + \text{偏差}^2
  $$
  *（注：当 $\hat{\theta}$ 是无偏估计时，偏差为 $0$，此时 $Mse(\hat{\theta}) = Var(\hat{\theta})$）。*
* **均方误差准则**：若 $Mse(\hat{\theta}_1) \le Mse(\hat{\theta}_2)$ 对所有 $\theta \in \Theta$ 成立（且至少一点严格小于），则称在均方误差准则下 $\hat{\theta}_1$ 优于 $\hat{\theta}_2$（在实际工程中，有时人们允许引入微小偏差以换取方差的大幅下降，从而获得更小的整体 MSE）。

### 2.4 相合性 / 一致性准则 (Consistency)

无偏性、有效性和 MSE 都是在固定样本容量 $n$ 下的小样本性质；而**相合性**刻画的是当样本容量 $n \to +\infty$ 时的**大样本渐近性质**：

* **定义 2.4（弱相合估计量 Consistent Estimator）**：设 $\hat{\theta}_n = \hat{\theta}(X_1, \dots, X_n)$ 是参数 $\theta$ 的估计量。若对任意 $\theta \in \Theta$，当 $n \to +\infty$ 时，估计量序列**依概率收敛**于参数真值 $\theta$：
  $$
  \hat{\theta}_n \xrightarrow{P} \theta \iff \lim_{n \to +\infty} P\big(|\hat{\theta}_n - \theta| < \epsilon\big) = 1, \qquad \forall \epsilon > 0
  $$
  则称 $\hat{\theta}_n$ 是 $\theta$ 的**（弱）相合估计量**（或一致估计量）。
* **验证相合性的两大常用充分条件**：
  1. **Chebyshev 不等式法（最通用）**：若 $\lim_{n \to +\infty} E(\hat{\theta}_n) = \theta$（渐近无偏）且 $\lim_{n \to +\infty} Var(\hat{\theta}_n) = 0$，则由 Chebyshev 不等式立得 $\hat{\theta}_n \xrightarrow{P} \theta$；
  2. **辛钦大数定律 + 连续映射法**：对于矩估计量，由辛钦大数定律知样本原点矩 $A_l \xrightarrow{P} \mu_l$，再由连续函数保持性直接推出连续函数形式的参数估计量也是相合估计（例如 $\bar{X}, A_l, B_2, S^2, S$ 均分别是 $\mu, \mu_l, \sigma^2, \sigma^2, \sigma$ 的相合估计）。

---

## 3 第七章（§7.1–§7.2）核心例题精解 (Selected Examples)

<details markdown="1">
<summary>Example 7.1 & 7.2: Uniform Distribution U[0, θ] Full Analysis (MM, MLE, Unbiasedness, Efficiency, MSE & Consistency)（均匀分布 U[0, θ] 大满贯综合题）</summary>

**题目汇总（整合课件 Ex 10, 17, 18, 21, 23，期中/小测最高频综合大题模板）：**
设总体 $X \sim U[0, \theta]$（$\theta > 0$ 未知），$X = (X_1, X_2, \dots, X_n) \ (n \ge 3)$ 是来自总体 $X$ 的简单随机样本。
1. 求参数 $\theta$ 的矩估计量 $\hat{\theta}_1$ 和极大似然估计量 $\hat{\theta}_{\text{MLE}}$；
2. 检验 $\hat{\theta}_1$ 与 $\hat{\theta}_{\text{MLE}}$ 的**无偏性**；若无偏性不成立，对其进行线性纠偏得到无偏估计量 $\hat{\theta}_2$；
3. 比较两个无偏估计量 $\hat{\theta}_1$ 与 $\hat{\theta}_2$ 的**有效性**；
4. 比较 $\hat{\theta}_1$ 与原极大似然估计量 $\hat{\theta}_{\text{MLE}}$ 的**均方误差（MSE）**；
5. 证明 $\hat{\theta}_1$ 与 $\hat{\theta}_2$ 都是 $\theta$ 的**相合估计量**。

---

**详细解答：**

**1. 求矩估计量 $\hat{\theta}_1$ 与极大似然估计量 $\hat{\theta}_{\text{MLE}}$**：
* **矩估计**：$E(X) = \frac{0 + \theta}{2} = \frac{\theta}{2} \implies \theta = 2E(X)$，用 $\bar{X}$ 替换 $E(X)$ 得 **$\hat{\theta}_1 = 2\bar{X}$**。
* **极大似然估计**：似然函数为
  $$
  L(\theta) = \prod_{i=1}^n f(x_i; \theta) = \begin{cases}
  \dfrac{1}{\theta^n}, & 0 \le x_1, x_2, \dots, x_n \le \theta, \\[6pt]
  0, & \text{其他}.
  \end{cases}
  $$
  使 $L(\theta) > 0$ 的条件等价于 $\theta \ge \max\{x_1, \dots, x_n\} = x_{(n)}$。在该区间 $[x_{(n)}, +\infty)$ 上，$L(\theta) = \theta^{-n}$ 关于 $\theta$ **严格单调递减**，故在左端点边界 $\theta = x_{(n)}$ 处取得最大值，即 **$\hat{\theta}_{\text{MLE}} = X_{(n)} = \max\{X_1, \dots, X_n\}$**。

---

**2. 检验无偏性并纠偏**：
* 对 $\hat{\theta}_1 = 2\bar{X}$：$E(\hat{\theta}_1) = 2E(\bar{X}) = 2 \cdot \frac{\theta}{2} = \theta$，故 **$\hat{\theta}_1 = 2\bar{X}$ 是无偏估计**。
* 对 $\hat{\theta}_{\text{MLE}} = X_{(n)}$：先求最大值次序统计量 $X_{(n)}$ 的分布函数与密度函数：
  $$
  F_{X_{(n)}}(x) = [F(x)]^n = \left(\frac{x}{\theta}\right)^n \ (0 \le x \le \theta) \implies f_{X_{(n)}}(x) = \frac{n x^{n-1}}{\theta^n} \ (0 \le x \le \theta)
  $$
  计算期望：
  $$
  E(X_{(n)}) = \int_0^\theta x \cdot \frac{n x^{n-1}}{\theta^n}\,dx = \frac{n}{\theta^n} \cdot \frac{\theta^{n+1}}{n + 1} = \frac{n}{n + 1}\theta \neq \theta
  $$
  故 **$\hat{\theta}_{\text{MLE}} = X_{(n)}$ 是有偏估计**（低估了 $\theta$，但当 $n \to \infty$ 时 $\frac{n}{n+1}\theta \to \theta$，是渐近无偏的）。
  乘以常数因子 $\frac{n+1}{n}$ 进行纠偏，得到无偏估计量 **$\hat{\theta}_2 = \dfrac{n + 1}{n} X_{(n)}$**（满足 $E(\hat{\theta}_2) = \theta$）。

---

**3. 比较两个无偏估计量 $\hat{\theta}_1$ 与 $\hat{\theta}_2$ 的有效性**：
* 计算 $Var(\hat{\theta}_1)$：因 $X \sim U[0, \theta]$ 有 $Var(X) = \frac{\theta^2}{12}$，故
  $$
  Var(\hat{\theta}_1) = Var(2\bar{X}) = 4 \cdot \frac{Var(X)}{n} = \frac{\theta^2}{3n}
  $$
* 计算 $Var(\hat{\theta}_2)$：先求 $E(X_{(n)}^2) = \int_0^\theta x^2 \cdot \frac{n x^{n-1}}{\theta^n}\,dx = \frac{n}{n + 2}\theta^2$，则
  $$
  Var(X_{(n)}) = E(X_{(n)}^2) - \big[E(X_{(n)})\big]^2 = \left[\frac{n}{n + 2} - \left(\frac{n}{n + 1}\right)^2\right]\theta^2 = \frac{n}{(n + 1)^2(n + 2)}\theta^2
  $$
  从而
  $$
  Var(\hat{\theta}_2) = \left(\frac{n + 1}{n}\right)^2 Var(X_{(n)}) = \frac{\theta^2}{n(n + 2)}
  $$
  当 $n \ge 2$ 时，$n(n + 2) = n^2 + 2n > 3n \iff n > 1$，故 **$Var(\hat{\theta}_2) = \dfrac{\theta^2}{n(n + 2)} < \dfrac{\theta^2}{3n} = Var(\hat{\theta}_1)$**，即 **$\hat{\theta}_2$ 比 $\hat{\theta}_1$ 更有效**！

---

**4. 比较 $\hat{\theta}_1$ 与原 MLE $\hat{\theta}_{\text{MLE}} = X_{(n)}$ 的均方误差（MSE）**：
* 因 $\hat{\theta}_1$ 无偏，$Mse(\hat{\theta}_1) = Var(\hat{\theta}_1) = \dfrac{\theta^2}{3n}$；
* 对有偏估计 $\hat{\theta}_{\text{MLE}} = X_{(n)}$，由方差-偏差分解式：
  $$
  \begin{aligned}
  Mse(X_{(n)}) &= Var(X_{(n)}) + \big[E(X_{(n)}) - \theta\big]^2 \\
  &= \frac{n}{(n + 1)^2(n + 2)}\theta^2 + \left(\frac{n}{n + 1}\theta - \theta\right)^2 \\
  &= \frac{n + (n + 2)}{(n + 1)^2(n + 2)}\theta^2 = \frac{2(n + 1)}{(n + 1)^2(n + 2)}\theta^2 = \frac{2\theta^2}{(n + 1)(n + 2)}
  \end{aligned}
  $$
  当 $n \ge 3$ 时，$(n + 1)(n + 2) = n^2 + 3n + 2 > 6n \iff (n-1)(n-2) > 0$，故 **$Mse(X_{(n)}) = \dfrac{2\theta^2}{(n + 1)(n + 2)} < \dfrac{\theta^2}{3n} = Mse(\hat{\theta}_1)$**，即在 MSE 准则下 $X_{(n)}$ 优于 $2\bar{X}$。

---

**5. 证明相合性**：
由于 $E(\hat{\theta}_1) = E(\hat{\theta}_2) = \theta$，且当 $n \to +\infty$ 时，$Var(\hat{\theta}_1) = \frac{\theta^2}{3n} \to 0$、$Var(\hat{\theta}_2) = \frac{\theta^2}{n(n+2)} \to 0$，由 Chebyshev 不等式立得 $\hat{\theta}_1 \xrightarrow{P} \theta$ 且 $\hat{\theta}_2 \xrightarrow{P} \theta$，两者均为相合估计量。

</details>

<details markdown="1">
<summary>Example 7.3 & 7.4: Shifted Exponential Distribution & Discrete Parametric Distribution Estimation（双参数平移指数分布与离散分布律的 MM / MLE 求解）</summary>

**题目汇总：**
* **Ex 7.3（课件 Ex 11）**：设总体 $X$ 的概率密度为 $f(x; \theta, \mu) = \dfrac{1}{\theta}e^{-\frac{x - \mu}{\theta}} \ (x \ge \mu)$，其他处为 $0$（其中 $\theta > 0, \mu \in \mathbb{R}$ 均未知）。求 $\theta$ 和 $\mu$ 的矩估计量与极大似然估计量。
* **Ex 7.4（课件 Ex 14）**：设总体 $X$ 的概率分布律为 $P(X = 0) = \theta, \ P(X = 1) = \lambda, \ P(X = 2) = 1 - \theta - \lambda$（$\theta, \lambda > 0, \theta + \lambda < 1$）。现观测到样本值 $x = (0, 2, 1, 0, 0, 2, 1, 2)$，求 $\theta, \lambda$ 的矩估计值与极大似然估计值。

---

**详细解答：**

**1. 双参数平移指数分布的边界单调 + 微分混合求解（Ex 7.3，极易错题！）**：
* **矩估计**：作换元 $t = \frac{x - \mu}{\theta}$，算得 $E(X) = \mu + \theta$，$Var(X) = \theta^2$。反解参数并代换得：
  $$
  \begin{cases}
  \theta = \sqrt{\nu_2}, \\
  \mu = \mu_1 - \sqrt{\nu_2},
  \end{cases}
  \implies \begin{cases}
  \hat{\theta}_{\text{MM}} = \sqrt{B_2} = \sqrt{\dfrac{1}{n}\displaystyle\sum_{i=1}^n (X_i - \bar{X})^2}, \\[8pt]
  \hat{\mu}_{\text{MM}} = \bar{X} - \sqrt{B_2}.
  \end{cases}
  $$
* **极大似然估计（先用定义法固定边界 $\mu$，再用微分法求 $\theta$！）**：
  写出似然函数：
  $$
  L(\theta, \mu) = \prod_{i=1}^n \frac{1}{\theta}e^{-\frac{x_i - \mu}{\theta}} = \frac{1}{\theta^n}\exp\left\{ -\frac{1}{\theta}\sum_{i=1}^n (x_i - \mu) \right\}, \qquad x_i \ge \mu \ (i = 1, \dots, n)
  $$
  1. **先求 $\mu$**：要使 $L(\theta, \mu) > 0$，必须满足所有 $x_i \ge \mu \iff \mu \le \min\{x_1, \dots, x_n\} = x_{(1)}$。固定任意 $\theta > 0$ 时，$L(\theta, \mu)$ 中的因子 $e^{n\mu / \theta}$ 关于 $\mu$ **严格单调递增**，因此 $\mu$ 越大似然函数越大，在右边界处取得最大值：**$\hat{\mu}_{\text{MLE}} = X_{(1)} = \min\{X_1, \dots, X_n\}$**；
  2. **再求 $\theta$**：将 $\mu = x_{(1)}$ 代入对数似然函数 $\ln L(\theta, x_{(1)}) = -n\ln\theta - \frac{1}{\theta}\sum_{i=1}^n (x_i - x_{(1)})$，对 $\theta$ 求导令其为 $0$：
     $$
     \frac{\partial \ln L}{\partial \theta} = -\frac{n}{\theta} + \frac{1}{\theta^2}\sum_{i=1}^n (x_i - x_{(1)}) = 0 \implies \hat{\theta}_{\text{MLE}} = \bar{X} - X_{(1)}
     $$

---

**2. 离散分布律的多参数估计（Ex 7.4）**：
* **矩估计**：
  $$
  \begin{cases}
  \mu_1 = E(X) = 0\cdot\theta + 1\cdot\lambda + 2(1 - \theta - \lambda) = 2 - 2\theta - \lambda, \\
  \mu_2 = E(X^2) = 0^2\cdot\theta + 1^2\cdot\lambda + 2^2(1 - \theta - \lambda) = 4 - 4\theta - 3\lambda,
  \end{cases}
  \implies \begin{cases}
  \lambda = 2\mu_1 - \mu_2, \\
  \theta = 1 - \dfrac{3}{2}\mu_1 + \dfrac{1}{2}\mu_2.
  \end{cases}
  $$
  由样本 $x = (0, 2, 1, 0, 0, 2, 1, 2)$（共 8 个数：3 个 `0`，2 个 `1`，3 个 `2`），算得样本均值 $\bar{x} = \frac{8}{8} = 1$，样本二阶矩 $a_2 = \frac{2\times 1^2 + 3\times 2^2}{8} = \frac{14}{8} = 1.75$。代入得矩估计值为：
  $$
  \hat{\lambda}_{\text{MM}} = 2(1) - 1.75 = \mathbf{0.25}, \qquad \hat{\theta}_{\text{MM}} = 1 - 1.5 + 0.875 = \mathbf{0.375}
  $$
* **极大似然估计**：似然函数为 $L(\theta, \lambda) = \theta^3 \lambda^2 (1 - \theta - \lambda)^3$，取对数求偏导：
  $$
  \begin{cases}
  \dfrac{\partial \ln L}{\partial \theta} = \dfrac{3}{\theta} - \dfrac{3}{1 - \theta - \lambda} = 0, \\[6pt]
  \dfrac{\partial \ln L}{\partial \lambda} = \dfrac{2}{\lambda} - \dfrac{3}{1 - \theta - \lambda} = 0,
  \end{cases}
  \implies \hat{\theta}_{\text{MLE}} = \frac{3}{8} = \mathbf{0.375}, \quad \hat{\lambda}_{\text{MLE}} = \frac{2}{8} = \mathbf{0.25}
  $$

</details>

<details markdown="1">
<summary>Example 7.5 & 7.6: Optimal Pooled Variance Weights & MSE Comparison between S² and B₂（双正态样本方差加权最有效性证明与 S²、B₂ 的均方误差对比）</summary>

**题目汇总：**
* **Ex 7.5（课件 Ex 19）**：设独立样本 $X = (X_1, \dots, X_{n_1})$ 与 $Y = (Y_1, \dots, Y_{n_2})$ 分别来自等方差正态总体 $N(\mu_1, \sigma^2)$ 和 $N(\mu_2, \sigma^2)$，样本方差为 $S_1^2, S_2^2$。令 $T = a S_1^2 + b S_2^2$。(1) 求 $T$ 为 $\sigma^2$ 无偏估计的条件；(2) 在所有无偏组合中，证明当 $T = S_w^2$（合样本方差）时最有效。
* **Ex 7.6（课件 Ex 20）**：在正态总体 $N(\mu, \sigma^2)$ 下（样本容量 $n \ge 2$），用均方误差准则比较样本方差 $S^2$ 与样本二阶中心矩 $B_2 = \frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2$ 对 $\sigma^2$ 的估计优劣。

---

**详细解答：**

**1. 合样本方差 $S_w^2$ 最有效性的严格证明（Ex 7.5）**：
* **(1) 无偏条件**：$E(T) = a E(S_1^2) + b E(S_2^2) = (a + b)\sigma^2 = \sigma^2 \iff \mathbf{a + b = 1}$。
* **(2) 最小方差权重的导出**：由 $b = 1 - a$ 及两样本独立性，且正态总体下 $Var(S_i^2) = \frac{2\sigma^4}{n_i - 1}$：
  $$
  Var(T) = a^2 Var(S_1^2) + (1 - a)^2 Var(S_2^2) = 2\sigma^4 \left[ \frac{a^2}{n_1 - 1} + \frac{(1 - a)^2}{n_2 - 1} \right]
  $$
  对 $a$ 求导令其为零：
  $$
  \frac{d Var(T)}{da} = 4\sigma^4 \left[ \frac{a}{n_1 - 1} - \frac{1 - a}{n_2 - 1} \right] = 0 \implies a(n_2 - 1) = (1 - a)(n_1 - 1) \implies a = \frac{n_1 - 1}{n_1 + n_2 - 2}
  $$
  从而 $b = 1 - a = \dfrac{n_2 - 1}{n_1 + n_2 - 2}$，此时 $T = \dfrac{(n_1 - 1)S_1^2 + (n_2 - 1)S_2^2}{n_1 + n_2 - 2} = S_w^2$ 方差最小，最为有效！

---

**2. 均方误差准则下 $B_2$ 优于 $S^2$（Ex 7.6，经典反直觉结论！）**：
* 因为 $S^2$ 是 $\sigma^2$ 的无偏估计，故 $Mse(S^2) = Var(S^2) = \dfrac{2\sigma^4}{n - 1}$；
* 而对于有偏估计 $B_2 = \dfrac{n - 1}{n}S^2$，其期望为 $E(B_2) = \dfrac{n - 1}{n}\sigma^2$（偏差为 $-\frac{1}{n}\sigma^2$），方差为 $Var(B_2) = \left(\dfrac{n - 1}{n}\right)^2 Var(S^2) = \dfrac{2(n - 1)}{n^2}\sigma^4$。代入 MSE 分解式：
  $$
  \begin{aligned}
  Mse(B_2) &= Var(B_2) + \big[E(B_2) - \sigma^2\big]^2 \\
  &= \frac{2(n - 1)}{n^2}\sigma^4 + \left(-\frac{1}{n}\sigma^2\right)^2 = \frac{2n - 1}{n^2}\sigma^4
  \end{aligned}
  $$
* 比较两者大小（当 $n \ge 2$ 时）：
  $$
  \frac{2n - 1}{n^2} < \frac{2}{n - 1} \iff (2n - 1)(n - 1) = 2n^2 - 3n + 1 < 2n^2 \iff 3n > 1 \quad (\text{恒成立！})
  $$
  因此，虽然 $B_2$ 略微有偏，但在**均方误差（MSE）准则下 $B_2$ 严格优于无偏的 $S^2$**！

</details>