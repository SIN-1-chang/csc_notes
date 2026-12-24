# Chapter 5: Laws of Large Numbers and Central Limit Theorems（大数定律与中心极限定理）

!!! abstract
    Probability and Mathematical Statistics | 第五章课堂复习笔记
    
    参考：
    
    - 课堂课件 Chapter 5: *Laws of Large Numbers and Central Limit Theorems*（浙大·黄炜）

## 1 依概率收敛与两大概率不等式 (Convergence in Probability & Inequalities)

### 1.1 依概率收敛 (Convergence in Probability)

**定义 1.1（依概率收敛）**：设 $Y_1, Y_2, \dots, Y_n, \dots$ 为一列随机变量，$Y$ 为随机变量（或常数 $c$）。若对于**任意** $\epsilon > 0$，均有

$$
\lim_{n \to +\infty} P\big\{|Y_n - Y| \ge \epsilon\big\} = 0 \iff \lim_{n \to +\infty} P\big\{|Y_n - Y| < \epsilon\big\} = 1
$$

则称随机变量序列 $\{Y_n, n \ge 1\}$ **依概率收敛**于 $Y$（Converge to $Y$ in probability），记为：

$$
Y_n \xrightarrow{P} Y \quad (n \to +\infty)
$$

* **本质理解**：依概率收敛衡量的是随机变量 $Y_n$ 与极限 $Y$ 发生较大偏差（$\ge \epsilon$）的可能性随着 $n$ 的增大趋于零，它是在概率意义下的收敛，而非微积分中数列逐点收敛的确定性极限。

**定理 1.1（依概率收敛的连续函数保持性 / 四则运算性质，课件 Slide 7）**：
若当 $n \to +\infty$ 时，$X_n \xrightarrow{P} a$，$Y_n \xrightarrow{P} b$（$a, b$ 为常数），且二元函数 $g(x, y)$ 在点 $(a, b)$ 处连续（一元函数 $f(x)$ 在点 $a$ 处连续），则：

$$
g(X_n, Y_n) \xrightarrow{P} g(a, b), \qquad f(X_n) \xrightarrow{P} f(a) \quad (n \to +\infty)
$$

特别地，依概率收敛对加、减、乘、除保持不变：
* $X_n \pm Y_n \xrightarrow{P} a \pm b$；
* $X_n \cdot Y_n \xrightarrow{P} a \cdot b$；
* $\dfrac{X_n}{Y_n} \xrightarrow{P} \dfrac{a}{b} \ (b \neq 0)$。

### 1.2 Markov 不等式与 Chebyshev 不等式

当随机变量的具体概率分布未知，仅知道其低阶矩（如期望和方差）时，我们可以利用 Markov 不等式和 Chebyshev 不等式估计其偏离程度的上界：

| 不等式名称 | 前提条件 | 尾部概率上界形式（偏离 $\ge \epsilon$） | 集中概率下界形式（偏离 $< \epsilon$） | 证明核心与特点 |
| :--- | :--- | :---: | :---: | :--- |
| **Markov 不等式**<br>（Theorem 1） | $Y$ 的 $k \ (k \ge 1)$ 阶绝对矩 $E(|Y|^k)$ 存在，任给 $\epsilon > 0$ | $$P\{|Y| \ge \epsilon\} \le \frac{E(|Y|^k)}{\epsilon^k}$$ | $$P\{|Y| < \epsilon\} \ge 1 - \frac{E(|Y|^k)}{\epsilon^k}$$ | 构造示性变量 $Z = \epsilon \cdot \mathbb{I}_{|Y|\ge\epsilon} \le |Y|$ 证得；<br>当 $Y \ge 0, k=1$ 时：$P\{Y \ge \epsilon\} \le \frac{E(Y)}{\epsilon}$ |
| **Chebyshev 不等式**<br>（Theorem 2） | $E(X) = \mu, \ Var(X) = \sigma^2$ 存在，任给 $\epsilon > 0$ | $$P\{|X - \mu| \ge \epsilon\} \le \frac{\sigma^2}{\epsilon^2}$$ | $$P\{|X - \mu| < \epsilon\} \ge 1 - \frac{\sigma^2}{\epsilon^2}$$ | 在 Markov 不等式中令 $Y = X - \mu, \ k = 2$ 即得；<br>**分布无关，适用面极广，但界较粗糙** |

* **Chebyshev 不等式的 $K\sigma$ 准则（课件 Example 2）**：
  在 Chebyshev 不等式中取 $\epsilon = K\sigma \ (K > 0)$，得：
  $$
  P\{|X - \mu| \ge K\sigma\} \le \frac{1}{K^2}
  $$
  例如取 $K = 3$ 时，对**任意**方差存在的分布，落在 $(\mu - 3\sigma, \mu + 3\sigma)$ 之外的概率至多为 $\frac{1}{9} \approx 0.1111$（而若已知 $X \sim N(\mu, \sigma^2)$，该概率精确为 $2[1 - \Phi(3)] = 0.0027 \ll \frac{1}{9}$，可见 Chebyshev 估计非常保守）。
* **证明依概率收敛的通用套路（课件 Example 5）**：
  若随机变量序列 $\{X_n\}$ 满足 $\lim_{n \to \infty} E(X_n) = c$ 且 $\lim_{n \to \infty} Var(X_n) = 0$，则由 Chebyshev 不等式 $0 \le P(|X_n - E(X_n)| \ge \epsilon) \le \frac{Var(X_n)}{\epsilon^2} \to 0$，立得 **$X_n \xrightarrow{P} c$**。

---

## 2 大数定律 (Laws of Large Numbers, LLN)

### 2.1 弱大数定律的一般定义

**定义 2.1（弱大数定律 Weak Law of Large Numbers, WLLN）**：
设 $\{X_i, i \ge 1\}$ 为一列随机变量，若存在常数序列 $\{c_n, n \ge 1\}$，使得对任意 $\epsilon > 0$，均有

$$
\lim_{n \to +\infty} P\left\{ \left| \frac{1}{n}\sum_{i=1}^n X_i - c_n \right| \ge \epsilon \right\} = 0 \iff \frac{1}{n}\sum_{i=1}^n X_i - c_n \xrightarrow{P} 0 \quad (n \to +\infty)
$$

则称随机变量序列 $\{X_i, i \ge 1\}$ 服从**（弱）大数定律**。本书中所有大数定律均取 $c_n = E\left(\frac{1}{n}\sum_{i=1}^n X_i\right)$；当各 $X_i$ 期望均为 $\mu$ 时，即算术平均值 $\bar{X}_n = \frac{1}{n}\sum_{i=1}^n X_i \xrightarrow{P} \mu$。

### 2.2 四大经典大数定律对比表

| 定律名称 | 核心前提条件 | 结论（依概率收敛形式） | 考点与理论意义 |
| :--- | :--- | :---: | :--- |
| **1. 伯努利大数定律**<br>（Bernoulli LLN, Thm 3） | $n_A$ 为 $n$ 重独立伯努利试验中事件 $A$ 发生的次数，每次发生概率为 $p$ | $$\frac{n_A}{n} \xrightarrow{P} p$$ | 证明了大量重复独立试验中**频率的稳定性**，是“用频率估计概率”的理论基石 |
| **2. 辛钦大数定律**<br>（Khinchin LLN, Thm 4） | $\{X_i\}$ **独立同分布（i.i.d.）**，且数学期望 $E(X_i) = \mu$ 存在 | $$\frac{1}{n}\sum_{i=1}^n X_i \xrightarrow{P} \mu$$ | **最常用！不要求方差存在**（只需 i.i.d. + 一阶矩存在即可）；用特征函数证明 |
| **辛钦大数定律推论**<br>（Corollary 1） | $\{X_i\}$ **i.i.d.**，$h(x)$ 为连续函数，且 $E(|h(X_1)|) < +\infty$ | $$\frac{1}{n}\sum_{i=1}^n h(X_i) \xrightarrow{P} E[h(X_1)]$$ | 是统计学中**矩估计法（Method of Moments）**相合性的直接理论依据 |
| **3. 马尔可夫大数定律**<br>（*Markov LLN, Thm 5） | 方差存在，且满足 $\lim_{n \to \infty} \dfrac{1}{n^2} Var\left(\sum_{i=1}^n X_i\right) = 0$ | $$\frac{1}{n}\sum_{i=1}^n X_i - \frac{1}{n}\sum_{i=1}^n E(X_i) \xrightarrow{P} 0$$ | **不要求独立，也不要求同分布**（只需均值和的方差增长慢于 $n^2$） |
| **4. 切比雪夫大数定律**<br>（*Chebyshev LLN, Thm 6） | $\{X_i\}$ **相互独立**（**不要求同分布**），且方差有共同上界 $Var(X_i) \le C$ | $$\frac{1}{n}\sum_{i=1}^n X_i - \frac{1}{n}\sum_{i=1}^n E(X_i) \xrightarrow{P} 0$$ | **推论 2（常用）**：若独立序列 $\{X_i\}$ 有相同期望 $\mu$ 和相同方差 $\sigma^2$，则 $\frac{1}{n}\sum_{i=1}^n X_i \xrightarrow{P} \mu$ |

---

## 3 中心极限定理 (Central Limit Theorems, CLT)

### 3.1 两大中心极限定理

**中心极限定理**（Central Limit Theorem, CLT）从数学上解释了自然界与工程中“万物归一（正态分布）”的现象：当大量相互独立的随机因素共同叠加影响，且每个个别因素的作用都很微小时，它们的总和（或平均值）在 $n$ 充分大时近似服从**正态分布**。

**1. Lindeberg-Lévy 中心极限定理（独立同分布中心极限定理，Theorem 7）**
设随机变量序列 $X_1, X_2, \dots, X_n, \dots$ **相互独立且同分布（i.i.d.）**，且具有相同的数学期望与非零方差：$E(X_i) = \mu, \ Var(X_i) = \sigma^2 > 0 \ (i = 1, 2, \dots)$。则当 $n$ 充分大时，标准化和依分布收敛于标准正态分布 $N(0, 1)$：

$$
\lim_{n \to +\infty} P\left\{ \frac{\sum_{i=1}^n X_i - n\mu}{\sqrt{n}\sigma} \le x \right\} = \lim_{n \to +\infty} P\left\{ \frac{\bar{X} - \mu}{\sigma / \sqrt{n}} \le x \right\} = \int_{-\infty}^x \frac{1}{\sqrt{2\pi}}e^{-\frac{t^2}{2}}\,dt = \Phi(x), \quad \forall x \in \mathbb{R}
$$

**工程与解题近似公式（当 $n$ 充分大时，记住期望与方差不变！）**：

$$
\sum_{i=1}^n X_i \stackrel{\text{近似}}{\sim} N(n\mu, \ n\sigma^2), \qquad \bar{X} = \frac{1}{n}\sum_{i=1}^n X_i \stackrel{\text{近似}}{\sim} N\left(\mu, \ \frac{\sigma^2}{n}\right)
$$

$$
P\left(a < \sum_{i=1}^n X_i \le b\right) \approx \Phi\left(\frac{b - n\mu}{\sqrt{n}\sigma}\right) - \Phi\left(\frac{a - n\mu}{\sqrt{n}\sigma}\right)
$$

**2. De Moivre-Laplace 中心极限定理（二项分布的正态近似，Corollary 3）**
设 $n_A \sim B(n, p) \ (0 < p < 1)$ 为 $n$ 重独立伯努利试验中事件 $A$ 发生的次数（可视为 $n$ 个独立同分布 $B(1, p)$ 变量之和，其期望为 $np$、方差为 $np(1-p)$）。则当 $n$ 充分大时，对任意实数 $x$ 有：

$$
\lim_{n \to +\infty} P\left( \frac{n_A - np}{\sqrt{np(1-p)}} \le x \right) = \Phi(x) \implies n_A \stackrel{\text{近似}}{\sim} N\big(np, \ np(1 - p)\big)
$$

### 3.2 大数定律（LLN）与中心极限定理（CLT）的本质区别

| 对比维度 | 大数定律（Law of Large Numbers, LLN） | 中心极限定理（Central Limit Theorem, CLT） |
| :--- | :--- | :--- |
| **研究对象** | 样本均值 $\bar{X}_n = \dfrac{1}{n}\sum_{i=1}^n X_i$ | 标准化后的和 $\dfrac{\sum_{i=1}^n X_i - n\mu}{\sqrt{n}\sigma} = \dfrac{\bar{X}_n - \mu}{\sigma / \sqrt{n}}$ |
| **极限对象** | **退化为一个确定常数 $\mu$**（方差 $\frac{\sigma^2}{n} \to 0$，分布坍缩为单点） | **收敛为一个非退化的标准正态分布 $N(0, 1)$** |
| **解决的问题** | 回答“当 $n \to \infty$ 时，样本均值/频率**稳定在什么值**” | 回答“当 $n$ 很大但有限时，样本均值/总和的**波动服从什么分布**” |
| **估计精度** | 配合 Chebyshev 不等式给出**分布无关的保守上下界**（偏松） | 利用正态分布表 $\Phi(x)$ 给出**高精度近似概率值**（精确度高） |

!!! tip "二项分布 $B(n, p)$ 的两大近似法则对比（课件 Example 13）"
    当 $n$ 很大时，计算二项分布 $X \sim B(n, p)$ 的概率有两种近似方法，需根据 $p$ 的大小选择：
    * **泊松近似（Poisson Approximation）**：适用于 **$n$ 很大且 $p$ 很小**（如 $n \ge 100, \ np \le 10$），取 $\lambda = np$，用 $P(X = k) \approx \frac{\lambda^k e^{-\lambda}}{k!}$；
    * **正态近似（De Moivre-Laplace CLT）**：适用于 **$n$ 很大且 $p$ 不太靠近 $0$ 或 $1$**（如 $np \ge 5$ 且 $n(1-p) \ge 5$），用 $X \stackrel{\text{近似}}{\sim} N(np, np(1-p))$。
    * *课件 Ex 13 对比*：当 $X \sim B(400, 0.02)$ 求 $P(X \ge 2)$ 时，精确二项分布值为 $0.9972$；泊松近似（$\lambda = 8$）为 $0.9970$（极接近）；不加连续性修正的正态近似为 $1 - \Phi\left(\frac{1 - 8}{\sqrt{7.84}}\right) = \Phi(2.5) = 0.9938$。

---

## 4 第五章核心例题精解 (Selected Examples)

<details markdown="1">
<summary>Example 5.1 & 5.2: Chebyshev Inequality vs. CLT Precision Comparison（切比雪夫不等式与中心极限定理双法对比）</summary>

**题目汇总：**
* **Ex 5.1（课件 Ex 3 & Ex 15 伯努利频率偏差估计）**：在 $n$ 重独立伯努利试验中，每次事件 $A$ 发生的概率为 $p = 0.75$。请**分别使用 Chebyshev 不等式和中心极限定理**求解：
  (1) 当 $n = 7500$ 时，事件 $A$ 出现的频率 $X_n / n$ 落在 $(0.74, 0.76)$ 内的概率；
  (2) 要使频率落在 $(0.74, 0.76)$ 内的概率不小于 $0.90$，试验次数 $n$ 至少需要多少？
* **Ex 5.2（课件 Ex 4 观测误差控制）**：独立观测两颗行星距离 $n$ 次，每次观测 $X_i$ 满足 $E(X_i) = \mu, \ Var(X_i) = 5$。用均值 $\bar{X}_n = \frac{1}{n}\sum_{i=1}^n X_i$ 估计 $\mu$，利用 Chebyshev 不等式求：(1) $n = 100$ 时误差在 $\pm 0.5$ 光年内的概率至少多大？(2) 要以不低于 $95\%$ 的把握使误差在 $\pm 0.5$ 内，至少观测多少次？

---

**详细解答：**

**1. 频率偏差估计：Chebyshev 不等式 vs. 中心极限定理对比（Ex 5.1，小测必考题型）**：
已知 $X_n \sim B(n, 0.75)$，则 $E(X_n) = 0.75n, \ Var(X_n) = 0.75 \times 0.25n = 0.1875n$，频率为 $f_n(A) = \frac{X_n}{n}$。所求事件为：

$$
\left\{ 0.74 < \frac{X_n}{n} < 0.76 \right\} = \big\{ |X_n - 0.75n| < 0.01n \big\}
$$

* **方法一：使用 Chebyshev 不等式（给出最保守的下界估计）**：
  $$
  P\big\{|X_n - 0.75n| < 0.01n\big\} \ge 1 - \frac{Var(X_n)}{(0.01n)^2} = 1 - \frac{0.1875n}{0.0001n^2} = 1 - \frac{1875}{n}
  $$
  * (1) 代入 $n = 7500$：概率**至少为** $1 - \frac{1875}{7500} = 1 - 0.25 = \mathbf{0.75}$；
  * (2) 令 $1 - \frac{1875}{n} \ge 0.90 \implies \frac{1875}{n} \le 0.10 \implies n \ge \mathbf{18750}$ 次。
* **方法二：使用 De Moivre-Laplace 中心极限定理（给出高精度近似值）**：
  当 $n$ 充分大时，$X_n \stackrel{\text{近似}}{\sim} N(0.75n, \ 0.1875n)$，标准差 $\sqrt{0.1875n} = \frac{\sqrt{3n}}{4}$：
  $$
  P\big\{|X_n - 0.75n| < 0.01n\big\} \approx \Phi\left(\frac{0.01n}{\sqrt{0.1875n}}\right) - \Phi\left(\frac{-0.01n}{\sqrt{0.1875n}}\right) = 2\Phi\left(\frac{0.04\sqrt{n}}{\sqrt{3}}\right) - 1
  $$
  * (1) 代入 $n = 7500$：$\frac{0.04\sqrt{7500}}{\sqrt{3}} = 0.04 \times 50 = 2$，概率**约为** $2\Phi(2) - 1 = 2 \times 0.9772 - 1 = \mathbf{0.9544}$（远高于 Chebyshev 的保底下界 $0.75$！）；
  * (2) 令 $2\Phi\left(\frac{0.04\sqrt{n}}{\sqrt{3}}\right) - 1 \ge 0.90 \implies \Phi\left(\frac{0.04\sqrt{n}}{\sqrt{3}}\right) \ge 0.95 = \Phi(1.645)$，故 $\frac{0.04\sqrt{n}}{\sqrt{3}} \ge 1.645 \implies n \ge (25 \times 1.645)^2 \times 3 = 5073.77 \implies n \ge \mathbf{5074}$ 次（所需样本量仅为 Chebyshev 估计的约 $1/4$！）。

---

**2. 观测误差与最小样本量估计（Ex 5.2）**：
由独立性，$E(\bar{X}_n) = \mu$，$Var(\bar{X}_n) = \frac{1}{n^2}\sum_{i=1}^n Var(X_i) = \frac{5}{n}$。
由 Chebyshev 不等式：

$$
P\big\{|\bar{X}_n - \mu| < 0.5\big\} \ge 1 - \frac{Var(\bar{X}_n)}{0.5^2} = 1 - \frac{5 / n}{0.25} = 1 - \frac{20}{n}
$$

* (1) 当 $n = 100$ 时，概率至少为 $1 - \frac{20}{100} = \mathbf{0.80}$；
* (2) 令 $1 - \frac{20}{n} \ge 0.95 \implies \frac{20}{n} \le 0.05 \implies n \ge \mathbf{400}$ 次。

</details>

<details markdown="1">
<summary>Example 5.3 & 5.4: Khinchin LLN with Continuous Transformations & Non-i.i.d. LLN（几何平均数依概率收敛与独立不同分布大数定律）</summary>

**题目汇总：**
* **Ex 5.3（课件 Ex 6 & Ex 7）**：设 $X_1, X_2, \dots, X_n, \dots$ 独立同分布，且 $X_1 \sim U(0, 1)$。判断当 $n \to +\infty$ 时，几何平均数 $Y_n = \sqrt[n]{X_1 X_2 \cdots X_n}$ 是否依概率收敛？若收敛，求其极限。
* **Ex 5.4（课件 Ex 8）**：设随机变量序列 $X_1, X_2, \dots, X_n, \dots$ 相互独立，且 $X_i$ 的分布律为
  $$
  P(X_i = \sqrt{i}) = P(X_i = -\sqrt{i}) = \frac{1}{2i}, \qquad P(X_i = 0) = 1 - \frac{1}{i} \qquad (i = 1, 2, \dots)
  $$
  判断 $\{X_i, i \ge 1\}$ 是否服从大数定律？

---

**详细解答：**

**1. 几何平均数的依概率收敛（Ex 5.3，经典对数化技巧）**：
对正随机变量乘积的 $n$ 次方根 $Y_n = \sqrt[n]{X_1 X_2 \cdots X_n}$ 两边取自然对数，将其转化为算术平均数：

$$
Z_n = \ln Y_n = \frac{1}{n}\big(\ln X_1 + \ln X_2 + \cdots + \ln X_n\big)
$$

由于 $X_1, \dots, X_n, \dots$ 独立同分布，故 $\ln X_1, \dots, \ln X_n, \dots$ 也独立同分布。计算单变量的期望（分部积分）：

$$
E(\ln X_1) = \int_0^1 \ln x \cdot 1\,dx = \big[x\ln x - x\big]_0^1 = -1
$$

由**辛钦大数定律的推论**，当 $n \to +\infty$ 时，$Z_n \xrightarrow{P} -1$。
再由于指数函数 $f(z) = e^z$ 在 $z = -1$ 处连续，利用**依概率收敛的连续函数保持性**，立得：

$$
Y_n = e^{Z_n} \xrightarrow{P} e^{-1} = \frac{1}{e} \quad (n \to +\infty)
$$

---

**2. 独立但不同分布序列的大数定律判定（Ex 5.4）**：
注意本序列中的 $X_i$ **不同分布**，因此不能用辛钦大数定律，必须检查方差条件以验证**切比雪夫大数定律**：
对任意 $i \ge 1$：

$$
E(X_i) = \sqrt{i}\cdot\frac{1}{2i} + (-\sqrt{i})\cdot\frac{1}{2i} + 0\cdot\left(1 - \frac{1}{i}\right) = 0
$$

$$
Var(X_i) = E(X_i^2) - [E(X_i)]^2 = i\cdot\frac{1}{2i} + i\cdot\frac{1}{2i} + 0 - 0 = 1
$$

可见 $\{X_i, i \ge 1\}$ 相互独立，且所有 $X_i$ 具有相同的期望 $0$ 和相同的方差 $1$（有共同上界 $C = 1$）。由切比雪夫大数定律及其推论，**$\{X_i\}$ 服从大数定律**，即 $\frac{1}{n}\sum_{i=1}^n X_i \xrightarrow{P} 0$。

</details>

<details markdown="1">
<summary>Example 5.5, 5.6 & 5.7: Practical Applications of CLT & Approximate Distributions of Function Sums（教室座位数、保险公司盈亏及均匀分布函数均值近似分布）</summary>

**题目汇总：**
* **Ex 5.5（课件 Ex 10 教室座位数问题）**：某校 1500 名学生选修概率统计（共 10 位教师主讲），每位学生独立地等可能任选一位教师（概率均为 $1/10$）。问每位教师的教室至少应设多少个座位，才能保证因座位不够而使学生离开的概率小于 $5\%$？
* **Ex 5.6（课件 Ex 11 保险公司盈亏问题）**：某人寿保险有 $10000$ 人投保（健康状况相互独立），每人年交保费 $200$ 元；若老人在年内死亡，公司赔付 $10000$ 元。已知老年人年死亡率为 $p = 0.017$，求：(1) 公司在一年内亏本的概率；(2) 公司盈利 $10$ 万元以上的概率。
* **Ex 5.7（课件 Ex 14 非线性变换均值的 CLT 近似分布）**：设 $X_1, X_2, \dots, X_{50}$ 独立同分布且 $X_1 \sim U(-1, 1)$，分别求：(1) $\bar{X} = \frac{1}{50}\sum_{k=1}^{50} X_k$；(2) $\frac{1}{50}\sum_{k=1}^{50} |X_k|$；(3) $\frac{1}{50}\sum_{k=1}^{50} X_k^2$ 的近似分布。

---

**详细解答：**

**1. 教室座位数设计（Ex 5.5）**：
考察某位教师的选课人数 $Y$，每位学生选该教师的概率为 $0.1$，故 $Y \sim B(1500, 0.1)$，期望 $E(Y) = 150$，方差 $Var(Y) = 1500 \times 0.1 \times 0.9 = 135$。
由 De Moivre-Laplace 中心极限定理，$Y \stackrel{\text{近似}}{\sim} N(150, 135)$。设教室设 $a$ 个座位，要求 $P(Y > a) < 0.05 \iff P(Y \le a) > 0.95$：

$$
P(Y \le a) \approx \Phi\left(\frac{a - 150}{\sqrt{135}}\right) \ge 0.95 = \Phi(1.645) \implies a \ge 150 + 1.645\sqrt{135} \approx 169.11
$$

向上取整，每位教师的教室至少应设 **$170$ 个座位**。

---

**2. 保险公司亏本与盈利概率（Ex 5.6）**：
设一年内死亡人数为 $X$，则 $X \sim B(10000, 0.017)$，期望 $E(X) = 170$，方差 $Var(X) = 10000 \times 0.017 \times 0.983 = 167.11$（标准差 $\sqrt{167.11} \approx 12.927$）。由 CLT，$X \stackrel{\text{近似}}{\sim} N(170, 167.11)$。
总保费收入为 $10000 \times 200 = 200\text{ 万元}$，赔付支出为 $10000 X\text{ 元}$：
* **(1) 亏本概率**：$10000X > 2000000 \iff X > 200$：
  $$
  P(X > 200) \approx 1 - \Phi\left(\frac{200 - 170}{\sqrt{167.11}}\right) = 1 - \Phi(2.321) \approx 0.01
  $$
* **(2) 盈利 $10$ 万元以上概率**：$2000000 - 10000X > 100000 \iff X < 190 \iff X \le 189$：
  $$
  P(X \le 189) \approx \Phi\left(\frac{189 - 170}{\sqrt{167.11}}\right) - \Phi\left(\frac{0 - 170}{\sqrt{167.11}}\right) = \Phi(1.47) - \Phi(-13.15) \approx 0.9292
  $$

---

**3. 均匀分布及其函数均值的 CLT 近似分布（Ex 5.7）**：
由于 $X_1, \dots, X_{50} \stackrel{\text{i.i.d.}}{\sim} U(-1, 1)$（$f(x) = 1/2, \ -1 < x < 1$），且 $n = 50$ 充分大，分别计算单个变量的期望与方差后套用 $\frac{1}{n}\sum_{k=1}^n g(X_k) \stackrel{\text{近似}}{\sim} N\left(E[g(X_1)], \ \frac{Var[g(X_1)]}{n}\right)$：
* **(1)** $E(X_1) = 0, \ Var(X_1) = \frac{2^2}{12} = \frac{1}{3} \implies \dfrac{1}{50}\sum_{k=1}^{50} X_k \stackrel{\text{近似}}{\sim} N\left(0, \ \dfrac{1}{150}\right)$；
* **(2)** $E(|X_1|) = \int_{-1}^1 \frac{|x|}{2}\,dx = \frac{1}{2}$，$Var(|X_1|) = E(X_1^2) - [E(|X_1|)]^2 = \frac{1}{3} - \frac{1}{4} = \frac{1}{12} \implies \dfrac{1}{50}\sum_{k=1}^{50} |X_k| \stackrel{\text{近似}}{\sim} N\left(\dfrac{1}{2}, \ \dfrac{1}{600}\right)$；
* **(3)** $E(X_1^2) = \frac{1}{3}$，$E(X_1^4) = \int_{-1}^1 \frac{x^4}{2}\,dx = \frac{1}{5}$，$Var(X_1^2) = \frac{1}{5} - \frac{1}{9} = \frac{4}{45} \implies \dfrac{1}{50}\sum_{k=1}^{50} X_k^2 \stackrel{\text{近似}}{\sim} N\left(\dfrac{1}{3}, \ \dfrac{2}{1125}\right)$。

</details>