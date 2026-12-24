# Chapter 6: Statistics and Sampling Distributions（样本及抽样分布）

!!! abstract
    Probability and Mathematical Statistics | 第六章课堂复习笔记
    
    参考：
    
    - 课堂课件 Chapter 6: *Statistics and Sampling Distributions*（浙大·黄炜）

## 1 总体、简单随机样本与统计量 (Population, Sample & Statistics)

### 1.1 总体与简单随机样本 (Simple Random Sample, SRS)

* **总体（Population）与个体（Individual）**：研究对象的全体称为总体，每个成员称为个体。在数理统计中，我们关心个体的某项数量指标，因此**用一个随机变量 $X$ 及其概率分布 $F(x)$ 来描述总体**。
* **简单随机样本（Simple Random Sample, SRS）**：设 $X = (X_1, X_2, \dots, X_n)$ 是来自总体 $X$ 的容量为 $n$ 的样本，若同时满足：
  1. **代表性（Identically Distributed）**：每个分量 $X_i \ (i = 1, \dots, n)$ 与总体 $X$ 具有相同的分布；
  2. **独立性（Mutually Independent）**：$X_1, X_2, \dots, X_n$ 是相互独立的随机变量；
  则称 $(X_1, \dots, X_n)$ 为简单随机样本（样本具有“二重性”：抽样前是 $n$ 维随机向量，抽样观测后得到一组具体实数样本值 $x = (x_1, \dots, x_n)$）。
* **样本的联合分布**：若总体 $X$ 的分布函数为 $F(x)$、密度函数（或分布律）为 $f(x)$，则简单随机样本 $(X_1, \dots, X_n)$ 的联合分布函数与联合密度函数（或分布律）为：
  $$
  F_n(x_1, x_2, \dots, x_n) = \prod_{i=1}^n F(x_i), \qquad f_n(x_1, x_2, \dots, x_n) = \prod_{i=1}^n f(x_i)
  $$

### 1.2 统计量 (Statistic) 的定义与辨析

**定义 1.1（统计量 Statistic）**：设 $X = (X_1, X_2, \dots, X_n)$ 是来自总体 $X$ 的样本，$T = T(X_1, X_2, \dots, X_n)$ 是样本的函数。若 **$T(\cdot)$ 的表达式中不含任何未知参数**，则称 $T(X)$ 为一个**统计量**。

!!! warning "高频概念辨析：判断是否为统计量的核心标准"
    * **只看解析式是否含“未知参数”**：若题目中明确告知某个参数（如 $\mu$）**已知**，则包含 $\mu$ 的表达式（如 $X_2 + 2\mu$）**是统计量**；若 $\sigma^2$ **未知**，则 $\frac{1}{\sigma^2}\sum_{i=1}^n X_i^2$ **不是统计量**（但它可以作为第 7 章构造区间估计时的**枢轴量 Pivotal Quantity**）。
    * **统计量的分布可以依赖未知参数**：统计量本身是随机变量，其概率分布（称为**抽样分布 Sampling Distribution**）通常依赖于总体的未知参数，这与“统计量表达式不含未知参数”并不矛盾。

### 1.3 常用统计量与样本矩/总体矩对照表

设 $X = (X_1, X_2, \dots, X_n)$ 为来自总体 $X$ 的简单随机样本：

| 数字特征名称 | 样本统计量（随机变量，不含未知参数） | 样本观察值（具体数值） | 对应的总体特征（确定常数） |
| :--- | :---: | :---: | :---: |
| **均值**（Mean） | **样本均值**：$\bar{X} = \dfrac{1}{n}\displaystyle\sum_{i=1}^n X_i$ | $\bar{x} = \dfrac{1}{n}\displaystyle\sum_{i=1}^n x_i$ | $\mu = E(X)$ |
| **方差**（Variance） | **样本方差**：$S^2 = \dfrac{1}{n - 1}\displaystyle\sum_{i=1}^n (X_i - \bar{X})^2$<br>*（注意分母为 $n - 1$，展开式 $\frac{1}{n-1}\left(\sum X_i^2 - n\bar{X}^2\right)$）* | $s^2 = \dfrac{1}{n - 1}\displaystyle\sum_{i=1}^n (x_i - \bar{x})^2$ | $\sigma^2 = Var(X)$ |
| **标准差**（Std. Dev.） | **样本标准差**：$S = \sqrt{S^2}$ | $s = \sqrt{s^2}$ | $\sigma = \sqrt{\sigma^2}$ |
| **$k$ 阶原点矩** | **样本 $k$ 阶原点矩**：$A_k = \dfrac{1}{n}\displaystyle\sum_{i=1}^n X_i^k \ (k=1,2,\dots)$ | $a_k = \dfrac{1}{n}\displaystyle\sum_{i=1}^n x_i^k$ | $\mu_k = E(X^k)$ |
| **$k$ 阶中心矩** | **样本 $k$ 阶中心矩**：$B_k = \dfrac{1}{n}\displaystyle\sum_{i=1}^n (X_i - \bar{X})^k \ (k=2,3,\dots)$<br>*（特别注意：$B_2 = \dfrac{1}{n}\sum (X_i - \bar{X})^2 = \dfrac{n - 1}{n}S^2$）* | $b_k = \dfrac{1}{n}\displaystyle\sum_{i=1}^n (x_i - \bar{x})^k$ | $\nu_k = E\big\{[X - E(X)]^k\big\}$ |

---

## 2 一般总体抽样矩性质与三大抽样分布 (Three Major Sampling Distributions)

### 2.1 一般总体下 $\bar{X}, S^2, B_2$ 的期望与方差（普适结论）

**命题 2.1（课件 Proposition 1，对任意总体均成立，无需正态假设！）**：
设 $(X_1, X_2, \dots, X_n)$ 是来自总体 $X$ 的简单随机样本，只要总体一、二阶矩存在且 $E(X) = \mu, \ Var(X) = \sigma^2$，则恒有：

$$
E(\bar{X}) = \mu, \qquad Var(\bar{X}) = \frac{\sigma^2}{n}
$$

$$
E(S^2) = \sigma^2, \qquad E(B_2) = \frac{n - 1}{n}\sigma^2
$$

<details markdown="1">
<summary>点击展开：证明样本方差的无偏性 $E(S^2) = \sigma^2$（课件 Slide 30 两种证法）</summary>

**证法一（利用平方和展开式）**：
由代数恒等式 $\sum_{i=1}^n (X_i - \bar{X})^2 = \sum_{i=1}^n X_i^2 - n\bar{X}^2$，且 $E(X_i^2) = \sigma^2 + \mu^2$、$E(\bar{X}^2) = Var(\bar{X}) + [E(\bar{X})]^2 = \frac{\sigma^2}{n} + \mu^2$，代入得：

$$
E(S^2) = \frac{1}{n - 1}\left( \sum_{i=1}^n E(X_i^2) - n E(\bar{X}^2) \right) = \frac{1}{n - 1}\left[ n(\sigma^2 + \mu^2) - n\left(\frac{\sigma^2}{n} + \mu^2\right) \right] = \frac{(n - 1)\sigma^2}{n - 1} = \sigma^2
$$

**证法二（中心化拆分）**：
注意到 $\sum_{i=1}^n (X_i - \bar{X})^2 = \sum_{i=1}^n [(X_i - \mu) - (\bar{X} - \mu)]^2 = \sum_{i=1}^n (X_i - \mu)^2 - n(\bar{X} - \mu)^2$，两边取期望即得：

$$
E(S^2) = \frac{1}{n - 1}\left[ \sum_{i=1}^n Var(X_i) - n Var(\bar{X}) \right] = \frac{1}{n - 1}\left( n\sigma^2 - n\cdot\frac{\sigma^2}{n} \right) = \sigma^2
$$

这也解释了为什么样本方差 $S^2$ 的分母必须取 **$n - 1$**（自由度为 $n - 1$，因为 $\sum_{i=1}^n (X_i - \bar{X}) = 0$ 消耗了 1 个自由度），从而保证 $S^2$ 是总体方差 $\sigma^2$ 的无偏估计。

</details>

### 2.2 数理统计中的三大抽样分布（$\chi^2$ 分布、$t$ 分布、$F$ 分布）

| 分布名称与记号 | 构造型定义（考试核心考点！） | 期望与方差 | 核心运算性质与渐近行为 |
| :--- | :--- | :--- | :--- |
| **1. $\chi^2$ 分布**<br>（卡方分布）<br>$\chi_n^2 \sim \chi^2(n)$ | 设 $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} N(0, 1)$，则：<br>$$\chi_n^2 = \sum_{i=1}^n X_i^2 \sim \chi^2(n)$$<br>（$n$ 为自由度；等价于 $\Gamma\left(\frac{n}{2}, \frac{1}{2}\right)$） | $E(\chi_n^2) = n$<br>$Var(\chi_n^2) = 2n$ | • **非负右偏**（支撑集 $x > 0$）<br>• **可加性**：若 $Y_1 \sim \chi^2(n_1), \ Y_2 \sim \chi^2(n_2)$ 且**独立**，则 $Y_1 + Y_2 \sim \chi^2(n_1 + n_2)$<br>• Fisher 近似（$n > 40$）：$\chi_\alpha^2(n) \approx \frac{1}{2}(z_\alpha + \sqrt{2n - 1})^2$ |
| **2. $t$ 分布**<br>（学生氏分布）<br>$T \sim t(n)$ | 设 $X \sim N(0, 1), \ Y \sim \chi^2(n)$，且 **$X$ 与 $Y$ 相互独立**，则：<br>$$T = \frac{X}{\sqrt{Y / n}} \sim t(n)$$ | $E(T) = 0 \ (n \ge 2)$<br>$Var(T) = \dfrac{n}{n - 2} \ (n \ge 3)$ | • **关于 $0$ 偶对称**，钟形单峰，但**尾部比标准正态 $N(0,1)$ 更厚重**（$P(|T| \ge a_0) \ge P(|N| \ge a_0)$）<br>• 当 $n \to \infty$ 时收敛于 $N(0, 1)$（$n > 45$ 时 $t_\alpha(n) \approx z_\alpha$） |
| **3. $F$ 分布**<br>$F \sim F(n_1, n_2)$ | 设 $U \sim \chi^2(n_1), \ V \sim \chi^2(n_2)$，且 **$U$ 与 $V$ 相互独立**，则：<br>$$F = \frac{U / n_1}{V / n_2} \sim F(n_1, n_2)$$<br>（$n_1$ 为第一自由度，$n_2$ 为第二自由度） | — | • **非负右偏**（支撑集 $x > 0$）<br>• **倒数性质**：若 $F \sim F(n_1, n_2)$，则 $\dfrac{1}{F} \sim F(n_2, n_1)$<br>• **与 $t$ 分布的关系**：若 $\xi \sim t(n)$，则 **$\xi^2 \sim F(1, n)$** |

### 2.3 上（侧）$\alpha$ 分位数与 $F$ 分布的“三变性质”

对于连续型随机变量 $X$，满足 $P(X > x_\alpha) = \int_{x_\alpha}^{+\infty} f(x)\,dx = \alpha \ (0 < \alpha < 1)$ 的实数 $x_\alpha$ 称为该分布的**上 $\alpha$ 分位数**。三大分布上 $\alpha$ 分位数的关键转换公式如下（查表必用！）：

1. **标准正态分布 $N(0, 1)$**：$z_{1/2} = 0$，**$z_{1 - \alpha} = -z_\alpha$**；
2. **$t(n)$ 分布**：$t_{1/2}(n) = 0$，**$t_{1 - \alpha}(n) = -t_\alpha(n)$**；
3. **$F(n_1, n_2)$ 分布的“三变性质”（课件 Slides 52–53）**：
   $$
   F_{1 - \alpha}(n_1, n_2) = \frac{1}{F_\alpha(n_2, n_1)}
   $$
   *记忆口诀（三变）*：① **取倒数**；② **下标 $\alpha$ 变 $1 - \alpha$**；③ **第一自由度与第二自由度互换 $(n_1, n_2) \leftrightarrow (n_2, n_1)$**！
   *（推导：由 $\frac{1}{F} \sim F(n_2, n_1)$，有 $\alpha = P\left(\frac{1}{F} > F_\alpha(n_2, n_1)\right) = P\left(F < \frac{1}{F_\alpha(n_2, n_1)}\right) \implies P\left(F > \frac{1}{F_\alpha(n_2, n_1)}\right) = 1 - \alpha$，即得上式）。*

---

## 3 正态总体的抽样分布定理 (Sampling Distributions of Normal Populations)

### 3.1 单个正态总体 $N(\mu, \sigma^2)$ 的抽样分布定理（Theorems 1 & 2）

设 $X = (X_1, X_2, \dots, X_n)$ 是来自**正态总体 $N(\mu, \sigma^2)$** 的简单随机样本，$\bar{X}$ 为样本均值，$S^2$ 为样本方差，则有四大核心结论：

1. **样本均值的精确正态分布**：
   $$
   \bar{X} \sim N\left(\mu, \ \frac{\sigma^2}{n}\right) \iff \frac{\bar{X} - \mu}{\sigma / \sqrt{n}} = \frac{\sqrt{n}(\bar{X} - \mu)}{\sigma} \sim N(0, 1)
   $$
2. **样本方差的卡方分布（注意自由度为 $n - 1$！）**：
   $$
   \frac{(n - 1)S^2}{\sigma^2} = \frac{1}{\sigma^2}\sum_{i=1}^n (X_i - \bar{X})^2 \sim \chi^2(n - 1)
   $$
   *（对比：若用总体真均值 $\mu$ 替换 $\bar{X}$，则无线性约束损失自由度，有 $\dfrac{1}{\sigma^2}\sum_{i=1}^n (X_i - \mu)^2 \sim \chi^2(n)$，自由度为 $n$！由此还可直接求得正态总体下 $S^2$ 的方差：$Var(S^2) = \frac{\sigma^4}{(n-1)^2} \cdot 2(n-1) = \dfrac{2\sigma^4}{n - 1}$）。*
3. **$\bar{X}$ 与 $S^2$ 相互独立（正态总体的独有特征！）**：
   在正态总体下，**样本均值 $\bar{X}$ 与样本方差 $S^2$ 相互独立**（统计学中著名的 Cochran / Geary 定理表明：$\bar{X}$ 与 $S^2$ 相互独立是总体服从正态分布的充分必要条件）。
4. **用样本标准差 $S$ 替换未知 $\sigma$ 后的 $t$ 分布（Theorem 2）**：
   $$
   \frac{\bar{X} - \mu}{S / \sqrt{n}} = \frac{\sqrt{n}(\bar{X} - \mu)}{S} \sim t(n - 1)
   $$

<details markdown="1">
<summary>点击展开：正态总体 Theorem 1（$\bar{X}$ 与 $S^2$ 独立性及卡方分布）的正交变换证明（课件 Slides 74–80）</summary>

记样本列向量 $\mathbf{X} = (X_1, \dots, X_n)^T \sim N(\boldsymbol{\mu}, \sigma^2 I_n)$，其中 $\boldsymbol{\mu} = (\mu, \dots, \mu)^T$。
构造一个 $n \times n$ **正交矩阵** $A$（满足 $A^T A = A A^T = I_n$），使其第一行元素全为 $\frac{1}{\sqrt{n}}$（例如 Helmert 正交矩阵）：

$$
A = \begin{pmatrix}
\frac{1}{\sqrt{n}} & \frac{1}{\sqrt{n}} & \frac{1}{\sqrt{n}} & \cdots & \frac{1}{\sqrt{n}} \\
\frac{1}{\sqrt{2\cdot 1}} & -\frac{1}{\sqrt{2\cdot 1}} & 0 & \cdots & 0 \\
\frac{1}{\sqrt{3\cdot 2}} & \frac{1}{\sqrt{3\cdot 2}} & -\frac{2}{\sqrt{3\cdot 2}} & \cdots & 0 \\
\vdots & \vdots & \vdots & \ddots & \vdots \\
\frac{1}{\sqrt{n(n-1)}} & \frac{1}{\sqrt{n(n-1)}} & \frac{1}{\sqrt{n(n-1)}} & \cdots & -\frac{n-1}{\sqrt{n(n-1)}}
\end{pmatrix}
$$

作正交线性变换 $\mathbf{Y} = A\mathbf{X}$：
1. 由多元正态分布的线性变换不变性，$\mathbf{Y}$ 仍服从 $n$ 维正态分布：
   * 期望向量：$E(\mathbf{Y}) = A\boldsymbol{\mu} = (\sqrt{n}\mu, \ 0, \ \dots, \ 0)^T$（因第 $2 \dots n$ 行与第一行正交，行和全为 $0$）；
   * 协方差矩阵：$Var(\mathbf{Y}) = A(\sigma^2 I_n)A^T = \sigma^2 A A^T = \sigma^2 I_n$。
   因此 **$Y_1, Y_2, \dots, Y_n$ 相互独立**，且 $Y_1 = \frac{1}{\sqrt{n}}\sum_{i=1}^n X_i = \sqrt{n}\bar{X} \sim N(\sqrt{n}\mu, \sigma^2)$，$Y_k \sim N(0, \sigma^2) \ (k = 2, \dots, n)$。
2. 利用正交变换保范数（长度平方不变）：
   $$
   \sum_{i=1}^n Y_i^2 = \mathbf{Y}^T \mathbf{Y} = \mathbf{X}^T A^T A \mathbf{X} = \mathbf{X}^T \mathbf{X} = \sum_{i=1}^n X_i^2 = \sum_{i=1}^n (X_i - \bar{X})^2 + n\bar{X}^2 = (n - 1)S^2 + Y_1^2
   $$
   消去两边的 $Y_1^2$，立即得到：
   $$
   (n - 1)S^2 = \sum_{i=2}^n Y_i^2 \implies \frac{(n - 1)S^2}{\sigma^2} = \sum_{i=2}^n \left(\frac{Y_i}{\sigma}\right)^2 \sim \chi^2(n - 1)
   $$
   且因为 $\bar{X} = \frac{Y_1}{\sqrt{n}}$ 仅依赖于 $Y_1$，而 $S^2$ 仅依赖于 $Y_2, \dots, Y_n$，由 $Y_1$ 与 $(Y_2, \dots, Y_n)$ 相互独立，直接证得 **$\bar{X}$ 与 $S^2$ 相互独立**！

</details>

### 3.2 两个独立正态总体的抽样分布定理（Theorem 3）

设 $X = (X_1, \dots, X_{n_1})$ 与 $Y = (Y_1, \dots, Y_{n_2})$ 分别是来自正态总体 $N(\mu_1, \sigma_1^2)$ 和 $N(\mu_2, \sigma_2^2)$ 的简单随机样本，且**两样本相互独立**。记样本均值与样本方差分别为 $\bar{X}, \bar{Y}$ 和 $S_1^2, S_2^2$，则有三大核心结论：

1. **双总体样本方差比（用于比较两总体方差是否相等）**：
   $$
   F = \frac{S_1^2 / \sigma_1^2}{S_2^2 / \sigma_2^2} = \frac{S_1^2}{S_2^2} \bigg/ \frac{\sigma_1^2}{\sigma_2^2} \sim F(n_1 - 1, \ n_2 - 1)
   $$
2. **双总体样本均值差（$\sigma_1^2, \sigma_2^2$ 已知）**：
   $$
   \frac{(\bar{X} - \bar{Y}) - (\mu_1 - \mu_2)}{\sqrt{\dfrac{\sigma_1^2}{n_1} + \dfrac{\sigma_2^2}{n_2}}} \sim N(0, 1)
   $$
3. **双总体样本均值差（$\sigma_1^2 = \sigma_2^2 = \sigma^2$ 但 $\sigma^2$ 未知，引入合样本方差 $S_w^2$）**：
   $$
   \frac{(\bar{X} - \bar{Y}) - (\mu_1 - \mu_2)}{S_w \sqrt{\dfrac{1}{n_1} + \dfrac{1}{n_2}}} \sim t(n_1 + n_2 - 2)
   $$
   其中**合样本方差（Pooled Sample Variance）** $S_w^2$ 定义为两样本方差按各自自由度的加权平均：
   $$
   S_w^2 = \frac{(n_1 - 1)S_1^2 + (n_2 - 1)S_2^2}{n_1 + n_2 - 2} = \frac{\displaystyle\sum_{i=1}^{n_1}(X_i - \bar{X})^2 + \displaystyle\sum_{j=1}^{n_2}(Y_j - \bar{Y})^2}{n_1 + n_2 - 2}, \qquad S_w = \sqrt{S_w^2}
   $$

---

## 4 第六章核心例题精解 (Selected Examples)

<details markdown="1">
<summary>Example 6.1 & 6.2: Statistic Identification & Chi-Square / t / F Parameter Construction（统计量判定与卡方、t、F 分布参数构造）</summary>

**题目汇总：**
* **Ex 6.1（课件 Ex 3）**：设从总体 $N(\mu, \sigma^2)$ 中抽取样本 $(X_1, X_2, X_3)$，其中 $\mu$ **已知**，$\sigma^2$ **未知**。判断下列哪些是统计量：① $X_1 + X_2 + X_3$；② $X_2 + 2\mu$；③ $\max(X_1, X_2, X_3)$；④ $\frac{1}{\sigma^2}\sum_{i=1}^3 X_i^2$；⑤ $|X_3 - X_1|$。
* **Ex 6.2（课件 Ex 7 & Ex 8 综合）**：设总体 $X \sim N(\mu, \sigma^2)$，$X = (X_1, \dots, X_4)$ 与 $Y = (Y_1, \dots, Y_9)$ 是取自总体 $X$ 的两个独立样本，$\bar{X}, \bar{Y}$ 和 $S_1^2, S_2^2$ 分别为样本均值和样本方差。
  (1) 求 $Var(S_1^2 - S_2^2)$；
  (2) 若 $a\dfrac{\bar{X} - \bar{Y}}{S_1} \sim t(k)$，求常数 $a$ 与自由度 $k$；
  (3) 若 $b \dfrac{\sum_{i=1}^4 (X_i - \mu)^2}{S_2^2} \sim F(n_1, n_2)$，求常数 $b$ 与自由度 $(n_1, n_2)$；
  (4) 若 $c(X_1 - X_2)^2 + d(2X_3 - X_4)^2 \sim \chi^2(m)$，求常数 $c, d$ 与自由度 $m$。

---

**详细解答：**

**1. 统计量概念判定（Ex 6.1）**：
* ①、③、⑤ 完全由样本分量构成，**是统计量**；
* ② 中虽然出现了 $\mu$，但题目已声明 $\mu$ **已知**，故不含未知参数，**是统计量**；
* ④ 中含有未知参数 $\sigma^2$，**不是统计量**。

---

**2. 三大抽样分布的标准化凑形技巧（Ex 6.2，小测必考核心题型）**：
* **(1) 求 $Var(S_1^2 - S_2^2)$**：
  在正态总体下，$\frac{(n-1)S^2}{\sigma^2} \sim \chi^2(n-1) \implies Var\left(\frac{(n-1)S^2}{\sigma^2}\right) = 2(n-1) \implies Var(S^2) = \frac{2\sigma^4}{n-1}$。
  代入 $n_1 = 4, \ n_2 = 9$ 得：$Var(S_1^2) = \frac{2\sigma^4}{3}$，$Var(S_2^2) = \frac{2\sigma^4}{8} = \frac{\sigma^4}{4}$。
  由于两样本独立，故 $S_1^2$ 与 $S_2^2$ 独立：
  $$
  Var(S_1^2 - S_2^2) = Var(S_1^2) + Var(S_2^2) = \frac{2}{3}\sigma^4 + \frac{1}{4}\sigma^4 = \frac{11}{12}\sigma^4
  $$
* **(2) 凑 $t$ 分布形式 $T = \dfrac{N(0, 1)}{\sqrt{\chi^2(k) / k}}$**：
  * 分子部分：$\bar{X} \sim N(\mu, \sigma^2/4), \ \bar{Y} \sim N(\mu, \sigma^2/9)$ 且独立，故 $\bar{X} - \bar{Y} \sim N\left(0, \ \frac{\sigma^2}{4} + \frac{\sigma^2}{9}\right) = N\left(0, \ \frac{13}{36}\sigma^2\right)$，标准化得 $\dfrac{\bar{X} - \bar{Y}}{\frac{\sqrt{13}}{6}\sigma} \sim N(0, 1)$；
  * 分母部分：$\frac{3S_1^2}{\sigma^2} \sim \chi^2(3)$（自由度 $k = 3$），且与 $\bar{X} - \bar{Y}$ 相互独立；
  * 构造标准 $t(3)$ 变量：
    $$
    \frac{\dfrac{\bar{X} - \bar{Y}}{(\sqrt{13}/6)\sigma}}{\sqrt{\dfrac{3S_1^2 / \sigma^2}{3}}} = \frac{6}{\sqrt{13}}\frac{\bar{X} - \bar{Y}}{S_1} = \frac{6\sqrt{13}}{13}\frac{\bar{X} - \bar{Y}}{S_1} \sim t(3) \implies a = \frac{6\sqrt{13}}{13}, \ \ k = 3
    $$
* **(3) 凑 $F$ 分布形式 $F = \dfrac{\chi^2(n_1) / n_1}{\chi^2(n_2) / n_2}$**：
  * 分子卡方：$\frac{1}{\sigma^2}\sum_{i=1}^4 (X_i - \mu)^2 \sim \chi^2(4)$（自由度 $n_1 = 4$）；
  * 分母卡方：$\frac{8S_2^2}{\sigma^2} \sim \chi^2(8)$（自由度 $n_2 = 8$），且两样本独立；
  * 构造标准 $F(4, 8)$ 变量：
    $$
    \frac{\dfrac{1}{\sigma^2}\sum_{i=1}^4 (X_i - \mu)^2 \big/ 4}{\dfrac{8S_2^2}{\sigma^2} \big/ 8} = \frac{1}{4}\frac{\sum_{i=1}^4 (X_i - \mu)^2}{S_2^2} \sim F(4, 8) \implies b = \frac{1}{4}, \ \ (n_1, n_2) = (4, 8)
    $$
* **(4) 凑独立标准正态平方和**：
  * $X_1 - X_2 \sim N(0, 2\sigma^2) \implies \frac{(X_1 - X_2)^2}{2\sigma^2} \sim \chi^2(1)$；
  * $2X_3 - X_4 \sim N(0, 4\sigma^2 + \sigma^2) = N(0, 5\sigma^2) \implies \frac{(2X_3 - X_4)^2}{5\sigma^2} \sim \chi^2(1)$；
  * 因下标互不重叠，两项独立，相加得 $\frac{(X_1 - X_2)^2}{2\sigma^2} + \frac{(2X_3 - X_4)^2}{5\sigma^2} \sim \chi^2(2)$，故 $c = \frac{1}{2\sigma^2}, \ d = \frac{1}{5\sigma^2}, \ m = 2$。

</details>

<details markdown="1">
<summary>Example 6.3 & 6.4: Symmetry of F(n, n) & Independence of Sample Mean and Sample Variance（F 分布对称概率与正态样本均值方差乘积的数字特征）</summary>

**题目汇总：**
* **Ex 6.3（课件 Ex 9）**：设总体 $X \sim \chi^2(n) \ (n \ge 1)$，取容量为 $16$ 的简单随机样本 $(X_1, X_2, \dots, X_{16})$，求 $E(\bar{X}), \ Var(\bar{X}), \ E(B_2)$ 以及概率 $P\left(\dfrac{\sum_{i=1}^8 X_i}{\sum_{i=9}^{16} X_i} \ge 1\right)$。
* **Ex 6.4（课件 Ex 10）**：设总体 $X \sim N(\mu, \sigma^2)$，$(X_1, \dots, X_n) \ (n \ge 2)$ 为样本，$\bar{X}, S^2$ 为样本均值和样本方差。求 $E(\bar{X} S^2)$ 与 $Var(\bar{X} S^2)$。

---

**详细解答：**

**1. 卡方总体抽样与同自由度 $F$ 分布的对称性（Ex 6.3）**：
* 注意本题总体自身为 $\chi^2(n)$，故 $E(X) = n, \ Var(X) = 2n$，而**样本容量为 $16$**！由命题 2.1：
  $$
  E(\bar{X}) = E(X) = n, \qquad Var(\bar{X}) = \frac{Var(X)}{16} = \frac{2n}{16} = \frac{n}{8}, \qquad E(B_2) = \frac{16 - 1}{16}Var(X) = \frac{15}{8}n
  $$
* 由 $\chi^2$ 分布的可加性，$U = \sum_{i=1}^8 X_i \sim \chi^2(8n)$，$V = \sum_{i=9}^{16} X_i \sim \chi^2(8n)$ 且相互独立，故 $F = \frac{U / (8n)}{V / (8n)} = \frac{U}{V} \sim F(8n, 8n)$。
  利用 $F$ 分布的倒数性质知 $\frac{1}{F} \sim F(8n, 8n)$ 与 $F$ 同分布，且连续型变量单点概率 $P(F = 1) = 0$。设 $\gamma = P(F \ge 1)$，则：
  $$
  \gamma = P(F \ge 1) = P\left(\frac{1}{F} \ge 1\right) = P(F \le 1) = 1 - P(F > 1) = 1 - \gamma \implies \gamma = \mathbf{0.5}
  $$

---

**2. 利用 $\bar{X}$ 与 $S^2$ 的独立性求高阶矩（Ex 6.4）**：
在正态总体下，**$\bar{X}$ 与 $S^2$ 相互独立**，故 $\bar{X}^2$ 与 $S^4$ 也相互独立：
* $E(\bar{X} S^2) = E(\bar{X}) E(S^2) = \mu \sigma^2$；
* 先分别计算 $E(\bar{X}^2)$ 与 $E(S^4)$：
  $$
  E(\bar{X}^2) = Var(\bar{X}) + [E(\bar{X})]^2 = \frac{\sigma^2}{n} + \mu^2
  $$
  $$
  E(S^4) = Var(S^2) + [E(S^2)]^2 = \frac{2\sigma^4}{n - 1} + \sigma^4 = \frac{n + 1}{n - 1}\sigma^4
  $$
* 代入方差公式：
  $$
  Var(\bar{X} S^2) = E(\bar{X}^2 S^4) - \big[E(\bar{X} S^2)\big]^2 = E(\bar{X}^2)E(S^4) - \mu^2\sigma^4 = \left(\frac{\sigma^2}{n} + \mu^2\right)\frac{n + 1}{n - 1}\sigma^4 - \mu^2\sigma^4
  $$

</details>