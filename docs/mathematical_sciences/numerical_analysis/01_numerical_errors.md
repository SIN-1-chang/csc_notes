# Chapter 1: Mathematical Preliminaries & Errors（数学基础与误差分析）

!!! abstract
    Numerical Analysis | 第一章课堂与 IEEE 754 整合笔记

    参考：`NA00 - weiweixu.pptx`、`NA01_Ch1_B(2).ppt`、`IEEE 754 FLOATING POINT.ppt`、Burden & Faires Ch 1。

## 0 本章研究的基本问题

- **基本问题**：计算机只能用**有限位二进制**存储和运算实数，如何定量刻画“近似计算与真实数学值之间的偏差”，并防止微小误差在多步计算中被灾难性放大？
- **核心矛盾**：理论数学中的无穷级数、无理数和连续运算无法直接上机，必然带来**截断误差**与**舍入误差**。
- **本章路线**：先定义误差度量与 IEEE 754 浮点编码（弄清误差从哪来） → 再学公式化简与 Horner 算法（减少单步误差） → 最后区分线性/指数误差增长（判断算法是否稳定）。

---

## 1 截断误差、舍入误差与有效数字

1. **截断误差（Truncation Error）**：用有限求和或有限阶展开近似无穷级数/连续过程产生的误差（如泰勒展开截断）。
2. **舍入误差（Roundoff Error）**：计算机用有限位二进制浮点数表示实数和运算所引入的误差。
3. **规格化十进制机器数**：$k$ 位浮点数形如 $\pm 0.d_1 d_2 \dots d_k \times 10^n$（$1 \le d_1 \le 9$）。多余尾数处理分两种：
   - **截断（Chopping）**：直接舍去 $d_{k+1}$ 及之后各位，最大相对误差 $\le 10^{-k+1}$。
   - **四舍五入（Rounding）**：按 $d_{k+1} \ge 5$ 进位，最大相对误差 $\le 0.5 \times 10^{-k+1}$。
4. **绝对误差与相对误差**（设精确值为 $p$，近似值为 $p^*$）：

$$
E_{\text{abs}} = \lvert p - p^* \rvert, \qquad E_{\text{rel}} = \frac{\lvert p - p^* \rvert}{\lvert p \rvert} \quad (p \neq 0)
$$

!!! warning "CC98 考试易错点：绝对误差限 vs. 相对误差限"
    做题务必先看清题干问的是 **absolute error bound** 还是 **relative error bound**——后者必须再除以 $\lvert p\rvert$（`topic/5504400` 提醒过很多人忘了除以真值而丢分）。

5. **有效数字（Significant Digits）**：若 $t$ 是满足 $\dfrac{\lvert p - p^*\rvert}{\lvert p\rvert} \le 5 \times 10^{-t}$ 的最大非负整数，则称 $p^*$ 具有 **$t$ 位有效数字**。

---

## 2 IEEE 754 浮点数标准

计算机内部用二进制科学计数法 $\pm 1.xxxxx_2 \times 2^{e}$ 存储浮点数（**隐藏前导位 `1.`**，称为 hidden bit）：

![IEEE 754 单精度 32 位浮点数格式](assets/01/ieee754_format.svg)

*图 1.1　IEEE 754 单精度（32-bit）浮点数位域结构与偏移阶码（Bias = 127）*

| 精度类型 | 总位数 | 符号位 $S$ | 阶码位 $E$ | 偏移量 Bias | 尾数位 $F$ | 有效十进制位 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 单精度（`float`） | 32 | 1 | 8 | **127** | 23 | $\approx 7$ |
| 双精度（`double`） | 64 | 1 | 11 | **1023** | 52 | $\approx 16$ |

* **特殊编码**：单精度中 $E = 00000000_2$（全 0）表示 $0$ 或非规格化数（denormalized）；$E = 11111111_2$（全 1）表示 $\pm\infty$（$F=0$）或 `NaN`（$F\neq 0$）。
* **机器精度（Machine Epsilon）**：满足 $1 + \epsilon_{\text{mach}} > 1$ 的最小正浮点数。双精度 $\epsilon_{\text{mach}} = 2^{-52} \approx 2.22 \times 10^{-16}$；单精度 $\epsilon_{\text{mach}} = 2^{-23} \approx 1.19 \times 10^{-7}$。

---

## 3 避免相近数相减与 Horner（秦九韶）算法

**核心原则**：将公式交给计算机前，先做代数化简，避免**灾难性抵消（Catastrophic Cancellation）**。

* **经典例题（课件 Research Topic 1）**：求解 $x^2 + 62.10x + 1 = 0$（4 位 rounding）。两根中较小根若直接用 $\dfrac{-b + \sqrt{b^2 - 4ac}}{2a}$，分子出现相近大数相减严重丢失有效数字；改写为有理化等价形式：

$$
x_2 = \frac{-2c}{b + \sqrt{b^2 - 4ac}}
$$

即可保留全部有效数字。
* **Horner 法（秦九韶算法）**：计算 $n$ 次多项式 $P(x) = a_n x^n + a_{n-1}x^{n-1} + \dots + a_0$ 时写成嵌套形式：

$$
P(x) = (\dots((a_n x + a_{n-1})x + a_{n-2})\dots)x + a_0
$$

只需 **$n$ 次乘法 + $n$ 次加法**（远少于朴素法 $\frac{n(n+1)}{2}$ 次乘法），且数值误差更小。

---

## 4 算法稳定性、误差增长与收敛阶

* **稳定性（Stability）**：初始数据微小扰动只导致输出微小变化，称为**稳定**；否则称为**不稳定**；仅对部分初值稳定称为**条件稳定**。
* **线性误差增长 vs. 指数误差增长**（设初始误差为 $E_0$，$C > 1$）：

![线性误差增长与指数误差增长对比](assets/01/error_growth.svg)

*图 1.2　线性误差增长 $CnE_0$（可接受）与指数误差增长 $C^nE_0$（须避免）*

* **收敛速度大 $O$ 记号**：若存在常数 $K > 0$ 使 $\lvert \alpha_n - \alpha\rvert \le K\lvert\beta_n\rvert$，记作 $\alpha_n = \alpha + O(\beta_n)$；对连续变量 $h \to 0$ 记作 $F(h) = L + O(h^p)$。

<details markdown="1">
<summary>常用微积分基础定理速查（Burden & Faires §1.1）</summary>

1. **介值定理（IVT）**：$f \in C[a,b]$，对任意 $K$ 介于 $f(a), f(b)$ 之间，必存在 $c \in (a,b)$ 使 $f(c)=K$。
2. **中值定理（MVT）**：$f \in C[a,b]$ 且在 $(a,b)$ 可导，存在 $c \in (a,b)$ 使 $f'(c) = \dfrac{f(b)-f(a)}{b-a}$。
3. **泰勒定理与拉格朗日余项**：

$$
f(x) = \sum_{k=0}^{n} \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k + \frac{f^{(n+1)}(\xi(x))}{(n+1)!}(x - x_0)^{n+1}
$$

</details>

## 5 课后作业题号（Burden & Faires 第 7 版 · 待补题解）

- `NA01_Ch1_B(2).ppt`：p.27–28 `#3, 11, 17(b)`；p.38 `#7`
- *说明：待找到教材电子书后补充完整原题与步骤解析。*
