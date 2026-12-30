# Chapter 4: Numerical Differentiation and Integration（数值微分与积分）

!!! abstract
    Numerical Analysis | 第四章课堂整合笔记

    参考：`NA10_Ch4_B.ppt`、`NA11_Ch4_B.ppt`、`NA12_Ch4_B.ppt`、Burden & Faires Ch 4。

## 0 本章研究的基本问题

- **基本问题**：计算机面对黑盒函数或离散采样数据时，如何仅用**有限个点上的函数值**近似计算导数 $f'(x_0)$ 和定积分 $\int_a^b f(x)\,dx$（尤其是原函数写不出的积分，如 $\int e^{-x^2}\,dx$）？
- **核心矛盾**：微分会放大舍入误差（步长不能无限小）；积分若只靠等距节点（Newton–Cotes），需要大量求值点且怕端点奇异性。
- **本章路线**：差商数值微分 + Richardson 外推（用多步长消掉低阶误差） → 梯形/辛普森与复化公式（分段拼装控误差） → Romberg 积分（复化梯形配外推） → 高斯求积（连**节点位置**都放开优化，用 $n+1$ 个点达到 $2n+1$ 次代数精度，并借切比雪夫权处理端点奇异）。

---

## 1 数值微分与 Richardson 外推

| 公式 | 表达式 | 截断误差 |
| :--- | :--- | :---: |
| 前向/后向两点公式 | $f'(x_0) \approx \dfrac{f(x_0+h) - f(x_0)}{h}$ | $O(h)$ |
| **三点端点公式** | $\dfrac{1}{2h}\big[-3f(x_0) + 4f(x_0+h) - f(x_0+2h)\big]$ | $O(h^2)$ |
| **三点中点公式** | $\dfrac{1}{2h}\big[f(x_0+h) - f(x_0-h)\big]$ | $O(h^2)$ |
| 二阶导三点中点 | $\dfrac{1}{h^2}\big[f(x_0-h) - 2f(x_0) + f(x_0+h)\big]$ | $O(h^2)$ |

* **舍入误差陷阱**：步长 $h$ 并非越小越好！总误差 $\sim \frac{\epsilon}{h} + c h^p$，过小会导致相近数相减舍入误差反噬。
* **Richardson 外推**：若 $M = N_1(h) + K_1 h^2 + K_2 h^4 + \dots$，则消去 $O(h^2)$ 项得：

$$
N_2(h) = N_1(h/2) + \frac{N_1(h/2) - N_1(h)}{3} = M + O(h^4)
$$

  一般消去 $O(h^{2(j-1)})$：$N_j(h) = N_{j-1}(h/2) + \dfrac{N_{j-1}(h/2) - N_{j-1}(h)}{4^{j-1} - 1}$。

---

## 2 Newton–Cotes 求积、复化求积与 Romberg 积分

### 2.1 闭型 Newton–Cotes 公式与代数精度 (Degree of Precision)

![梯形公式与辛普森公式几何对比](assets/08/trapezoid_simpson.svg)

*图 8.1　梯形公式（直线近似）与辛普森公式（抛物线近似）对比*

| 公式 | 表达形式 | 误差项 | 代数精度 |
| :--- | :--- | :---: | :---: |
| **梯形 (Trapezoidal)** | $\dfrac{h}{2}[f(x_0) + f(x_1)]$ | $-\dfrac{h^3}{12}f''(\xi)$ | **1** |
| **辛普森 (Simpson's 1/3)** | $\dfrac{h}{3}[f(x_0) + 4f(x_1) + f(x_2)]$ | $-\dfrac{h^5}{90}f^{(4)}(\xi)$ | **3** |
| **Simpson's 3/8** | $\dfrac{3h}{8}[f(x_0)+3f(x_1)+3f(x_2)+f(x_3)]$ | $-\dfrac{3h^5}{80}f^{(4)}(\xi)$ | **3** |

* **复化求积**（$n$ 等分，$h = \frac{b-a}{n}$）：
  - 复化梯形：误差 $-\dfrac{b-a}{12}h^2 f''(\mu) = O(h^2)$；
  - 复化辛普森（$n$ 为偶数）：误差 $-\dfrac{b-a}{180}h^4 f^{(4)}(\mu) = O(h^4)$。

### 2.2 Romberg 积分（复化梯形 + Richardson 外推）

令 $h_k = (b-a)/2^{k-1}$，先算第一列复化梯形 $R_{k,1}$，再按三角递推表逐列升阶：

![Romberg 外推三角关系图](assets/08/richardson_romberg.svg)

*图 8.2　Romberg 积分三角外推关系（每向右一列误差阶提高 $O(h^2)$）*

$$
R_{k,j} = R_{k,j-1} + \frac{R_{k,j-1} - R_{k-1,j-1}}{4^{j-1} - 1}
$$

---

## 3 高斯求积 (Gaussian Quadrature) — 期末压轴常客！

选取 $n+1$ 个不等距节点 $x_0, \dots, x_n$ 与权重 $c_0, \dots, c_n$：

$$
\int_a^b w(x) f(x)\,dx \approx \sum_{i=0}^{n} c_i f(x_i)
$$

* **核心定理（课件 `NA12_Ch4_B.ppt` S2）**：节点 $x_0, \dots, x_n$ 达到最高代数精度 **$2n + 1$** 的充要条件是——它们恰好是 $[a,b]$ 上关于权函数 $w(x)$ 的 **$n+1$ 次正交多项式 $\phi_{n+1}(x)$ 的零点**！

<details markdown="1">
<summary>构造任意权函数高斯求积公式三步法（`NA12_Ch4_B.ppt` S3–S4）</summary>

1. 用正交化构造 $[a,b]$ 上权 $w(x)$ 的 $n+1$ 次正交多项式 $\phi_{n+1}(x)$（使其与所有次数 $\le n$ 的多项式正交）。
2. 求 $\phi_{n+1}(x) = 0$ 的 $n+1$ 个实根，即为**高斯节点** $x_0, \dots, x_n$。
3. 要求公式对 $f(x) = 1, x, \dots, x^n$ 精确成立（解线性方程组），或用拉格朗日基积分 $c_i = \int_a^b w(x) L_{n,i}(x)\,dx$ 求得权重。

</details>

* **两大经典族（课件 `NA12_Ch4_B.ppt` S5「最后一页陷阱」！）**：
  1. **Gauss–Legendre**（$[-1,1], \; w(x) \equiv 1$）：$n=1$（2 点）：$x_{0,1} = \pm \dfrac{1}{\sqrt{3}}, \; c_0=c_1=1$；一般区间 $[a,b]$ 通过 $x = \dfrac{b-a}{2}t + \dfrac{a+b}{2}$ 换元。
  2. **Gauss–Chebyshev**（$[-1,1], \; w(x) = \dfrac{1}{\sqrt{1-x^2}}$）：**专治端点 $\pm 1$ 存在奇异性的反常积分**（等距 Newton–Cotes 会失效！）：

$$
\int_{-1}^{1} \frac{f(x)}{\sqrt{1-x^2}}\,dx \approx \frac{\pi}{n+1} \sum_{k=0}^{n} f\!\left(\cos\frac{(2k+1)\pi}{2n+2}\right)
$$

## 4 课后作业题号（Burden & Faires 第 7 版 · 待补题解）

- `NA10_Ch4_B.ppt`：p.176–177 `#7, 13`；p.195 `#7, 9, 11, 13`
- `NA11_Ch4_B.ppt`：p.204 `#7(a)(b)`
- `NA12_Ch4_B.ppt`：p.226 `#1, 5`
