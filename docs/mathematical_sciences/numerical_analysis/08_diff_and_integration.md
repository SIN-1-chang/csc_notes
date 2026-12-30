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

## 4 课后作业与典型例题精解（Burden & Faires 第 7 版）

> 对应课件作业：`p.176–177 #7, 13`；`p.195 #7, 9, 11, 13`；`p.204 #7(a)(b)`；`p.226 #1, 5`。

<details markdown="1">
<summary>§4.1 #7 & #13（作业）　三点 vs. 五点求导误差界与二阶导公式推导</summary>

- **#7（比较三点中点与五点中点误差界）**：三点中点误差界为 $\dfrac{h^2}{6}\max\lvert f'''(\xi)\rvert$，五点中点为 $\dfrac{h^4}{30}\max\lvert f^{(5)}(\xi)\rvert$。将已知高阶导数上界与步长 $h$ 代入对比即可判定更优公式（*一般规律*：只有当 $f^{(5)}$ 增长极快以致压倒 $h^2/5$ 时，五点公式才可能不如三点公式）。
- **#13（二阶导三点中点公式推导与误差）**：将 $f(x_0 \pm h)$ 泰勒展开至 4 阶并相加，奇数阶自动抵消：

$$
f(x_0+h) + f(x_0-h) = 2f(x_0) + h^2 f''(x_0) + \frac{h^4}{12}f^{(4)}(\xi)
$$

  移项即得 $f''(x_0) = \dfrac{f(x_0-h) - 2f(x_0) + f(x_0+h)}{h^2} - \dfrac{h^2}{12}f^{(4)}(\xi)$（截断误差 **$O(h^2)$**）。

</details>

<details markdown="1">
<summary>§4.3 #7, #9, #11 & #13（作业）　求积公式代数精度与待定系数母题</summary>

- **#7**：$[0,2]$ 上梯形公式给出 $\frac{2}{2}[f(0)+f(2)] = 4 \implies f(0)+f(2)=4$；辛普森公式给出 $\frac{1}{3}[f(0)+4f(1)+f(2)] = 2 \implies 4 + 4f(1)=6 \implies \mathbf{f(1) = 0.5}$。
- **#9**：验证 $\int_{-1}^1 f(x)dx \approx f(-\frac{\sqrt{3}}{3}) + f(\frac{\sqrt{3}}{3})$ 的代数精度：代入 $f = 1, x, x^2, x^3$ 全部精确成立（如 $x^2$: 精确 $\frac{2}{3}$，近似 $\frac{1}{3}+\frac{1}{3}=\frac{2}{3}$）；代入 $x^4$: 精确 $\frac{2}{5}$，近似 $\frac{1}{9}+\frac{1}{9}=\frac{2}{9} \neq \frac{2}{5}$。故代数精度为 **3**（正是 2 点 Gauss–Legendre 公式！）。
- **#11**：$\int_{-1}^1 f(x)dx = c_0 f(-1) + c_1 f(0) + c_2 f(1)$ 对 $1, x, x^2$ 精确：

$$
c_0+c_1+c_2=2,\quad -c_0+c_2=0,\quad c_0+c_2=\frac{2}{3} \implies \mathbf{c_0=\frac{1}{3},\; c_1=\frac{4}{3},\; c_2=\frac{1}{3}}
$$

- **#13（Radau 型 2 点求积，固定左端点 $x_0 = 0$）**：令 $\int_0^1 f(x)dx = c_0 f(0) + c_1 f(x_1)$ 对 $1, x, x^2$ 精确：

$$
c_0 + c_1 = 1,\quad c_1 x_1 = \frac{1}{2},\quad c_1 x_1^2 = \frac{1}{3} \implies \mathbf{x_1 = \frac{2}{3},\; c_1 = \frac{3}{4},\; c_0 = \frac{1}{4}}
$$

  （代数精度为 **2**。）

</details>

<details markdown="1">
<summary>§4.4 #7(a)(b)（作业）　保证复化梯形/辛普森误差 $\le 10^{-4}$ 的最小等分数 $n$</summary>

**题目**：估算用 (a) 复化梯形、(b) 复化辛普森计算 $\int_0^2 e^{2x}\sin(3x)\,dx$ 误差不超过 $10^{-4}$ 所需的最小 $n$ 与步长 $h$。

**解答**（利用复数求导 $(2+3i)^2 = -5+12i$、$(2+3i)^4 = -119-120i$）：
- **(a) 复化梯形**：$[0,2]$ 上 $M_2 = \max\lvert f''(x)\rvert \approx 705.36$（解析上界 $13e^4 \approx 709.78$）。由 $\dfrac{2}{12}\left(\dfrac{2}{n}\right)^2 M_2 \le 10^{-4}$ 得 **$n \ge 2169$**（$h \approx 0.00092$）。
- **(b) 复化辛普森**：$[0,2]$ 上 $M_4 = \max\lvert f^{(4)}(x)\rvert \approx 4475.41$（若粗用解析上界 $169e^4 \approx 9227$ 则更保守，取 $n$ 为偶数约 64）。按 $M_4 \approx 4475.41$ 解 $\dfrac{2}{180}\left(\dfrac{2}{n}\right)^4 M_4 \le 10^{-4}$ 得 **$n \ge 54$**（偶数，$h \approx 0.0370$）——**高阶方法计算量碾压低阶！**

</details>

<details markdown="1">
<summary>§4.7 #1(a)(b) & #5（作业）　2 点 Gauss–Legendre 换元与带导数 Hermite 求积</summary>

- **#1 示例（$n=2$ Gauss–Legendre 节点 $t_{1,2} = \pm\frac{1}{\sqrt{3}}$，权重 $c_1=c_2=1$）**：
  - **(a)** $\int_1^{1.5} x^2\ln x\,dx$：换元 $x = 0.25t + 1.25$，得 **$\text{GL}_2 \approx 0.192269$**（精确值 **$0.192259$**，误差仅 $9.3\times 10^{-6}$！）；
  - **(b)** $\int_0^1 x^2 e^{-x}\,dx$：换元 $x = 0.5t + 0.5$，得 **$\text{GL}_2 \approx 0.159410$**（精确值 **$0.160603$**，误差 $1.2\times 10^{-3}$）。
- **#5（求 $a,b,c,d$ 使 $\int_{-1}^1 f(x)dx = af(-1)+bf(1)+cf'(-1)+df'(1)$ 代数精度为 3）**：
  代入 $1, x, x^2, x^3$：

$$
a+b=2,\quad -a+b+c+d=0,\quad a+b-2c+2d=\frac{2}{3},\quad -a+b+3c+3d=0
$$

  由 (4)−(2) 得 $c+d=0$；代回 (2) 得 $a=b=1$；再代 (3) 得 $2+4d=\frac{2}{3} \implies \mathbf{d = -\frac{1}{3},\; c = \frac{1}{3}}$。

</details>
