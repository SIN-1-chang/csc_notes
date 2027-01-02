# Chapter 19: Grating and Spectra（光栅与光谱）

!!! abstract
    General Physics II | 第十九章课堂与讲义整合笔记
    
    参考：
    
    - 课堂课件 `lecture19(1).pdf`: *Grating and Spectra*（Xin Lu / Gentaro Watanabe）
    - 配套讲义 `optics_part.pdf`, Chapter 5: *Grating and Spectra*（Lih-King Lim） & Halliday, Resnick & Krane, Chapter 43: *Gratings and Spectra*
    - 对应作业：`homework09_25.pdf`（P9-5：双缝衍射+干涉读图与缺级；P9-6：三缝光栅光强公式推导）

## 0 本章在解决什么问题？（衔接与直觉地图）

双缝能产生明暗条纹，但条纹宽宽胖胖、光强很弱，没法用来精准区分波长差只有 $0.6\text{ nm}$ 的两根光谱线。本章把 $2$ 条缝一口气推广到 **$N$ 条等间距狭缝（衍射光栅）**，再推广到三维原子阵列（**X 射线晶体衍射**）。

* **核心思想**：**「有限缝宽的双缝/多缝 = 单缝衍射包络 × 多缝干涉因子」**。单缝决定整体亮度轮廓（以及缺级），多缝决定主极大的位置与尖锐程度。
* **为什么光谱仪都用光栅？** $N$ 越大，主极大不仅亮（$\propto N^2$），而且极其细锐（半宽 $\propto 1/N$），色分辨本领达到 $R = mN$。
* **学习路线**：有限缝宽双缝与缺级（及卷积视角）→ 多缝光栅主极大与分辨本领 → 布拉格定律与 X 射线晶体衍射。

---

## 1 有限缝宽的双缝衍射与干涉 (Double-Slit Diffraction & Convolution)

### 1.1 光强公式与包络调制效应

![有限缝宽双缝衍射包络与缺级](assets/19/double_slit_envelope.svg)

*图 19.1　有限缝宽双缝衍射光强曲线及缺级（示例 d = 3a）*


在杨氏双缝干涉（第 17 章）中，我们理想化地假设缝宽 $a \ll \lambda$，此时单缝衍射的中央主极大铺满整个屏幕，各干涉亮纹亮度几乎相等。但在可见光实验中，缝宽往往不能忽略，**每条缝自身的单缝衍射会对双缝干涉条纹施加一个强度包络（Envelope）**。

* **物理效果**：干涉条纹的**位置不变**，仅相对亮度被单缝衍射因子压低；若某个干涉亮纹恰好落在单缝衍射的暗纹处，该级亮纹就会消失，即**缺级（Missing Order）**。
* **完整光强分布**：

$$
I(\theta) = I_{\max}\left(\frac{\sin\alpha}{\alpha}\right)^2 \cos^2\beta
$$

  其中两个无量纲相位参数定义为：

$$
\beta \equiv \frac{\delta_2}{2} = \frac{\pi d}{\lambda}\sin\theta, \qquad \alpha \equiv \frac{\pi a}{\lambda}\sin\theta
$$

  * **$\delta_2 = \dfrac{2\pi d}{\lambda}\sin\theta$**：两缝中心对应光线间的相位差。第一个干涉暗纹位于 $\delta_2 = \pi$（即 $\beta = \pi/2, \ d\sin\theta = \lambda/2$）。
  * **$\alpha = \dfrac{\pi a}{\lambda}\sin\theta$**：单缝边缘到中心光线的相位差（全缝宽相位差的一半）。第一个衍射包络暗纹位于 $\alpha = \pi$（即 $a\sin\theta = \lambda$）。
  * **缺级条件**：干涉主极大（$d\sin\theta = m\lambda$）与单缝衍射极小（$a\sin\theta = p\lambda, \ p = \pm 1, \pm 2, \dots$）重合时发生缺级，即：

$$
m = p\frac{d}{a} \qquad (p = \pm 1, \pm 2, \dots)
$$

  * **数条纹定 $d/a$**：由于 $d$ 和 $a$ 在角度空间（或 $k_x = k\sin\theta$）内呈倒易关系——**缝距或缝宽越大，对应的条纹角间隔越小**——在中央衍射包络（$-\pi < \alpha < \pi$）内可数出的干涉亮纹总数满足 $N_{\text{central}} = 2m_{\max} + 1$（$m_{\max}$ 为严格小于 $d/a$ 的最大整数；若 $d/a$ 为整数，则 $d/a = (N_{\text{central}} + 1)/2$）。

### 1.2 极限退化与干涉/衍射辨析

| 极限 / 情况 | 数学近似 | 退化后的光强表达式 | 物理图像 |
| :--- | :--- | :--- | :--- |
| **极窄双缝**（$a \to 0$） | $\alpha \to 0 \implies \dfrac{\sin\alpha}{\alpha} \to 1$ | $I(\theta) = I_{\max}\cos^2\beta$ | 纯杨氏双缝干涉，等亮条纹 |
| **两缝合并**（$d \to 0$） | $\beta \to 0 \implies \cos^2\beta \to 1$ | $I(\theta) = I_{\max}\left(\dfrac{\sin\alpha}{\alpha}\right)^2$ | 合并为宽度为 $a$ 的单缝衍射 |
| **一般双缝**（$d > a > 0$） | 两因子同时起作用 | $I(\theta) = I_{\max}\left(\dfrac{\sin\alpha}{\alpha}\right)^2 \cos^2\beta$ | 高频干涉条纹受低频衍射包络调制 |

* **干涉 vs. 衍射**：少量分立相干波源的叠加通常称为**干涉**，同一波阵面内连续无穷多子波的叠加通常称为**衍射**；本质上都是波动的线性叠加，实际问题中往往同时存在。
* **自然光照射双缝会怎样？（回应课件 p. 13 提问）**：普通自然光在空间和时间上均非相干（由大量原子随机发射、相位在 $\sim 10^{-8}\text{ s}$ 量级内突变，且包含连续多种波长）。若不加前置窄缝 $S_0$（空间滤波）与滤光片（时间滤波），各点相位差迅速随机变化，屏幕上的干涉项平均为零，只剩均匀光斑；若仅加单缝 $S_0$ 而保留白光，则中央 $m = 0$ 处因各波长光程差均为零而呈**白色**，两侧出现蓝紫在内、红在外展开的彩色条纹，高级次迅速彼此重叠模糊。

### 1.3 傅里叶变换与卷积定理推导 (Convolution Theorem)

设 $k_x \equiv k\sin\theta = \dfrac{2\pi}{\lambda}\sin\theta$（下式中为简洁暂简记为 $k$），远场夫琅禾费衍射振幅正比于孔径透射函数的傅里叶变换。

<details markdown="1">
<summary>展开推导：有限缝宽双缝 = 单缝方波 $*$ 双 $\delta$ 脉冲</summary>

1. **单缝方波孔径及其傅里叶变换**：

$$
E_{\text{sq}}(x) = \begin{cases} E_0, & \lvert x \rvert \le a/2, \\ 0, & \text{其他}. \end{cases}
$$

$$
\mathcal{F}[E_{\text{sq}}](k_x) = \int_{-a/2}^{a/2} E_0 e^{ik_x x}\,dx = \frac{E_0}{ik_x}\left[e^{ik_x x}\right]_{-a/2}^{a/2} = E_0 a\frac{\sin(k_x a/2)}{k_x a/2} = E_0 a\frac{\sin\alpha}{\alpha}
$$

2. **极窄双缝脉冲函数及其傅里叶变换**：

$$
h(x) = \delta\!\left(x + \frac{d}{2}\right) + \delta\!\left(x - \frac{d}{2}\right)
$$

   利用狄拉克 $\delta$ 函数的筛选性质 $\int_{-\infty}^{\infty} f(x)\delta(x - x_0)\,dx = f(x_0)$：

$$
\mathcal{F}[h](k_x) = \int_{-\infty}^{\infty} h(x)e^{ik_x x}\,dx = e^{-ik_x d/2} + e^{ik_x d/2} = 2\cos\!\left(\frac{k_x d}{2}\right) = 2\cos\beta
$$

3. **有限缝宽双缝的直接积分**：
   设双缝中心位于 $x = \pm d/2$、每缝宽 $a$（$d \ge a$），则孔径函数为：

$$
E_{\text{ds}}(x) = \begin{cases} E_0, & \dfrac{d-a}{2} \le \lvert x \rvert \le \dfrac{d+a}{2}, \\ 0, & \text{其他}. \end{cases}
$$

   作平移换元 $x' = x \pm d/2$：

$$
\begin{aligned}
\mathcal{F}[E_{\text{ds}}](k_x) &= \int_{-(d+a)/2}^{-(d-a)/2} E_0 e^{ik_x x}\,dx + \int_{(d-a)/2}^{(d+a)/2} E_0 e^{ik_x x}\,dx \\
&= \underbrace{\left(e^{-ik_x d/2} + e^{ik_x d/2}\right)}_{\text{双缝干涉因子 } \mathcal{F}[h]} \underbrace{\int_{-a/2}^{a/2} E_0 e^{ik_x x'}\,dx'}_{\text{单缝衍射因子 } \mathcal{F}[E_{\text{sq}}]} = 2E_0 a\cos\beta\cdot\frac{\sin\alpha}{\alpha}
\end{aligned}
$$

4. **卷积定理视角（Convolution Theorem）**：
   两个函数 $g_1, g_2$ 的卷积定义为 $(g_1 * g_2)(x) = \int_{-\infty}^{\infty} g_1(x - y)g_2(y)\,dy$。卷积定理指出：**两函数卷积的傅里叶变换，等于各自傅里叶变换的乘积**：

$$
\mathcal{F}[g_1 * g_2](k_x) = \mathcal{F}[g_1](k_x)\cdot\mathcal{F}[g_2](k_x)
$$

   验证双缝孔径恰为 $E_{\text{sq}}$ 与 $h$ 的卷积：

$$
(E_{\text{sq}} * h)(x) = \int_{-\infty}^{\infty} E_{\text{sq}}(x - y)\left[\delta\!\left(y + \frac{d}{2}\right) + \delta\!\left(y - \frac{d}{2}\right)\right]dy = E_{\text{sq}}\!\left(x + \frac{d}{2}\right) + E_{\text{sq}}\!\left(x - \frac{d}{2}\right) = E_{\text{ds}}(x)
$$

   故 $\mathcal{F}[E_{\text{ds}}](k_x) = \mathcal{F}[E_{\text{sq}}](k_x)\,\mathcal{F}[h](k_x)$；模方后即得 $I(\theta) = I_{\max}\left(\dfrac{\sin\alpha}{\alpha}\right)^2\cos^2\beta$。

   *(注：课件 p. 11 等式左端误印为 $\mathcal{F}[E_{\text{sq}}(x)]$，正确写法为 $\mathcal{F}[E_{\text{ds}}(x)]$；讲义 Fig. 5.4 中用 $b$ 表示单缝宽、$a$ 表示缝距，阅读图示时留意符号对应。)*

</details>

---

## 2 衍射光栅与光谱分辨 (Diffraction Gratings & Linewidth)

### 2.1 多缝干涉光强与主极大条件

![多缝光栅随 N 增加的锐化效应](assets/19/grating_n_comparison.svg)

*图 19.2　多缝光栅（N = 2, 3, 5）归一化光强分布对比*


双缝干涉（$N = 2$）的亮纹很宽，不同波长的条纹容易严重重叠。**衍射光栅（Diffraction Grating）**在很小宽度内刻划极大数量 $N$ 的等距平行狭缝/刻槽（rulings，常达每毫米数千条），使亮峰极度锐利成为**谱线（Lines）**。光盘（CD）表面紧密排列的轨道也构成反射式衍射光栅，从而呈现出彩虹色散。

设相邻两缝间距为 $d$（光栅常数），相邻两缝光线的相位差为：

$$
\delta_N = \frac{2\pi}{\lambda}d\sin\theta
$$

忽略单缝包络（$a \ll \lambda$）时，复用第 18 章的 $N$ 项复等比级数求和结果，可得 $N$ 缝干涉光强分布（讲义 Eq. 5.1）：

$$
I(\theta) = I_1 \frac{\sin^2(N\delta_N / 2)}{\sin^2(\delta_N / 2)}
$$

*(其中 $I_1 \propto E_0^2$ 为单缝光强；若考虑有限缝宽 $a$，整体再乘以单缝衍射包络 $\left(\dfrac{\sin\alpha}{\alpha}\right)^2$。)*

* **主极大（Principal Maxima / 光栅方程）**：当分母为零，即 $\delta_N / 2 = m\pi$ 时，各缝子波完全同相相加，由洛必达法则得峰值强度正比于 **$N^2$**（$I_{\text{peak}} = N^2 I_1$）：

$$
\delta_N = \frac{2\pi}{\lambda}d\sin\theta = 2\pi m \iff d\sin\theta = m\lambda \qquad (m = 0, \pm 1, \pm 2, \dots)
$$

  *(符号提醒：课件 p. 15 彩色光谱图中曾用 $N = 0, \pm 1, \pm 2$ 标注级次，正式公式统一使用 $m$ 表示级次、$N$ 表示狭缝总数。)*

* **极小值（暗纹）与次极大个数**：当 $N\delta_N / 2 = p\pi$ 且 $p$ 不是 $N$ 的整数倍时，$I(\theta) = 0$。因此在任意相邻两个主极大之间，存在 **$N - 1$ 个极小（暗纹）**和 **$N - 2$ 个微弱次极大**。
  * $N = 2$：主峰相对值 $4$，间夹 $1$ 暗纹、$0$ 次极大；
  * $N = 3$：主峰相对值 $9$，间夹 $2$ 暗纹、$1$ 次极大（相对值 $1$，详见 **P9-6**）；
  * $N = 4$：主峰相对值 $16$，间夹 $3$ 暗纹、$2$ 次极大；
  * $N = 5$：主峰相对值 $25$，间夹 $4$ 暗纹、$3$ 次极大（正中次极大相对值为 $1$）；
  * $N = 6$：主峰相对值 $36$，间夹 $5$ 暗纹、$4$ 次极大。

<details markdown="1">
<summary>展开解析：$N = 4$ 四缝干涉的复振幅与相量闭合图（课件 p. 17）</summary>

取四缝中心为相位参考点，复振幅为：

$$
\tilde{E}_\theta = E_0\left(e^{-3i\delta_4/2} + e^{-i\delta_4/2} + e^{i\delta_4/2} + e^{3i\delta_4/2}\right) = 2E_0\left(\cos\frac{3\delta_4}{2} + \cos\frac{\delta_4}{2}\right) = 4E_0\cos\!\left(\frac{\delta_4}{2}\right)\cos\delta_4
$$

| 相位差 $\delta_4$ | $\delta_4 / 2$ | 相量矢量几何形状 | 振幅比 $E(\theta)/E_0$ | 相对光强 $I(\theta)/I_1$ |
| :---: | :---: | :--- | :---: | :---: |
| $0$ | $0$ | 四矢量同向排成直线 | $+4$ | **$16$**（$m=0$ 主极大） |
| $\pi/2$ ($90^\circ$) | $\pi/4$ ($45^\circ$) | 顺/逆时针首尾闭合成**正方形** | $0$ | **$0$**（第 1 极小） |
| $\approx 131.8^\circ$ | $\approx 65.9^\circ$ | 绕行角满足 $\cos(\delta_4/2) = 1/\sqrt{6}$ | $-\dfrac{4\sqrt{6}}{9} \approx -1.09$ | $\dfrac{32}{27} \approx 1.19$（第 1 次极大） |
| $\pi$ ($180^\circ$) | $\pi/2$ ($90^\circ$) | 两对反向矢量上下抵消 | $0$ | **$0$**（第 2 极小） |
| $\approx 228.2^\circ$ | $\approx 114.1^\circ$ | 对称于 $\delta_4 = \pi$（$\cos(\delta_4/2) = -1/\sqrt{6}$） | $+\dfrac{4\sqrt{6}}{9} \approx +1.09$ | $\dfrac{32}{27} \approx 1.19$（第 2 次极大） |
| $3\pi/2$ ($270^\circ$) | $3\pi/4$ ($135^\circ$) | 闭合成反向**正方形** | $0$ | **$0$**（第 3 极小） |
| $2\pi$ ($360^\circ$) | $\pi$ ($180^\circ$) | 四矢量再次同向（反向）直线 | $-4$ | **$16$**（$m=1$ 主极大） |

*(校对注：课件 p. 17 示意图中把第 1 次极大画在 $\delta_4/2 = 60^\circ$ 附近，对应 $E/E_0 = -1$，严格极值由 $\frac{d}{du}[4u(2u^2 - 1)] = 0$ 给出，即 $u = \cos(\delta_4/2) = \pm 1/\sqrt{6}$；图中标注 (f) 的 $144^\circ$ 并非 $N=4$ 的零点。)*

</details>

!!! warning "考场防错：光栅方程中的 $N$ 与双缝缺级 $m, a, d$ 关系（25–26 / 23–24 期末真题考点！）"

    1. **主极大位置不含狭缝数 $N$**：主极大条件永远是 **$d\sin\theta = m\lambda$**（$m = 0, \pm 1, \pm 2, \dots$），只由光栅常数 $d$ 决定！
    2. **$N$ 出现在哪里？** 仅出现在**全部零点（极小值）条件** **$Nd\sin\theta = m'\lambda$**（$m' \in \mathbb{Z}$，但 **$m' \neq 0, \pm N, \pm 2N, \dots$**；当 $m' = mN$ 时刚好退化回主极大 $d\sin\theta = m\lambda$）。每相邻两主极大间有 **$N-1$ 个极小值**与 **$N-2$ 个微弱次极大**，主极大峰高 $\propto N^2$，角半宽 $\propto 1/N$。
    3. **双缝衍射缺级（Missing Orders，$m, a, d$ 关系）**：干涉极大 $d\sin\theta = m\lambda$ 与单缝衍射极小 $a\sin\theta = m'\lambda$ 重合时该级干涉亮纹消失，条件为：

$$
\frac{d}{a} = \frac{m}{m'} \qquad (m' = \pm 1, \pm 2, \dots)
$$

*注意：23–24 期末有大题只要求快速写出 $m, a, d$ 的关系，直接联立两条件消去 $\sin\theta/\lambda$ 即可，不必做冗长积分推导。*

### 2.2 谱线半宽与光谱仪分辨特征

中央谱线（$m = 0$）的**角半宽 $\Delta\theta_{\text{hw}}$**定义为从峰值（$\theta = 0$）到两侧第一个极小值（此时 $N$ 支相量首尾恰围成封闭正 $N$ 边形，总相位差 $N\delta_N = 2\pi$）的角距离：

$$
\delta_N = \frac{2\pi}{\lambda}d\sin\Delta\theta_{\text{hw}} = \frac{2\pi}{N} \implies \Delta\theta_{\text{hw}} \approx \sin\Delta\theta_{\text{hw}} = \frac{\lambda}{Nd}
$$

* **关键物理规律**：
  * **刻线总数 $N$ 越大**（光栅总宽度 $Nd$ 越宽），谱线半宽 $\Delta\theta_{\text{hw}}$ **越窄**，不同波长的谱线越不容易重叠；
  * **衍射级次 $m$ 越高**，由光栅方程 $d\sin\theta = m\lambda$ 可知，相同波长差 $\Delta\lambda$ 对应的**角度张开越大**（角分散更强）；同时对第 $m$ 级谱线，半宽修正为 $\Delta\theta_{\text{hw}, m} \approx \dfrac{\lambda}{Nd\cos\theta_m}$。
  * **典型应用**：氢灯在可见光波段有四条分立特征谱线（410 nm、434 nm、486 nm、656 nm，第 25 章用玻尔模型解释），利用光栅可清晰分离并识别。

---

!!! tip "直观理解：为什么缝数 $N$ 越多，主极大越尖锐、次极大越暗？"

    用相量（首尾相连的小箭头）理解最直观：

    * 在**主极大**处（$d\sin\theta = m\lambda$），相邻两缝相位差是 $2m\pi$，所有 $N$ 支小箭头排成一条直线，合振幅 $= N E_1$，峰值光强 $\propto \mathbf{N^2}$！
    * 只要角度**稍微偏离一点点**，每支小箭头就相对前一支转过一个小角度 $\delta$。$N$ 很大时，很快只需要极小的偏角 $\delta = 2\pi/N$，这 $N$ 支箭头就首尾闭合围成正 $N$ 边形，**合振幅瞬间跌为零**！因此主极大宽度被压缩到 $\propto 1/N$。
    * 而在主极大之间的 $N-2$ 个**次极大**处，箭头基本卷成圆环，合振幅只有 $E_1$ 量级，与主极大 $N E_1$ 相比，**相对光强只有 $1/N^2$**（当 $N = 1000$ 时次极大亮度仅为主极大的百万分之一！）。

**光栅的色分辨本领（Chromatic Resolving Power）**：

将瑞利判据用于第 $m$ 级光栅谱线：两个相近波长 $\lambda$ 与 $\lambda + \Delta\lambda$ 恰能分辨时，其第 $m$ 级主极大的角间距 $\Delta\theta_{\text{sep}}$ 等于该级谱线的角半宽 $\Delta\theta_{\text{hw}, m}$。由光栅方程 $d\sin\theta = m\lambda$ 微分得角分散 $\dfrac{d\theta}{d\lambda} = \dfrac{m}{d\cos\theta_m}$，于是：

$$
\Delta\theta_{\text{sep}} = \frac{m\Delta\lambda}{d\cos\theta_m} \ge \frac{\lambda}{Nd\cos\theta_m} \implies R \equiv \frac{\lambda}{\Delta\lambda_{\min}} = mN
$$

*(注意：决定光栅能否分开两条相近谱线的关键是**总刻线数 $N$ 与级次 $m$ 的乘积**，而不是单个光栅常数 $d$！但 $d$ 决定了给定波长最高能看到第几级 $m_{\max} \le d/\lambda$。)*

<details markdown="1">
<summary>手算示例：分辨钠黄双线（589.0 nm / 589.6 nm）所需最少刻线数</summary>

**题目**：钠原子发光在黄光波段有一对非常著名的精细结构双线（D 双线，第 26 章附录将解释其自旋-轨道耦合起源）：$\lambda_1 = 589.0\text{ nm}$ 与 $\lambda_2 = 589.6\text{ nm}$。若在光栅光谱仪的第 $m = 2$ 级光谱中分辨这两条谱线，该光栅被照亮区域至少需要包含多少条有效刻线 $N_{\min}$？

**分步演算**：

1. **求目标色分辨本领 $R$**：
   平均波长 $\lambda = \frac{589.0 + 589.6}{2} = 589.3\text{ nm}$，波长差 $\Delta\lambda = 589.6 - 589.0 = 0.6\text{ nm}$：

$$
R = \frac{\lambda}{\Delta\lambda} = \frac{589.3}{0.6} \approx 982.2
$$

2. **由 $R = mN$ 反解最少刻线数**：

$$
N \ge \frac{R}{m} = \frac{982.2}{2} \approx 491.1
$$

   刻线数必须取正整数并**向上取整**，故至少需要：

$$
N_{\min} = 492\text{ 条}
$$

**易错提醒**：即使光栅本身每毫米刻有 600 条线，但如果你的入射光束太细，只照亮了 $0.5\text{ mm}$ 宽（只覆盖 300 条刻线），实际参与干涉的 $N = 300 < 492$，仍然分不开钠黄双线！

</details>

## 3 原子光栅与 X 射线晶体衍射 (X-Ray Diffraction & Bragg's Law)

### 3.1 为何必须使用 X 射线？

晶体（如食盐 NaCl，晶格常数 $a_0$）内部原子呈规则三维阵列排列，等效于间距 **$d \sim 10^{-10}\text{ m} = 1\text{ Å}$** 的天然三维“原子光栅”。

若尝试用可见光（$\lambda \simeq 5.5\times 10^{-7}\text{ m}$）探测第一级衍射极大（$m = 1$），代入布拉格条件得：

$$
\sin\theta = \frac{m\lambda}{2d} \simeq \frac{5.5\times 10^{-7}}{2\times 10^{-10}} = 2750 \gg 1
$$

该方程无实数解，完全观察不到一级衍射峰。因此必须采用波长与晶面间距可比的电磁波（$\lambda \approx d \sim 1\text{ Å}$），即 **X 射线**。

* **X 射线的发现与产生**：
  * **1895 年**，伦琴（Wilhelm Röntgen）发现 X 射线（拍摄了著名的妻子手骨与戒指照片），开创医学影像技术；
  * **产生原理**：加热灯丝 $F$ 逸出的电子经高压 $V$ 加速后轰击金属靶 $T$，从窗口 $W$ 射出波长约 $10^{-10}\text{ m}$ 的 X 射线；
  * **1912 年**，劳厄（Max von Laue）首次提出晶体可作为 X 射线的天然三维衍射光栅。

### 3.2 布拉格定律 (Bragg's Law) 与衍射实验

![X 射线布拉格衍射光程差](assets/19/bragg_diffraction.svg)

*图 19.3　晶体原子层对 X 射线的布拉格反射与光程差 2d sinθ*


!!! warning "角度定义易错点！"
    在光学折射/反射定律与普通光栅方程中，角度均相对于**法线**度量；而在晶体 X 射线衍射（布拉格定律）中，掠射角 $\theta$ 是相对于**平行原子晶面（Reflecting plane）**度量的。

当平行 X 射线以掠射角 $\theta$ 射向间距为 $d$ 的一族平行晶面时，相邻两层晶面的“反射”光线之间的几何光程差为 $2d\sin\theta$（入射与反射各多走 $d\sin\theta$）。由于大量（$N$ 层）平行晶面相干叠加，满足同相条件的方向会出现极强的 $\sim N^2$ 增强衍射峰，即**布拉格定律（Bragg's Law）**：

$$
2d\sin\theta = m\lambda, \qquad m = 1, 2, 3, \dots
$$

* **多晶面族**：同一晶体固定不动时，内部可以划分出许多不同取向与间距 $d$ 的平行晶面族——如 `(100)`、`(110)`、`(111)`、`(200)`、`(210)` 等，各自产生独立衍射峰。X 射线衍射仪（XRD）谱图横坐标通常采用入射束与衍射束的总夹角 **$2\theta$**（Two-Theta）。
* **单晶 vs. 粉末衍射**：
  * **单晶（Single Crystal）**：固定取向，在探测屏上形成分立、锐利的**衍射斑点**；
  * **粉末（Powder）**：包含成千上万个随机取向的微晶粒，所有方向平均后形成**同心圆环**；通过最小二乘曲线拟合将实测衍射谱与理论计算模型比对，即可反推出晶格结构。

### 3.3 DNA 双螺旋结构的发现 (Franklin, Watson & Crick)

* **历史贡献**：罗莎琳德·富兰克林（Rosalind Franklin）与其学生高斯林（R. G. Gosling）拍摄了湿润 DNA 纤维的 X 射线衍射图（经典的 X 形“十字”图样）；结合查伽夫（Erwin Chargaff）发现的碱基等量关系（$\text{A}\approx\text{T}, \ \text{G}\approx\text{C}$），启发沃森（Watson）与克里克（Crick）提出了双螺旋结构模型。
* **倒易空间读图与卷积联系**（参考 David T. Crouse, *J. Chem. Educ.* **84**, 803 (2007)）：
  * **螺距 $p$**（旋转一周的轴向周期）$\longleftrightarrow$ 层线（layer lines）垂直间距 $\dfrac{2\pi}{p}$；
  * **碱基对间距 $b$** $\longleftrightarrow$ 顶部/底部强斑点距中心的倒易距离 $\dfrac{2\pi}{b}$；
  * **螺旋倾角 $\theta$** $\longleftrightarrow$ X 形衍射臂相对于竖直轴的张角 $\theta$；
  * **卷积结构**：实空间中 `磷酸骨架双螺旋 = 连续双螺旋 × 等距平行晶面阵列`；傅里叶倒易空间中对应为两者变换的**卷积**。

---

## 4 课后作业重点精解 (Homework 09: P9-5 & P9-6)

<details markdown="1">
<summary>P9-5: 双缝衍射-干涉光强图谱读取缝宽 $a$、缝距 $d$ 与核验 $m=1,2$ 光强</summary>

**题目（原题直译，据 `homework09_25.pdf` p. 6 原图读取）**：波长 $\lambda = 440\text{ nm}$ 的单色光通过双缝，得到如图所示的 $I$–$\theta$ 衍射-干涉图样：中央主极大峰值 $I_m = 7.0\text{ mW/cm}^2$，衍射包络线**首次降至零**位于 $\theta_{\text{env},1} = 5.0^\circ$；在 $0^\circ \sim 5.0^\circ$ 之间清晰可见 $m=0$（峰值 $7.0$）、$m=1$（约 $5.7$）、$m=2$（约 $2.9$）、$m=3$（约 $0.65$）四个亮峰，而第 $m=4$ 级亮纹正好被包络线零点吞没（**缺级**）。求：

- **(a)** 缝宽 $a$；
- **(b)** 缝距 $d$；
- **(c)** 理论核验 $m = 1$ 与 $m = 2$ 两级干涉亮纹的显示光强。

**解题思路**：双缝总光强 $I(\theta) = I_m\left(\dfrac{\sin\alpha}{\alpha}\right)^2\cos^2\beta$，其中 $\alpha = \frac{\pi a}{\lambda}\sin\theta$，$\beta = \frac{\pi d}{\lambda}\sin\theta$。**包络零点定缝宽 $a$，缺级整数比定缝距 $d$**！

**详细解答**：

**(a) 由衍射包络第一零点求缝宽 $a$**：
单缝第一极小条件为 $a\sin\theta_{\text{env},1} = \lambda$：

$$
a = \frac{\lambda}{\sin 5.0^\circ} = \frac{440 \times 10^{-9}\text{ m}}{0.087156} \approx \mathbf{5.05\text{ }\mu\text{m}}
$$

**(b) 由缺级关系求缝距 $d$**：
图中 $0^\circ < \theta < 5.0^\circ$ 内依次出现了 $m = 1, 2, 3$ 三个侧亮峰，而第 $m = 4$ 级干涉极大恰与 $\theta = 5.0^\circ$ 处的单缝衍射极小重合（缺级）。因此 $d/a = 4$：

$$
d = 4a = \frac{4\lambda}{\sin 5.0^\circ} \approx 4 \times 5.048\text{ }\mu\text{m} \approx \mathbf{20.2\text{ }\mu\text{m}}
$$

**(c) 理论核验各级干涉亮纹光强**：
在第 $m$ 级干涉极大处 $\cos^2\beta = 1$ 且 $\sin\theta_m = \dfrac{m\lambda}{d}$，故 $\alpha_m = \dfrac{\pi a}{\lambda}\cdot\dfrac{m\lambda}{d} = \dfrac{m\pi}{4}$：

| 级次 $m$ | 角度 $\theta_m$ | $\alpha_m = m\pi/4$ | 理论光强 $I_m\left(\frac{\sin\alpha_m}{\alpha_m}\right)^2$ | 原图目测读数 |
| :---: | :---: | :---: | :---: | :---: |
| $0$ | `0.00°` | $0$ | **`7.00 mW/cm²`** | `7.0` |
| **$1$** | `1.25°` | $\pi/4$ | **`5.67 mW/cm²`** | `≈ 5.7` ✓ |
| **$2$** | `2.50°` | $\pi/2$ | **`2.84 mW/cm²`** | `≈ 2.9` ✓ |
| **$3$** | `3.75°` | $3\pi/4$ | **`0.63 mW/cm²`** | `≈ 0.65` ✓ |
| $4$ | `5.00°` | $\pi$ | **`0.00`（缺级）** | `0` ✓ |

*(与原图绿色曲线峰值完全吻合！考试做此类读图题时，先数“**中央主极大右边到第一个包络零点之间有几个峰**”，若为 $k-1$ 个峰且零点处恰好缺级，则 $d/a = k$。)*

</details>

<details markdown="1">
<summary>P9-6: 三缝光栅（$N = 3$）光强公式推导与极值分析</summary>

**题目**：推导三个等距（间距 $d$）、等振幅（单缝振幅 $E_0$、光强 $I_1$）的极窄相干狭缝（$a \ll \lambda$）在远场屏幕上产生的光强分布公式 $I(\theta)$（记相邻缝相位差 $\delta = \dfrac{2\pi d}{\lambda}\sin\theta$，最大总光强为 $I_m$）。

---

#### 方法一：复振幅法（最简洁）

以**中间那条缝（第 2 缝）**作为零相位参考，三缝在远场观测点产生的复振幅为：

$$
\tilde{E}(\theta, t) = E_0 e^{-i\omega t}\left(e^{-i\delta} + 1 + e^{i\delta}\right)
$$

利用欧拉公式 $e^{i\delta} + e^{-i\delta} = 2\cos\delta$：

$$
\tilde{E}(\theta, t) = E_0 (1 + 2\cos\delta) e^{-i\omega t}
$$

光强正比于复振幅模的平方（单缝光强 $I_1 \propto E_0^2$）：

$$
I(\theta) = I_1 (1 + 2\cos\delta)^2 = I_1 \left(1 + 4\cos\delta + 4\cos^2\delta\right)
$$

当 $\delta = 2m\pi$（即 $\cos\delta = 1$）时取得全局主极大值 $I_m = 9I_1$，因此也可写作：

$$
I(\theta) = \frac{I_m}{9}(1 + 2\cos\delta)^2 = \frac{I_m}{9}\left(1 + 4\cos\delta + 4\cos^2\delta\right)
$$

*(注：若题目采用**半相位差** $\beta = \delta/2 = \dfrac{\pi d}{\lambda}\sin\theta$，利用 $\cos\delta = 2\cos^2\beta - 1$ 可等价化为 $I(\theta) = \dfrac{I_m}{9}(4\cos^2\beta - 1)^2 = \dfrac{I_m}{9}\left(\dfrac{\sin 3\beta}{\sin\beta}\right)^2$；若考虑有限缝宽 $a$，再整体乘上单缝衍射因子 $\left(\dfrac{\sin\alpha}{\alpha}\right)^2$。)*

#### 方法二：相量法（几何交叉验证）

三支等长（$E_0$）相量相邻夹角为 $\delta$。将第 1 支（角度 $-\delta$）与第 3 支（角度 $+\delta$）按对称性合并，其垂直分量相抵消，水平分量叠加为 $2E_0\cos\delta$；再与沿参考轴的第 2 支相量（$E_0$）相加，合振幅为：

$$
E_\theta = \lvert E_0 + 2E_0\cos\delta \rvert = E_0\lvert 1 + 2\cos\delta \rvert \implies I(\theta) = I_1(1 + 2\cos\delta)^2
$$

#### 极值特征核验（与课件 $N = 3$ 曲线完全吻合）

对 $I(\delta)$ 求导：$\dfrac{dI}{d\delta} = -4I_1(1 + 2\cos\delta)\sin\delta = 0$。在一个周期 $\delta \in [0, 2\pi)$ 内：

| 位置 $\delta$ | 对应条件 $d\sin\theta$ | $\cos\delta$ | $I(\theta)/I_1$ | 特征 |
| :---: | :---: | :---: | :---: | :--- |
| $0$ | $m\lambda$ | $+1$ | **$9$** ($I_m$) | **主极大**（三支相量同向对齐） |
| $2\pi/3$ ($120^\circ$) | $(m + \frac{1}{3})\lambda$ | $-1/2$ | **$0$** | **第 1 极小**（围成闭合等边三角形） |
| $\pi$ ($180^\circ$) | $(m + \frac{1}{2})\lambda$ | $-1$ | **$1$** ($I_m/9$) | **次极大**（两支相消，仅余 1 支） |
| $4\pi/3$ ($240^\circ$) | $(m + \frac{2}{3})\lambda$ | $-1/2$ | **$0$** | **第 2 极小**（围成反向等边三角形） |

</details>
