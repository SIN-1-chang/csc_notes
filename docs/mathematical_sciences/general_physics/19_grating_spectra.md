# Chapter 19: Grating and Spectra（光栅与光谱）

!!! abstract
    General Physics II | 第十九章课堂与讲义整合笔记
    
    参考：
    
    - 课堂课件 `lecture19(1).pdf`: *Grating and Spectra*（Xin Lu / Gentaro Watanabe）
    - 配套讲义 `optics_part.pdf`, Chapter 5: *Grating and Spectra*（Lih-King Lim） & Halliday, Resnick & Krane, Chapter 43: *Gratings and Spectra*
    - 对应作业：`homework09_25.pdf`（P9-5：双缝衍射+干涉读图与缺级；P9-6：三缝光栅光强公式推导）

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

!!! tip "题面核对说明"
    当前对话未重新附带 `homework09_25.pdf` 原件，以下给出 **P9-5** 的标准读图解题流程、缺级验证公式（无具体图谱数据，避免臆测数值）以及 **P9-6**（三缝光栅光强推导）的完整解析解答。如贴出 P9-5 的具体图谱或数值，可立即补算核对。

<details markdown="1">
<summary>P9-5: 双缝衍射-干涉光强图谱读取 $d, a$ 与缺级验证（通用解题模板）</summary>

对于光强曲线 $I(\theta) = I_{\max}\left(\dfrac{\sin\alpha}{\alpha}\right)^2\cos^2\beta$（已知入射波长 $\lambda$）：

1. **读取缝距 $d$**：
   * 从图中读取任意清晰可见的第 $m$ 级干涉亮纹角度 $\theta_m$（或相邻亮纹平均角间距 $\Delta\theta$）。
   * 小角近似下 $\Delta\theta \approx \dfrac{\lambda}{d}$，或精确利用：
     $$
     d = \frac{m\lambda}{\sin\theta_m}
     $$
   * *(防错检查：读取“亮纹”位置时应取 $\cos^2\beta = 1$ 的局部峰值中心；因衍射包络斜率影响，严格峰值会略偏向中央一点点，但通常取干涉极大方程估计 $d$，或改读相邻干涉暗纹 $\theta_k$ 用 $d\sin\theta_k = (k + \frac{1}{2})\lambda$ 读数更准确。)*

2. **读取缝宽 $a$**：
   * 找到光强包络线**首次平滑降至零**的位置 $\theta_{\text{env}, 1}$（此处可能正好吞掉某个干涉亮纹，也可能位于两亮纹之间）。
   * 由单缝第一级暗纹条件 $a\sin\theta_{\text{env}, 1} = \lambda$ 解出：
     $$
     a = \frac{\lambda}{\sin\theta_{\text{env}, 1}}
     $$

3. **验证缺级（Missing Orders）**：
   * 计算比值 $\dfrac{d}{a}$。若 $d/a$ 恰好等于某整数 $k$，则满足 $m = p k$（$p = \pm 1, \pm 2, \dots$）的干涉亮纹均因 $\sin\alpha = 0$ 而完全消失，例如 $d/a = 3$ 时第 $\pm 3, \pm 6, \dots$ 级缺级；
   * 中央包络（$-\pi < \alpha < \pi$）内应有 $2k - 1$ 个亮峰（如 $d/a = 3$ 时中央有 $5$ 个亮峰：$m = -2, -1, 0, +1, +2$）。

4. **验证某级亮纹相对光强 $I_m / I_{\max}$**：
   * 在第 $m$ 级干涉亮纹处，$\cos^2\beta = 1$ 且 $\sin\theta_m = \dfrac{m\lambda}{d}$，代入 $\alpha_m = \dfrac{\pi a}{\lambda}\sin\theta_m = \dfrac{\pi m a}{d}$：
     $$
     \frac{I_m}{I_{\max}} = \left[\frac{\sin(\pi m a / d)}{\pi m a / d}\right]^2
     $$
   * 与图中第 $m$ 级亮峰的纵坐标读数比对即可完成校验。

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
