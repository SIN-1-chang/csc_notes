# Chapter 18: Diffraction（光的衍射）

!!! abstract
    General Physics II | 第十八章课堂与讲义整合笔记
    
    参考：
    
    - 课堂课件 `lecture18(1).pdf`: *Diffraction*（Xin Lu / Gentaro Watanabe）
    - 配套讲义 `optics_part.pdf`, Chapter 4: *Diffraction*（Lih-King Lim） & Halliday, Resnick & Krane, Chapter 42: *Diffraction*
    - 对应作业：`homework09_25.pdf`（P9-4：单缝衍射次极大 $\tan\alpha = \alpha$）

## 0 本章在解决什么问题？（衔接与直觉地图）

第 17 章我们把每条缝都当成没有宽度的几何点/线（理想点源）。现实中任何狭缝、圆孔、光圈都有**有限尺寸**，光波穿过时各子波源之间也会彼此干涉——这就是**衍射**。

* **衍射的实质**：并没有什么新定律，就是**连续分布的无穷多个惠更斯子波源做相干叠加**（把双缝求和换成单缝积分）。
* **核心后果**：一切成像仪器（人眼、望远镜、芯片光刻机）都受圆孔衍射艾里斑的根本限制，分辨率不可能无限高。
* **学习路线**：惠更斯-菲涅尔原理与夫琅禾费衍射 → 单缝暗纹配对法与 $\operatorname{sinc}^2$ 光强推导 → 圆孔衍射与瑞利判据。

---

## 1 惠更斯-菲涅尔原理与衍射分类 (Motivation & Regimes)

### 1.1 针孔成像与惠更斯-菲涅尔原理

* **物理动机（最佳针孔半径）**：在针孔相机中，孔太大时几何光斑模糊（尺寸 $\propto r$）；但孔太小时光波发生显著展宽（衍射光斑尺寸 $\propto \lambda D / r$）。两者量级平衡时成像最清晰，最佳针孔半径通常满足 $r_{\text{opt}} \sim \sqrt{\lambda D}$。
* **惠更斯-菲涅尔原理（Huygens–Fresnel Principle）**：菲涅尔发展了惠更斯原理——波阵面上每一个未受阻挡的点都可以看作发出同频率球面次级子波的波源，空间任意后续位置的光学场振幅等于**所有子波（连同各自振幅与相对相位）的相干叠加**。
* **单缝衍射的物理本质**：当缝宽 $a$ 不可忽略时，光波从缝内不同位置发出的子波相互干涉（“光与自身发生干涉”），在屏幕上形成明暗相间的衍射条纹。

### 1.2 夫琅禾费衍射 vs. 菲涅尔衍射

| 衍射类型 | 判据（屏距 $D$ 与缝宽 $a$、波长 $\lambda$） | 图样特征 | 典型实验实现方式 |
| :--- | :---: | :--- | :--- |
| **夫琅禾费衍射（Fraunhofer / 远场）** | $D > \dfrac{a^2}{\lambda}$（远大于） | 衍射图样**形状不随屏距 $D$ 改变**（仅按角位置成比例缩放） | 极远屏幕，或在缝前后各加会聚透镜（$L_1$ 准直平行光，$L_2$ 将同方向衍射光聚焦到焦平面屏幕） |
| **菲涅尔衍射（Fresnel / 近场）** | $D$ 较小（可比或小于 $a^2/\lambda$） | 图样的**尺寸和形状都会随 $D$ 剧烈变化** | 点光源或屏幕紧邻狭缝/障碍物边缘 |

### 1.3 重访双缝干涉（复振幅视角）与干涉/衍射辨析

以复振幅重新表述杨氏双缝干涉（忽略缝宽）：

$$
\tilde{E} = E_0 e^{-i\omega t}\left(e^{ikr_2} + e^{ikr_1}\right) = E_0 e^{-i\omega t} e^{ikr_2}\left(1 + e^{ikd\sin\theta}\right)
$$

* **暗纹条件**：$1 + e^{ikd\sin\theta} = 0 \implies kd\sin\theta = (2m + 1)\pi \iff d\sin\theta = \left(m + \frac{1}{2}\right)\lambda$。
* **相量图景（回应课件提问）**：两个等长相量夹角为 $\pi$（方向完全相反），首尾相接刚好抵消，合矢量为零。

| 对比维度 | 干涉（Interference） | 衍射（Diffraction） |
| :--- | :--- | :--- |
| **参与叠加的波源** | 少数几个分立的相干光源（如极窄双缝，$a \ll \lambda$） | 同一波阵面上连续分布的无穷多个次级子波（有限缝宽/孔径） |
| **物理共性** | 本质上完全相同，都是相干波的线性叠加，实际光学现象中往往同时存在 | 本质上完全相同；衍射常表现为对多缝干涉条纹的包络调制（见第 19 章） |
| **暗纹/明纹方程（防混淆！）** | $d\sin\theta = m\lambda$ 为**明纹**；$(m+\frac{1}{2})\lambda$ 为**暗纹** | 单缝 $a\sin\theta = m\lambda$（$m \ge 1$）为**暗纹**；$m=0$ 为中央主极大 |

---

## 2 单缝夫琅禾费衍射 (Single-Slit Diffraction)

### 2.1 暗纹位置（半波带配对法）

![单缝半波带配对法光路](assets/18/single_slit_pairings.svg)

*图 18.1　单缝衍射第一暗纹的半波带配对相消示意*


设平面波（波长 $\lambda$）垂直入射宽为 $a$ 的长狭缝，远场条件下（$D \gg a$）各条光线以近似相同的角度 $\theta$ 射向屏幕：

1. **第一级暗纹（$m = 1$）**：将狭缝平分为上下两个宽为 $a/2$ 的子带。取上子带顶端光线 $r_1$ 与下子带顶端光线 $r_2$，若它们到达屏幕时程差为 $\lambda/2$，则两子带内任意对应位置的光线均成对相消：

$$
\frac{a}{2}\sin\theta = \frac{\lambda}{2} \implies \sin\theta = \frac{\lambda}{a}
$$

2. **第二级暗纹（$m = 2$）**：将狭缝平分为四个宽为 $a/4$ 的子带，令相邻两子带对应光线程差为 $\lambda/2$（两两成对抵消）：

$$
\frac{a}{4}\sin\theta = \frac{\lambda}{2} \implies a\sin\theta = 2\lambda
$$

3. **一般暗纹条件**（上下对称分布）：

$$
a\sin\theta = m\lambda, \qquad m = \pm 1, \pm 2, \pm 3, \dots
$$

   *(注：$m = 0$ 对应中央亮纹中心，不是暗纹。)*

* **临界情形 $a = \lambda$**：第一级暗纹出现在 $\sin\theta = 1 \implies \theta = \pm 90^\circ$，此时**中央亮纹铺满整个观察屏**；若 $a < \lambda$，则屏幕上不再出现衍射暗纹（退化为近似均匀扩散的球面/柱面波）。

### 2.2 光强分布公式与三种等价推导

![单缝夫琅禾费衍射光强分布](assets/18/single_slit_diffraction.svg)

*图 18.2　单缝夫琅禾费衍射相对光强曲线 I/Im = (sinα/α)²*


将单缝产生的总光强分布记为（其中 $\phi = 2\alpha = ka\sin\theta$ 为缝顶与缝底边缘光线的相位差）：

$$
I(\theta) = I_{\max}\left(\frac{\sin\alpha}{\alpha}\right)^2, \qquad \alpha \equiv \frac{ka}{2}\sin\theta = \frac{\pi a}{\lambda}\sin\theta
$$

*(说明：部分讲义中记 $\beta \equiv \alpha, \ \delta_1 \equiv \phi = 2\alpha$；若不写时间平均系数 $1/2$，常直接记 $I_{\max} = E_0^2$ 或 $E_m^2$。)*

<details markdown="1">
<summary>展开推导 1：复振幅等比级数求和（Complex Geometric Series）</summary>

将宽度为 $a$ 的狭缝均分为 $N$ 个宽为 $\Delta x = a/N$ 的窄带，每带等效为振幅为 $E_0/N$ 的惠更斯子波源。相邻子波程差为 $\delta = \Delta x \sin\theta$，相位差记为 $\gamma \equiv k\delta = \frac{ka}{N}\sin\theta$：

$$
\tilde{E}_\theta = \frac{E_0}{N} e^{-i\omega t} e^{ikr_1}\left[1 + e^{i\gamma} + e^{2i\gamma} + \cdots + e^{i(N-1)\gamma}\right] = \frac{E_0}{N} e^{-i\omega t} e^{ikr_1}\frac{1 - e^{iN\gamma}}{1 - e^{i\gamma}}
$$

计算光强 $I(\theta) = \tilde{E}_\theta \tilde{E}_\theta^*$（利用 $(1 - e^{ix})(1 - e^{-ix}) = 2(1 - \cos x) = 4\sin^2(x/2)$）：

$$
I(\theta) = \frac{E_0^2}{N^2}\frac{1 - \cos(N\gamma)}{1 - \cos\gamma} = \frac{E_0^2}{N^2}\frac{\sin^2(N\gamma/2)}{\sin^2(\gamma/2)}
$$

注意到 $N\gamma/2 = \frac{kN\Delta x}{2}\sin\theta = \frac{\pi a}{\lambda}\sin\theta = \alpha$，取连续极限 $N \to \infty$（此时 $\gamma/2 = \alpha/N \to 0$，故 $\sin(\alpha/N) \approx \alpha/N$）：

$$
I(\theta) = E_0^2 \lim_{N \to \infty} \frac{\sin^2\alpha}{N^2 (\alpha/N)^2} = I_{\max}\left(\frac{\sin\alpha}{\alpha}\right)^2
$$

</details>

<details markdown="1">
<summary>展开推导 2：相量圆弧几何法（Phasor Arc Construction）</summary>

将 $N$ 个等长（$E_m/N$）的子波相量首尾相接，相邻两相量偏转角为 $\gamma = \frac{ka}{N}\sin\theta$。当 $N \to \infty$ 时，折线趋于一段**弧长为 $E_m$、圆心角为 $\phi = ka\sin\theta = 2\alpha$ 的圆弧**。

1. 由弧长公式得圆弧半径：$E_m = R\phi \implies R = \dfrac{E_m}{\phi}$。
2. 合振幅 $E_\theta$ 即为该圆弧所对的弦长（由等腰三角形余弦定理 $E_\theta^2 = 2R^2 - 2R^2\cos\phi = 4R^2\sin^2(\phi/2)$）：

$$
E_\theta = 2R\sin\frac{\phi}{2} = \frac{2E_m}{\phi}\sin\frac{\phi}{2} = E_m\frac{\sin\alpha}{\alpha}
$$

3. 平方即得相对光强：

$$
\frac{I(\theta)}{I_{\max}} = \frac{E_\theta^2}{E_m^2} = \left(\frac{\sin\alpha}{\alpha}\right)^2
$$

**关键相量状态速查（对应课件 Fig. 3 / 讲义 Fig. 4.8）**：

| 图示位置 | $\alpha$（即 $\beta$） | 总相位差 $\phi = 2\alpha$（即 $\delta_1$） | 相量几何形状 | 相对振幅 $E_\theta/E_m$ 与光强 $I/I_{\max}$ |
| :---: | :---: | :---: | :--- | :--- |
| Point 1 | $0$ | $0$ | 拉直成线段 | $1$，$I/I_{\max} = 1$（中央主极大） |
| Point 2 | $\pi/2$ | $\pi$ | 半圆弧（弦为直径） | $2/\pi \approx 0.637$，$I/I_{\max} \approx 0.405$ |
| Point 2–3 间 | $3\pi/4$ | $3\pi/2$ | $3/4$ 圆弧 | $\frac{2\sqrt{2}}{3\pi} \approx 0.300$，$I/I_{\max} \approx 0.090$ |
| **Point 3** | **$\pi$** | **$2\pi$** | **恰好闭合 1 圈圆** | **$0$（第 1 级暗纹）** |
| Point 4 | $3\pi/2$ | $3\pi$ | 绕行 1.5 圈（弦为直径） | $2/(3\pi) \approx 0.212$，$I/I_{\max} \approx 0.0450$（近似第 1 次极大） |
| **Point 5** | **$2\pi$** | **$4\pi$** | **恰好闭合 2 圈圆** | **$0$（第 2 级暗纹）** |

</details>

<details markdown="1">
<summary>展开推导 3：傅里叶变换法（Fourier Transform Method）</summary>

将离散复振幅求和改写为积分（$x = n\Delta x, \ \Delta x \to dx, \ k_x \equiv k\sin\theta$）：

$$
\tilde{E}_\theta = \frac{E_0}{a} e^{i(kr_1 - \omega t)} \int_0^a e^{ik_x x}\,dx = e^{i(kr_1 - \omega t + k_x a/2)} \frac{E_0}{a}\int_{-a/2}^{a/2} e^{ik_x x}\,dx
$$

引入一维傅里叶变换及其逆变换定义：

$$
F(k_x) = \int_{-\infty}^{\infty} f(x) e^{ik_x x}\,dx, \qquad f(x) = \frac{1}{2\pi}\int_{-\infty}^{\infty} F(k_x) e^{-ik_x x}\,dk_x
$$

单缝对应的孔径函数为方波脉冲（Square pulse）：

$$
E_{\text{sq}}(x) = \begin{cases} E_0, & \lvert x \rvert \le a/2, \\ 0, & \lvert x \rvert > a/2. \end{cases}
$$

对其作傅里叶变换（$\alpha = \frac{k_x a}{2} = \frac{\pi a}{\lambda}\sin\theta$）：

$$
\tilde{E}_{\text{sq}}(k_x) = E_0 \int_{-a/2}^{a/2} e^{ik_x x}\,dx = \frac{E_0}{ik_x}\left(e^{ik_x a/2} - e^{-ik_x a/2}\right) = \frac{2E_0}{k_x}\sin\!\left(\frac{k_x a}{2}\right) = E_0 a\frac{\sin\alpha}{\alpha}
$$

光强正比于该变换模的平方（带回归一化因子 $1/a$）：

$$
I_{\text{sq}}(\theta) = \left\lvert\frac{1}{a}\tilde{E}_{\text{sq}}(k_x)\right\rvert^2 = I_{\max}\left(\frac{\sin\alpha}{\alpha}\right)^2
$$

!!! note "核心物理洞察"
    **夫琅禾费衍射远场的复振幅分布，正是孔径平面上场分布的傅里叶变换。** 这一结论将在第 19 章结合卷积定理直接秒杀有限缝宽双缝的衍射-干涉图样。

</details>

### 2.3 缝宽 $a/\lambda$ 变化对图样的影响（回应课件 p. 19 提问）

对比 $a = \lambda, \ 5\lambda, \ 10\lambda$ 的相对光强曲线，随着相对缝宽 $a/\lambda$ 增大：

* **中央主极大角宽度**：由 $-\theta_1$ 到 $+\theta_1$ 跨度 $\Delta\theta_{\text{central}} = 2\arcsin(\lambda/a) \approx \dfrac{2\lambda}{a}$，随 $a/\lambda$ 增大而**显著变窄**（约为相邻次极大宽度的 **2 倍**）。
* **次极大宽度与相对高度**：各级次极大的角宽度按 $\Delta\theta_{\text{sec}} \approx \lambda/a$ **变窄**；但它们相对主极大的**高度比值** $I_m/I_{\max} = \dfrac{1}{1 + \alpha_m^2}$ **保持不变**（仅由 $\alpha_m$ 决定，与 $a, \lambda$ 无关）。
* **几何光学极限（$a \gg \lambda$）**：$\lambda/a \to 0$，所有衍射条纹极度向 $\theta = 0$ 中心挤压，光束近似无发散地沿直线穿过狭缝，**平滑退化为几何光学**（同时体现与不确定度关系相似的倒易律：$\Delta x \cdot \Delta k_x \sim 2\pi$）。

---

!!! tip "两个最容易卡壳的直觉问题"

    1. **为什么缝越窄，屏幕上的光斑反而越宽？**
       把单缝想象成一排肩并肩的子波源。第一暗纹出现条件是 $a\sin\theta_1 = \lambda$，即缝最上端和最下端的光程差恰好达到 $1\lambda$（上半缝与下半缝恰好两两配对相消）。缝宽 $a$ 越窄，想凑够同样 $1\lambda$ 的光程差，光线就必须**拐过更大的角度 $\theta_1$**！这在数学上是傅里叶变换的倒易关系 $\Delta x \cdot \Delta k_x \sim 2\pi$，也是第 22 章海森堡不确定度原理 $\Delta x \Delta p_x \ge \hbar/2$ 的光学前身。
    2. **为什么单缝次极大不在两暗纹的正中点？**
       光强公式 $I(\alpha) = I_0\left(\frac{\sin\alpha}{\alpha}\right)^2$ 里，分子 $\sin^2\alpha$ 的极大值确实在 $\alpha = (m + \frac{1}{2})\pi$（暗纹正中），但**分母 $\alpha^2$ 随角度增大而单调变大**，把峰顶往 $\alpha$ 更小（更靠近中央主极大）的一侧拽了一点点。严格求导得 $\tan\alpha = \alpha$（见 **P9-4**），例如一级次极大在 $\alpha_1 \approx 1.430\pi$ 而非 $1.5\pi$。

## 3 圆孔衍射、瑞利判据与实际应用 (Circular Aperture & Resolvability)

### 3.1 艾里斑与瑞利判据

![瑞利判据重叠光强曲线](assets/18/rayleigh_criterion.svg)

*图 18.3　瑞利判据：两相邻艾里斑刚好分辨时的合成光强曲线*


当光通过直径为 $a$（或记作 $d$）的圆孔（如透镜光圈、望远镜口径、人眼瞳孔）时，远场图样是圆盘二维傅里叶变换（含一阶贝塞尔函数 $J_1$）形成的**艾里斑（Airy Pattern）**——中央亮圆盘外围环绕若干渐暗同心亮环。

* **圆孔第一级暗环条件**（对比单缝 $\sin\theta = \lambda/a$，多出几何因子 **1.22**）：

$$
\sin\theta = 1.22\frac{\lambda}{a}
$$

* **瑞利判据（Rayleigh's Criterion）**：两个遥远点光源发出的衍射图样，当**一个光源的中央主极大中心刚好落在另一个光源的第一级暗环上**时，两者刚好可被分辨，对应最小分辨角：

$$
\theta_R = \arcsin\!\left(\frac{1.22\lambda}{a}\right) \approx 1.22\frac{\lambda}{a}
$$

* **空间最小可分辨间距**：若两物体距光学孔径距离为 $D$、间距为 $L$（张角 $\theta \approx L/D$），可分辨条件为 $\theta > \theta_R$，即：

$$
L > 1.22\frac{\lambda D}{a}
$$

### 3.2 典型应用：人眼分辨极限与芯片光刻

* **人眼视觉与点彩画派（回应课件总结提问）**：人眼瞳孔（pupil）与晶状体系统构成直径约 $a \approx 2\text{–}8\text{ mm}$ 的圆孔。取典型明亮环境 $a \approx 2\text{–}3\text{ mm}$、敏感黄绿光 $\lambda \approx 550\text{ nm}$，衍射极限分辨角约 $\theta_R \approx 2.2\times 10^{-4}\text{–}3.4\times 10^{-4}\text{ rad}$（约 $0.8'\text{–}1.2'$ 角分，在明视近点 $25\text{ cm}$ 处对应约 $0.06\text{–}0.08\text{ mm}$）。因此当观察者远离 GIMP 点阵化图片或马西米利安·吕斯（Maximilien Luce）的点彩画（Pointillism）时，相邻色点张角 $\theta < \theta_R$，艾里斑重叠混合成连续色调。
* **集成电路光刻与摩尔定律（讲义 §4.10.1 补充）**：晶体管密度随时间指数增长的摩尔定律，其物理底座就是不断缩短光刻激光波长以突破瑞利衍射极限——从 1990s–2010s 依次使用的 **365 nm**、**248 nm**、**193 nm** 紫外光源（推动特征尺寸从 250 nm 降至 45 nm / 23 nm 量级），演进到现代智能手机芯片制造所用的 **13.5 nm 极紫外光（EUV）**技术（讲义图中简标为 `13 nm EUV`）。

---

<details markdown="1">
<summary>手算示例：夜间人眼分辨两盏汽车前灯的极限距离（瑞利判据）</summary>

**题目**：两盏汽车前灯相距 $d = 1.2\text{ m}$，发出主波长近似为 $\lambda = 550\text{ nm}$ 的黄绿光。若某人眼睛瞳孔直径取 $a = 3.0\text{ mm}$，在仅考虑圆孔衍射极限的理想条件下，最远在多远处人眼仍能将两盏车灯分辨为两个独立光源？

**分步演算**：

1. **计算人眼的瑞利最小分辨角 $\theta_R$**：
   当第一盏灯的艾里斑中心恰好落在第二盏灯的第一暗环上时，恰能分辨：

$$
\theta_R = 1.22\frac{\lambda}{a} = 1.22 \times \frac{550 \times 10^{-9}\text{ m}}{3.0 \times 10^{-3}\text{ m}} \approx 2.237 \times 10^{-4}\text{ rad}
$$

   （换算为角度约为 $0.0128^\circ \approx 0.77'$，略低于 1 角分，这正是正常视力「1.0」接近衍射极限的原因。）

2. **由小角度几何关系求极限距离 $D_{\max}$**：
   车灯对眼睛的张角为 $\theta \approx d / D$。临界可分辨时 $\theta = \theta_R$：

$$
D_{\max} = \frac{d}{\theta_R} = \frac{1.2\text{ m}}{2.237 \times 10^{-4}\text{ rad}} \approx 5.365 \times 10^{3}\text{ m} \approx 5.37\text{ km}
$$

**物理直觉与现实补充**：若处于更暗的夜晚，瞳孔放大到 $a = 6.0\text{ mm}$，理论衍射极限距离还会翻倍至约 $10.7\text{ km}$；但现实中受大气散射、晶状体像差和视网膜视杆/视锥细胞密度限制，人眼实际分辨距离通常明显小于该理想衍射上限。

</details>

## 4 课后作业重点精解 (Homework 09: P9-4)

<details markdown="1">
<summary>P9-4: 单缝衍射次极大条件 $\tan\alpha = \alpha$ 的推导与前三级精确求解 `(a)–(g)`</summary>

**题目（原题直译）**：单缝夫琅禾费衍射光强为 $I(\theta) = I_m\left(\dfrac{\sin\alpha}{\alpha}\right)^2$。

- **(a)** 证明对 $\alpha$ 求导并令结果为零，可精确得到次极大位置满足超越方程 $\tan\alpha = \alpha$；
- 再结合 $\alpha = \left(m + \frac{1}{2}\right)\pi$（注意这些 $m$ **不是整数**，因为次极大并不严格位于两暗纹正中点），分别求：
  - **(b)(c)** 最小正根 $\alpha_1$ 及对应 $m_1$；
  - **(d)(e)** 第二小正根 $\alpha_2$ 及对应 $m_2$；
  - **(f)(g)** 第三小正根 $\alpha_3$ 及对应 $m_3$。

**解题思路**：对 $\frac{\sin\alpha}{\alpha}$ 用商法则求导 → 舍去暗纹 $\sin\alpha = 0$ 得到 $\tan\alpha = \alpha$ → 用牛顿迭代法在略小于 $(k + \frac{1}{2})\pi$ 处求解。

**详细解答**：

**(a) 极值条件推导**：

$$
\frac{dI}{d\alpha} = 2I_m\frac{\sin\alpha}{\alpha}\cdot\frac{\alpha\cos\alpha - \sin\alpha}{\alpha^2} = 0
$$

- **暗纹（极小）**：$\sin\alpha = 0$（$\alpha \neq 0$），即 $\alpha = \pm k\pi$（$k=1,2,\dots$），此时 $I=0$。
- **中央主极大**：$\alpha \to 0$ 时 $\sin\alpha/\alpha \to 1$，取全局极大 $I(0) = I_m$。
- **次极大**：由 $\alpha\cos\alpha - \sin\alpha = 0$（且 $\cos\alpha\neq 0$）得：

$$
\tan\alpha = \alpha
$$

*(实用恒等式：在根 $\alpha_k$ 处利用 $\sin^2\alpha_k = \dfrac{\tan^2\alpha_k}{1+\tan^2\alpha_k} = \dfrac{\alpha_k^2}{1+\alpha_k^2}$，立得精确相对光强 $\dfrac{I(\alpha_k)}{I_m} = \dfrac{1}{1+\alpha_k^2}$！)*

**(b)–(g) 数值求解（牛顿迭代）**：
令 $f(\alpha) = \tan\alpha - \alpha$，$f'(\alpha) = \sec^2\alpha - 1 = \tan^2\alpha$（或更稳健的 $g(\alpha) = \sin\alpha - \alpha\cos\alpha$，避免渐近线附近发散）。以 $\alpha^{(0)} = \left(k + \frac{1}{2}\right)\pi - 0.1$ 为初值迭代，再由 $m = \dfrac{\alpha}{\pi} - \dfrac{1}{2}$ 反解 $m$：

| 次极大 | 对应小问 | 精确根 $\alpha$ (rad) | $\alpha$ (度) | $m = \frac{\alpha}{\pi} - \frac{1}{2}$ | 精确光强 $I/I_m = \frac{1}{1+\alpha^2}$ | 中点近似 $(k+\frac{1}{2})\pi$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 第 1 级 | **(b)(c)** | **`4.49341`** | `257.45°` | **`0.9303`** | **`4.72%`** | `4.7124` ($m=1$) |
| 第 2 级 | **(d)(e)** | **`7.72525`** | `442.62°` | **`1.9590`** | **`1.65%`** | `7.8540` ($m=2$) |
| 第 3 级 | **(f)(g)** | **`10.90412`** | `624.76°` | **`2.9709`** | **`0.834%`** | `10.9956` ($m=3$) |

> **物理洞察**：三级次极大的 $m$ 依次为 **`0.930`、`1.959`、`2.971`**，都略小于整数 $1, 2, 3$——说明次极大**总是略微偏向中央主极大一侧**，且级次越高越接近暗纹中点。

</details>
