# Chapter 15: Light as Electromagnetic Waves（作为电磁波的光）

!!! abstract
    General Physics II | 第十五章课堂与讲义整合笔记
    
    参考：
    
    - 课堂课件 `lecture15.pdf`: *Light as Electromagnetic Waves*（Xin Lu / Gentaro Watanabe）
    - 配套讲义 `chap15.pdf` & Halliday, Resnick & Krane, Chapter 39: *Light Waves*
    - 对应作业：`homework08_25.pdf`（P8-1 ～ P8-3）

## 0 本章在解决什么问题？（衔接与直觉地图）

在第 14 章我们得到了麦克斯韦方程组，本章把它的波动解正式识别为**光**，完成「电磁学 → 光学」的桥接。如果跳过这层直觉，很容易把光学当成一堆孤立的反射/折射公式去死背。

* **电磁学怎么变成光学？** 真空中交变 $\vec{E}$ 与 $\vec{B}$ 相互激发并以 $c = 1/\sqrt{\mu_0\epsilon_0}$ 传播，光只是特定频段的电磁波；进入介质后受 $(\epsilon, \mu)$ 响应拖慢，自然生出折射率 $n = c/v$。
* **为什么能用「光线」画图？** 当障碍物远大于波长（$a \gg \lambda$）时，波阵面的局部法线近似直线传播，光学退化为几何光学（衔接第 16 章）。
* **学习路线**：真空平面波与方向判定 → 介质折射率、斯涅尔定律与全反射（光纤应用）→ 反射/折射的三种等价视角（惠更斯、费马、动量守恒）→ 相对论视角补充。

---

## 1 电磁波与光的统一 (Electromagnetic Waves & Plane Waves)

### 1.1 真空中的电磁波方程与光速

在真空无源区域（$\rho = 0, \ \vec{j} = 0$），麦克斯韦方程组（第 14 章）解耦为电场 $\vec{E}(\vec{r}, t)$ 和磁场 $\vec{B}(\vec{r}, t)$ 各自满足的二阶波动方程：

$$
\nabla^2 \vec{E} = \frac{1}{c^2}\frac{\partial^2 \vec{E}}{\partial t^2}, \qquad \nabla^2 \vec{B} = \frac{1}{c^2}\frac{\partial^2 \vec{B}}{\partial t^2}
$$

其中真空光速由电磁学基本常数决定，现代国际单位制将其精确固定为：

$$
c = \frac{1}{\sqrt{\mu_0 \epsilon_0}} = 2.997\,924\,58 \times 10^8\text{ m/s}
$$

* **历史脉络**：1676 年丹麦天文学家罗默（Ole Roemer）首次测出光速；19 世纪中叶麦克斯韦（课件标注为 1852 年，相关论述通常见于其 1861–1862 年发表的论文）发现 $1/\sqrt{\mu_0\epsilon_0}$ 与光速极为接近，从而确立**光本质上是电磁波**。
* **参考系无关性**：上述波动方程未指定任何特定惯性参考系，暗示真空光速 $c$ 在所有惯性系中相同（详见 §4 Appendix 15A）。
* **叠加原理（Superposition Principle）**：波动方程是线性的，任意两个解 $f_1, f_2$ 的线性组合 $\alpha_1 f_1 + \alpha_2 f_2$ 仍是解，因此一般电磁波均可分解为平面波的叠加。

### 1.2 平面波、波阵面与光线近似

虽然 $\vec{E}$ 与 $\vec{B}$ 满足各自独立的二阶波动方程，但它们仍受原始一阶麦克斯韦方程组约束（并非彼此独立）。以沿 $+x$ 方向传播的单色平面波为例：

$$
\vec{E}(x, t) = \vec{E}_m \cos(kx - \omega t + \phi), \qquad \vec{B}(x, t) = \vec{B}_m \cos(kx - \omega t + \phi)
$$

推广到沿任意方向传播的三维标量形式：

$$
\psi(\vec{r}, t) = A\cos(\vec{k}\cdot\vec{r} - \omega t + \phi)
$$

| 物理量 / 概念 | 表达式 / 关系 | 物理含义与要点 |
| :--- | :--- | :--- |
| **波矢（Wavevector）** | $\vec{k} = (k_x, k_y, k_z), \quad \lvert\vec{k}\rvert = k = \dfrac{2\pi}{\lambda}$ | 方向为波的传播方向，大小决定空间周期（波长 $\lambda$） |
| **角频率与周期** | $\omega = 2\pi f = \dfrac{2\pi}{T}$ | 决定时间周期 $T$ |
| **真空色散关系** | $\omega = ck \iff \dfrac{\omega}{k} = \dfrac{\lambda}{T} = c$ | 平面波满足波动方程的条件 |
| **场量正交与振幅比** | $\vec{E} \perp \vec{B} \perp \vec{k}, \quad \vec{B} = \dfrac{1}{c}(\hat{k} \times \vec{E}), \quad E_m = cB_m$ | $\vec{E}$ 与 $\vec{B}$ 同相位振荡，且 $(\vec{E}, \vec{B}, \vec{k})$ 构成右手系 |
| **波阵面（Wavefront）** | $\vec{k}\cdot\vec{r} = \text{const}$（固定时刻 $t$） | 等相位面；平面波的波阵面是一族垂直于 $\vec{k}$ 的平行平面 |
| **光线（Light Ray）** | 垂直于波阵面的有向直线 | 指示波阵面推进方向 |

* **电磁波谱范围**：从无线电波（$\lambda > 0.1\text{ m}$）、微波、红外、**可见光（约 $400\text{–}700\text{ nm}$）**、紫外到 X 射线与伽马射线，均受同一套麦克斯韦方程组支配。
* **几何光学近似条件**：当光波长远小于观测特征尺度（$\lambda \ll L_{\text{obs}}$）时，波动效应可忽略，电磁波退化为近似沿直线传播的**光线**（Geometrical Optics），主要研究透射、反射与折射。

---

!!! tip "直观理解：为什么 $n = c/v$ 源于介质 $(\epsilon, \mu)$，以及如何秒判 $\vec{E}, \vec{B}, \vec{k}$ 方向？"

    * **折射率的微观来源**：真空光速为 $c = 1/\sqrt{\mu_0\epsilon_0}$。光进入电介质后，交变电场驱动介质内束缚电荷极化振荡，次级辐射与原波叠加，宏观上等价于真空常数变为 $(\epsilon, \mu) = (\epsilon_r\epsilon_0, \mu_r\mu_0)$，于是相速度降为 $v = 1/\sqrt{\mu\epsilon} = c/\sqrt{\mu_r\epsilon_r}$。绝大多数透明介质无磁性（$\mu_r \approx 1$），因此 $n = c/v \approx \sqrt{\epsilon_r}$。注意：穿过界面时**频率 $f$ 由光源决定保持不变**，变的是波速 $v$ 和波长 $\lambda_n = \lambda_0 / n$。
    * **右手定则秒判传播方向**：平面电磁波满足 $\vec{E} \perp \vec{B} \perp \vec{k}$，且能流（坡印廷矢量 $\vec{S} = \frac{1}{\mu_0}\vec{E}\times\vec{B}$）沿传播方向 $\vec{k}$。伸出右手，四指从 $\vec{E}$ 弯向 $\vec{B}$，大拇指指向即为光传播方向 $\vec{k}$；同时大小满足 $E = cB$（介质中为 $E = vB$）。考场遇到「已知 $\vec{E}$ 朝 $+y$、光沿 $+z$ 传，求 $\vec{B}$」时，只需凑出 $\hat{j}\times\vec{e}_B = +\hat{k}$，秒得 $\vec{B}$ 沿 $+x$。

## 2 介质中的光传播、反射与折射 (Transmission, Reflection & Refraction)

### 2.1 介质中的折射率与波参数变化

在电介质中电场因电极化减弱为 $E = E_0 / \kappa$（相对介电常数 $\epsilon_r = \kappa$）；在磁介质中磁场按相对磁导率 $\mu_r$ 改变（玻璃、塑料等非磁材料 $\mu_r \approx 1$）。因此，光在介质中的传播速度为：

$$
v = \frac{1}{\sqrt{\epsilon_r \mu_r}}\frac{1}{\sqrt{\epsilon_0 \mu_0}} = \frac{c}{n}, \qquad n \equiv \sqrt{\epsilon_r \mu_r} \ge 1
$$

其中 $n$ 为介质的**折射率**（Index of Refraction）。

!!! warning "易错核心：光进入介质时，频率不变，光速与波长按 $1/n$ 缩放"
    决定光的颜色（本质特征）的物理量是**频率 $f$（或 $\omega$）**，它由波源决定，与介质无关；而速度、波长和波数均随介质改变。

| 物理量 | 真空（$n = 1$） | 折射率为 $n$ 的介质 | 变化规律 |
| :--- | :---: | :---: | :--- |
| **频率 / 角频率** | $f, \ \omega$ | $f, \ \omega$ | **不变**（界面处受迫振动决定） |
| **传播速度** | $c$ | $v = c / n$ | 减小为 $1/n$ |
| **波长** | $\lambda_0$ | $\lambda = \lambda_0 / n$ | 缩短为 $1/n$ |
| **波数** | $k_0 = 2\pi / \lambda_0$ | $k = n k_0$ | 增大为 $n$ 倍 |
| **色散关系** | $\omega = c k_0$ | $\omega = vk = ck / n$ | 保持 $\omega / k = v$ |

<details markdown="1">
<summary>常见介质折射率速查表（黄钠光 $\lambda = 589\text{ nm}$，课件 Slide 9）</summary>

| 介质 | 折射率 $n$ | 介质 | 折射率 $n$ |
| :--- | :---: | :--- | :---: |
| 真空 (Vacuum) | $1$（精确） | 典型冕牌玻璃 (Typical crown glass) | $1.52$ |
| 空气 (Air, STP: $0^\circ\text{C}, 1\text{ atm}$) | $1.00029$ | 氯化钠 (Sodium chloride) | $1.54$ |
| 水 (Water, $20^\circ\text{C}$) | $1.33$ | 聚苯乙烯 (Polystyrene) | $1.55$ |
| 丙酮 (Acetone) | $1.36$ | 二硫化碳 (Carbon disulfide) | $1.63$ |
| 乙醇 (Ethyl alcohol) | $1.36$ | 重火石玻璃 (Heavy flint glass) | $1.65$ |
| 糖水 (Sugar solution, 30%) | $1.38$ | 蓝宝石 (Sapphire) | $1.77$ |
| 熔融石英 (Fused quartz) | $1.46$ | 最重火石玻璃 (Heaviest flint glass) | $1.89$ |
| 糖水 (Sugar solution, 80%) | $1.49$ | 金刚石 (Diamond) | $2.42$ |

</details>

### 2.2 反射定律、折射定律（斯涅尔定律）与全反射

入射角 $\theta_1$、反射角 $\theta_1'$ 与折射角 $\theta_2$ 均相对于**界面法线（Normal）**度量，且三条光线共面（位于入射面内）：

* **反射定律（Law of Reflection）**：

$$
\theta_1' = \theta_1
$$

* **折射定律 / 斯涅尔定律（Snell's Law）**：

$$
n_1 \sin\theta_1 = n_2 \sin\theta_2
$$

  * **$n_2 = n_1$**：$\theta_2 = \theta_1$，光线不偏折；
  * **$n_2 > n_1$**（光疏 $\to$ 光密）：$\theta_2 < \theta_1$，折射光线**偏向法线**；
  * **$n_2 < n_1$**（光密 $\to$ 光疏）：$\theta_2 > \theta_1$，折射光线**偏离法线**。
* **多层平行介质不变量（对应 P8-2）**：若光线依次穿过相互平行的 $k$ 层介质（$n_1 \mid n_2 \mid \cdots \mid n_k$），相邻界面反复应用斯涅尔定律可得：

$$
n_1\sin\theta_1 = n_2\sin\theta_2 = \cdots = n_k\sin\theta_k
$$

  只要中间各层**未发生全内反射**，最终出射角 $\theta_k$ 只取决于 $(n_1, \theta_1, n_k)$，**与中间层折射率 $n_2$ 无关**（注意：若某中间层过于光疏满足 $n_j < n_1\sin\theta_1$，光会在进入该层前发生全反射而被挡回！）。

* **色散（Dispersion，讲义补充）**：不同颜色（频率）的光在玻璃等介质中的折射率 $n$ 不同（如紫光 $n$ 通常大于红光），因此白光通过三棱镜时会按波长分离成连续光谱（牛顿三棱镜实验）。

**全内反射（Total Internal Reflection, TIR）**：
当光线从**光密介质射向光疏介质（$n_1 > n_2$）**时，增大入射角 $\theta_1$ 会使折射角 $\theta_2$ 率先达到 $90^\circ$（折射光线沿界面掠射）。定义此时的**临界角（Critical Angle）** $\theta_c$ 满足：

$$
n_1 \sin\theta_c = n_2 \sin\frac{\pi}{2} \implies \sin\theta_c = \frac{n_2}{n_1}
$$

例如玻璃射向空气时 $n_{\text{glass}}\sin\theta_c = n_{\text{air}}$。当 $\theta_1 > \theta_c$ 时，不再有折射光线，**全部光能被反射回原介质**。

* **典型应用**：通信光纤中的“之”字形光传输；医用内窥镜（endoscope）通常包含两束细光纤，一束负责导入照明光，另一束将体内图像传回相机。

---

<details markdown="1">
<summary>手算示例：光纤全内反射临界角、数值孔径（NA）与最大接收角</summary>

**题目**：一根阶跃型通信光纤置于空气（$n_0 = 1.00$）中，纤芯折射率 $n_1 = 1.50$，包层折射率 $n_2 = 1.46$。求：

1. 光线在纤芯–包层界面发生全内反射（TIR）的最小入射角（临界角 $\theta_c$）；
2. 光纤端面处能被光纤导引传输的最大入射角（接收半角 $\theta_{\max}$）及数值孔径 $\mathrm{NA}$。

**分步演算**：

1. **为什么光能被「关」在纤芯里？**
   只有从光密（$n_1 = 1.50$）射向光疏（$n_2 = 1.46$）才可能发生全反射。当内部光线打到纤芯–包层界面的入射角 $\theta_1 \ge \theta_c$ 时，折射光消失，光能几乎无损耗地不断反射前进：

$$
\sin\theta_c = \frac{n_2}{n_1} = \frac{1.46}{1.50} \approx 0.9733 \implies \theta_c = \arcsin(0.9733) \approx 76.74^\circ
$$

2. **由内部临界角反推端面最大接收角 $\theta_{\max}$**：
   光线以角 $\theta_{\max}$ 从空气（$n_0 = 1$）射入光纤端面，折射角设为 $\theta_r$。由几何关系（端面法线与纤芯–包层界面法线互相垂直），该光线打到侧壁时的入射角恰为 $\theta_1 = 90^\circ - \theta_r$。要满足 $\theta_1 \ge \theta_c$，必须有：

$$
\sin\theta_r = \cos\theta_1 \le \cos\theta_c = \sqrt{1 - \sin^2\theta_c} = \sqrt{1 - \left(\frac{n_2}{n_1}\right)^2} = \frac{\sqrt{n_1^2 - n_2^2}}{n_1}
$$

   在端面应用斯涅尔定律 $n_0\sin\theta_{\max} = n_1\sin\theta_{r,\max}$，即得光纤核心参数**数值孔径（Numerical Aperture, NA）**：

$$
\mathrm{NA} \equiv n_0\sin\theta_{\max} = \sqrt{n_1^2 - n_2^2} = \sqrt{1.50^2 - 1.46^2} = \sqrt{0.1184} \approx 0.344
$$

   空气中 $n_0 = 1.00$，因此最大接收半角为：

$$
\theta_{\max} = \arcsin(0.344) \approx 20.13^\circ
$$

**物理直觉检验**：入射角 $\theta_0 > 20.13^\circ$ 时，光在端面折射后太「陡」，打到侧壁时入射角小于 $76.74^\circ$，能量会漏出包层衰减掉。纤芯与包层折射率差越小，临界角越接近 $90^\circ$，允许进入的接收锥角也越窄。

</details>

## 3 反射与折射定律的三种等价理解 (Three Perspectives)

课件从三个不同层次的物理视角推导了反射与折射定律，体现了实验事实在不同理论框架下的逻辑自洽性：

| 视角框架 | 核心公设 / 出发点 | 理论层次与独特洞察 |
| :--- | :--- | :--- |
| **1. 费马原理**（1657） | 光在两点间实际走**用时最短（取极值）**的路径 | 变分/极值视角，可自然解释海市蜃楼，并通向力学最小作用量原理 |
| **2. 惠更斯原理**（1678） | 波阵面上每一点均为次级球面子波源，新波阵面为其公切包络面 | 波动几何构造视角，直观展现波速与波长比 $\lambda_1/\lambda_2 = v_1/v_2$ |
| **3. 电磁场理论**（Maxwell） | 界面两侧电场切向分量连续（法拉第定律） | 最本质理论：直接导出频率不变 $\omega_i = \omega_r = \omega_t$、矢量形式定律，并引出菲涅尔公式 |

<details markdown="1">
<summary>展开推导 1：费马原理（Fermat's Principle）与海市蜃楼（Mirage）</summary>

1. **均匀介质**：直线是两点间最短路径，因而光沿直线传播。
2. **反射定律**：光从 $S$ 经界面点 $B$ 到 $P$。作 $S$ 关于镜面的像点 $S'$，由于折线长 $SBP = S'BP$，根据“两点之间线段最短”，当 $S', B, P$ 共线时总光程（及总时间）最小，由几何对称即得 $\theta_i = \theta_r$。
3. **折射定律**：设 $S$ 在介质 $n_i$ 中距界面高 $h$，$P$ 在介质 $n_t$ 中距界面深 $b$，两点水平距离为 $a$，折射点距 $S$ 的水平投影为 $x$。总传输时间为：

![费马原理折射最速路径](assets/15/fermat_refraction.svg)

*图 15.1　费马原理推导折射定律的光程极值路径*

$$
t(x) = \frac{\overline{SO}}{v_i} + \frac{\overline{OP}}{v_t} = \frac{\sqrt{h^2 + x^2}}{c / n_i} + \frac{\sqrt{b^2 + (a - x)^2}}{c / n_t}
$$

   令一阶导数为零求极值：

$$
\frac{dt}{dx} = \frac{n_i}{c}\frac{x}{\sqrt{h^2 + x^2}} - \frac{n_t}{c}\frac{a - x}{\sqrt{b^2 + (a - x)^2}} = \frac{n_i}{c}\sin\theta_i - \frac{n_t}{c}\sin\theta_t = 0
$$

   整理即得斯涅尔定律 **$n_i \sin\theta_i = n_t \sin\theta_t$**（二阶导数 $\frac{d^2 t}{dx^2} = \frac{n_i h^2}{c(h^2+x^2)^{3/2}} + \frac{n_t b^2}{c[b^2+(a-x)^2]^{3/2}} > 0$，确为极小值）。
   *注意：极小化的对象是**总时间**，而非总几何长度。*

4. **海市蜃楼（下蜃景，Pool Mirage）**：炎热沙漠或夏季公路表面附近空气温度随高度下降（越贴近地面越热、密度越低、折射率越小、光速越快）。来自天空的光线在掠射角很小时，为使到达观察者眼睛的**总时间最短**，会向下弯曲并在靠近热路面处多走一段“更快”的路径再折回上方，观察者逆着光线望去便会在路面上看到倒立的天空虚像，宛如积水倒影。

</details>

<details markdown="1">
<summary>展开推导 2：惠更斯原理（Huygens' Principle）推导折射定律</summary>

选取入射平面波中相邻两个间距为 $\lambda_1$（介质 1 中波长）的波阵面，波速分别为 $v_1$ 和 $v_2$。

![惠更斯原理子波折射作图](assets/15/huygens_refraction.svg)

*图 15.2　惠更斯次波包络面作图推导斯涅耳折射定律*

* 当波阵面一端 $h$ 刚触及界面时，另一端 $e$ 在空气中尚需经过时间 $\Delta t = \lambda_1 / v_1$ 才能到达界面上的 $c$ 点（$\overline{ec} = \lambda_1$）。
* 在同一时间 $\Delta t$ 内，$h$ 点发出的次级子波在介质 2（玻璃）中以速度 $v_2$ 扩散形成半径为 $\overline{hg} = v_2 \Delta t = \lambda_2$ 的球面波，因此满足：

$$
\frac{\lambda_1}{\lambda_2} = \frac{v_1}{v_2}
$$

* 新的折射波阵面必为同时相切于 $c$ 点与半径 $\lambda_2$ 圆弧（切点 $g$）的平面 $cg$。在直角三角形 $ehc$ 与 $hgc$ 中，共同斜边为 $\overline{hc}$，故：

$$
\sin\theta_1 = \frac{\lambda_1}{\overline{hc}}, \qquad \sin\theta_2 = \frac{\lambda_2}{\overline{hc}}
$$

* 两式相除并代入 $n = c/v$：

$$
\frac{\sin\theta_1}{\sin\theta_2} = \frac{\lambda_1}{\lambda_2} = \frac{v_1}{v_2} = \frac{c/n_1}{c/n_2} = \frac{n_2}{n_1} \implies n_1\sin\theta_1 = n_2\sin\theta_2
$$

</details>

<details markdown="1">
<summary>展开推导 3：电磁场边值条件推导反射与折射定律</summary>

设入射、反射、透射三束线偏振平面波分别为（以 $y = b$ 为界面，单位法矢 $\hat{u}_n$ 垂直界面）：

$$
\begin{aligned}
\vec{E}_i &= \vec{E}_{0i}\cos(\vec{k}_i\cdot\vec{r} - \omega_i t), \\
\vec{E}_r &= \vec{E}_{0r}\cos(\vec{k}_r\cdot\vec{r} - \omega_r t + \phi_r), \\
\vec{E}_t &= \vec{E}_{0t}\cos(\vec{k}_t\cdot\vec{r} - \omega_t t + \phi_t).
\end{aligned}
$$

1. **切向电场连续条件**：在界面处取跨两介质的极窄矩形闭合回路 $C$，应用法拉第电磁感应定律 $\oint \vec{E}\cdot d\vec{l} = -\frac{d\Phi_B}{dt}$。令回路高度趋于零（磁通量趋于零），得到界面两侧电场切向分量连续：

$$
\hat{u}_n \times (\vec{E}_i + \vec{E}_r) - \hat{u}_n \times \vec{E}_t = \vec{0}
$$

2. **时间匹配（频率守恒）**：上述等式须对**所有时刻 $t$** 恒成立，这要求三角函数的时间项完全相同，即：

$$
\omega_i = \omega_r = \omega_t
$$

   物理意义：介质内的带电粒子在入射波驱动下作同频率的受迫振动。

3. **空间相位匹配（共面与角度定律）**：上述等式还须对界面 $y = b$ 上的**所有位置 $\vec{r}$** 恒成立，即：

$$
(\vec{k}_i\cdot\vec{r})\big|_{y=b} = (\vec{k}_r\cdot\vec{r} + \phi_r)\big|_{y=b} = (\vec{k}_t\cdot\vec{r} + \phi_t)\big|_{y=b}
$$

   对界面上任意两点 $\vec{r}_1, \vec{r}_2$ 作差消去初相位常数，得到：

$$
(\vec{k}_i - \vec{k}_r)\cdot(\vec{r}_1 - \vec{r}_2) = 0, \qquad (\vec{k}_i - \vec{k}_t)\cdot(\vec{r}_1 - \vec{r}_2) = 0
$$

   由于界面内任意矢量 $\vec{r}_1 - \vec{r}_2$ 均满足 $\hat{u}_n\cdot(\vec{r}_1 - \vec{r}_2) = 0$，故 $(\vec{k}_i - \vec{k}_r)$ 和 $(\vec{k}_i - \vec{k}_t)$ 均平行于 $\hat{u}_n$，等价于叉乘为零：

$$
\vec{k}_i \times \hat{u}_n = \vec{k}_r \times \hat{u}_n = \vec{k}_t \times \hat{u}_n
$$

   由此可见三者共面（入射面）；又因入射与反射波在同一介质中 $k_i = k_r$，得 **$\theta_i = \theta_r$**；代入 $\vec{k} = nk_0\hat{k}$ 即得斯涅尔定律的矢量形式：

$$
n_i(\hat{k}_i \times \hat{u}_n) = n_t(\hat{k}_t \times \hat{u}_n)
$$

4. **延伸注记**：反射与折射定律仅依赖界面的**相位匹配条件**；而振幅 $\vec{E}_{0i}, \vec{E}_{0r}, \vec{E}_{0t}$ 间的约束关系给出**菲涅尔方程（Fresnel Equations）**，将在第 20 章用于解释反射偏振现象。

</details>

---



## 4 Appendix 15A：另一惯性系中的光与电磁场洛伦兹不变量

设惯性系 $F'$ 相对 $F$ 沿 $+x$ 方向以速度 $v$ 匀速运动（$\beta = v/c, \ \gamma = 1/\sqrt{1-\beta^2}$），坐标满足标准洛伦兹变换 $x' = \gamma(x - \beta ct), \ y'=y, \ z'=z, \ t' = \gamma(t - \beta x/c)$。

**电磁场的洛伦兹变换公式**：

| 分量形式 | 矢量分解形式（$\parallel$ 平行于 $\vec{v}$，$\perp$ 垂直于 $\vec{v}$） |
| :--- | :--- |
| $E_x' = E_x$ <br> $E_y' = \gamma(E_y - \beta c B_z)$ <br> $E_z' = \gamma(E_z + \beta c B_y)$ | $\vec{E}_\parallel' = \vec{E}_\parallel$ <br> $\vec{E}_\perp' = \gamma(\vec{E}_\perp + \vec{v} \times \vec{B}_\perp)$ |
| $B_x' = B_x$ <br> $B_y' = \gamma\left(B_y + \beta \dfrac{E_z}{c}\right)$ <br> $B_z' = \gamma\left(B_z - \beta \dfrac{E_y}{c}\right)$ | $\vec{B}_\parallel' = \vec{B}_\parallel$ <br> $\vec{B}_\perp' = \gamma\left(\vec{B}_\perp - \dfrac{\vec{v}}{c^2} \times \vec{E}_\perp\right)$ |

**两大电磁场洛伦兹不变量（对任意电磁场均成立）**：

$$
\vec{E}' \cdot \vec{B}' = \vec{E} \cdot \vec{B}, \qquad E'^2 - c^2 B'^2 = E^2 - c^2 B^2
$$

<details markdown="1">
<summary>展开验证：两大电磁场不变量与平面光波的协变性</summary>

1. **点积不变性 $\vec{E}'\cdot\vec{B}' = \vec{E}\cdot\vec{B}$**：

$$
\begin{aligned}
\vec{E}'\cdot\vec{B}' &= E_x B_x + \gamma^2\left(E_y B_y + \frac{\beta}{c}E_y E_z - c\beta B_y B_z - \beta^2 E_z B_z\right) \\
&\quad + \gamma^2\left(E_z B_z - \frac{\beta}{c}E_y E_z + c\beta B_y B_z - \beta^2 E_y B_y\right) \\
&= E_x B_x + \gamma^2(1 - \beta^2)(E_y B_y + E_z B_z) = \vec{E}\cdot\vec{B}
\end{aligned}
$$

2. **模方差异不变性 $E'^2 - c^2 B'^2 = E^2 - c^2 B^2$**：

$$
\begin{aligned}
E_y'^2 - c^2 B_z'^2 &= \gamma^2\big[(E_y - \beta c B_z)^2 - (cB_z - \beta E_y)^2\big] = \gamma^2(1-\beta^2)(E_y^2 - c^2 B_z^2) = E_y^2 - c^2 B_z^2, \\
E_z'^2 - c^2 B_y'^2 &= \gamma^2\big[(E_z + \beta c B_y)^2 - (cB_y + \beta E_z)^2\big] = \gamma^2(1-\beta^2)(E_z^2 - c^2 B_y^2) = E_z^2 - c^2 B_y^2.
\end{aligned}
$$

   再加上 $E_x'^2 - c^2 B_x'^2 = E_x^2 - c^2 B_x^2$ 相加即得证。

3. **物理推论（联系狭义相对论光速不变原理）**：对于真空平面光波，因 $\vec{E} \perp \vec{B}$ 且 $E = cB$，上述两个不变量**均为零**。因此经过任意洛伦兹变换后仍有 $\vec{E}' \perp \vec{B}'$ 且 $E' = cB'$——**光波在任何惯性参考系中看起来仍然是光波**。

</details>

---

## 5 课后作业重点精解 (Homework 08: P8-1 ～ P8-3)

!!! tip "作业章节对应说明"
    `homework08_25.pdf` 中，**P8-1**（真空平面电磁波）、**P8-2**（三层平行介质折射读图）和**P8-3**（三棱镜最小偏向角证明）对应本章（及第 14 章）；**P8-4**（球面折射公式推导）与 **P8-5**（一般介质薄透镜磨镜者公式推导）对应第 16 章几何光学，将在第 16 章笔记中展开。

<details markdown="1">
<summary>P8-1: 真空平面电磁波的磁场振幅、偏振轴与瞬时方向</summary>

**题目**：真空中沿 $+x$ 方向传播的平面电磁波，$E_x = E_y = 0$，$E_z = (2.0\text{ V/m})\cos\big[(\pi \times 10^{15}\text{ s}^{-1})(t - x/c)\big]$。求：(a) 磁场分量振幅；(b) 磁场沿哪个坐标轴振荡；(c) 当某点 $P$ 处电场指向 $+z$ 时，该点磁场方向。

---

**解答**：

* **(a)** 真空平面波满足 $B_m = E_m / c$：

$$
B_m = \frac{2.0\text{ V/m}}{2.9979 \times 10^8\text{ m/s}} \approx 6.67 \times 10^{-9}\text{ T} = 6.67\text{ nT}
$$

* **(b)** 传播方向 $\hat{k} = +\hat{x}$，电场 $\vec{E} \parallel \hat{z}$。由 $\vec{B} \perp \vec{E}$ 且 $\vec{B} \perp \vec{k}$，磁场沿 **$y$ 轴**方向振荡。
* **(c)** 由 $\vec{B} = \dfrac{1}{c}(\hat{k} \times \vec{E})$，当 $\vec{E}$ 沿 $+\hat{z}$ 时：

$$
\hat{k} \times \hat{E} = \hat{x} \times \hat{z} = -\hat{y}
$$

  即磁场指向 **$-y$ 方向**（复核坡印亭矢量：$\vec{E}\times\vec{B} \propto \hat{z}\times(-\hat{y}) = +\hat{x}$，与传播方向一致）。

</details>

<details markdown="1">
<summary>P8-2: 三层平行介质斯涅尔定律读图计算</summary>

**题目**：光在介质 1 中以入射角 $\theta_1 = 40^\circ$ 射向两界面平行的三层介质（1 → 2 → 3），图 (b) 给出折射角 $\theta_3$ 随介质 3 折射率 $n_3$ 的变化曲线（纵轴下端 $\theta_{3a} = 30.0^\circ$，上端 $\theta_{3b} = 50.0^\circ$，中刻度 $40.0^\circ$，横轴每格 $0.1$、纵轴每格 $2^\circ$）。求：(a) 介质 1 的折射率 $n_1$；(b) 介质 2 的折射率 $n_2$（或说明信息不足）；(c) 若 $\theta_1$ 改为 $70^\circ$ 且 $n_3 = 2.4$，求 $\theta_3$。

---

**解答**：
因两分界面相互平行，介质 2 内的折射角等于射向介质 3 的入射角，连续应用斯涅尔定律得：

$$
n_1 \sin\theta_1 = n_2 \sin\theta_2 = n_3 \sin\theta_3
$$

* **(a)** 从图 (b) 可清晰读出曲线穿过网格交点 **$(n_3 = 1.6, \ \theta_3 = 40.0^\circ)$**（验证其余交点：$n_3=1.5 \to \theta_3\approx 43.3^\circ$，$n_3=1.75 \to \theta_3\approx 36.0^\circ$，$n_3=2.0 \to \theta_3\approx 31.0^\circ$，完全吻合）。代入 $\theta_1 = 40^\circ$：

$$
n_1 = n_3 \frac{\sin\theta_3}{\sin\theta_1} = 1.6 \times \frac{\sin 40^\circ}{\sin 40^\circ} = \mathbf{1.6}
$$

* **(b)** **无法计算（信息不足）**。因为平行边界使 $n_2\sin\theta_2$ 在首尾方程中完全消去，只要光不在 1–2 界面发生全反射（即满足 $n_2 \ge n_1\sin 40^\circ \approx 1.03$），$n_2$ 的具体数值不影响 $\theta_3$ 随 $n_3$ 的关系曲线。
* **(c)** 仍假设光能顺利穿过介质 2（即 $n_2 \ge 1.6\sin 70^\circ \approx 1.50$），由 $n_1\sin\theta_1 = n_3\sin\theta_3$：

$$
\sin\theta_3 = \frac{1.6 \sin 70^\circ}{2.4} \approx \frac{1.6 \times 0.9397}{2.4} \approx 0.6265 \implies \theta_3 \approx \mathbf{38.8^\circ}
$$

</details>

<details markdown="1">
<summary>P8-3: 三棱镜最小偏向角折射率公式证明</summary>

**题目**：空气中一束光以入射角 $\theta$ 射入顶角为 $\phi$ 的玻璃三棱镜，并从另一面以相同的出射角 $\theta$ 射出，总偏转角（偏向角）为 $\psi$。证明玻璃折射率满足：

$$
n = \frac{\sin\frac{1}{2}(\psi + \phi)}{\sin\frac{1}{2}\phi}
$$

---

**证明**：

1. 设光在入射面内的折射角为 $\theta_r$，在出射面内的入射角为 $\theta_r'$。因两侧外部均为空气（$n_{\text{air}} \approx 1$）且外部角均为 $\theta$，由斯涅尔定律得 $\sin\theta = n\sin\theta_r = n\sin\theta_r'$，故 **$\theta_r = \theta_r'$**。
2. 考察三棱镜顶点、两处入射/出射点及两法线交点构成的四边形：两法线与棱镜侧面分别成 $90^\circ$，故两法线夹角为 $180^\circ - \phi$。再看内部光线与两法线构成的三角形：

$$
\theta_r + \theta_r' + (180^\circ - \phi) = 180^\circ \implies \theta_r + \theta_r' = \phi \implies \theta_r = \frac{1}{2}\phi
$$

3. 光线在入射面处偏转 $\delta_1 = \theta - \theta_r$，在出射面处偏转 $\delta_2 = \theta - \theta_r'$，总偏向角为：

$$
\psi = \delta_1 + \delta_2 = 2\theta - (\theta_r + \theta_r') = 2\theta - \phi \implies \theta = \frac{1}{2}(\psi + \phi)
$$

4. 将 $\theta$ 与 $\theta_r$ 代入入射面的斯涅尔定律 $1\cdot\sin\theta = n\sin\theta_r$，立得：

$$
n = \frac{\sin\frac{1}{2}(\psi + \phi)}{\sin\frac{1}{2}\phi}
$$

   （该对称光路对应的偏向角为最小偏向角，是实验室精密测量玻璃折射率的经典方法。）

</details>
