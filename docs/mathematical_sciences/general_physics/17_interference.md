# Chapter 17: Interference（光的干涉）

!!! abstract
    General Physics II | 第十七章课堂与讲义整合笔记
    
    参考：
    
    - 课堂课件 `lecture17.pdf`: *Interference*（Xin Lu / Gentaro Watanabe）
    - 配套讲义 `chap17.pdf` & Halliday, Resnick & Krane, Chapter 41: *Interference*
    - 对应作业：`homework09_25.pdf`（P9-1 ～ P9-3）

## 0 本章在解决什么问题？（衔接与直觉地图）

从本章开始，几何光学的「光线近似」不再够用——我们要直面光的**波动本性**。核心问题只有一个：**当两束同频相干光相遇时，什么时候变亮（相长），什么时候变暗（相消）？**

* **统一判据**：一切干涉题归根结底都在算两束光的**总相位差 $\Delta\phi$**（或等效光程差 $\Delta L$）。相长要求 $\Delta\phi = 2m\pi$（$\Delta L = m\lambda$），相消要求 $\Delta\phi = (2m+1)\pi$（$\Delta L = (m + \frac{1}{2})\lambda$）。
* **两大高频模型**：
  * **分波阵面**（杨氏双缝）：光程差来自几何路径差 $d\sin\theta$；
  * **分振幅**（薄膜干涉、劈尖、牛顿环）：光程差来自介质内往返 $2n_2 L$，**千万别忘了检查半波损失！**
* **学习路线**：波叠加与相量法 → 相干条件 → 杨氏双缝 → 薄膜干涉半波损失与牛顿环。

---

## 1 引力波探测引入与波的叠加原理 (LIGO & Superposition)

### 1.1 干涉仪与引力波探测（Advanced LIGO）

干涉的本质是利用两束几乎完全相同的光波叠加时对光程差的极度敏感性来测量微小变化：

* **物理背景**：广义相对论指出“时空告诉物质如何运动，物质告诉时空如何弯曲”；大质量天体（如背景星系）可产生**引力透镜效应**（1919 年日全食首次验证光线偏折），双黑洞并合则会辐射时空涟漪——**引力波**。
* **Advanced LIGO（2016 年 2 月 11 日宣布直接探测）**：两颗分别约为 29 和 36 倍太阳质量的黑洞并合为约 62 倍太阳质量的黑洞（约 3 倍太阳质量转化为引力波能量）。探测器本质是一台臂长 4 km 的巨型迈克耳孙干涉仪：正常情况下两臂返回光在分光镜处相消干涉；引力波经过使两臂一伸一缩，光程差改变，探测器即可捕捉到约 $10^{-19}\text{ m}$（约质子直径万分之一）量级的臂长变化。

### 1.2 线性波动方程与两个经典叠加例子

电磁波的每个场分量（$E_x, E_y, E_z, B_x, B_y, B_z$）都满足三维线性标量波动方程：

$$
\frac{1}{v^2}\frac{\partial^2 \psi}{\partial t^2} = \frac{\partial^2 \psi}{\partial x^2} + \frac{\partial^2 \psi}{\partial y^2} + \frac{\partial^2 \psi}{\partial z^2}
$$

由于方程对 $\psi$ 及其导数均为一次，满足**叠加原理**：若 $\psi_i(\vec{r}, t)$ 为解，则任意线性组合 $\psi(\vec{r}, t) = \sum_{i=1}^n C_i \psi_i(\vec{r}, t)$ 也是解。

利用和差化积恒等式 $\cos\alpha + \cos\beta = 2\cos\frac{\alpha+\beta}{2}\cos\frac{\alpha-\beta}{2}$ 和 $\cos\alpha - \cos\beta = -2\sin\frac{\alpha+\beta}{2}\sin\frac{\alpha-\beta}{2}$，可得两个经典叠加例子：

| 叠加现象 | 构成波条件 | 合成波形 | 物理特征 |
| :--- | :--- | :--- | :--- |
| **拍（Beats）** | 同方向传播，频率相近（$\omega_1 \approx \omega_2$） | $\psi = A\cos\omega_1 t + A\cos\omega_2 t = 2A\cos\left(\dfrac{\omega_1 - \omega_2}{2}t\right)\cos\left(\dfrac{\omega_1 + \omega_2}{2}t\right)$ | **时间域**包络调制；响度（能量）每周期出现两次极大，拍频为 $\lvert f_1 - f_2 \rvert$ |
| **驻波（Standing Wave）** | 同频率、同波长，**反方向**传播 | $\psi = A\cos(kx - \omega t) - A\cos(-kx - \omega t) = 2A\sin(kx)\sin(\omega t)$ | **空间域**振幅调制；波节（Node）与波腹（Antinode）位置固定，相邻波节间距为 $\lambda / 2$ |

---

## 2 同频简谐波叠加的三种等价方法 (Adding Coherent Waves)

考虑两列同频率 $\omega$、同波数 $k = 2\pi/\lambda$ 的波在观测点叠加：

$$
E_1 = E_{01}\cos(\alpha_1 - \omega t), \qquad E_2 = E_{02}\cos(\alpha_2 - \omega t)
$$

其中总空间相位 $\alpha_i = k x_i + \phi_i$（$x_i$ 为波源到观测点的路程，$\phi_i$ 为初相位）。合成波仍为同频简谐波 $E = E_1 + E_2 = E_0\cos(\alpha - \omega t)$，其振幅平方满足：

$$
E_0^2 = E_{01}^2 + E_{02}^2 + 2E_{01}E_{02}\cos\delta
$$

其中决定叠加结果的**相位差** $\delta \equiv \alpha_2 - \alpha_1$ 为：

$$
\delta = \frac{2\pi}{\lambda}(x_2 - x_1) + (\phi_2 - \phi_1)
$$

| 方法名称 | 所在数学空间 | 核心表达式 | 优缺点 |
| :--- | :--- | :--- | :--- |
| **1. 代数/三角函数法** | $\cos\omega t, \sin\omega t$ 张成的二维希尔伯特空间 | $E_0\cos\alpha = E_{01}\cos\alpha_1 + E_{02}\cos\alpha_2$ <br> $E_0\sin\alpha = E_{01}\sin\alpha_1 + E_{02}\sin\alpha_2$ | 直接利用基底线性无关性，但多波叠加时计算最繁琐 |
| **2. 复振幅法** | 一维复平面 $\mathbb{C}^1$ | $\tilde{E} = \big(E_{01}e^{i\alpha_1} + E_{02}e^{i\alpha_2}\big)e^{-i\omega t}$ <br> $E_0^2 = \big(E_0 e^{i\alpha}\big)^*\big(E_0 e^{i\alpha}\big)$ | **解析推导最简洁**，在衍射与光栅多缝求和中极其强大 |
| **3. 相量法（Phasor）** | 二维实矢量空间 $\mathbb{R}^2$ | $\vec{E}_i = (E_{0i}\cos\alpha_i)\hat{x} + (E_{0i}\sin\alpha_i)\hat{y}$ <br> $\vec{E} = \vec{E}_1 + \vec{E}_2$（余弦定理求模） | 几何图像直观，适合多列波数值合成（见 **P9-2**）与单缝衍射 |

* **光强与干涉项**：实验观测到的光强 $I$ 是电场平方的**时间平均值**，$I = \langle E^2 \rangle \propto E_0^2$（代表单位时间单位面积传输的平均能量）。表达式中的交叉项 $2E_{01}E_{02}\cos\delta$ 即**干涉项（Interference term）**。
  * **相长干涉（Constructive）**：$\delta = 2m\pi \ (m \in \mathbb{Z}) \implies E_0^2 = (E_{01} + E_{02})^2$；等振幅时 $E_0^2 = 4E_{01}^2$（光强为单束的 **4 倍**）。
  * **相消干涉（Destructive）**：$\delta = (2m + 1)\pi \ (m \in \mathbb{Z}) \implies E_0^2 = (E_{01} - E_{02})^2$；等振幅时 $E_0^2 = 0$（完全变暗）。

### 2.1 自然光与产生稳定干涉的条件

普通热光源（如两根白炽灯丝）发出的光是**非相干光（Incoherent light）**：大量原子各自随机、独立地辐射极短波列（持续约纳秒量级），各点相位差迅速随机跳变，干涉项在人眼/探测器的观测时间尺度内被平均为零，屏幕呈现均匀照明。

要观察到清晰稳定的干涉图样，两束光须满足：

1. **频率（几乎）相同**：否则相位差 $\delta$ 随时间线性变化，干涉条纹会在检测时间内被平均抹平；
2. **相位差保持恒定（相干性 Coherence）**：允许存在非零初相位差，但必须不随时间随机变化（激光器出现前，难以用两个独立光源产生稳定干涉）；
3. **振幅相近/相等（衬比度最高）**：回答课件“Why?”——条纹可见度（对比度）定义为 $V = \frac{I_{\max} - I_{\min}}{I_{\max} + I_{\min}} = \frac{2E_{01}E_{02}}{E_{01}^2 + E_{02}^2}$；由均值不等式知当且仅当 $E_{01} = E_{02}$ 时 $V = 1$（暗纹光强降为零，明暗对比最鲜明）。

---

## 3 杨氏双缝干涉实验 (Young's Double-Slit Experiment, 1801)

![杨氏双缝干涉与远场光程差](assets/17/double_slit_geometry.svg)

*图 17.1　杨氏双缝干涉光路与远场光程差 ΔL ≈ d sinθ*


* **前置单缝 $S_0$ 的作用**：现实普通光源在空间上是非相干的。在双缝屏 $B$ 之前加一道窄单缝 $S_0$（基于惠更斯原理，孔径小于或接近波长时波向前散开），可制备出**空间相干**的波阵面，使 $S_1$ 和 $S_2$ 被同一波阵面同相位照明（现代实验可直接用激光平面波替代 $S_0$）。
* **远场光程差与相位差**：设双缝间距为 $d$，双缝到屏幕距离为 $D$（满足远场条件 $d \ll D$），屏幕上某点 $P$ 的角位置为 $\theta$（垂直偏移 $y$）：

$$
\Delta L = r_1 - r_2 = d\sin\theta, \qquad \delta_2 = 2\beta = k\Delta L = \frac{2\pi d}{\lambda}\sin\theta
$$

* **光强分布**：令 $L = (r_1 + r_2)/2 = \sqrt{D^2 + y^2}$，则 $E_1 = E_0\cos(kL + \beta - \omega t)$，$E_2 = E_0\cos(kL - \beta - \omega t)$。因单缝光强 $I_1 = \langle E_1^2 \rangle = \frac{1}{2}E_0^2$，叠加后时间平均光强为：

$$
I = E_0^2\big[1 + \cos(2\beta)\big] = 2E_0^2\cos^2\beta = I_{\max}\cos^2\beta, \qquad \beta = \frac{\pi d}{\lambda}\sin\theta
$$

  其中 $I_{\max} = 4I_1 = 2E_0^2$（若忽略时间平均系数 $1/2$，则 $I \propto 2E_0^2[1 + \cos(2\beta)]$）。

* **明暗条纹条件与条纹间距**（$m = 0, \pm 1, \pm 2, \dots$）：
  * **明纹（Bright fringes）**：$\Delta L = d\sin\theta = m\lambda$；
  * **暗纹（Dark fringes）**：$\Delta L = d\sin\theta = \left(m + \dfrac{1}{2}\right)\lambda$；
  * **小角近似（$y \ll D \implies \sin\theta \approx \tan\theta = y/D$）**：相邻明纹（或暗纹）间距 $\Delta y = \dfrac{\lambda D}{d}$。

---

### 3.1 双缝一缝加盖薄透明片导致的条纹平移（对应 P9-1）

若在杨氏双缝中的**其中一条缝**前覆盖一层厚度为 $t$、折射率为 $n$ 的透明薄片（如云母片，置于空气 $n_0 = 1$ 中），该束光穿过薄片时比同等厚度的空气多积累了额外光程：

$$
\Delta L_{\text{film}} = nt - t = (n - 1)t
$$

* **中央亮纹移动方向与级数**：新的零总光程差位置满足 $d\sin\theta = (n - 1)t$，因此**整套干涉条纹向盖有薄片的那一侧平移**；原屏中心（$\theta = 0$）被原先的第 $m$ 级亮纹占据，满足：

$$
(n - 1)t = m\lambda
$$

* **条纹间距不变**：因为额外光程 $(n - 1)t$ 是常数、与屏幕位置 $y$ 无关，**相邻明/暗纹间距 $\Delta y = \dfrac{\lambda D}{d}$ 保持不变**。

---

## 4 薄膜干涉与牛顿环 (Thin-Film Interference & Newton's Rings)

### 4.1 反射相位突变（半波损失）与介质内波长

![三层薄膜反射干涉与半波损失](assets/17/thin_film_interference.svg)

*图 17.2　三层薄膜反射光路及两界面的相位突变点*


光在两种折射率不同的介质界面发生反射或折射时：

* **折射（透射）**：**无**附加相位突变（$0$）。
* **从光密射向光疏（Off lower index，$n_{\text{inc}} > n_{\text{ref}}$）反射**：**无**附加相位突变（$0$）。
* **从光疏射向光密（Off higher index，$n_{\text{inc}} < n_{\text{ref}}$）反射**：产生 **$\lambda/2$（即 $\pi$ rad，半个波长）的附加相位突变（半波损失）**。
* **介质内波长缩短**：设真空波长为 $\lambda$，折射率为 $n_2$ 的薄膜内波长为 $\lambda_2 = \dfrac{v_2}{f} = \dfrac{\lambda}{n_2}$，故垂直入射（$\theta \approx 0$）时往返几何路程 $2L$ 对应的光程差为 $2n_2 L$。

### 4.2 一般三层薄膜（$n_1 \mid n_2 \mid n_3$）反射与透射条件总表

下表总结了**垂直入射**时，薄膜厚度 $L$、折射率 $n_2$ 与明暗条纹的判据（$m = 0, 1, 2, \dots$）：

| 折射率排列关系 | 相对反射相移（半波损失次数） | **反射光**相长（明） | **反射光**相消（暗） | **透射光**相长（明） / 相消（暗） |
| :--- | :--- | :---: | :---: | :--- |
| **$n_1 < n_2 > n_3$**（如空气–肥皂膜–空气）<br>**$n_1 > n_2 < n_3$**（如玻璃–空气隙–玻璃） | **1 次**（相对相移 $\lambda/2$） | $2n_2 L = \left(m + \dfrac{1}{2}\right)\lambda$ | $2n_2 L = m\lambda$ | 与反射互补（见 **P9-3**）：<br>明：$2n_2 L = m\lambda$；暗：$2n_2 L = \left(m + \dfrac{1}{2}\right)\lambda$ |
| **$n_1 < n_2 < n_3$**（如空气–增透膜–玻璃）<br>**$n_1 > n_2 > n_3$** | **2 次或 0 次**（相对相移 $0$） | $2n_2 L = m\lambda$ | $2n_2 L = \left(m + \dfrac{1}{2}\right)\lambda$ | 与反射互补：<br>明：$2n_2 L = \left(m + \dfrac{1}{2}\right)\lambda$；暗：$2n_2 L = m\lambda$ |

* **极薄薄膜发黑现象（$L \ll \lambda$，如 $L < 0.1\lambda$）**：对于空气中的肥皂膜（$n_1 = n_3 = 1 < n_2$），在重力作用下薄膜顶部越来越薄，当 $2n_2 L \ll \lambda$ 时几何光程差可忽略，两反射光之间仅剩一次半波损失（$\pi$ 相位差），故对**所有波长**均相消干涉，顶部呈现黑色（Regardless of $\lambda$ and intensity）。
* **增透膜（Anti-reflection coating）**：在空气–$\text{MgF}_2$–玻璃（$1 < 1.38 < 1.52$）结构中，两次反射均有半波损失相互抵消，反射暗纹最小厚度为 $L_{\min} = \dfrac{\lambda}{4n_2}$。

!!! tip "半波损失 3 步判定口诀（考场绝不出错）"

    对三层介质 $n_1 \mid n_2 \mid n_3$（垂直入射，求反射光干涉）：

    1. **标界面**：写出上界面折射率对比（$n_1$ vs $n_2$）和下界面折射率对比（$n_2$ vs $n_3$）。
    2. **数「光疏 → 光密」的次数**：每次从低 $n$ 反射回低 $n$ 且对面是高 $n$（$n_{\text{来}} < n_{\text{对方}}$），就多一次半波损失（$\pi$ 相移，等价于额外光程 $+\lambda/2$）。
    3. **算净次数**：
       * **净 1 次**（如空气–水–空气、玻璃–空气–玻璃）：$2n_2 L$ 本身**不带** $\lambda/2$ 时反射**相消**（$2n_2 L = m\lambda$ 暗），带 $\lambda/2$ 时反射**相长**（明）。
       * **净 0 次或 2 次**（如空气–$\text{MgF}_2$–玻璃）：两次相移抵消，**只看纯几何光程差 $2n_2 L$**（$2n_2 L = m\lambda$ 明，$(m+\frac{1}{2})\lambda$ 暗）。

<details markdown="1">
<summary>手算示例：MgF₂ 增透膜最小厚度 & 牛顿环注水半径对比</summary>

**问题 (a)（增透膜）**：在折射率 $n_3 = 1.52$ 的光学玻璃镜片表面镀一层折射率 $n_2 = 1.38$ 的氟化镁（$\text{MgF}_2$）薄膜（置于空气 $n_1 = 1.00$ 中）。为使人眼最敏感的黄绿光 $\lambda = 550\text{ nm}$ 在垂直入射时反射最弱，求薄膜的最小厚度 $L_{\min}$。

**解答 (a)**：

1. **判定半波损失**：$n_1(1.00) < n_2(1.38) < n_3(1.52)$。上界面（空气→$\text{MgF}_2$）是疏→密，有 1 次半波损失；下界面（$\text{MgF}_2$→玻璃）也是疏→密，有 1 次半波损失。净相对半波损失为 **$2 - 2 = 0$**（相互抵消）。
2. **写反射相消条件**（$m = 0, 1, 2, \dots$）：

$$
2n_2 L = \left(m + \frac{1}{2}\right)\lambda
$$

3. **取最小非零厚度 $m = 0$**：

$$
L_{\min} = \frac{\lambda}{4n_2} = \frac{550\text{ nm}}{4 \times 1.38} \approx 99.6\text{ nm}
$$

*(小贴士：由于增透膜专门消除了绿黄光，剩余的红光和蓝紫光反射相对较多，所以优质镀膜镜片看起来常泛紫红色！)*

---

**问题 (b)（牛顿环注水对比）**：将曲率半径 $R = 1.0\text{ m}$ 的平凸透镜放在平板玻璃（两者 $n_g = 1.52$）上，用波长 $\lambda = 600\text{ nm}$ 的单色光垂直照射。求反射光中第 $m = 10$ 级暗环的半径 $r_{10}$：① 空气隙时；② 缝隙中注入水（$n_w = 1.33$）后。

**解答 (b)**：

1. **判定半波损失**：玻璃 → 空气（或水）→ 玻璃，两端均为 $n_g > n_{\text{隙}}$。上界面无半波损失，下界面有 1 次半波损失，净 1 次。因此中心（$L=0$）为暗斑，第 $m$ 级暗环满足 $2n_{\text{隙}} L = m\lambda$。
2. **代入球冠近似 $L \approx \dfrac{r^2}{2R}$**：

$$
2n_{\text{隙}}\frac{r_m^2}{2R} = m\lambda \implies r_m = \sqrt{\frac{m\lambda R}{n_{\text{隙}}}}
$$

3. **数值代入（$m = 10, \ \lambda = 600\times 10^{-9}\text{ m}, \ R = 1.0\text{ m}$）**：
   * 空气隙（$n_{\text{隙}} = 1.00$）：

$$
r_{10,\text{air}} = \sqrt{10 \times 6.00 \times 10^{-7} \times 1.0} = \sqrt{6.00 \times 10^{-6}} \approx 2.449\times 10^{-3}\text{ m} = 2.449\text{ mm}
$$

   * 注水后（$n_{\text{隙}} = 1.33$，因为 $n_w < n_g$，半波损失次数不变，中心仍暗！）：

$$
r_{10,\text{water}} = \frac{r_{10,\text{air}}}{\sqrt{1.33}} = \frac{2.449\text{ mm}}{1.1533} \approx 2.124\text{ mm}
$$

**物理直觉检验**：介质中波长缩短为 $\lambda / n_w$，只需更薄的空气/水层厚度就能凑够 $10$ 个完整波长光程差，因此所有牛顿环都会**整体向中心收缩**。*(思考：若注入的液体折射率大于玻璃折射率 $n_{\text{liq}} > n_g$，半波损失变成 0 或 2 次，中心会反过来变成亮斑！)*

</details>

### 4.3 牛顿环 (Newton's Rings) 半径公式推导（回应课件思考题）

<details markdown="1">
<summary>展开推导：牛顿环的明环与暗环半径（对应课件 p. 35）</summary>

![牛顿环空气层厚度几何推导](assets/17/newtons_rings.svg)

*图 17.3　牛顿环装置与空气隙厚度近似关系 r² ≈ 2Rd*


将曲率半径为 $R$ 的平凸透镜置于平板玻璃上，两者之间形成中心厚度为零、向外逐渐增厚的**空气薄膜**（$n_{\text{air}} \approx 1 < n_{\text{glass}}$）。

1. **几何厚度 $t(r)$**：在距接触中心水平距离为 $r$ 处，由直角三角形勾股定理（斜边为 $R$，两直角边为 $R - t$ 和 $r$）：

$$
R^2 = (R - t)^2 + r^2 = R^2 - 2Rt + t^2 + r^2 \implies 2Rt - t^2 = r^2
$$

   由于空气隙极薄（$t \ll R$），略去二阶小项 $t^2$，得：

$$
t \approx \frac{r^2}{2R} \implies 2t \approx \frac{r^2}{R}
$$

2. **判断反射光的半波损失**：
   * 上表面（玻璃 → 空气）反射：由光密射向光疏，相移为 **$0$**；
   * 下表面（空气 → 玻璃）反射：由光疏射向光密，相移为 **$\lambda / 2$**（1 次半波损失）。
3. **反射干涉明暗环半径**（$m = 0, 1, 2, \dots$）：
   * **暗环（相消）**：$2t = m\lambda \implies \dfrac{r^2}{R} = m\lambda \implies$

$$
r_{\text{dark}} = \sqrt{m\lambda R} \qquad (m = 0 \text{ 给出中心为暗斑！})
$$

   * **明环（相长）**：$2t = \left(m + \dfrac{1}{2}\right)\lambda \implies \dfrac{r^2}{R} = \left(m + \dfrac{1}{2}\right)\lambda \implies$

$$
r_{\text{bright}} = \sqrt{\left(m + \frac{1}{2}\right)\lambda R}
$$

   *(注：越向外圆环间距越密；若在缝隙中充入折射率为 $n$ 的液体且 $n < n_{\text{glass}}$，则将 $\lambda$ 替换为 $\lambda/n$；若从**透射光**观察，明环与暗环位置互换，中心为亮斑。)*

</details>

---

## 5 课后作业重点精解 (Homework 09: P9-1 ～ P9-3)

!!! tip "作业章节对应说明"
    `homework09_25.pdf` 中，**P9-1**（双缝加薄云母片）、**P9-2**（三相量叠加）和**P9-3**（劈尖薄膜透射干涉）对应本章；**P9-4**（单缝衍射次极大）对应第 18 章；**P9-5**（双缝衍射+干涉读图）和 **P9-6**（三缝光栅公式推导）对应第 19 章，将在后续两章展开。

<details markdown="1">
<summary>P9-1: 双缝一缝覆盖云母片引起条纹移动</summary>

**题目**：在杨氏双缝干涉装置的一条缝上覆盖一片薄云母片（折射率 $n = 1.58$）。屏幕中央原本为中央明纹（$m = 0$），现被原来的第 7 级侧明纹（$m = 7$）占据。若光在空气中的波长 $\lambda = 550\text{ nm}$，求云母片的厚度 $t$。

---

**解答**：

1. 放置厚度为 $t$ 的云母片后，光线穿过该厚度的光程由空气中的 $t$ 变为云母片中的 $nt$，引入的**额外光程差**（等效相位延迟）为：

$$
\Delta_{\text{OPL}} = nt - t = (n - 1)t
$$

   （等价地，云母片内包含的波数减去同厚度空气内包含的波数：$\frac{t}{\lambda/n} - \frac{t}{\lambda} = \frac{(n - 1)t}{\lambda}$。）

2. 屏幕中央点（几何路程差为零）现对应原来的第 $m = 7$ 级明纹，说明该额外光程差恰好等于 $7$ 个波长：

$$
(n - 1)t = m\lambda
$$

3. 代入数值求解：

$$
t = \frac{m\lambda}{n - 1} = \frac{7 \times 550\text{ nm}}{1.58 - 1} = \frac{3850\text{ nm}}{0.58} \approx 6.64 \times 10^3\text{ nm} = \mathbf{6.64\text{ }\mu\text{m}}
$$

   （按 $n - 1 = 0.58$ 两位有效数字保留为 $6.6\text{ }\mu\text{m}$；干涉条纹整体向被云母片覆盖的那条缝一侧移动。）

</details>

<details markdown="1">
<summary>P9-2: 使用相量法叠加三个同频正弦波</summary>

**题目**：用相量法（phasor method）叠加 $y_1 = 10\sin\omega t$，$y_2 = 15\sin(\omega t + 30^\circ)$ 和 $y_3 = 5.0\sin(\omega t - 45^\circ)$。

---

**解答**：
以初相为 $0^\circ$ 的 $y_1$ 为参考方向（设为 $t = 0$ 时的水平 $+x$ 轴，逆时针为相位超前；每个相量在竖直轴上的投影即为对应正弦函数值）。三支相量的直角坐标分量分别为：

* **相量 1**（模 $10$，角 $0^\circ$）：

$$
y_{1x} = 10\cos 0^\circ = 10.000, \qquad y_{1y} = 10\sin 0^\circ = 0.000
$$

* **相量 2**（模 $15$，角 $+30^\circ$）：

$$
y_{2x} = 15\cos 30^\circ = \frac{15\sqrt{3}}{2} \approx 12.990, \qquad y_{2y} = 15\sin 30^\circ = 7.500
$$

* **相量 3**（模 $5.0$，角 $-45^\circ$）：

$$
y_{3x} = 5.0\cos(-45^\circ) = \frac{5\sqrt{2}}{2} \approx 3.536, \qquad y_{3y} = 5.0\sin(-45^\circ) = -\frac{5\sqrt{2}}{2} \approx -3.536
$$

将分量相加得合相量 $\vec{y}_m = (y_{mx}, y_{my})$：

$$
y_{mx} = 10.000 + 12.990 + 3.536 = 26.526, \qquad y_{my} = 0.000 + 7.500 - 3.536 = 3.964
$$

求合相量的模（合振幅）与初相角：

$$
y_m = \sqrt{y_{mx}^2 + y_{my}^2} = \sqrt{(26.526)^2 + (3.964)^2} = \sqrt{703.62 + 15.72} \approx \mathbf{26.8}
$$

$$
\phi = \arctan\left(\frac{y_{my}}{y_{mx}}\right) = \arctan\left(\frac{3.964}{26.526}\right) = \arctan(0.1495) \approx \mathbf{8.50^\circ} \quad (\approx 0.148\text{ rad})
$$

因 $y_{mx} > 0, \ y_{my} > 0$，合相量位于第一象限。因此叠加结果为：

$$
y = y_1 + y_2 + y_3 \approx \mathbf{26.8\sin(\omega t + 8.50^\circ)}
$$

</details>

<details markdown="1">
<summary>P9-3: 劈尖薄膜的透射干涉厚度变化量</summary>

**题目**：波长 $\lambda = 630\text{ nm}$ 的宽光束垂直入射（与膜表面成 $90^\circ$）到一块折射率 $n = 1.50$ 的薄劈尖膜上。**透射光（Transmission）**沿薄膜长度方向形成 10 条亮纹和 9 条暗纹。求薄膜从左到右的厚度变化量 $\Delta L$。

---

**解答**：

1. **分析透射干涉的相位差（注意本题看的是透射，不是反射！）**：
   * 直接透射光 $t_1$：空气 → 薄膜 → 空气，两次折射均无半波损失（相对相移 $0$）；
   * 经薄膜内部上下界面各反射一次后再透射出的光 $t_2$：两次内部反射均为从光密介质（$n = 1.50$）射向光疏介质（空气 $n_{\text{air}} \approx 1$），**两次反射相移均为 $0$**；
   * 几何光程差：$\Delta_{\text{OPL}} = 2nL$。
   * 因此，透射光相长（亮纹）与相消（暗纹）条件为（$m = 0, 1, 2, \dots$）：

$$
\text{亮纹：} 2nL = m\lambda, \qquad \text{暗纹：} 2nL = \left(m + \frac{1}{2}\right)\lambda
$$

2. **求相邻亮纹对应的厚度差**：

$$
\Delta L_{\text{adj}} = \frac{\lambda}{2n} = \frac{630\text{ nm}}{2 \times 1.50} = 210\text{ nm}
$$

3. **根据“10 亮 9 暗”计算总厚度变化**：
   10 条亮纹与夹在其间的 9 条暗纹按 `亮-暗-亮-…-暗-亮` 交替排列，从第 1 条亮纹（级次 $m_1$）到第 10 条亮纹（级次 $m_1 + 9$）共跨越 $\Delta m = 10 - 1 = 9$ 个级次间隔：

$$
\Delta L = L_{\text{right}} - L_{\text{left}} = \frac{9\lambda}{2n} = 9 \times 210\text{ nm} = 1890\text{ nm} = \mathbf{1.89\text{ }\mu\text{m}}
$$

   *（严谨说明：若薄膜左、右边界不恰好落在亮纹中心，而是各自向外延伸不足半个条纹间距但又尚未出现第 10 条暗纹，则严格范围为 $9\frac{\lambda}{2n} \le \Delta L < 10\frac{\lambda}{2n}$，即 $1.89\text{ }\mu\text{m} \le \Delta L < 2.10\text{ }\mu\text{m}$；标准教材按两端取第 1 与第 10 条亮纹中心计算，结果为 **$1.89\text{ }\mu\text{m}$**。）*

</details>
