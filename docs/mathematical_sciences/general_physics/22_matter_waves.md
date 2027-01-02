# Chapter 22: Matter Waves（物质波与波粒二象性）

!!! abstract
    General Physics II | 第二十二章课堂与教材整合笔记
    
    参考：
    
    - 课堂课件 `lecture22(1).pdf`: *Matter Waves*（Xin Lu / Gentaro Watanabe）
    - 配套教材 `quantum part textbook.pdf`, Chapter 2: *Wave-Particle Duality*（Xin Wan）
    - 延伸阅读：Halliday, Resnick & Krane, Chapter 46: *The Nature of Matter*；Feynman, *The Feynman Lectures on Physics*, Vol. III, Ch. 1: *Quantum Behavior*；R. P. Feynman, *QED* (1985)
    - 对应作业：`homework10_25.pdf`（P10-7 ～ P10-8）

## 0 本章在解决什么问题？（衔接与直觉地图）

第 21 章发现「原本以为是波的光，其实有粒子性」；德布罗意大胆对称地追问：**「那原本以为是粒子的电子，会不会其实也有波动性？」** 答案是肯定的，而且一切微观粒子都是**概率波**。

* **整章最颠覆直觉的三件事**：
  1. 即使把电子**一颗一颗**射过双缝，积累足够多后依然出现干涉条纹——说明单个电子自身同时带着两缝的**概率幅**；
  2. 概率幅**必须是复数**（带相位），否则只能正正相加，永远不可能相消成暗纹；
  3. 位置和动量天生不可能同时无限精确（$\Delta x \Delta p_x \ge \hbar/2$），这是波的傅里叶本质，而非仪表不够精密。
* **学习路线**：光的概率波诠释 → 德布罗意关系与电子衍射实验 → 概率幅三条规则与 Which-Way → 不确定度原理 → 自由粒子波包与群速度。

---

## 1 光的概率波诠释 (Light as a Probability Wave)

### 1.1 双缝干涉的两种版本与核心困惑

在经典波动理论中，光传播时是展开在空间中的波（可发生干涉和衍射，且干涉是**非定域现象**——总能量守恒，只是从暗纹位置重新分配到亮纹位置）；而在第 21 章的光电效应中，光发射和吸收时又表现为局域点上的光子。

* **标准双缝实验（Thomas Young, 1801）**：在观察屏 $C$ 上放置一个微型光电探测器 $D$，每次吸收一个光子就发出一次“咔哒”声。实验发现：
  * 探测器响应时刻在时间上完全随机，无法预测下一个光子何时到达；
  * 缓慢上下移动 $D$，**单位时间点击率的分布精确复现经典干涉条纹的明暗极大与极小**。
* **单光子双缝实验（G. I. Taylor, 1909，由 J. J. Thomson 发起）**：使用多层熏黑玻璃将光源减弱到“如同在略超一英里外燃烧的蜡烛”，保证任意时刻整个干涉区最多只有一个光子，持续曝光三个月（课件表述为数月），**屏幕上依然逐渐累积出完整的干涉条纹**。
  * 这彻底排除了“不同光子之间相互干涉”的可能；正如狄拉克（P. A. M. Dirac）的名言：**“每个光子只与它自己发生干涉。”**

### 1.2 光作为概率波的定量联系

双缝实验迫使我们采用概率波图像来统一光的波动性与粒子性：

1. 光在光源处以**光子**形式产生；
2. 在探测器处以**光子**形式被吸收；
3. 在光源与探测器之间作为**概率波（Probability wave）**传播，形成“概率条纹”。

对面积为 $A$、接收单色光（频率 $\nu$、电场振幅 $E_m$）的光电探测器，光强与每秒抵达（即被探测到）的光子数分别为：

$$I = \frac{1}{2}\epsilon_0 E_m^2 c, \qquad \frac{dN}{dt} = \frac{IA}{h\nu} = \frac{\epsilon_0 E_m^2 A c}{2h\nu}$$

因此，在空间某点小体积元内探测到光子的相对概率密度正比于 $I \propto \lvert E_m\rvert^2$，**净电场振幅 $E_m$ 可诠释为概率幅（Probability amplitude）**。

---

## 2 德布罗意物质波与实验证据 (De Broglie Hypothesis & Matter Waves)

### 2.1 德布罗意关系（1924）与非相对论电子波长

既然光波能表现出粒子性（光子动量 $p = h/\lambda$），路易·德布罗意（Louis de Broglie）在 1924 年提出对称假设：**任何运动的实物粒子（如电子、质子、中子乃至分子）都伴随物质波**，其**德布罗意波长**为：

$$\lambda = \frac{h}{p}$$

对于非相对论电子（动能 $E_K \ll m_e c^2 \approx 511\text{ keV}$），由 $E_K = \dfrac{p^2}{2m_e}$ 得：

$$\lambda = \frac{h}{\sqrt{2m_e E_K}} = \frac{hc}{\sqrt{2(m_e c^2)E_K}}$$

* **算例（电子束光刻分辨率，教材 §2.2）**：将电子加速到动能 $E_K = 10\text{ keV}$：

$$\lambda = \frac{12400\text{ eV}\cdot\text{Å}}{\sqrt{2 \times 511{,}000\text{ eV} \times 10{,}000\text{ eV}}} \approx 0.12\text{ Å}$$

  远小于可见光/极紫外光刻波长，因此电子束光刻（E-beam lithography）的分辨率几乎不受原子尺度衍射限制。

### 2.2 物质波关键实验里程碑对比

| 实验类型 | 代表工作 / 年份 | 核心现象与结论 |
| :--- | :--- | :--- |
| **多晶铝靶衍射** | PSSC 演示（电子 vs. X 射线） | 将电子加速到与 X 射线具有**相同德布罗意波长 $\lambda$**，二者穿过铝微晶靶后给出**完全相同的同心圆衍射环**；电子与中子衍射现广泛用于测定固体/液体及表面原子结构 |
| **电子双缝干涉** | Claus Jönsson (1961) | 首次在电子版杨氏双缝实验中观测到清晰干涉条纹，直接验证德布罗意假设 |
| **单电子双缝累积** | A. Tonomura 等, Hitachi (*Am. J. Phys.* **57**, 117, 1989) | 利用电子双棱镜每次只放行一个电子，屏幕逐点闪烁记录；起初杂乱无章，累积后浮现清晰条纹——**排除电子相互碰撞干涉的可能**（现代电镜再现见 Tavabi et al., *Sci. Rep.* **9**, 10458, 2019） |
| **大粒子与分子干涉** | $\text{I}_2$ (1994)；$\text{C}_{60}, \text{C}_{70}$ (1999) | 除质子、中子、原子外，碘分子 $\text{I}_2$ 与富勒烯（巴基球）$\text{C}_{60}, \text{C}_{70}$ 同样展示了量子干涉效应 |

---

!!! tip "为什么概率幅 $\psi$ 必须是复数？（一个极简直觉）"

    * 如果 $\psi$ 只是非负实概率 $P$，那双缝打开后只能 $P_{12} = P_1 + P_2$，永远只会越加越亮，不可能出现「两缝都开反而某些地方打不到电子」的**暗纹**。
    * 就算退一步允许 $\psi$ 是**正负实数**，那一个自由粒子平面波 $\cos(kx - \omega t)$ 的概率密度 $|\psi|^2 = \cos^2(kx - \omega t)$ 也会在空间里出现一串周期性零点——可是自由电子在真空里处处等价，不应该凭空偏好某些位置！
    * 只有采用**复指数** $\psi(x, t) = e^{i(kx - \omega t)} = \cos(kx-\omega t) + i\sin(kx-\omega t)$，才同时做到两件看似矛盾的事：① 模方 $|\psi|^2 = \cos^2 + \sin^2 \equiv 1$ 处处均匀；② 内部携带不断旋转的**相位** $(kx - \omega t)$，两束波相遇时就能通过 $2\operatorname{Re}(\psi_1^*\psi_2)$ 完美实现相长与相消！

<details markdown="1">
<summary>手算示例：宏观棒球 vs 100 eV 电子的德布罗意波长对比</summary>

**题目**：计算下列两个物体的德布罗意波长 $\lambda = h / p$，并判断它们能否通过典型狭缝或晶体发生可观测的衍射：

1. 一颗质量 $m = 0.145\text{ kg}$、以 $v = 40.0\text{ m/s}$ 飞行的棒球；
2. 一个经 $V = 100\text{ V}$ 加速电压静止加速（动能 $K = 100\text{ eV}$）的电子。

**分步演算**：

1. **宏观棒球**：

$$
p_{\text{ball}} = mv = 0.145 \times 40.0 = 5.80\text{ kg}\cdot\text{m/s}
$$

$$
\lambda_{\text{ball}} = \frac{h}{p_{\text{ball}}} = \frac{6.626 \times 10^{-34}\text{ J}\cdot\text{s}}{5.80\text{ kg}\cdot\text{m/s}} \approx \mathbf{1.14 \times 10^{-34}\text{ m}}
$$

   对比原子核尺度（$\sim 10^{-15}\text{ m}$），棒球波长还要小 **19 个数量级**！地球上没有任何狭缝能逼近这个尺寸，所以宏观物体永远只表现为经典粒子轨迹。

2. **$100\text{ eV}$ 电子**（先判非相对论：$K = 100\text{ eV} \ll m_e c^2 = 511\text{ keV}$，可用 $p = \sqrt{2m_e K}$）：

$$
p_e = \sqrt{2 \times (9.109 \times 10^{-31}\text{ kg}) \times (100 \times 1.602 \times 10^{-19}\text{ J})} \approx 5.402 \times 10^{-24}\text{ kg}\cdot\text{m/s}
$$

$$
\lambda_e = \frac{h}{p_e} = \frac{6.626 \times 10^{-34}}{5.402 \times 10^{-24}} \approx 1.226 \times 10^{-10}\text{ m} = \mathbf{1.226\text{ Å}}
$$

   *(速算口诀：非相对论电子经 $V$ 伏特加速后，直接用 $\lambda_e \approx \dfrac{12.26}{\sqrt{V}}\text{ Å}$！代入 $V = 100$ 秒得 $1.226\text{ Å}$。)*

**物理直觉检验**：$1.226\text{ Å}$ 恰好与镍晶体原子面间距（$\sim 1\text{–}2\text{ Å}$）同一量级，所以把晶体当成「天然原子光栅」就能轻松看到电子衍射峰（这正是戴维孙-革末实验！）——也解释了为什么电子显微镜分辨率能远超光学显微镜。

</details>

## 3 概率幅的三条规则与路径观测 (Rules for Probability Amplitude)

电子等微观粒子**像粒子一样一颗颗到达探测器，其到达位置的统计概率又像波的光强一样分布**。为同时刻画这两种属性，量子力学引入复值**概率幅（波函数）$\psi(\vec{r}, t)$**，遵循三条核心规则：

### 3.1 经典粒子 vs. 量子概率幅叠加对比

![双缝电子概率分布：干涉 vs 路径观测](assets/22/double_slit_probability.svg)

*图 22.1　电子双缝实验：无路径探测干涉条纹 vs. 路径探测概率相加*


| 规则 / 物理情景 | 经典牛顿粒子 | 量子微观粒子（概率幅规则） |
| :--- | :--- | :--- |
| **规则 1：单路径概率** | 粒子落在屏幕某处的概率 $P_1, P_2$ 非负叠加 | $\psi$ 必须为**复函数**；探测概率密度为 $P \propto \lvert\psi\rvert^2 = \psi^*\psi$。自由平面波为 $\psi(\vec{r}, t) = e^{i(\vec{k}\cdot\vec{r} - \omega t)}$（$\vec{p}=\hbar\vec{k}, \ E=\hbar\omega$） |
| **规则 2：双缝全开（未测路径）** | 粒子只过一缝，不知另一缝存在：<br>$P_{12} = P_1 + P_2$（无条纹） | 先加**概率幅**再取模方：<br>$\psi_{12} = \psi_1 + \psi_2$，$P_{12} = \lvert\psi_1\rvert^2 + \lvert\psi_2\rvert^2 + \underbrace{2\operatorname{Re}(\psi_1^*\psi_2)}_{\text{干涉项}}$（出现条纹） |
| **规则 3：路径观测（Which-Way）** | 照明观察不影响弹丸宏观分布 | 用光子判断粒子穿过哪条缝后，**干涉条纹完全消失**，退化为经典和：<br>$P_{12}' = \lvert\psi_1\rvert^2 + \lvert\psi_2\rvert^2$ |

### 3.2 为何“看一眼”就会破坏干涉？（Which-Way Experiment）

在双缝后放置光源，试图分辨电子究竟通过了哪条缝（间距为 $d$）：

1. 由波动光学分辨极限，要求照明光波长 **$\lambda < d$**；
2. 根据德布罗意/光子动量公式，该光子携带动量 **$p > h / d$**；
3. 光子散射电子时，传递给电子的动量扰动大小不确定，足以将原本精巧的相对相位关系（从而干涉条纹）彻底抹平。

!!! warning "关键物理警示（Caveat，课件 p. 23）"
    虽然上述“光子看电子”的理想实验直观展示了不确定度原理，但**海森堡不确定度原理并非仅仅由测量动作的机械扰动引起，而是物质内禀波动性的数学必然结果**——即便不执行任何测量，量子对象自身的状态依然受该不等式约束。

---

## 4 海森堡不确定度原理 (Heisenberg's Uncertainty Principle)

### 4.1 位置-动量不确定度不等式（1927）

不能同时以无限精度确定微观粒子的位置分量与对应的动量分量；以多次重复测量的**标准差**（spread）衡量不确定度：

$$\Delta x \cdot \Delta p_x \ge \frac{\hbar}{2}, \qquad \Delta y \cdot \Delta p_y \ge \frac{\hbar}{2}, \qquad \Delta z \cdot \Delta p_z \ge \frac{\hbar}{2}$$

*(课程记号差异提示：在 `lecture22(1).pdf` p. 24 中写作量级形式 $\Delta x\cdot\Delta p_x \ge \hbar$，而在 `quantum part textbook.pdf` pp. 18、20 与 `lecture23(2).pdf` p. 16 中写作严格标准差下界 $\Delta x\cdot\Delta p_x \ge \hbar/2$；量级估算时二者均可使用，严格推导与高斯波包最小不确定态以 $\hbar/2$ 为准。)*

### 4.2 先测 $p_x$ 再测 $x$，是否违反不确定度原理？

常见疑问：“如果我先精确测出 $p_x$，紧接着再精确测出 $x$，岂不是同时知道了两者？”
**答案是不能**——因为第二次测位置必然彻底破坏第一次测得的动量值：

1. **先精确测定动量 $p_x = \hbar k$（$\Delta p_x = 0$）**：波函数处于平面波本征态 $\psi(x, t) = e^{i(kx - \omega t)}$，空间概率密度 $\lvert\psi\rvert^2 = 1$ 处处均匀，故 **$\Delta x = \infty$**，不违反原理。
2. **随后在 $x_0$ 处精确测到电子（$\Delta x = 0$）**：波函数瞬间坍缩为狄拉克 $\delta$ 函数 **$\psi(x) = \delta(x - x_0)$**（满足 $\int_{-\infty}^{\infty}\delta(x-x_0)\,dx = 1$）。此时动量分布由其傅里叶变换给出，所有动量值的出现概率均等，即 **$\Delta p_x = \infty$**，先前的动量值已完全失效，依然不违反原理。

<details markdown="1">
<summary>展开剖析：为何平面波必须是复指数 $e^{i(kx-\omega t)}$？$\delta$ 函数的傅里叶变换</summary>

1. **排除实三角函数 $\sin kx$ 与 $\cos kx$**：若用实数函数描述具有单一波数 $k$（即确定动量 $p_x = \hbar k$）的自由粒子，其概率密度为 $\sin^2(kx)$ 或 $\cos^2(kx)$，会在空间中周期性地出现零点（波节）和波腹，与“动量完全确定时粒子在空间任何位置被发现的概率均相同”相矛盾。改用复指数波函数并结合欧拉公式：

$$\psi(x, t) = e^{i(kx - \omega t)} = \cos(kx - \omega t) + i\sin(kx - \omega t)$$

   其模平方 $\lvert\psi(x, t)\rvert^2 = \cos^2(kx - \omega t) + \sin^2(kx - \omega t) = 1$ 恰好处处恒定，同时保留波长 $\lambda = 2\pi/k$ 的振荡相位信息。

2. **$\delta(x - x_0)$ 的动量空间表示（傅里叶变换）**：

$$\tilde{\psi}(p) = \frac{1}{\sqrt{2\pi\hbar}}\int_{-\infty}^{\infty} \delta(x - x_0) e^{-ipx/\hbar}\,dx = \frac{1}{\sqrt{2\pi\hbar}} e^{-ipx_0/\hbar}$$

   其模长 $\lvert\tilde{\psi}(p)\rvert = \dfrac{1}{\sqrt{2\pi\hbar}}$ 为**与 $p$ 无关的常数**（课件与教材简述为 $\mathcal{F}[\delta] = \text{constant}$），故所有动量 $p$ 的概率密度 $\lvert\tilde{\psi}(p)\rvert^2$ 相等，对应 $\Delta p_x = \infty$。

</details>

---

## 5 自由粒子波包初探：相速度与群速度 (Wave Packet — 教材 §2.5)

![波包的相速度与群速度](assets/22/wave_packet_vg_vp.svg)

*图 22.2　自由粒子波包：高频波纹相速度 vp 与包络群速度 vg*


单色平面波 $\psi(x, t) = Ae^{i(kx - \omega t)}$（其中 $\omega = \dfrac{E}{\hbar} = \dfrac{\hbar k^2}{2m}$）虽然满足 $p = \hbar k$，但不能直接代表一个真实的经典自由粒子，原因有二：

1. **相速度仅为经典速度的一半**：

$$v_{\text{ph}} = \frac{\omega}{k} = \frac{\hbar k}{2m} = \sqrt{\frac{E}{2m}} = \frac{1}{2}v_{\text{cl}} \qquad \left(v_{\text{cl}} = \sqrt{\frac{2E}{m}}\right)$$

2. **波函数不可归一化**：

$$\int_{-\infty}^{\infty}\lvert\psi(x)\rvert^2\,dx = \lvert A\rvert^2 \int_{-\infty}^{\infty} 1\,dx = \infty$$

**解决方案——构建波包（Wave Packet）**：将一系列波数 $k$ 略有差异的平面波按权重 $\phi(k)$（通常取高斯函数）连续叠加：

$$\Psi(x, t) = \frac{1}{\sqrt{2\pi}}\int_{-\infty}^{\infty} \phi(k) e^{i\left(kx - \frac{\hbar k^2}{2m}t\right)}\,dk$$

* **局域化与不确定度**：叠加的平面波 $k$ 范围（$\Delta k = \Delta p/\hbar$）越宽，空间波包宽度 $\Delta x$ 越窄，满足 $\Delta x \Delta p \ge \hbar/2$。
* **群速度与经典粒子速度一致**：波包**包络峰值**的传播速度称为**群速度（Group velocity）**：

$$v_g = \frac{d\omega}{dk} = \frac{d}{dk}\!\left(\frac{\hbar k^2}{2m}\right) = \frac{\hbar k}{m} = \frac{p}{m} = \sqrt{\frac{2E}{m}} = v_{\text{cl}}$$

*(注：波包与时间演化将在第 23 章结合薛定谔方程进一步展开。)*

---

!!! note "直觉补充：为什么自由电子的波包会「越走越宽」（波包色散）？"

    对比真空中的**光波包**与**自由电子波包**：

    * 光满足**线性色散** $\omega = ck$，所有频率成分的相速度 $v_{\text{ph}} = c$ 和群速度 $v_g = c$ 完全相等，齐步走，波包形状永远不散。
    * 自由电子满足**二次色散** $\omega = \dfrac{\hbar k^2}{2m}$，不同波数 $k$ 的成分跑得快慢不一样（$k$ 大的高频成分跑得更快，$k$ 小的跑得慢！）。就像一群起跑速度略有差异的选手一起出发，队伍中心（群速度 $v_g = \hbar k_0/m = v_{\text{cl}}$）照常按牛顿力学匀速前进，但队伍本身会随时间越拉越散——这就是**波包展宽（Dispersion）**。这在下一章中对应薛定谔方程 $\partial_t\psi \propto i\partial_x^2\psi$ 的扩散特性。

## 6 课后作业重点精解 (Homework 10: P10-7 & P10-8)

<details markdown="1">
<summary>P10-7: 分辨 10 pm 原子内部细节：电子显微镜 vs. 光学显微镜所需能量</summary>

**题目（原题直译）**：显微镜的极限分辨本领受所用波长限制（最小可分辨尺度约等于波长 $\lambda$）。假设想“看清”直径为 $100\text{ pm}$ 的原子内部，需要分辨约 **$\lambda = 10\text{ pm}$** 的宽度。求：

- **(a)** 若使用**电子显微镜**，所需电子的最小动能是多少？
- **(b)** 若使用**光学（电磁波）显微镜**，所需光子的最小能量是多少？
- **(c)** 哪种显微镜更切实可行？为什么？

**解题思路**：两者波长同取 $\lambda = 10\text{ pm}$，但光子能量与 $1/\lambda$ 成正比（$E_\gamma = hc/\lambda$），而电子非相对论动能与 $1/\lambda^2$ 成正比（$K_e = h^2/(2m_e\lambda^2)$），且一定要**核验 $K_e$ 是否远小于 $m_e c^2 = 511\text{ keV}$**！

**详细解答**：

**(a) 电子显微镜所需最小动能**：
先按非相对论公式估算（$p = h/\lambda$）：

$$
K_e^{\text{nr}} = \frac{p^2}{2m_e} = \frac{h^2}{2m_e\lambda^2} = \frac{(6.6261\times 10^{-34})^2}{2\times 9.1094\times 10^{-31}\times (10\times 10^{-12})^2} \approx 2.410\times 10^{-15}\text{ J} \approx \mathbf{15.0\text{ keV}}
$$

*(相对论精确核验：因 $15.0\text{ keV} / 511\text{ keV} \approx 2.9\%$，可用 $K_e = \sqrt{(pc)^2 + (m_e c^2)^2} - m_e c^2$ 得精确值 **$14.8\text{ keV}$**，偏差仅 $1.4\%$，非相对论近似很好！)*

**(b) 光学显微镜所需最小光子能量**：

$$
E_\gamma = \frac{hc}{\lambda} = \frac{1239.84\text{ eV}\cdot\text{nm}}{0.010\text{ nm}} \approx \mathbf{124\text{ keV}} \quad (\text{硬 X 射线 / }\gamma\text{ 射线})
$$

**(c) 哪种更可行？**
**电子显微镜**实用得多！原因有二：① 所需电子能量（`15 keV`）比同分辨率光子（`124 keV`）低 **8 倍以上**，只需 15 kV 静电加速器即可产生；② 电子带电，可用电磁场（磁透镜）轻松偏转聚焦成像，而高能硬 X 射线极难用透镜聚焦且会强烈电离/破坏样品。

</details>

<details markdown="1">
<summary>P10-8: 能否用 10 pm 光子连续“观测”原子内电子的经典轨道？</summary>

**题目（原题直译）**：为什么电子不能像行星绕太阳一样沿确定轨道运动？试着用波长 $\lambda = 10\text{ pm}$ 的光学显微镜把电子轨道位置测准到 $10\text{ pm}$（典型原子半径约 $100\text{ pm}$）：

- **(a)** 该光子的能量是多少？
- **(b)** 在一次**正碰（180° 背散射）**中，该光子会传递给电子多少能量？
- **(c)** 结合“原子外层电子束缚能仅为几个 eV”的提示，分析能否在所谓轨道上**连续观测到两个及以上位置**？

**解题思路**：直接复用 P10-7(b) 的光子能量 `124 keV`，并代入 P10-6 已推导出的**康普顿背散射最大反冲动能公式** $K_{\max} = \dfrac{E^2}{E + m_e c^2 / 2}$！

**详细解答**：

**(a) 光子能量**：

$$
E = \frac{hc}{\lambda} = \frac{1239.84\text{ eV}\cdot\text{nm}}{0.010\text{ nm}} \approx \mathbf{124\text{ keV}}
$$

**(b) 正碰传递给电子的能量**（$m_e c^2 / 2 \approx 255.5\text{ keV}$）：

$$
K_{\max} = \frac{E^2}{E + m_e c^2 / 2} = \frac{(123.98\text{ keV})^2}{123.98\text{ keV} + 255.50\text{ keV}} \approx \mathbf{40.5\text{ keV}}
$$

**(c) 能否连续观测两个轨道点？**
**绝无可能！** 仅仅做一次位置测量，光子就向电子砸入了高达 **`40.5 keV`（$40{,}500\text{ eV}$）**的反冲动能，这比原子外层电子仅**几个 eV** 的束缚能大了**上万倍**！因此第一次测量瞬间就会把电子直接从原子里“撞飞”（电离），根本不存在后续“沿原轨道继续观测第二点”的可能——这正是海森堡测不准原理的深刻物理体现。

</details>
