# Chapter 21: The Quantum Nature of Light（光的量子本性）

!!! abstract
    General Physics II | 第二十一章课堂与教材整合笔记
    
    参考：
    
    - 课堂课件 `lecture21(2).pdf`: *The Quantum Nature of Light*（Xin Lu / Gentaro Watanabe）
    - 配套教材 `quantum part textbook.pdf`, Chapter 1: *The Quantum Nature of Light*（Xin Wan） & Halliday, Resnick & Krane, Chapter 45: *The Nature of Light*
    - 对应作业：`homework10_25.pdf`（P10-4 ～ P10-6）

## 0 本章在解决什么问题？（衔接与直觉地图）

在第 15–20 章，我们刚刚把「光是电磁波」这件事讲得滴水不漏；然而本章开头就要自己“拆台”：一旦光与**单个电子**一对一碰撞（光电效应、康普顿散射），光又表现出像台球一样的**粒子性**——携带着不可分割的能量量子 $E = hf$ 与动量 $p = h/\lambda$。

* **什么时候看波动性，什么时候看粒子性？** 传播、干涉、衍射时看波；发射、吸收、弹性散射（计数光子）时看粒子。
* **和第 20 章怎么无缝对接？** 第 20 章的偏振琼斯矢量 $\lvert H\rangle, \lvert V\rangle, \lvert L\rangle, \lvert R\rangle$ 在本章直接升级为**单个光子的量子态与自旋态**，并成为 BB84 量子密钥分发的物理底座。
* **学习路线**：光电效应三大反常与光子方程 → 康普顿散射（动量证据）→ 光子自旋与偏振概率诠释 → BB84 量子密钥分发。

---

## 1 光电效应与爱因斯坦光子假说 (Photoelectric Effect & Photons)

### 1.1 历史背景与实验装置

19 世纪末电磁波理论看似已经彻底解决光的本性问题，但赫兹（Heinrich Hertz）在验证电磁波时偶然发现紫外线照射能增强金属电极放电能力。1900 年普朗克在解释黑体辐射谱时引入“量子”（quantum）概念（详见本章 §4），1905 年爱因斯坦将其推广到光与物质的相互作用中，成功解释了**光电效应（Photoelectric Effect）**。

* **实验测量**：将频率为 $f$（教材中记作 $\nu$）的单色光照射到真空管内的金属靶极 $T$（Metal 1）上，打出**光电子（Photoelectrons）**，飞向收集杯 $C$（Metal 2）形成光电流 $i$。
* **遏止电压（Stopping Potential，$V_{\text{stop}}$）**：调节滑动变阻器使收集极 $C$ 相对于靶极 $T$ 带负电，当光电流恰好降为零时的反向电压称为 $V_{\text{stop}}$。此时动能最大的光电子刚好在到达 $C$ 前被减速折返，其最大初动能为：

$$
K_{\max} = eV_{\text{stop}}
$$

### 1.2 经典波动理论遭遇的三大难题

按经典波动理论，光电场驱动金属内电子作受迫简谐振动，振幅（光强）越大电子获得能量越大；然而实验结果与之尖锐冲突：

| 编号 | 实验观测事实 | 经典波动理论预期 | 光子模型解释（1905） |
| :--- | :--- | :--- | :--- |
| **难题 #1** | 固定入射光频率时，光电子最大初动能 **$K_{\max}$ 与光强无关** | 增大光强（增大 $E_m$）应给电子更强的“踢击”，$K_{\max}$ 应增大 | 光强只决定单位时间到达的**光子数目**，不改变单个光子能量 $hf$ |
| **难题 #2** | 频率低于某**截止频率 $f_0$**（$\nu_{\text{th}}$）时，无论光多强都**不会发生**光电效应 | 只要光足够亮，任何低频光都能累积出足够能量击出电子 | 电子一次只能吸收一个光子；若 $hf < W$，单光子能量不足以克服逸出功 |
| **难题 #3** | 光照开启后光电流**几乎瞬间产生**（无明显延迟，教材补充） | 极弱光照下电子应需较长能量累积时间才能挣脱表面 | 光强极弱仅降低光子抵达率（光电流变小），但单个光子能量仍一次交付 |

### 1.3 光子能量、光电方程与光子数密度

![光电效应遏止电压与频率关系](assets/21/photoelectric_stopping.svg)

*图 21.1　光电效应遏止电压 Us–ν 直线（斜率 h/e，横截距 ν0）*


爱因斯坦（1905）提出：电磁辐射以离散的能量量子——**光子（Photon）**——的形式存在，频率为 $f$（角频率 $\omega = 2\pi f$）的单个光子能量为：

$$
E = hf = \hbar\omega, \qquad h = 2\pi\hbar \approx 6.63 \times 10^{-34}\text{ J}\cdot\text{s}
$$

* **量纲与常用自然单位**：普朗克常数 $h$ 的量纲为「能量 × 时间」，与角动量（动量 × 长度）相同。理论推导中常令 $\hbar = 1$（写 $E = \omega$）或 $c = 1$，最后再按量纲分析补回。
* **逸出功（Work Function，$W$）**：电子从特定金属表面逃逸所需的最小束缚能，仅取决于金属材料本身，与光强和光频无关。典型值从约 **2.46 eV**（教材所列钠的取值）到 **6.35 eV**（铂），对应截止频率 $f_0 = W/h \sim 10^{15}\text{ Hz}$（多处于紫外波段）。
* **爱因斯坦光电方程**：根据能量守恒 $hf = K + W$；表面电子若未因碰撞损耗额外动能，则获得最大初动能：

$$
K_{\max} = eV_{\text{stop}} = hf - W = h(f - f_0), \qquad W = hf_0
$$

  * **$V_{\text{stop}}$–$f$ 直线特征**（不同金属平行）：**斜率**恒为 **$h/e$**（$K_{\max}$–$f$ 图斜率恒为 **$h$**），与金属种类无关；**横截距**为截止频率 $f_0 = W/h$；外推至 $f \to 0$ 的**纵截距**为 $-W/e$（或 $-W$）。
  * *数据核对注记*：课件 p. 6 钠实验曲线所示 $f_0 \approx 5.5\times 10^{14}\text{ Hz}$，对应 $W = hf_0 \approx 2.28\text{ eV}$（略不同于教材 p. 10 列出的 2.46 eV）。
* **光强与光子数密度（教材 Eq. 1.4–1.5）**：结合麦克斯韦电磁波理论，单色光强 $I$ 与光子数密度 $n$（单位体积光子数）分别为：

$$
I = \frac{\epsilon_0 E_m^2}{2}c = \frac{B_m^2}{2\mu_0}c, \qquad n = \frac{I/c}{hf} = \frac{\epsilon_0 E_m^2}{2hf}
$$

  单位面积单位时间抵达的光子通量则为 $\Phi = nc = I/(hf)$。

* **现实与生物医学联系**：皮肤癌常由紫外线诱发而不易由频率更低的可见光引起，关键在于分子/化学键响应依赖光子能量（频率）阈值而非总光强；人眼视觉极限方面，Hecht 等人（1942）测定可感知低至几个光子，Tinsley 等人（2016）还报告了显著高于随机水平的单光子探测证据。

---

* **单色光源的光子发射速率（对应 P10-4）**：若光源电功率为 $P_{\text{elec}}$、光电转换效率为 $\eta$，发射波长为 $\lambda$ 的单色光，则单位时间发射的光子数 $R_{\text{photon}}$ 及时间 $t$ 内的总光子数 $N$ 为：

$$
R_{\text{photon}} = \frac{P_{\text{light}}}{hf} = \frac{\eta P_{\text{elec}}\lambda}{hc}, \qquad N = R_{\text{photon}}\,t
$$

---

## 2 光子动量与康普顿散射 (Photon Momentum & Compton Scattering)

### 2.1 零质量相对论粒子的动量

1916 年爱因斯坦进一步提出光子具有线动量。光子以真空光速 $c$ 运动、静止质量为 $m = 0$，代入狭义相对论能量-动量关系 $E^2 - c^2 p^2 = m^2 c^4 = 0$ 得：

$$
p = \frac{E}{c} = \frac{hf}{c} = \frac{h}{\lambda} = \hbar k
$$

### 2.2 康普顿散射实验（1923）

* **经典预期 vs. 实验发现**：经典波动理论中，碳靶内电子在入射 X 射线交变电场驱动下作受迫振荡，理应仅辐射出**原频率/原波长**的散射波。然而康普顿（Arthur Compton）将单色 X 射线（$\lambda = 71.1\text{ pm}$）射向碳靶，在不同散射角 $\phi$ 下都观测到**两个显著强度峰**：
  1. **未频移峰**：中心始终保持在入射波长 $\lambda$ 附近；
  2. **频移峰（康普顿峰）**：中心位于更长波长 $\lambda' = \lambda + \Delta\lambda$ 处，且波长移动 $\Delta\lambda$ 随散射角 $\phi$ 增大而增大。
* **康普顿频移公式**：

$$
\Delta\lambda \equiv \lambda' - \lambda = \frac{h}{mc}(1 - \cos\phi) = \lambda_C(1 - \cos\phi)
$$

  其中 $\lambda_C \equiv \dfrac{h}{mc}$ 称为散射粒子的**康普顿波长**（物理意义：能量恰好等于该粒子静质能 $mc^2$ 的光子所对应的波长）。

* **双峰来源定量解释**：
  * **自由/松散束缚电子**（频移峰）：代入 $hc \approx 12400\text{ eV}\cdot\text{Å}$、$m_e c^2 \approx 511{,}000\text{ eV}$：

$$
\lambda_C = \frac{h}{m_e c} = \frac{hc}{m_e c^2} = \frac{12400\text{ eV}\cdot\text{Å}}{511{,}000\text{ eV}} \approx 2.426\text{ pm}
$$

当 $\phi = 90^\circ$ 时 $\Delta\lambda = 2.426\text{ pm}$；$\phi = 180^\circ$（背散射）时达最大 $\Delta\lambda_{\max} = 2\lambda_C \approx 4.852\text{ pm}$。

  * **紧束缚电子 / 整个碳原子**（未频移峰）：12 个核子的碳原子质量约为电子的 $12 \times m_u/m_e \approx 12 \times 1836 \approx 22{,}000$ 倍（教材粗估为 $12 \times 2000 = 24{,}000$ 倍），康普顿波长小了四个数量级以上，频移小到可忽略，因此各角度都存在与入射波长重合的峰。

<details markdown="1">
<summary>展开推导：相对论能量-动量守恒导出康普顿频移公式</summary>

设入射光子波长 $\lambda$（沿 $+x$ 方向），撞击静止质量为 $m$ 的目标粒子后，散射光子波长 $\lambda'$、散射角为 $\phi$，目标粒子以速度 $v$（洛伦兹因子 $\gamma = 1/\sqrt{1 - v^2/c^2}$）沿角度 $\theta$（位于 $-y$ 半平面）反冲。

![康普顿散射几何示意图](assets/21/compton_scattering.svg)

*图 21.2　康普顿散射几何与动量关系（散射角 φ、电子反冲角 θ）*


1. **写出三个守恒方程**：

$$
\begin{aligned}
\text{能量：}\quad & \frac{hc}{\lambda} + mc^2 = \frac{hc}{\lambda'} + \gamma mc^2 \\
x\text{ 动量：}\quad & \frac{h}{\lambda} = \frac{h}{\lambda'}\cos\phi + \gamma mv\cos\theta \\
y\text{ 动量：}\quad & 0 = \frac{h}{\lambda'}\sin\phi - \gamma mv\sin\theta
\end{aligned}
$$

2. **消元整理（把含 $\gamma, v, \theta$ 的项孤立到右侧）**：

$$
\frac{h}{\lambda} - \frac{h}{\lambda'} + mc = \gamma mc \tag{1}
$$

$$
\frac{h}{\lambda} - \frac{h}{\lambda'}\cos\phi = \gamma mv\cos\theta \tag{2}
$$

$$
\frac{h}{\lambda'}\sin\phi = \gamma mv\sin\theta \tag{3}
$$

3. **计算 $(1)^2 - (2)^2 - (3)^2$**：
   * 右侧利用 $\gamma^2 m^2(c^2 - v^2) = m^2 c^2$，直接消去 $\gamma, v, \theta$！
   * 左侧展开：

$$
\left(\frac{h^2}{\lambda^2} + \frac{h^2}{\lambda'^2} - \frac{2h^2}{\lambda\lambda'}\right) + 2mch\left(\frac{1}{\lambda} - \frac{1}{\lambda'}\right) + m^2 c^2 - \left(\frac{h^2}{\lambda^2} + \frac{h^2}{\lambda'^2} - \frac{2h^2}{\lambda\lambda'}\cos\phi\right) = m^2 c^2
$$

4. **化简**：消去 $m^2 c^2$、$\frac{h^2}{\lambda^2}$ 与 $\frac{h^2}{\lambda'^2}$，得：

$$
2mch\frac{\lambda' - \lambda}{\lambda\lambda'} = \frac{2h^2}{\lambda\lambda'}(1 - \cos\phi) \implies \Delta\lambda = \lambda' - \lambda = \frac{h}{mc}(1 - \cos\phi)
$$

</details>

!!! tip "微观计算常用物理常数组合（SI 换算防错）"

    * $hc \approx 12400\text{ eV}\cdot\text{Å} = 1240\text{ eV}\cdot\text{nm}$
    * $\hbar c = hc/(2\pi) \approx 1973\text{ eV}\cdot\text{Å}$
    * $m_e c^2 \approx 511{,}000\text{ eV} = 0.511\text{ MeV}$
    * $e^2/(4\pi\epsilon_0) \approx 14.4\text{ eV}\cdot\text{Å}$（*注：`quantum part textbook.pdf` p. 12 简写作 $e^2 \approx 14.4\text{ eV}\cdot\text{Å}$，使用时勿漏 $4\pi\epsilon_0$*）

---

!!! tip "光电效应读图速查：改光强 vs 改频率，图像怎么变？"

    把爱因斯坦方程改写成直线：$V_{\text{stop}} = \dfrac{h}{e} f - \dfrac{W}{e}$。

    * **换金属（逸出功 $W$ 变）**：直线**上下平移**，斜率 $h/e$ **永远不变**（所有金属的 $V_{\text{stop}}$–$f$ 线严格平行！），横截距 $f_0 = W/h$ 改变。
    * **只增强光强（频率 $f$ 不变）**：光子个数变多 $\implies$ **饱和光电流 $I_{\text{sat}}$ 按比例变大**，但单个光子能量 $hf$ 不变 $\implies$ **遏止电压 $V_{\text{stop}}$ 丝毫不变**！
    * **常用数值神器**：$hc \approx 1240\text{ eV}\cdot\text{nm}$（即 $12400\text{ eV}\cdot\text{Å}$），做光电效应与 X 射线波长题能省一半计算时间。

<details markdown="1">
<summary>手算示例：0.100 nm X 射线的康普顿散射（90° 与 180°）及反冲电子动能</summary>

**题目**：一束波长为 $\lambda_0 = 0.100\text{ nm}$ 的 X 射线照射石墨中的近似自由静止电子。已知电子康普顿波长 $\lambda_C = \dfrac{h}{m_e c} \approx 2.426 \times 10^{-12}\text{ m} = 0.00243\text{ nm}$。求：

1. 入射光子能量 $E_0$ 与动量 $p_0$；
2. 散射角 $\theta = 90^\circ$ 与 $\theta = 180^\circ$（正碰反弹）处的波长偏移 $\Delta\lambda$ 与散射波长 $\lambda'$；
3. 上述两个角度下反冲电子获得的动能 $K_e$ 及占入射光子能量的比例；
4. 若同一束光垂直射向理想全反射镜 vs 完全吸收黑体，光压动量转移差几倍？

**分步演算**：

1. **入射光子能量与动量**：

$$
E_0 = \frac{hc}{\lambda_0} = \frac{1239.84\text{ eV}\cdot\text{nm}}{0.100\text{ nm}} \approx 12.40\text{ keV}
$$

$$
p_0 = \frac{h}{\lambda_0} = \frac{6.626 \times 10^{-34}\text{ J}\cdot\text{s}}{0.100 \times 10^{-9}\text{ m}} = 6.626 \times 10^{-24}\text{ kg}\cdot\text{m/s}
$$

2. **康普顿波长偏移公式** $\Delta\lambda = \lambda' - \lambda_0 = \lambda_C(1 - \cos\theta)$：

   * **$\theta = 90^\circ$**（$\cos 90^\circ = 0$）：

$$
\Delta\lambda_{90^\circ} = \lambda_C = 0.00243\text{ nm}, \qquad \lambda'_{90^\circ} = 0.10243\text{ nm}
$$

   * **$\theta = 180^\circ$**（$\cos 180^\circ = -1$，最大偏移！）：

$$
\Delta\lambda_{180^\circ} = 2\lambda_C = 0.00485\text{ nm}, \qquad \lambda'_{180^\circ} = 0.10485\text{ nm}
$$

3. **由能量守恒求反冲电子动能** $K_e = E_0 - E' = hc\!\left(\dfrac{1}{\lambda_0} - \dfrac{1}{\lambda'}\right)$：

   * **$\theta = 90^\circ$**：$E' = \dfrac{1239.84}{0.10243} \approx 12.105\text{ keV} \implies K_e = 12.398 - 12.105 \approx \mathbf{293.7\text{ eV}}$（占 $E_0$ 的 $2.37\%$）；
   * **$\theta = 180^\circ$**：$E' = \dfrac{1239.84}{0.10485} \approx 11.825\text{ keV} \implies K_e = 12.398 - 11.825 \approx \mathbf{573.8\text{ eV}}$（占 $E_0$ 的 $4.63\%$）。

4. **光压动量转移对比**：
   单个光子被黑体**完全吸收**时，交给表面的动量为 $\Delta p_{\text{abs}} = p_0$；被理想镜面**垂直全反射**时（末动量 $-p_0$），动量变化为 $\Delta p_{\text{ref}} = p_0 - (-p_0) = \mathbf{2p_0}$，因此全反射镜面承受的光压是全吸收表面的 **2 倍**！

**物理直觉检验**：为什么我们平时拿可见光（$\lambda_0 \approx 550\text{ nm}$）做实验根本看不到康普顿效应？因为 $\Delta\lambda$ 永远只有 $\sim 0.0024\text{ nm}$，对可见光而言相对偏移仅 $0.0004\%$，几乎淹没在仪器误差里；只有波长接近 $\lambda_C$ 的 **X 射线或 $\gamma$ 射线**才能清晰观测到！

</details>

!!! note "康普顿反冲电子的最大动能（对应 P10-6）"

    当入射能量为 $E = hc/\lambda_0$ 的光子发生 **$\theta = 180^\circ$ 正碰背散射**时，波长偏移达最大值 $\Delta\lambda_{\max} = \dfrac{2h}{m_e c}$，传递给静止电子（静能 $m_e c^2 \approx 511\text{ keV}$）的动能最大：

    $$
    K_{\max} = E - E'_{\min} = \frac{hc}{\lambda_0} - \frac{hc}{\lambda_0 + 2h/(m_e c)} = \frac{E^2}{E + m_e c^2/2}
    $$

    *（极限检验：低能光子 $E \ll m_e c^2$ 时 $K_{\max} \approx 2E^2/(m_e c^2) \ll E$，电子几乎抢不走能量；高能 $\gamma$ 光子 $E \gg m_e c^2$ 时 $K_{\max} \approx E$，几乎全部能量都转给反冲电子。）*

---

## 3 光子角动量与偏振的量子概率诠释 (Photon Spin & Polarization)

### 3.1 自旋角动量与光学/量子手性对应

量子力学中，单个光子除能量 $hf$ 与线动量 $h/\lambda$ 外，还携带内禀**自旋角动量**，其沿传播方向 $\vec{k}$ 的分量只能取 **$+\hbar$** 或 **$-\hbar$**（每当带电粒子发射或吸收一个光子，其角动量相应改变 $\pm\hbar$）。

| 光学偏振态（迎光观察固定 $z$ 处 $\vec{E}$ 旋转） | 粒子物理手性 | 自旋角动量 $\vec{L}$ 相对 $\vec{k}$ | 投影值 | 归一化琼斯矢量 |
| :--- | :--- | :--- | :---: | :---: |
| **左旋圆偏振（$\mathcal{L}$-state，逆时针）** | **右手光子（Right-handed）** | 与传播方向 $\vec{k}, \vec{p}$ **同向** | $+\hbar$ | $\lvert L\rangle = \dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ i \end{pmatrix}$ |
| **右旋圆偏振（$\mathcal{R}$-state，顺时针）** | **左手光子（Left-handed）** | 与传播方向 $\vec{k}, \vec{p}$ **反向** | $-\hbar$ | $\lvert R\rangle = \dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -i \end{pmatrix}$ |

### 3.2 线偏振光与量子态叠加的概率诠释

一束线偏振光与物质相互作用时，效果仿佛由等量左、右手光子组成；但**更准确的说法是：所有光子都是全同的，每一个单独的光子都处于两种自旋态的等权量子叠加中**，测量时以各 50% 的概率坍缩到其中之一：

$$
\lvert H\rangle = \frac{\lvert R\rangle + \lvert L\rangle}{\sqrt{2}} = \frac{1}{\sqrt{2}}\left[\frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -i \end{pmatrix} + \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ i \end{pmatrix}\right] = \begin{pmatrix} 1 \\ 0 \end{pmatrix}, \qquad \lvert V\rangle = \frac{i(\lvert R\rangle - \lvert L\rangle)}{\sqrt{2}} = \begin{pmatrix} 0 \\ 1 \end{pmatrix}
$$

同理，线偏振的水平/竖直基（$\{\lvert H\rangle, \lvert V\rangle\}$）与对角/反对角基（$\{\lvert D\rangle, \lvert A\rangle\}$）也互为无偏共轭叠加基：

$$
\lvert D\rangle = \frac{\lvert H\rangle + \lvert V\rangle}{\sqrt{2}}, \quad \lvert A\rangle = \frac{\lvert H\rangle - \lvert V\rangle}{\sqrt{2}} \qquad \Longleftrightarrow \qquad \lvert H\rangle = \frac{\lvert D\rangle + \lvert A\rangle}{\sqrt{2}}, \quad \lvert V\rangle = \frac{\lvert D\rangle - \lvert A\rangle}{\sqrt{2}}
$$

---

## 4 黑体辐射与普朗克量子假说 (Blackbody Radiation — Homework 11: P11-6)

黑体辐射是物理学史上**第一个**无法用经典理论解释、并直接催生「量子」概念的现象（1900 年普朗克）。带一个小孔的等温空腔是理想黑体的良好模型——其发射的热辐射光谱**只取决于温度 $T$，与空腔材料和内壁细节无关**。

### 4.1 空腔驻波模式密度与光谱辐射出射度

1. **单位波长内的驻波模式数**（量纲分析见 **P11-6(a)**）：设空腔体积为 $V$（量纲 $[\mathrm{L}]^3$），模式数 $N$ 无量纲且 $N \propto V$，则 $dN/d\lambda$ 的量纲必为 $[\mathrm{L}]^{-1}$，因此只能满足：

$$
\frac{dN}{d\lambda} = \frac{8\pi V}{\lambda^4} \propto \frac{V}{\lambda^4}
$$

   *（严格推导时，在 $\vec{k}$ 空间数第一象限驻波格点并计入电磁波的 **2 个独立偏振态**，得到前置常数 $8\pi$。）*

2. **空腔能量密度 $u(\lambda)$ 与小孔辐射出射度 $S(\lambda)$**：若每个驻波模式的平均能量为 $\langle E(\lambda)\rangle$，则单位体积、单位波长的能量密度为 $u(\lambda) = \dfrac{1}{V}\dfrac{dN}{d\lambda}\langle E(\lambda)\rangle$。由各向同性辐射通量几何因子得小孔单位面积、单位波长的辐射功率（**光谱辐射出射度**）：

$$
S(\lambda) = \frac{c}{4}\,u(\lambda) = \frac{2\pi c}{\lambda^4}\,\langle E(\lambda)\rangle
$$

### 4.2 经典瑞利-金斯定律 vs. 普朗克量子假说

| 理论模型 | 每模式平均能量 $\langle E(\lambda)\rangle$ | 光谱辐射出射度 $S(\lambda)$ | 短波（$\lambda \to 0$）行为 | 长波（$\lambda \gg hc/k_B T$）行为 |
| :--- | :---: | :---: | :--- | :--- |
| **瑞利-金斯（经典均分）** | $k_B T$ | $\dfrac{2\pi c k_B T}{\lambda^4}$ | 发散 $\to \infty$（**紫外灾难**） | 与实验吻合良好 |
| **普朗克公式（1900 量子化）** | $\dfrac{hc/\lambda}{e^{hc/(\lambda k_B T)} - 1}$ | $\dfrac{2\pi h c^2}{\lambda^5}\dfrac{1}{e^{hc/(\lambda k_B T)} - 1}$ | 指数趋于 $0$（高频模式被**冻结**） | 泰勒展开 $e^x - 1 \approx x$ 后**严格退化为瑞利-金斯定律** |

* **为什么不会发生紫外灾难？** 经典均分定理无条件给每个高频模式分配同样的能量 $k_B T$，而高频模式数 $\propto \lambda^{-4}$ 爆炸式增长；普朗克假设能量必须以量子 $E = hc/\lambda$ 离散吸收/发射，当 $hc/\lambda \gg k_B T$ 时热涨落根本凑不够一个量子，该模式的激发概率被玻尔兹曼因子 $e^{-hc/(\lambda k_B T)}$ 强烈抑制（等价于光子玻色-爱因斯坦平均占据数 $\langle n\rangle = \dfrac{1}{e^{hc/(\lambda k_B T)} - 1}$）。

### 4.3 维恩位移定律与太阳颜色（P11-6(d)–(e)）

令无量纲变量 $x = \dfrac{hc}{\lambda k_B T}$，求 $S(\lambda) \propto \dfrac{x^5}{e^x - 1}$ 的极大值，得超越方程 $(5 - x)e^x = 5$（非零解 **$x_0 \approx 4.9651$**），于是：

$$
\lambda_{\max}\,T = \frac{hc}{x_0 k_B} \approx 2.898 \times 10^{-3}\ \mathrm{m\cdot K} = \mathbf{2898\ \mu\mathrm{m\cdot K}}
$$

* **太阳呈金黄色的原因**：太阳表面温度 $T \approx 6000\text{ K}$，峰值波长 $\lambda_{\max} \approx 483\text{ nm}$（青绿光区，覆盖整个可见光近似白光）；穿过地球大气时，**瑞利散射（强度 $\propto \lambda^{-4}$）**优先把蓝紫光散射到整个天空（所以晴空呈蓝），剩余直射光以黄、橙、红等较长波长为主，因此我们常看到金色阳光。

!!! warning "考场与资料口径提醒（P11-6 两个易踩坑点）"

    * **单位勘误**：`homework11_25.pdf` p. 11 原题将维恩常数印成了 `2898 μm/K`，正确单位应为乘积 **`2898 μm·K`**（温度越高，峰值波长越短！）。
    * **$\pi$ 倍系数差异**：`quantum part textbook.pdf` §6.4 式 (6.14)–(6.16) 采用的是**单位立体角**光谱辐射亮度（前置系数为 `2`），而 `P11-6` 求的是**半球总**光谱辐射出射度 $S(\lambda) = \frac{c}{4}u(\lambda)$（前置系数为 **`2π`**），两者仅差半球立体角因子 $\pi$。

---

## 5 Appendix 21A: 量子密钥分发与 BB84 协议 (QKD & BB84)

### 5.1 加密困境与量子原理突破

* **经典加密痛点**：若发送方 Alice 与接收方 Bob 反复使用同一加密映射 $f: m \to f(m)$，窃听者 Eve 可通过频率分析破解；改用动态密钥 $f(m, k)$（如大数乘积 $km$，分解时间随密钥**位数**超多项式增长），仍面临**如何在不泄密前提下频繁交换新密钥**的难题。
* **量子破局**：量子测量必然干扰未知量子态——**不可能在不把未知态矢量改变到该可观测量本征态的情况下完成测量**，这使 Eve 窃听会留下可统计检测的痕迹。

### 5.2 BB84 协议流程（Bennett & Brassard, 1984）

Alice 每次随机选择两种测量基之一（$+$ 直角基或 $\times$ 对角基）编码 0/1，以线偏振矢量 $\vec{e} = (\cos\zeta, \sin\zeta)$ 发送单光子序列（按课件 p. 28 表格约定）：

| 模式（基） | 二进制比特 | 偏振角 $\zeta$ | 琼斯矢量 |
| :---: | :---: | :---: | :---: |
| **$+$**（HV 基） | `0` | $0$ | $\lvert H\rangle$ |
| **$+$**（HV 基） | `1` | $\pi/2$ | $\lvert V\rangle$ |
| **$\times$**（DA 基） | `0` | $\pi/4$ | $\lvert D\rangle$ |
| **$\times$**（DA 基） | `1` | $3\pi/4$ | $-\lvert A\rangle$（等价于 $\lvert A\rangle$） |

1. **制备与发送**：Alice 随机选定基和比特，发送单光子偏振态。
2. **随机基测量**：Bob 不知道 Alice 用了哪个基，独立随机选择 $+$ 或 $\times$ 分束器探测每个光子。
3. **基比对与筛选密钥（Sifted Key）**：通过公开的经典信道，Alice 与 Bob **仅比对每个光子所用的基**（不公开比特值），丢弃选基不同的位（保留约 50%），得到共享的筛选密钥。

### 5.3 窃听检测率（25% 误码率）与不可克隆定理

<details markdown="1">
<summary>展开计算：Eve 截获-重发攻击为何引发 25% 密钥不匹配？</summary>

考虑已被 Alice 和 Bob 筛选保留的比特（双方选用了相同基，不妨记为 $+$ 基，Alice 发送 `0` 即 $\lvert H\rangle$）：

1. **Eve 猜对基（概率 50%，用 $+$ 基测量）**：无损测得 $\lvert H\rangle$ 并重发 $\lvert H\rangle$；Bob 用 $+$ 基测得 `0`，**错误概率为 0**。
2. **Eve 猜错基（概率 50%，用 $\times$ 基测量）**：$\lvert H\rangle = \frac{1}{\sqrt{2}}(\lvert D\rangle + \lvert A\rangle)$ 随机坍缩到 $\lvert D\rangle$ 或 $\lvert A\rangle$，Eve 重发该错误基态；Bob 再用 $+$ 基测量时，以 **50%** 概率错得 `1`（50% 概率巧合得到 `0`）。
3. **总误码率（QBER）**：

$$
P_{\text{mismatch}} = 50\% \times 0 + 50\% \times 50\% = \mathbf{25\%}
$$

Alice 和 Bob 只需在公开信道抽样比对筛选密钥的一小段，一旦发现接近 25% 的不匹配率即可立即察觉 Eve 窃听并废弃本次密钥（**Eve 可以破坏密钥建立，但无法在不被发现的情况下窃取密钥**）。

* **为何必须依赖量子不可克隆定理（No-Cloning Theorem，回应课件 p. 32 提问）？** 偏振本身也有经典对应；经典世界中 Eve 可以用分光镜切走一小份强光脉冲备份而不显著干扰原脉冲，而量子态遵循**不可克隆定理——无法制造任意未知量子态的完全相同副本**。因此 Eve 不能把每个飞行的单光子“复制存档、等双方公开基后再测量”，只能在无基信息的情况下强行测量并扰动状态。

</details>

* **前沿实验里程碑**：中国“墨子号”（Micius）量子科学实验卫星（2016 年 8 月发射，轨道高度约 500 km）利用纠缠光子对在 1200 km 跨度上验证了量子非定域性，并实现了星地量子密钥分发（S.-K. Liao et al., *Nature* **549**, 43, 2017）。

---

## 6 课后作业重点精解 (Homework 10: P10-4 ～ P10-6 & Homework 11: P11-6)

<details markdown="1">
<summary>P10-4: 60 W、效率 93% 的 630 nm 灯泡寿命 730 h 共发射多少光子</summary>

**题目（原题直译）**：一种特殊灯泡发出波长 $\lambda = 630\text{ nm}$ 的单色光。输入电功率为 $P_{\text{in}} = 60\text{ W}$，电能转化为光能的效率为 $\eta = 93\%$，灯泡寿命为 $t = 730\text{ h}$。求该灯泡在整个寿命期内共发射多少个光子？

**解题思路**：总光能 $E_{\text{tot}} = \eta P_{\text{in}} t$ 除以单个光子能量 $E_{\text{ph}} = hc/\lambda$。注意把小时换算成秒！

**详细解答**：

1. **单个光子能量**：

$$
E_{\text{ph}} = \frac{hc}{\lambda} = \frac{6.6261 \times 10^{-34}\text{ J}\cdot\text{s} \times 2.9979 \times 10^8\text{ m/s}}{630 \times 10^{-9}\text{ m}} \approx 3.153 \times 10^{-19}\text{ J} \;(\approx 1.97\text{ eV})
$$

2. **寿命期内发射的总光能**（$t = 730 \times 3600 = 2.628 \times 10^6\text{ s}$）：

$$
E_{\text{tot}} = 0.93 \times 60\text{ W} \times 2.628 \times 10^6\text{ s} \approx 1.4664 \times 10^8\text{ J}
$$

3. **发射光子总数**：

$$
N = \frac{E_{\text{tot}}}{E_{\text{ph}}} = \frac{1.4664 \times 10^8}{3.1531 \times 10^{-19}} \approx \mathbf{4.65 \times 10^{26}\text{ 个}}
$$

</details>

<details markdown="1">
<summary>P10-5: 钠金属光电效应测普朗克常量 $h$、逸出功 $W$ 与截止波长 $\lambda_0$</summary>

**题目（原题直译）**：在对钠（Na）表面做光电效应实验时，测得：

- 波长 $\lambda_1 = 300\text{ nm}$ 时遏止电压 $V_1 = 1.85\text{ V}$；
- 波长 $\lambda_2 = 400\text{ nm}$ 时遏止电压 $V_2 = 0.820\text{ V}$。

由以上实验数据求：**(a)** 普朗克常量 $h$；**(b)** 钠的逸出功 $\Phi$（即 $W$）；**(c)** 钠的截止波长 $\lambda_0$。

**解题思路**：爱因斯坦光电效应方程 $eV_{\text{stop}} = \dfrac{hc}{\lambda} - \Phi = hf - \Phi$，两方程相减直接消去 $\Phi$ 得 $h$！

**详细解答**：

**(a) 求普朗克常量 $h$**：
先算两个频率：$f_1 = \dfrac{c}{\lambda_1} \approx 9.993 \times 10^{14}\text{ Hz}$，$f_2 = \dfrac{c}{\lambda_2} \approx 7.495 \times 10^{14}\text{ Hz}$。两式相减：

$$
h = \frac{e(V_1 - V_2)}{f_1 - f_2} = \frac{1.6022 \times 10^{-19}\text{ C} \times (1.85 - 0.820)\text{ V}}{(9.9931 - 7.4948)\times 10^{14}\text{ Hz}} \approx \mathbf{6.61 \times 10^{-34}\text{ J}\cdot\text{s}}
$$

*(与公认值 $6.626 \times 10^{-34}\text{ J}\cdot\text{s}$ 仅差 $0.3\%$！)*

**(b) 求逸出功 $\Phi$**：代回第 1 组数据（以 eV 计算最清爽）：

$$
\Phi = \frac{hf_1}{e} - V_1 = \frac{6.6055\times 10^{-34} \times 9.9931\times 10^{14}}{1.6022\times 10^{-19}} - 1.85 \approx 4.120 - 1.85 = \mathbf{2.27\text{ eV}}
$$

**(c) 求截止波长 $\lambda_0$**（令 $eV_{\text{stop}} = 0 \implies \lambda_0 = hc/\Phi$，使用本实验测得的 $h$）：

$$
\lambda_0 = \frac{hc}{\Phi} = \frac{6.6055\times 10^{-34} \times 2.9979\times 10^8}{2.270 \times 1.6022\times 10^{-19}} \approx \mathbf{545\text{ nm}} \quad (\text{绿光区})
$$

*(注：若直接用公认 $hc \approx 1240\text{ eV}\cdot\text{nm}$ 计算则得 $546\text{ nm}$，仅差 $1\text{ nm}$。)*

</details>

<details markdown="1">
<summary>P10-6: 康普顿散射反冲电子最大动能 $K_{e,\max}$ 完整推导</summary>

**题目**：波长为 $\lambda$（能量 $E_0 = hc/\lambda$）的光子与静止电子（质量 $m$）发生康普顿散射。证明反冲电子所能获得的最大动能为（给出波长与能量两种等价形式）。

---

#### 方法一：由康普顿频移公式直接导出

1. 由能量守恒，反冲电子获得的动能等于光子损失的能量：

$$
K_e = \frac{hc}{\lambda} - \frac{hc}{\lambda'} = \frac{hc(\lambda' - \lambda)}{\lambda\lambda'} = \frac{hc\Delta\lambda}{\lambda(\lambda + \Delta\lambda)} = \frac{hc}{\lambda}\left(1 - \frac{1}{1 + \Delta\lambda/\lambda}\right)
$$

2. 代入康普顿频移公式 $\Delta\lambda = \lambda_C(1 - \cos\phi)$，其中 $\lambda_C = \dfrac{h}{mc}$。显然 $K_e$ 是 $\Delta\lambda$ 的严格增函数；当散射角 **$\phi = 180^\circ$**（光子正碰后**反向弹回**，电子沿原方向正向前冲，$\theta = 0^\circ$）时，$1 - \cos\phi$ 取最大值 $2$，故：

$$
\Delta\lambda_{\max} = 2\lambda_C = \frac{2h}{mc}
$$

3. 代入动能表达式得（**波长形式**）：

$$
K_{e,\max} = \frac{hc}{\lambda}\cdot\frac{2\lambda_C}{\lambda + 2\lambda_C} = \frac{2hc\lambda_C}{\lambda(\lambda + 2\lambda_C)} = \frac{2h^2 c}{\lambda(mc\lambda + 2h)}
$$

4. 用入射光子能量 $E_0 = hc/\lambda$（以及无量纲参数 $\alpha \equiv \dfrac{E_0}{mc^2} = \dfrac{\lambda_C}{\lambda}$）改写得（**能量形式**）：

$$
K_{e,\max} = \frac{2\alpha}{1 + 2\alpha}E_0 = \frac{2E_0^2}{mc^2 + 2E_0} = \frac{E_0}{1 + \dfrac{mc^2}{2E_0}}
$$

#### 方法二：一维正碰能量-动量守恒直接验证（独立交叉核验）

正碰背散射（$\phi = 180^\circ, \ \theta = 0^\circ$）时，设散射光子能量为 $E' = E_0 - K_e$，则：

* **动量守恒**：$\dfrac{E_0}{c} = -\dfrac{E'}{c} + p_e \implies p_e c = E_0 + E' = 2E_0 - K_e$；
* **电子相对论色散关系**：$(K_e + mc^2)^2 - (p_e c)^2 = m^2 c^4$；
* 代入展开并消去 $K_e^2$ 与 $m^2 c^4$：

$$
2K_e mc^2 - 4E_0^2 + 4E_0 K_e = 0 \implies K_{e,\max} = \frac{2E_0^2}{mc^2 + 2E_0}
$$

#### 两个物理极限检验

* **低能极限（$E_0 \ll mc^2 \iff \lambda \gg \lambda_C$）**：$K_{e,\max} \approx \dfrac{2E_0^2}{mc^2} = \dfrac{(2p_0)^2}{2m}$，与光子反向弹性撞击重静止靶的经典估算完全一致。
* **高能极限（$E_0 \gg mc^2 \iff \lambda \ll \lambda_C$）**：$K_{e,\max} \approx E_0 - \dfrac{1}{2}mc^2$，绝大部分光子能量转移给电子，散射光子仅保留约 $\frac{1}{2}mc^2 \approx 0.256\text{ MeV}$ 的能量（波长约 $2\lambda_C$）。

</details>

<details markdown="1">
<summary>Homework 11 · P11-6: 黑体辐射腔模密度、瑞利-金斯定律、普朗克极限与维恩位移定律</summary>

**题目**：考虑体积为 $V$ 的立方体空腔内的电磁驻波，模式数 $N \propto V$。

1. **(a)** 用量纲分析证明单位波长内的模式数满足 $\dfrac{dN}{d\lambda} \propto \dfrac{V}{\lambda^4}$。
2. **(b)** 经典能量均分给每个模式平均能量 $k_B T$，求光谱辐射出射度 $S(\lambda)$。
3. **(c)** 普朗克假定每模式平均能量 $\langle E(\lambda)\rangle = \dfrac{hc/\lambda}{e^{hc/(\lambda k_B T)} - 1}$，证明长波极限退化到经典结果。
4. **(d)** 推导维恩位移定律 $\lambda_{\max} T = 2898\ \mu\mathrm{m\cdot K}$（*注：`homework11_25.pdf` 原题误印为 `μm/K`*）。
5. **(e)** 太阳表面温度 $T = 6000\ \mathrm{K}$，解释为何我们常看到金色阳光。

---

**详细解答**：

**(a) 量纲分析**

- $N$ 无量纲，故 $\dfrac{dN}{d\lambda}$ 的量纲为 $[\mathrm{L}]^{-1}$；
- $V$ 的量纲为 $[\mathrm{L}]^3$，又因 $N \propto V$，需乘以 $\lambda^{-4}$（量纲 $[\mathrm{L}]^{-4}$）方得 $[\mathrm{L}]^3[\mathrm{L}]^{-4} = [\mathrm{L}]^{-1}$：

$$
\frac{dN}{d\lambda} = C\,\frac{V}{\lambda^4} \qquad \left(\text{三维严格计入两个偏振态后 } C = 8\pi\text{，即 }\frac{dN}{d\lambda} = \frac{8\pi V}{\lambda^4}\right)
$$

**(b) 瑞利-金斯（Rayleigh–Jeans）经典光谱辐射出射度**
空腔内单位体积、单位波长的能量密度为 $u(\lambda) = \frac{1}{V}\frac{dN}{d\lambda}\langle E\rangle = \frac{8\pi k_B T}{\lambda^4}$。小孔辐射出射度与腔内能量密度满足 $S(\lambda) = \dfrac{c}{4}u(\lambda)$，故：

$$
S_{\mathrm{RJ}}(\lambda) = \frac{2\pi c k_B T}{\lambda^4}
$$

*短波 $\lambda \to 0$ 时 $S_{\mathrm{RJ}} \to \infty$，即著名的“**紫外灾难（Ultraviolet Catastrophe）**”。*

![黑体辐射普朗克曲线与瑞利-金斯紫外灾难](assets/21/blackbody_planck.svg)

*图 21.3（习题 P11-6）　普朗克黑体辐射曲线与经典瑞利-金斯定律对比*


**(c) 普朗克公式的长波极限**

$$
S(\lambda) = \frac{c}{4}\cdot\frac{8\pi}{\lambda^4}\cdot\frac{hc/\lambda}{e^{hc/(\lambda k_B T)} - 1} = \frac{2\pi h c^2}{\lambda^5}\frac{1}{e^{hc/(\lambda k_B T)} - 1}
$$

当长波极限满足 $\lambda \gg \dfrac{hc}{k_B T}$（即 $x \equiv \dfrac{hc}{\lambda k_B T} \ll 1$）时，泰勒展开 $e^x - 1 \approx x$：

$$
\langle E(\lambda)\rangle \approx \frac{hc/\lambda}{hc/(\lambda k_B T)} = k_B T \implies S(\lambda) \approx \frac{2\pi c k_B T}{\lambda^4} = S_{\mathrm{RJ}}(\lambda)
$$

**(d) 维恩位移定律**
令无量纲变量 $x = \dfrac{hc}{\lambda k_B T}$，则 $S(\lambda) \propto \dfrac{x^5}{e^x - 1}$。对 $x$ 求极值：

$$
\frac{d}{dx}\left(\frac{x^5}{e^x - 1}\right) = 0 \implies 5(e^x - 1) - x e^x = 0 \implies (5 - x)e^x = 5
$$

数值解得非零根 **$x_0 \approx 4.9651$**，因此：

$$
\lambda_{\max} T = \frac{hc}{x_0 k_B} = \frac{6.626\times 10^{-34}\times 3.00\times 10^8}{4.9651\times 1.381\times 10^{-23}} \approx 2.898\times 10^{-3}\ \mathrm{m\cdot K} = \mathbf{2898\ \mu\mathrm{m\cdot K}}
$$

**(e) 太阳呈金黄色的原因**
代入 $T = 6000\ \mathrm{K}$ 得太阳辐射峰值波长：

$$
\lambda_{\max} = \frac{2898\ \mu\mathrm{m\cdot K}}{6000\ \mathrm{K}} \approx 0.483\ \mu\mathrm{m} = 483\ \mathrm{nm} \quad (\text{青绿光区})
$$

太阳在可见光波段近似白光（略偏青绿）；穿过地球大气层时，**瑞利散射**（散射强度 $\propto \lambda^{-4}$）强烈散射掉较短波长的蓝紫光（使天空呈蓝色），剩余直射光以黄、橙、红等较长波长为主，因此我们看到**金色阳光**。

</details>
