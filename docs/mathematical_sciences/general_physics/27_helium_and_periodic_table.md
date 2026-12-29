# Chapter 27: From Helium to the Periodic Table（从氦原子到元素周期表）

!!! abstract
    General Physics II | 第二十七章课堂、附录与进阶专题整合笔记

    参考：

    - 课堂课件 `lecture27.pdf`: *From Helium to the Periodic Table*（Xin Lu / Gentaro Watanabe）
    - 附录课件 `lecture27.pdf`, **Appendix 27A**: *More on Helium*（全同粒子对称化、单重态/三重态与交换能）
    - 附录课件 `lecture27.pdf`, **Appendix 27B**: *Structure of the Periodic Table*（构造原理、马德隆规则与洪特规则）
    - 延伸阅读：Halliday, Resnick & Krane, Chapter 48: *Properties of Atoms*
    - 关联作业：`homework11_25.pdf`（**P11-5**：三维方势阱中 8 个电子的基态填充，详见第 24 章 §5）

!!! warning "期末复习提示（来自 CC98 与课程 `review.pdf`）"
    - 官方 `review.pdf` 明确标注：`[L27] Keep in mind the Pauli exclusion principle in the case of a system of multiple electrons.`
    - 24–25 / 23–24 期末均重视多电子高维势阱填充、泡利不相容原理、以及课程后段内容（激光、X 射线、莫塞莱定律、全同粒子等）。

---

## 1 泡利不相容原理与费米子/玻色子 (Pauli Exclusion Principle)

### 1.1 不相容原理与二维势阱多电子填充

**泡利不相容原理（1925）**：在同一个束缚势阱中，**没有任何两个电子能拥有完全相同的一组量子数**（对原子即 $(n, \ell, m_\ell, m_s)$ 不能全同）。等价地说，每个空间轨道能级最多容纳 **2 个自旋相反的电子**。

> **典型例题（课件 p. 7 / Halliday Sample Problem 40.02）**：边长为 $L$ 的二维无限深方势阱中有 **7 个无相互作用电子**，能级 $E_{n_x,n_y} = (n_x^2 + n_y^2)\dfrac{h^2}{8mL^2}$。
>
> * 基态填充：$(1,1)$ 放 2 个（能 $2\times 2 = 4$）；简并的 $(2,1), (1,2)$ 各放 2 个，共 4 个（能 $4\times 5 = 20$）；第 7 个电子只能进入 $(2,2)$（能 $8$）。总基态能量 $E_{\mathrm{gr}} = 4 + 20 + 8 = 32\dfrac{h^2}{8mL^2}$。
> * 第一激发态：考察最低的可能跃迁 $(2,2)\to(3,1)/(1,3)$（$\Delta E = 10-8 = 2$）、$(2,1)\to(2,2)$（$\Delta E = 8-5 = 3$）、$(1,1)\to(2,2)$（$\Delta E = 8-2 = 6$），故第一激发态能量为 $E_{\mathrm{fe}} = 32 + 2 = 34\dfrac{h^2}{8mL^2}$。
> * *(三维 8 电子立方体势阱见第 24 章 §5 **P11-5**。)*

### 1.2 费米子 (Fermions) 与玻色子 (Bosons)

| 类别 | 自旋 $s$ | 遵循泡利原理？ | 交换对称性 | 常见粒子 / 复合粒子判断法 |
| :--- | :---: | :---: | :---: | :--- |
| **费米子 (Fermion)** | 半整数（$1/2, 3/2, \dots$） | **是** | 交换两粒子**反对称**（多出负号） | 电子、质子、中子；**奇数个**费米子复合体（如 ${}^{3}\mathrm{He}$：$2p+1n+2e=5$） |
| **玻色子 (Boson)** | 整数（$0, 1, 2, \dots$） | **否**（可无限凝聚于同态） | 交换两粒子**对称** | 光子（$s=1$）；**偶数个**费米子复合体（如 ${}^{4}\mathrm{He}$：$2p+2n+2e=6$） |

---

## 2 氦原子 (The Helium Atom) 与哈特里近似

氦原子含核电荷 $+2e$ 与两个 $1s$ 电子（自旋相反），其定态薛定谔方程为：

$$
(H_1 + H_2 + V_{12})\Psi(\vec{r}_1, \vec{r}_2) = E\Psi(\vec{r}_1, \vec{r}_2)
$$

$$
H_i = -\frac{\hbar^2}{2m}\nabla_i^2 - \frac{2e^2}{4\pi\epsilon_0 r_i}, \qquad V_{12} = \frac{e^2}{4\pi\epsilon_0 \lvert\vec{r}_1 - \vec{r}_2\rvert}
$$

由于电子间库仑排斥项 $V_{12}$ 耦合了两个电子坐标，方程**无法精确解析求解**。课程采用两步近似估算基态能量：

**第一步：忽略相互作用 $V_{12}$（独立类氢离子近似）**

每个电子在 $Z=2$ 核场中的基态能量为 $-Z^2 E_R = -4 E_R$，波函数为 $\psi_{100}(\vec{r}) = \frac{1}{\sqrt{\pi}}\left(\frac{2}{a_B}\right)^{3/2}e^{-2r/a_B}$。双电子总能量为：

$$
E_0 = -4E_R - 4E_R = -8E_R \approx -109\ \mathrm{eV}
$$

**第二步：一阶微扰 / 哈特里近似（Hartree approximation）计入排斥能**

$$
\langle V_{12}\rangle = \iint d\vec{r}_1\,d\vec{r}_2\,\lvert\psi_{100}(\vec{r}_1)\rvert^2 \lvert\psi_{100}(\vec{r}_2)\rvert^2 \frac{e^2}{4\pi\epsilon_0\lvert\vec{r}_1 - \vec{r}_2\rvert} \approx +34\ \mathrm{eV}
$$

因此氦原子基态总能量近似为：

$$
E_{\mathrm{He}} \approx -109 + 34 = -75\ \mathrm{eV}
$$

*（因排斥会改变真实波函数使其略向外舒展，严格变分与实验值为 $-79.0\ \mathrm{eV}$。）*

**第三步：第一电离能**

移走一个电子后剩下类氢 $\mathrm{He}^+$ 离子，其基态能量为 $-4E_R \approx -54.4\ \mathrm{eV}$，故估算第一电离能为：

$$
I_1 = E(\mathrm{He}^+) - E(\mathrm{He}) \approx -54.4 - (-75) \approx 21\ \mathrm{eV} \qquad (\text{实验值 } 24.6\ \mathrm{eV})
$$

---

## 3 壳层容量、X 射线谱与莫塞莱定律 (Shells, X-Rays & Moseley's Law)

### 3.1 壳层与子壳层电子容量

* **子壳层 $(n, \ell)$**：给定 $\ell$ 有 $2\ell + 1$ 个 $m_\ell$ 取值，每个轨道容纳 2 个自旋态，共 **$2(2\ell+1)$** 个态（$s, p, d, f$ 分别容纳 **$2, 6, 10, 14$** 个电子）。
* **主壳层 $n$**：

    $$
    \sum_{\ell=0}^{n-1} 2(2\ell + 1) = 2n^2
    $$

### 3.2 X 射线的连续谱与特征谱

![X 射线发射谱](assets/27/xray_spectrum.svg)

*图 27.1　X 射线韧致辐射连续谱（截止波长 λmin）与 Kα、Kβ 特征谱峰*


动能为 $K_0$（如 $35\ \mathrm{keV}$）的高能电子轰击金属靶时发出两种叠加的 X 射线谱：

| 谱类型 | 物理机制 | 核心公式 / 性质 |
| :--- | :--- | :--- |
| **连续谱（韧致辐射）** | 电子在原子核库仑场中受“刹车”减速，损失动能 $\Delta K$ 转化为 X 射线光子 | 存在**最短截止波长** $\lambda_{\min} = \dfrac{hc}{K_0}$（一次碰撞损失全部动能），**完全与靶材无关**！ |
| **特征谱（$K_\alpha, K_\beta$ 等）** | 入射电子敲出内层（低 $n$）电子形成空穴，外层（高 $n$）电子跃迁填补空穴放光子 | 波长尖峰**由靶材原子序数 $Z$ 唯一决定**（如 $K_\alpha$: $2\to 1$；$K_\beta$: $3\to 1$） |

### 3.3 莫塞莱定律 (Moseley's Law, 1913)

莫塞莱作 $\sqrt{f}$ 对元素序数的图发现严格直线关系，证明决定元素周期表顺序的本质是**核电荷数（原子序数 $Z$）**而非原子量：

$$
\hbar\omega_{nm} = Z_{\mathrm{eff}}^2 E_R \left(\frac{1}{n^2} - \frac{1}{m^2}\right)
$$

* **$K_\alpha$ 线（$n=1, m=2$）**：内层 $K$ 壳层剩 1 个电子屏蔽，故 **$Z_{\mathrm{eff}} = Z - 1$**。
* **$L_\alpha$ 线（$n=2, m=3$）**：屏蔽系数更大，经验值为 **$Z_{\mathrm{eff}} = Z - 7.4$**。

---

## 4 轨道杂化：碳与甲烷的 $sp^3$ 杂化 (Hybridization)

碳原子（$Z=6$）基态为 $1s^2 2s^2 2p^2$。在形成甲烷（$\mathrm{CH_4}$）等四面体分子时，能量接近的 $2s$ 与 $2p_x, 2p_y, 2p_z$ 轨道线性组合为四个等价正四面体指向的 **$sp^3$ 杂化轨道**：

$$
\begin{aligned}
\phi_1 &= \frac{1}{2}(s + p_x + p_y + p_z) \\
\phi_2 &= \frac{1}{2}(s - p_x - p_y + p_z) \\
\phi_3 &= \frac{1}{2}(s + p_x - p_y - p_z) \\
\phi_4 &= \frac{1}{2}(s - p_x + p_y - p_z)
\end{aligned}
$$

*(这四个组合相互正交归一化，分别指向立方体互不相邻的四个顶点，键角约 $109.5^\circ$。)*

---

## 5 光与物质相互作用及氦氖激光器 (Lasers)

### 5.1 电磁波谱与物质响应总表

| 波段 | 主要微观作用机制 |
| :--- | :--- |
| X 射线 | 康普顿散射、内层光电离 |
| 紫外光 (UV) | 光电离（高能）、近紫外电子跃迁（晒伤） |
| 可见光 | 原子外层电子能级跃迁吸收 |
| 红外光 (IR) | 分子振动、晶格振动（致热） |
| 微波 | 分子转动与扭转 |

### 5.2 三种基本跃迁过程与粒子数反转

设低能级 $E_0$、激发态 $E_x$，光子满足 $hf = E_x - E_0$：

1. **吸收（Absorption）**：低能态原子吸光子跃迁至高能态。
2. **自发辐射（Spontaneous emission）**：激发态原子随机衰变放光子（普通光源机制；一般寿命约 $10^{-8}\ \mathrm{s}$，**亚稳态 metastable** 寿命可长约 $10^5$ 倍）。
3. **受激辐射（Stimulated emission）**：入射光子触发激发态原子跃迁，**发射出与入射光子完全全同的光子**（相同能量、相位、偏振、传播方向——激光相干性、单色性、准直性的根源）。

热平衡下按玻尔兹曼分布 $N_x = N_0 e^{-(E_x - E_0)/(k_B T)} < N_0$，由于单原子受激吸收与受激辐射概率相等，净效果必然是**吸收**。要实现光放大（**LASER**），必须打破热平衡，建立**粒子数反转（Population Inversion，$N_x > N_0$）**。

### 5.3 氦氖激光器 (He–Ne Laser, 1961)

![He–Ne 激光器能级与共振泵浦](assets/27/hene_laser_levels.svg)

*图 27.2　He–Ne 激光器能级结构、共振碰撞转移与 632.8 nm 受激辐射*


* 放电管内充入约 **20:80 的 He:Ne 混合气体**（**Ne 是发光工作物质**）。
* **泵浦机制**：电流电子先碰撞激发较轻的 **He 原子**到 $20.61\ \mathrm{eV}$ 亚稳态；该能级与 **Ne 原子**的 $20.66\ \mathrm{eV}$ 亚稳态 $E_2$ 极其接近，He–Ne 碰撞将能量共振转移至 Ne。
* **激光产生**：Ne 在 $E_2 \to E_1$ 之间形成粒子数反转，发射 **$632.8\ \mathrm{nm}$ 红光**，经两端反射镜 $M_1, M_2$（半透）谐振放大后输出。

---

## 6 Appendix 27A: 全同粒子、单重态/三重态与交换能

两个全同电子不能写成可区分的 $\psi_{100}(\vec{r}_1)\psi_{100}(\vec{r}_2)\lvert\uparrow\rangle_1\lvert\downarrow\rangle_2$，必须满足**交换反对称要求**。无自旋-轨道耦合时，双电子波函数可写为“空间 × 自旋”乘积，且两者对称性必须互补：

$$
\Psi = \Phi_{\mathrm{sym}}(\vec{r}_1,\vec{r}_2)\,\chi_{\mathrm{as}}(m_1,m_2) \qquad \text{或} \qquad \Psi = \Phi_{\mathrm{as}}(\vec{r}_1,\vec{r}_2)\,\chi_{\mathrm{sym}}(m_1,m_2)
$$

* **自旋单重态（Singlet，$S = 0$，仲氦 parahelium）**：

    $$
    \chi_{\mathrm{as}} = \frac{1}{\sqrt{2}}(\lvert\uparrow\downarrow\rangle - \lvert\downarrow\uparrow\rangle)
    $$

* **自旋三重态（Triplet，$S = 1$，$S_z = +1, 0, -1$，正氦 orthohelium）**：

    $$
    \chi_{\mathrm{sym}} \in \left\{\lvert\uparrow\uparrow\rangle,\; \frac{1}{\sqrt{2}}(\lvert\uparrow\downarrow\rangle + \lvert\downarrow\uparrow\rangle),\; \lvert\downarrow\downarrow\rangle\right\}
    $$

* **为何氦基态 $1s^2$ 没有三重态？** 基态两电子同处 $\psi_{100}$，无法构造非零反对称空间波函数 $\Phi_{\mathrm{as}} = 0$，故只允许单重态（泡利原理的直接推论！）。
* **交换能（Exchange Energy）**：对激发态 $1sn\ell$，单重态（空间对称、两电子靠得更近、排斥更大）与三重态（空间反对称、$\Phi_{\mathrm{as}}(\vec{r},\vec{r})=0$ 自动避开）存在能量差：

    $$
    E^T - E^S = -2J

    $$

![氦激发态单重态与三重态交换能劈裂](assets/27/he_singlet_triplet.svg)

*图 27.3　氦原子激发态 1snl 单重态（仲氦）与三重态（正氦）的交换能劈裂 2J*


  其中 $J$ 为交换积分（源自**库仑相互作用 + 波函数对称化**，而非微弱的磁偶极作用！$J>0$ 时自旋倾向平行，即铁磁性与洪特第一定则的微观根源）。光学偶极选择定则 $\Delta S = 0$ 禁止单重态与三重态之间的直接跃迁。

---

## 7 Appendix 27B: 周期表结构、马德隆规则与洪特规则

1. **构造原理（Aufbau Principle）与马德隆规则（Madelung's Rule）**：
   * 电子优先填入 **$n + \ell$ 最小**的子壳层；
   * 若 $n + \ell$ 相同，先填 **$n$ 较小**的。
   * 填充顺序：$1s, 2s, 2p, 3s, 3p, 4s, 3d, 4p, 5s, 4d, 5p, 6s, 4f, \dots$（*例外如铜 Cu 会从 $4s$ “借”一个电子填满 $3d^{10}$*）。
   * **六大完整周期元素数**：$2,\; 8(2+6),\; 8,\; 18(2+10+6),\; 18,\; 32(2+14+10+6)$。
2. **洪特规则（Hund's Rules，未满壳层）**：
   * **第一规则**：尽可能使电子**自旋平行排列**（最大化总自旋 $S$），本质是库仑能与交换能降低。
   * **第二规则**：在满足第一规则与泡利原理前提下，尽可能**最大化总轨道角动量 $L$**。
    * **第三规则**（源自自旋-轨道耦合）：总角动量为（半满以下取负号、半满以上取正号）：

        $J = \lvert L - S \rvert$（子壳层半满以下），$\quad J = L + S$（子壳层半满以上）。

   * **课件例题（镨 Pr，$4f^3$，$\ell = 3$）**：3 个电子自旋全朝上占据 $m_\ell = +3, +2, +1$，故 $S = 3/2$，$L = 3+2+1 = 6$；$4f$ 最多 14 个电子，当前 3 个属半满以下，故 **$J = \lvert 6 - 3/2\rvert = 9/2$**。
