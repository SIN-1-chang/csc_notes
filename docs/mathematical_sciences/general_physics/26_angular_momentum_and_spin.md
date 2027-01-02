# Chapter 26: Angular Momentum and Spin（角动量与电子自旋）

!!! abstract
    General Physics II | 第二十六章课堂、附录与作业整合笔记

    参考：

    - 课堂课件 `lecture26.pdf`: *Angular Momentum and Spin*（Xin Lu / Gentaro Watanabe）
    - 附录课件 `lecture26.pdf`, **Appendix 26A**: *The Emission Spectrum of Na*（自旋-轨道耦合与塞曼效应）
    - 延伸阅读：Halliday, Resnick & Krane, Chapter 48: *Properties of Atoms*
    - 对应作业：`homework11_25.pdf`（**P11-4**：泡利矩阵、自旋本征态与级联施特恩-格拉赫实验）

!!! warning "期末复习提示（来自 CC98 与课程 `review.pdf`）"

    - 课程官方 `review.pdf` 明确列出 `[L26] Orbital and spin magnetic dipole moments` 与原子能级磁矩。
    - 往届 `cc/llk` 与 `lx` 班同学多次提醒：**学期最后 1–2 讲**即便课堂节奏较赶，仍属于期末考察范围，务必结合本篇与第 27 章完整复习，并关注附录中的 **Spin-Orbit Coupling**。

---

## 0 本章在解决什么问题？（衔接与直觉地图）

第 25 章解出了氢原子的空间波函数，得到了轨道量子数 $(l, m_l)$，但实验发现银原子在非均匀磁场里竟劈裂成**偶数（2）条**——而 $2l+1$ 永远是奇数！本章揭开这个大秘密：**电子天生自带一种没有经典对应的内禀角动量——自旋（Spin）**，且它与磁场作用时直接变成最经典的**量子二能级系统（量子比特 qubit）**。

* **与光学第 20 章的惊人同构**：电子自旋的 $\lvert 0\rangle, \lvert 1\rangle, \lvert \pm\rangle, \lvert \pm i\rangle$ 对应偏振光的 $\lvert H\rangle, \lvert V\rangle, \lvert D/A\rangle, \lvert L/R\rangle$；级联施特恩-格拉赫装置就是电子版的「三偏振片实验」！
* **学习路线**：经典电流环与磁旋比 → 轨道角动量空间量子化 → 拉莫尔进动与 SG 实验 → 电子自旋与五大量子数 → 核磁共振与自旋-轨道耦合 → 泡利矩阵与级联 SG 演练。

---

## 1 经典电流环模型与磁旋比 (Classical Loop Model)

在玻尔模型中，质量为 $m$、电荷为 $-e$ 的电子绕核作半径为 $r$、速率为 $v$ 的匀速圆周运动：

1. **轨道角动量**：$L_{\mathrm{orb}} = mrv$。
2. **等效电流**：$i = \dfrac{e}{T} = \dfrac{e}{2\pi r / v} = \dfrac{ev}{2\pi r}$。
3. **轨道磁偶极矩大小**：

$$
\mu_{\mathrm{orb}} = i(\pi r^2) = \frac{evr}{2} = \frac{e}{2m} L_{\mathrm{orb}}
$$

4. **矢量关系（负号源于电子带负电）**：

$$
\vec{\mu}_{\mathrm{orb}} = -\frac{e}{2m}\,\vec{L}_{\mathrm{orb}} \equiv \gamma\,\vec{L}_{\mathrm{orb}}, \qquad \gamma = -\frac{e}{2m}
$$

   其中 $\gamma$ 称为**磁旋比（gyromagnetic ratio）**。因电子带负电，$\vec{\mu}_{\mathrm{orb}}$ 与 $\vec{L}_{\mathrm{orb}}$ **方向相反**；而质子带正电，其磁矩与自旋方向**相同**。

![电子绕核轨道角动量与磁矩](assets/26/electron_orbit_magnetic.svg)

*图 26.1　电子绕核轨道运动的角动量 L、角速度 ω 与相反方向的轨道磁矩 μorb*


---

## 2 轨道角动量量子化 (Orbital Angular Momentum)

### 2.1 角动量算符与对易直觉

经典矢量积 $\vec{L} = \vec{r}\times\vec{p}$ 在量子力学中将动量替换为算符 $\hat{\vec{p}} = -i\hbar\nabla$：

$$
\hat{\vec{L}} = \begin{vmatrix}
\hat{i} & \hat{j} & \hat{k} \\
x & y & z \\
-i\hbar\dfrac{\partial}{\partial x} & -i\hbar\dfrac{\partial}{\partial y} & -i\hbar\dfrac{\partial}{\partial z}
\end{vmatrix}
$$

显式写出 $z$ 分量算符（在球坐标下尤为简洁）：

$$
\hat{L}_z = -i\hbar\left(x\frac{\partial}{\partial y} - y\frac{\partial}{\partial x}\right) = -i\hbar\frac{\partial}{\partial \varphi}
$$

* **为何不能同时测准两个分量？** 启发式地，$\Delta L_x \Delta L_y$ 涉及互不对易的坐标与动量（如 $\Delta z \Delta p_z \ge \hbar/2$），因此 $\vec{L}$ 的任意两个分量（$L_x, L_y, L_z$）**不能同时具有确定值**，角动量矢量不可能严格沿着 $z$ 轴。
* **可以同时测准的力学量**：**$\hat{L}^2 = \hat{L}_x^2 + \hat{L}_y^2 + \hat{L}_z^2$** 与任意**一个**分量（习惯取 $\hat{L}_z$）可以同时拥有确定本征值。

### 2.2 典型轨道验证：$s$ 轨道与 $p$ 轨道

* **$s$ 轨道（$\ell = 0, m_\ell = 0$）**：仅依赖径向坐标 $\psi_{n00}(r,\theta,\varphi) = f(r)$，因不含 $\varphi, \theta$：

$$
\hat{L}^2 \psi_{n00} = 0, \qquad \hat{L}_z \psi_{n00} = 0
$$

* **$p$ 轨道（$\ell = 1, m_\ell = +1, 0, -1$）**：
  * $p_x + ip_y$（$m_\ell = +1$）：$g(r)(x+iy) = \tilde{g}(r)\sin\theta\,e^{i\varphi} \implies \hat{L}_z = +\hbar$
  * $p_z$（$m_\ell = 0$）：$g(r)z = \tilde{g}(r)\cos\theta \implies \hat{L}_z = 0$
  * $p_x - ip_y$（$m_\ell = -1$）：$g(r)(x-iy) = \tilde{g}(r)\sin\theta\,e^{-i\varphi} \implies \hat{L}_z = -\hbar$
  * 三者均满足 $\hat{L}^2 \psi = 1(1+1)\hbar^2 \psi = 2\hbar^2 \psi$。

### 2.3 空间量子化与玻尔磁子

对氢原子或一般中心力场中的电子，轨道角动量与轨道磁矩均严格量子化：

$$
L = \sqrt{\ell(\ell+1)}\,\hbar, \qquad \ell = 0, 1, 2, \dots, n-1 \quad (\text{记作 } s, p, d, f, \dots)
$$

$$
L_z = m_\ell \hbar, \qquad m_\ell = -\ell, -\ell+1, \dots, +\ell \quad (\text{共 } 2\ell+1 \text{ 个取值})
$$

半经典倾角满足 $\cos\theta = \dfrac{L_z}{L} = \dfrac{m_\ell}{\sqrt{\ell(\ell+1)}} < 1$（永远无法严格等于 $\pm 1$）。相应的**轨道磁偶极矩**为：

$$
\mu_{\mathrm{orb}} = \lvert\gamma\rvert L = \frac{e}{2m}\sqrt{\ell(\ell+1)}\,\hbar = \sqrt{\ell(\ell+1)}\,\mu_B, \qquad
\mu_{\mathrm{orb},z} = \gamma L_z = -m_\ell \mu_B
$$

其中定义**玻尔磁子（Bohr magneton）**：

$$
\mu_B \equiv \frac{eh}{4\pi m} = \frac{e\hbar}{2m} \approx 9.274 \times 10^{-24}\ \mathrm{J/T}
$$

---

## 3 磁场中的磁偶极子：拉莫尔进动与施特恩-格拉赫实验

### 3.1 均匀磁场：力矩、势能与拉莫尔进动 (Larmor Precession)

外加均匀磁场 $\vec{B}$ 对磁偶极矩 $\vec{\mu}$ 施加力矩：

$$
\vec{\tau} = \frac{d\vec{L}}{dt} = \vec{\mu}\times\vec{B} = \gamma\,\vec{L}\times\vec{B} = (-\gamma\vec{B})\times\vec{L}
$$

因此 $\vec{L}$ 的端点绕 $\vec{B}$ 方向做圆锥面进动，其**拉莫尔进动角频率**为：

$$
\vec{\omega}_L = -\gamma\vec{B} \qquad \left(\text{对电子轨道磁矩，}\omega_L = \frac{eB}{2m}\right)
$$

对应的相互作用势能为（平行时能量最低，反平行时能量最高）：

$$
U_B = -\vec{\mu}\cdot\vec{B} = -\mu B \cos\theta
$$

### 3.2 非均匀磁场中的偏转力

若磁场沿 $z$ 方向存在梯度 $\vec{B}(z) = B(z)\hat{k}$，则 $U(z) = -\mu_z B(z)$，磁偶极子受沿 $z$ 方向的净力：

$$
F_z = -\frac{dU}{dz} = \mu_z \frac{dB}{dz}
$$

> **辨析**：中性银原子净电荷 $q = 0$，不受洛伦兹力 $q\vec{v}\times\vec{B}$；使其发生偏转的是**磁场梯度对磁偶极矩的作用力** $\mu_z \frac{dB}{dz}$。

### 3.3 施特恩-格拉赫实验 (Stern–Gerlach Experiment, 1922)

![空间量子化与施特恩-格拉赫实验](assets/26/stern_gerlach_and_cone.svg)

*图 26.2　轨道角动量空间量子化（ℓ = 2）与施特恩-格拉赫两束分裂实验*


银原子束（电中性）经准直狭缝穿过强梯度非均匀磁场后打在玻璃板上：

* **经典预期**：$\mu_z$ 可在 $[-\mu, +\mu]$ 间连续取值，玻璃板上应出现一条**连续竖直条带**（中间最浓）。
* **实验结果**：出现**上下对称的两颗分立银斑**！
* **理论危机与自旋的提出**：
  * 早期旧量子论（Bohr–Sommerfeld）曾误以为对应 $\ell = 1$ 的两个投影，但**新量子力学（薛定谔方程）**预言 $\ell = 1$ 应分裂为 $2\ell + 1 = 3$ 束（奇数束）！
  * 事实上，银原子基态电子构型为 $[\mathrm{Kr}]\,4d^{10}5s^1$，内层满壳层磁矩全部抵消，只剩单个 $5s^1$ 价电子，而 **$s$ 电子轨道角动量 $\ell = 0$**（$\mu_{\mathrm{orb}} = 0$）！
  * **结论**：Uhlenbeck & Goudsmit（1925–1926）提出电子必然具有一种无经典对应的内禀角动量——**自旋（Spin）**。

---

## 4 电子自旋与五大量子数汇总 (Electron Spin)

电子的自旋是与其质量、电荷同样基本的内禀属性（并非经典意义上的“小球自转”；其严格理论基础由狄拉克相对论量子力学给出）。对于电子（以及质子、中子）：

$$
s = \frac{1}{2}, \qquad S = \sqrt{s(s+1)}\,\hbar = \frac{\sqrt{3}}{2}\hbar, \qquad S_z = m_s \hbar \quad \left(m_s = \pm\frac{1}{2}\right)
$$

电子自旋磁矩的**朗德/自旋 $g$ 因子约为 $g = 2$**（QED 精密修正为 $2.00232$），即自旋角动量产生磁矩的效率是轨道角动量的**两倍**：

$$
\vec{\mu}_s = g\gamma\,\vec{S} = -\frac{e}{m}\vec{S}
$$

$$
\mu_s = g\lvert\gamma\rvert S = \frac{e}{m}\sqrt{s(s+1)}\,\hbar = \sqrt{3}\,\mu_B, \qquad
\mu_{s,z} = -g m_s \mu_B = \mp \mu_B
$$

!!! note "原子中电子的五个量子数速查（Halliday Table 40-1）"
    | 量子数 | 符号 | 允许取值 | 决定物理量 |
    | :--- | :---: | :---: | :--- |
    | 主量子数 | $n$ | $1, 2, 3, \dots$ | 能量主项与距核尺度 |
    | 轨道量子数 | $\ell$ | $0, 1, 2, \dots, n-1$ | 轨道角动量大小 $\sqrt{\ell(\ell+1)}\hbar$ |
    | 轨道磁量子数 | $m_\ell$ | $-\ell, \dots, 0, \dots, +\ell$ | 轨道角动量 $z$ 分量 $m_\ell\hbar$ |
    | 自旋量子数 | $s$ | $1/2$（电子固定） | 自旋角动量大小 $\frac{\sqrt{3}}{2}\hbar$ |
    | 自旋磁量子数 | $m_s$ | $+1/2, -1/2$ | 自旋 $z$ 分量 $m_s\hbar$ |

    对多电子原子，总角动量为 $\vec{J} = \sum_i \vec{L}_i + \sum_i \vec{S}_i$。由于 $\vec{\mu}_s$ 前多出因子 $g=2$，总磁矩矢量 $\vec{\mu}$ 与总角动量 $\vec{J}$ **一般不严格反向共线**，只有其在 $\vec{J}$ 上的投影构成有效磁矩 $\vec{\mu}_{\mathrm{eff}}$。

---

## 5 核磁共振 (NMR) 与磁共振成像 (MRI)

氢核（质子）是带正电的自旋 $1/2$ 粒子，其磁矩 $\vec{\mu}$ 与自旋 $\vec{S}$ **同向**。置于磁场 $\vec{B} = B\hat{k}$ 中时发生塞曼劈裂：

* **自旋向上（$\mu_z > 0$，与 $\vec{B}$ 同向）**：**低能态** $U_{\uparrow} = -\mu_z B$（*注意与电子相反！*）
* **自旋向下（$\mu_z < 0$，与 $\vec{B}$ 反向）**：**高能态** $U_{\downarrow} = +\mu_z B$
* **共振跃迁能差**（射频 RF 波段光子）：

$$
\Delta E = \hbar\omega = hf = 2\mu_z B
$$

  其中 $B = \lvert\vec{B}_{\mathrm{ext}} + \vec{B}_{\mathrm{int}}\rvert$。由于分子内不同化学基团（如乙醇 $\mathrm{CH_3CH_2OH}$ 中的 $\mathrm{CH_3}$、$\mathrm{CH_2}$、$\mathrm{OH}$）周围的**局部内磁场 $\vec{B}_{\mathrm{int}}$** 不同，固定 RF 频率扫描外场 $B_{\mathrm{ext}}$ 即可测得特征吸收峰（**NMR 谱**）。

* **MRI 成像原理**：强磁场使人体质子部分极化，施加射频脉冲激发自旋翻转，关闭脉冲后质子弛豫发射拉莫尔频率 $\omega_L = \gamma_p B$ 的 RF 信号；**在空间施加磁场梯度**即可让不同位置对应不同拉莫尔频率，从而实现空间定位成像。

---

## 6 Appendix 26A: 自旋-轨道耦合与塞曼效应 (Fine Structure & Zeeman Effect)

### 6.1 自旋-轨道耦合 (Spin–Orbit Coupling)

在电子静止参考系中，带正电的原子核绕电子运动，产生正比于 $\vec{L}$ 的等效内部磁场 $\vec{B}^* \propto \vec{L}$。该磁场与电子自旋磁矩相互作用，形成相对论效应的**自旋-轨道耦合哈密顿量**：

$$
H_{\mathrm{SO}} = \xi_{n\ell}\,\vec{L}\cdot\vec{S} \qquad (\xi_{n\ell} > 0)
$$

引入**总角动量 $\vec{J} = \vec{L} + \vec{S}$**，两边平方得：

$$
\vec{J}^2 = \vec{L}^2 + \vec{S}^2 + 2\vec{L}\cdot\vec{S} \implies \vec{L}\cdot\vec{S} = \frac{\vec{J}^2 - \vec{L}^2 - \vec{S}^2}{2} = \frac{\hbar^2}{2}\big[j(j+1) - \ell(\ell+1) - s(s+1)\big]
$$

*(课件记号中常将 $\hbar$ 吸收进 $\xi_{n\ell}$ 单位，直接以无量纲 $j(j+1)-\ell(\ell+1)-s(s+1)$ 计算能量劈裂。)*

### 6.2 经典例题：钠原子 D 双线劈裂（计算 $\xi_{3p}$）

钠原子（Na）基态为 $[\mathrm{Ne}]3s^1$，第一激发态为 $[\mathrm{Ne}]3p^1$。因 $3s$ 电子比 $3p$ 更易“穿透（penetrate）”内层 $1s/2s/2p$ 的屏蔽层，$3s$ 能量显著低于 $3p$（不像氢原子那样简并）。钠黄光（$\approx 2.1\ \mathrm{eV}$）来自 $3p \to 3s$ 跃迁，无外场时呈现两条精细结构双线（Na D-lines：**$588.9950\ \mathrm{nm}$** 与 **$589.5924\ \mathrm{nm}$**），能差 $\Delta E = 2.1\ \mathrm{meV}$。

对 $3p$ 态（$\ell = 1, s = 1/2$），$\ell(\ell+1) = 2$，$s(s+1) = 3/4$，$j$ 可取 $3/2$ 或 $1/2$：

| 精细结构能级 | $j$ | $j(j+1)$ | $\langle\vec{L}\cdot\vec{S}\rangle / \hbar^2 = \frac{j(j+1)-2-3/4}{2}$ | 能量偏移 |
| :--- | :---: | :---: | :---: | :---: |
| $3p_{3/2}$ | $3/2$ | $15/4$ | $+\dfrac{1}{2}$ | $+\dfrac{1}{2}\xi_{3p}$ |
| $3p_{1/2}$ | $1/2$ | $3/4$ | $-1$ | $-\xi_{3p}$ |

故劈裂宽度为：

$$
\Delta E = \frac{1}{2}\xi_{3p} - (-\xi_{3p}) = \frac{3}{2}\xi_{3p} = 2.1\ \mathrm{meV} \implies \boxed{\xi_{3p} = 1.4\ \mathrm{meV}}
$$

![钠原子 3p 自旋-轨道耦合劈裂](assets/26/na_spin_orbit.svg)

*图 26.3　钠原子 3p 能级自旋-轨道耦合劈裂与 D 双线跃迁*


### 6.3 塞曼效应 (Zeeman Effect)

若再施加弱外磁场 $\vec{B}$，能级进一步按总磁量子数 $m_j$ 劈裂（由**朗德 $g_j$ 因子**决定）：

* $3s_{1/2}$：$g_j = 2$；$3p_{1/2}$：$g_j = 2/3$；$3p_{3/2}$：$g_j = 4/3$。
* 电偶极跃迁选择定则：$\Delta j = 0, \pm 1$，$\Delta m_j = 0, \pm 1$（且 $\Delta m_j = 0$ 与 $\pm 1$ 对应不同偏振态），从而将钠 D 双线分别分裂为四线（$3p_{1/2}\to 3s_{1/2}$）与六线（$3p_{3/2}\to 3s_{1/2}$）。

---

!!! tip "两个必懂的角动量量子直觉"

    1. **为什么角动量矢量不能「笔直指向上方 $z$ 轴」？**
       若角动量 $\vec{L}$ 完全沿着 $z$ 轴，就意味着我们**同时**精确知道了 $L_z = L$ 且 $L_x = 0, \ L_y = 0$。但角动量三个分量互不对易（$[L_x, L_y] = i\hbar L_z$，对自旋同样有 $[S_x, S_y] = i\hbar S_z$），不能同时拥有确定值！所以即便取到最大投影 $m_l = l$，矢量长度仍为 $\sqrt{l(l+1)}\hbar > l\hbar$，只能在以 $z$ 轴为轴的**圆锥面上进动**（留给 $L_x, L_y$ 不可消除的量子涨落）。
    2. **为什么 $S_z$ 与 $S_x$ 不能同时确定？用泡利矩阵一秒检验**：
       直接算矩阵乘积 $XY - YX = \begin{pmatrix} i & 0 \\ 0 & -i \end{pmatrix} - \begin{pmatrix} -i & 0 \\ 0 & i \end{pmatrix} = 2iZ$，于是：

    $$
    [S_x, S_y] = \frac{\hbar^2}{4}[X, Y] = \frac{\hbar^2}{4}(2iZ) = i\hbar S_z
    $$

       （循环置换 $x \to y \to z \to x$ 同样成立！）

<details markdown="1">
<summary>进阶演练：求 $Y$ 矩阵本征态 $|\pm i\rangle$、计算任意叠加态期望值 $\langle S_x\rangle, \langle S_y\rangle, \langle S_z\rangle$ 及三级 SG 复活之谜</summary>

**演练 ①：求 $Y = \begin{pmatrix} 0 & -i \\ i & 0 \end{pmatrix}$ 的归一化本征态（即 $S_y = \pm\hbar/2$ 态）**

设 $Y\begin{pmatrix} a \\ b \end{pmatrix} = \lambda\begin{pmatrix} a \\ b \end{pmatrix}$，即 $\begin{pmatrix} -ib \\ ia \end{pmatrix} = \lambda\begin{pmatrix} a \\ b \end{pmatrix}$：

* $\lambda = +1$：$-ib = a \implies b = ia$，归一化得 **$\lvert +i\rangle = \dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ i \end{pmatrix} = \dfrac{1}{\sqrt{2}}(\lvert 0\rangle + i\lvert 1\rangle)$**；
* $\lambda = -1$：$-ib = -a \implies b = -ia$，归一化得 **$\lvert -i\rangle = \dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -i \end{pmatrix} = \dfrac{1}{\sqrt{2}}(\lvert 0\rangle - i\lvert 1\rangle)$**。

*(速记：$Z$ 本征基是 $\lvert 0\rangle, \lvert 1\rangle$；$X$ 本征基是 $\lvert \pm\rangle = \frac{1}{\sqrt{2}}(\lvert 0\rangle \pm \lvert 1\rangle)$；$Y$ 本征基是 $\lvert \pm i\rangle = \frac{1}{\sqrt{2}}(\lvert 0\rangle \pm i\lvert 1\rangle)$——与光学 $\lvert H/V\rangle, \lvert D/A\rangle, \lvert L/R\rangle$ 逐一对应！)*

---

**演练 ②：给定一般叠加态 $\lvert\psi\rangle = \dfrac{3}{5}\lvert 0\rangle + \dfrac{4i}{5}\lvert 1\rangle$，求沿 $z, x, y$ 测自旋的概率与期望值**

先检验归一化：$\left\lvert\frac{3}{5}\right\rvert^2 + \left\lvert\frac{4i}{5}\right\rvert^2 = \frac{9}{25} + \frac{16}{25} = 1$（合法！）。

1. **测 $S_z$**：
   * $P(+\hbar/2) = \lvert\langle 0\vert\psi\rangle\rvert^2 = \left(\frac{3}{5}\right)^2 = \mathbf{0.36}$，$P(-\hbar/2) = \left(\frac{4}{5}\right)^2 = \mathbf{0.64}$；
   * $\langle S_z\rangle = \left(+\frac{\hbar}{2}\right)(0.36) + \left(-\frac{\hbar}{2}\right)(0.64) = \mathbf{-0.14\,\hbar}$。
2. **测 $S_x$**（用 $\langle +\vert = \frac{1}{\sqrt{2}}(1, 1)$）：
   * $P(+\hbar/2) = \left\lvert\frac{1}{\sqrt{2}}\left(\frac{3}{5} + \frac{4i}{5}\right)\right\rvert^2 = \frac{1}{2}\cdot\frac{9 + 16}{25} = \mathbf{0.50}$，$P(-\hbar/2) = \mathbf{0.50}$；
   * $\langle S_x\rangle = \mathbf{0}$。
3. **测 $S_y$**（用 $\langle +i\vert = \frac{1}{\sqrt{2}}(1, -i)$，注意取**复共轭**！）：
   * $\langle +i\vert\psi\rangle = \frac{1}{\sqrt{2}}\left(\frac{3}{5} + (-i)\cdot\frac{4i}{5}\right) = \frac{1}{\sqrt{2}}\left(\frac{3}{5} + \frac{4}{5}\right) = \frac{7}{5\sqrt{2}}$；
   * $P(+\hbar/2) = \left(\frac{7}{5\sqrt{2}}\right)^2 = \frac{49}{50} = \mathbf{0.98}$，$P(-\hbar/2) = \frac{1}{50} = \mathbf{0.02}$；
   * $\langle S_y\rangle = \frac{\hbar}{2}(0.98 - 0.02) = \mathbf{+0.48\,\hbar}$。

*(关键领悟：两个分量间的**相对相位 $i$** 完全不改变 $S_z$ 的测量结果，却让这个态几乎完全沿 $+y$ 方向极化——$98\%$ 概率测得 $S_y = +\hbar/2$！)*

---

**演练 ③：为什么三级级联 SG 实验 `Z → X(仅留 |+⟩) → Z` 会重新「复活」出 $S_z = -\hbar/2$？**

1. **第一级 SG-Z**（筛选出 $\lvert 0\rangle$）：所有电子此时 $100\%$ 确定为 $S_z = +\hbar/2$。
2. **第二级 SG-X**（挡住 $\lvert -\rangle$，只留 $\lvert +\rangle$）：由于 $\lvert 0\rangle = \frac{1}{\sqrt{2}}(\lvert +\rangle + \lvert -\rangle)$，有一半电子通过并**坍缩**到纯态 $\lvert +\rangle$。**关键点**：$\lvert +\rangle$ 是 $S_x$ 的本征态，它**抹掉了原本关于 $S_z$ 的记忆**！
3. **第三级 SG-Z**：把 $\lvert +\rangle$ 展开回 $Z$ 基，得到 $\lvert +\rangle = \frac{1}{\sqrt{2}}(\lvert 0\rangle + \lvert 1\rangle)$！于是刚刚还被第一级彻底排除掉的 **$S_z = -\hbar/2$（$\lvert 1\rangle$）分量竟以 $50\%$ 概率（总入射的 $25\%$）重新出现**！

这与光学里「在两片正交偏振片（0° 与 90°）之间斜插一片 45° 偏振片，原本全黑的屏幕立刻重新透光 $I_0/8$」是**完全同一个物理机制**。

</details>

## 7 课后作业重点精解 (Homework 11: P11-4)

<details markdown="1">
<summary>P11-4: 泡利矩阵、自旋本征态与级联施特恩-格拉赫实验（高频必考！）</summary>

**题目**：泡利矩阵定义为：

$$
X = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \qquad
Y = \begin{pmatrix} 0 & -i \\ i & 0 \end{pmatrix}, \qquad
Z = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}
$$

并定义自旋算符 $S_x = \frac{\hbar}{2}X, \; S_y = \frac{\hbar}{2}Y, \; S_z = \frac{\hbar}{2}Z$。

1. **(a)** 证明 $\lvert 0\rangle = \begin{pmatrix} 1 \\ 0 \end{pmatrix}$ 与 $\lvert 1\rangle = \begin{pmatrix} 0 \\ 1 \end{pmatrix}$ 是 $Z$ 的归一化本征态，本征值分别为 $+1$ 与 $-1$。
2. **(b)** 用 $\lvert 0\rangle, \lvert 1\rangle$ 表示 $X$ 的归一化本征态 $\lvert +\rangle, \lvert -\rangle$（满足 $X\lvert\pm\rangle = \pm\lvert\pm\rangle$）。
3. **(c)** 将处于 $\lvert +\rangle$ 态的电子束射入测 $S_z$ 的 SG 装置，求得到 $\pm\hbar/2$ 的概率 $P(\pm\hbar/2)$。
4. **(d)** 级联装置：先经 $S_x$ 测量，再经 $S_z$ 测量。若入射 $N$ 个 $S_z = +\hbar/2$ 的电子，最终从 $S_z = \pm\hbar/2$ 出射的电子数各为多少？

![级联施特恩-格拉赫实验框图](assets/26/sg_cascade.svg)

*图 26.4（习题 P11-4）　先测 Sx、仅保留 |+⟩ 再测 Sz 的级联测量结果*

5. **(e)** 同上装置，若入射 $N$ 个 $S_x = +\hbar/2$ 的电子呢？

---

**详细解答**：

**(a) 验证 $Z$ 的本征态与归一化**

$$
Z\lvert 0\rangle = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}\begin{pmatrix} 1 \\ 0 \end{pmatrix} = \begin{pmatrix} 1 \\ 0 \end{pmatrix} = (+1)\lvert 0\rangle, \qquad
Z\lvert 1\rangle = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}\begin{pmatrix} 0 \\ 1 \end{pmatrix} = \begin{pmatrix} 0 \\ -1 \end{pmatrix} = (-1)\lvert 1\rangle
$$

且 $\langle 0\vert 0\rangle = 1^2 + 0^2 = 1$，$\langle 1\vert 1\rangle = 0^2 + 1^2 = 1$，$\langle 0\vert 1\rangle = 0$。故 $S_z = \frac{\hbar}{2}Z$ 的本征值为 $\pm\hbar/2$。

**(b) 求 $X$ 的归一化本征态**

设 $\begin{pmatrix} a \\ b \end{pmatrix}$ 满足 $X\begin{pmatrix} a \\ b \end{pmatrix} = \lambda\begin{pmatrix} a \\ b \end{pmatrix}$，即 $\begin{pmatrix} b \\ a \end{pmatrix} = \lambda\begin{pmatrix} a \\ b \end{pmatrix}$：

* $\lambda = +1$：$b = a$，归一化 $\lvert a\rvert^2 + \lvert b\rvert^2 = 1 \implies \lvert +\rangle = \dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ 1 \end{pmatrix} = \dfrac{1}{\sqrt{2}}(\lvert 0\rangle + \lvert 1\rangle)$；
* $\lambda = -1$：$b = -a$，归一化得 $\lvert -\rangle = \dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -1 \end{pmatrix} = \dfrac{1}{\sqrt{2}}(\lvert 0\rangle - \lvert 1\rangle)$。

**(c) 测量概率**

$$
P(+\hbar/2) = \lvert\langle 0\vert +\rangle\rvert^2 = \left\lvert\frac{1}{\sqrt{2}}\right\rvert^2 = \frac{1}{2}, \qquad
P(-\hbar/2) = \lvert\langle 1\vert +\rangle\rvert^2 = \left\lvert\frac{1}{\sqrt{2}}\right\rvert^2 = \frac{1}{2}
$$

**(d) 入射 $N$ 个 $\lvert 0\rangle$（$S_z = +\hbar/2$），先测 $S_x$ 再测 $S_z$**

注意：本题题干表述是两路 $S_x$ 输出**是否都进入**后续 $S_z$ 装置（或仅保留单路）：

* **若中间只选取其中一路（如 $S_x = +\hbar/2$）进入 $S_z$**：第一步投影后剩 $N/2$ 个 $\lvert +\rangle$，再经 $S_z$ 各占 $1/2$，最终 $S_z = +\hbar/2$ 与 $-\hbar/2$ 各出射 **$N/4$** 个。
* **若两路（$\lvert +\rangle$ 与 $\lvert -\rangle$）各自独立经 $S_z$ 后汇总**（非相干混合态）：$\frac{N}{2}\cdot\frac{1}{2} + \frac{N}{2}\cdot\frac{1}{2} = \dfrac{N}{2}$，则两路各出射 **$N/2$** 个。
  *(关键洞察：测量 $S_x$ 会破坏原有的 $S_z$ 确定状态，因此即使最初全都是 $S_z = +\hbar/2$，现在仍会有一半变成 $S_z = -\hbar/2$！)*

**(e) 入射 $N$ 个 $\lvert +\rangle$（$S_x = +\hbar/2$），先测 $S_x$ 再测 $S_z$**

$\lvert +\rangle$ 本身就是 $S_x$ 的本征态，故经过第一步 $S_x$ 后**全部 $N$ 个电子**都从 $S_x = +\hbar/2$ 通道通过（状态不变），随后进入 $S_z$ 测量，由 (c) 得最终 $S_z = +\hbar/2$ 与 $S_z = -\hbar/2$ 各出射 **$N/2$** 个。

*(延伸对比：第 20 章的偏振基 $\lvert H\rangle, \lvert V\rangle, \lvert D\rangle, \lvert A\rangle, \lvert R\rangle, \lvert L\rangle$ 与这里的 $\lvert 0\rangle, \lvert 1\rangle, \lvert +\rangle, \lvert -\rangle$ 在数学上完全同构！)*

</details>
