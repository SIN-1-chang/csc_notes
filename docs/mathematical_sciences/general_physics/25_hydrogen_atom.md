# Chapter 25: The Hydrogen Atom（氢原子）

!!! abstract
    General Physics II | 第二十五章课堂与教材整合笔记
    
    参考：
    
    - 课堂课件 `lecture25(2).pdf`: *The Hydrogen Atom*（Xin Lu / Gentaro Watanabe）
    - 配套教材 `quantum part textbook.pdf`, §4.1 (*Discrete Energy Levels in a Hydrogen Atom*) & §7.1 (*Schrödinger's Model for the Hydrogen Atom*)（Xin Wan）
    - 延伸阅读：Halliday, Resnick & Krane, Chapter 48: *Properties of Atoms*
    - 对应作业：`homework11_25.pdf`（P11-2：巴耳末系 $(n, m)$ 提取；P11-3：不确定度原理估算一维谐振子基态能量）

## 0 本章在解决什么问题？（衔接与直觉地图）

第 24 章的方势阱是人工简化的理想盒子；本章终于迎战自然界最真实的束缚系统——**氢原子（质子 + 电子的库仑势 $U(r) = -\frac{e^2}{4\pi\epsilon_0 r}$）**！

* **为什么既有玻尔模型又要学薛定谔方程？** 玻尔模型用「圆轨道 + 整数波长驻波」蒙对了氢原子能级 $E_n = -13.6/n^2\text{ eV}$ 和光谱公式，但它错把电子当扁平圆环、还误称基态角动量为 $\hbar$；三维薛定谔方程给出了真正的**电子云、$n/l/m_l$ 三个量子数、离心势垒和 $1s$ 零角动量**。
* **最核心物理图像**：径向方程里的**有效势 $U_{\text{eff}}(r)$** 多出了一项排斥性的「离心势垒」，一眼就能看穿为什么 $p, d, f$ 轨道在原子核处概率为零而 $s$ 轨道不为零！
* **学习路线**：经典坍缩危机 → 玻尔模型与三大光谱线系 → 不确定度估算基态 → **三维径向方程、有效势与节点计数规则** → $1s$ 平均半径与 Quiz 演算。

---

## 1 经典行星模型的困境与氢原子光谱 (Mystery of the Hydrogen Atom)

### 1.1 经典库仑轨道与辐射坍缩危机

因为质子质量远大于电子质量（$m_p / m_e \approx 1836$），可将质子（电荷 $+e$）视为固定在原点的中心力场源，电子（电荷 $-e$）在库仑引力下作圆周运动：

$$
\frac{1}{4\pi\epsilon_0}\frac{e^2}{r^2} = m\frac{v^2}{r}
$$

由此可得经典库仑势能 $E_C$、动能 $E_K$ 与总能量 $E$ 的维里关系（Virial relation）：

$$
E_C = -\frac{e^2}{4\pi\epsilon_0 r} = -mv^2 = -2E_K \implies E = E_K + E_C = \frac{E_C}{2} = -E_K = -\frac{1}{2}\left(\frac{e^2}{4\pi\epsilon_0 r}\right)
$$

* **经典电动力学的致命矛盾**：作圆周运动的电子具有向心加速度，按经典电磁学必然持续辐射电磁波、不断损失能量，导致轨道半径迅速缩小并最终与质子相撞坍缩——**经典物理无法解释原子为何稳定存在**。
* **实验线索（氢原子分立光谱）**：气体放电管中氢原子在可见光波段**只发射和吸收四条分立谱线**（656 nm 红、486 nm 蓝绿、434 nm 蓝紫、410 nm 紫），而非连续光谱。

---

## 2 玻尔氢原子模型 (The Bohr Model, 1913)

### 2.1 两条大胆假设与德布罗意驻波解释

玻尔（Niels Bohr）在 1913 年提出两条假设（在当时缺乏理论依据，但成功解释了可见光谱与稳定性）：

1. 电子像行星绕太阳一样沿圆形轨道绕核运动；
2. 电子轨道角动量的大小**量子化**为 $\hbar$ 的正整数倍：

$$
L = rmv = n\hbar, \qquad n = 1, 2, 3, \dots
$$

* **物理意义（德布罗意物质波驻波）**：由 $\lambda = h/p = h/(mv)$ 可得 $\lambda / r = h / (rmv) = h/L$，即：

$$
\frac{2\pi r}{\lambda} = \frac{L}{\hbar} = n \iff 2\pi r = n\lambda
$$

  **$L = n\hbar$ 等价于轨道周长恰好包含整数个德布罗意波长**，使电子波函数绕核一周后相位刚好回到初值（形成闭合驻波）。

### 2.2 量子化半径、能级与常用物理常数组合

联立经典向心力方程 $\frac{e^2}{4\pi\epsilon_0 r^2} = \frac{mv^2}{r}$ 与角动量量子化 $v = \frac{n\hbar}{mr}$：

* **轨道半径**：

$$
r_n = n^2 a_B, \qquad a_B = \frac{\hbar^2}{m e^2/(4\pi\epsilon_0)} = 0.529\text{ Å}
$$

  其中 **$a_B$（玻尔半径，Bohr radius）**是氢原子最小可能轨道（$n = 1$）的半径。禁止取 $n = 0$，防止电子坍缩进核内。

* **量子化能级**：

$$
E_n = \frac{1}{2}mv^2 - \frac{e^2}{4\pi\epsilon_0 r_n} = -\frac{E_R}{n^2}, \qquad E_R = \frac{\hbar^2}{2ma_B^2} = \frac{m\big[e^2/(4\pi\epsilon_0)\big]^2}{2\hbar^2} = 13.6\text{ eV}
$$

  其中 **$E_R$（里德伯能量，Rydberg）**是氢原子基态结合能；每个轨道仍满足 $E = E_C/2 = -E_K$。

* **常用物理常数组合速查**（微观计算极省力）：
  * $hc = 12400\text{ eV}\cdot\text{Å}$，$\hbar c = hc/(2\pi) = 1973\text{ eV}\cdot\text{Å}$
  * $e^2/(4\pi\epsilon_0) = 14.4\text{ eV}\cdot\text{Å}$
  * $m_e c^2 = 511{,}000\text{ eV} = 0.511\text{ MeV}$，$m_p/m_e = 1836$
  * $k_B T_{\text{room}} = 1/40\text{ eV}$
  * *验算示例*：$a_B = \dfrac{(\hbar c)^2}{(m_e c^2)[e^2/(4\pi\epsilon_0)]} = \dfrac{1973^2}{511{,}000 \times 14.4} \approx 0.529\text{ Å}$。

### 2.3 氢原子光谱与三大线系

![氢原子玻尔能级与三大谱线系](assets/25/hydrogen_bohr_levels.svg)

*图 25.1　氢原子玻尔能级图与莱曼、巴耳末、帕申三大线系跃迁*


电子在能级 $m$ 与 $n$（$m > n$）之间跃迁时，吸收或发射单个光子，频率与波长满足：

$$
\hbar\omega_{nm} = E_R\left(\frac{1}{n^2} - \frac{1}{m^2}\right), \qquad \frac{1}{\lambda} = \frac{E_R}{hc}\left(\frac{1}{n^2} - \frac{1}{m^2}\right), \qquad \frac{hc}{E_R} = 912\text{ Å}
$$

| 线系名称 | 终态能级 $n$ | 跃迁始态 $m$ | 光谱波段 | 典型波长 |
| :--- | :---: | :--- | :--- | :--- |
| **莱曼系（Lyman）** | $n = 1$ | $m = 2, 3, 4, \dots$ | 紫外光 | 122, 103, 97, 95, 94 nm |
| **巴耳末系（Balmer）** | $n = 2$ | $m = 3, 4, 5, 6, \dots$ | **可见光**（前四条） | **656, 486, 434, 410 nm**（详见 **P11-2**） |
| **帕申系（Paschen）** | $n = 3$ | $m = 4, 5, 6, \dots$ | 红外光 | 1875, 1282, 1094 nm |

---

## 3 用不确定度原理估算基态能量 (GS Energy from Uncertainty Principle)

基态能量是海森堡不确定度原理所允许的最低总能量。以波函数空间尺度 $\Delta r$ 估计电子位置不确定度，则动量不确定度约为 $\Delta p \sim \hbar / \Delta r$，从而总能量估计为：

$$
E(\Delta r) \sim \frac{(\Delta p)^2}{2m} - \frac{e^2}{4\pi\epsilon_0 \Delta r} = \frac{\hbar^2}{2m(\Delta r)^2} - \frac{e^2}{4\pi\epsilon_0 \Delta r}
$$

对 $\Delta r$ 求导并令其为零以寻找能量极小值：

$$
\frac{dE}{d(\Delta r)} = -\frac{\hbar^2}{m(\Delta r)^3} + \frac{e^2}{4\pi\epsilon_0 (\Delta r)^2} = 0 \implies \Delta r = \frac{\hbar^2}{m e^2/(4\pi\epsilon_0)} \equiv a_B
$$

代回 $E(\Delta r)$ 即精确给出基态能量尺度：

$$
E_{\min} = \frac{\hbar^2}{2m a_B^2} - \frac{e^2}{4\pi\epsilon_0 a_B} = -\frac{m\big[e^2/(4\pi\epsilon_0)\big]^2}{2\hbar^2} \equiv -E_R = -13.6\text{ eV}
$$

* **能量-时间不确定度关系**：$\Delta t \cdot \Delta E \ge \hbar / 2$。对于**定态**（如基态），其寿命 $\Delta t = \infty$，因此总能量 $E$ 是**严格确定**的（$\Delta E = 0$）；但定态内的**动能与势能各自仍存在不确定度**（源于位置与动量的涨落）。

---

## 4 氢原子的薛定谔方程解与电子云 (Schrödinger's Model)

### 4.1 球坐标分离变量与三个量子数

在三维中心库仑势 $U(r) = -\dfrac{e^2}{4\pi\epsilon_0 r}$ 中，采用球坐标 $(r, \theta, \phi)$ 分离变量 $\Psi(r, \theta, \phi) = R(r)\Theta(\theta)\Phi(\phi)$，其中角向部分乘积构成**球谐函数（Spherical Harmonics）** $Y_l^{m_l}(\theta, \phi) = \Theta_l^{m_l}(\theta)\Phi_{m_l}(\phi)$（$\Phi_{m_l}(\phi) \sim e^{im_l\phi}$，$\Theta_l^{m_l}(\theta)$ 为连带勒让德多项式）。

| 量子数 | 符号与允许取值 | 物理意义 |
| :--- | :--- | :--- |
| **主量子数** | $n = 1, 2, 3, \dots$ | 唯一决定氢原子能级 $E_n = -E_R / n^2$（与玻尔模型重合！） |
| **轨道（角量子数）** | $l = 0, 1, 2, \dots, n - 1$ | 刻画轨道角动量大小；$l = 0, 1, 2, 3$ 分别记为 **s, p, d, f** |
| **轨道磁量子数** | $m_l = -l, -l+1, \dots, l-1, l$ | 刻画轨道角动量在 $z$ 轴上的空间取向（共 $2l + 1$ 个） |

* **与玻尔模型的本质差异**：玻尔模型中基态角动量为 $\hbar$；薛定谔解中基态为 **$1s$ 态（$l = 0$），角动量为零**！此外每个能级 $n$ 的轨道简并度为 $g_n = \sum_{l=0}^{n-1}(2l + 1) = n^2$（源自库仑势隐藏的 Runge–Lenz 矢量守恒对称性；多电子原子中该对称性破缺，能级开始依赖 $l$）。

### 4.1.5 深度补充：径向薛定谔方程、有效势（离心势垒）与节点计数规则

把 $\Psi(r, \theta, \phi) = R(r)Y_l^{m_l}(\theta, \phi)$ 代入三维球坐标定态薛定谔方程，角向部分恰好给出轨道角动量平方本征值 $\hat{L}^2 Y_l^{m_l} = l(l+1)\hbar^2 Y_l^{m_l}$；再令 $u(r) \equiv r R(r)$，径向方程竟被化简成一个**长得和一维薛定谔方程一模一样**的方程：

$$
-\frac{\hbar^2}{2m}\frac{d^2 u(r)}{dr^2} + \underbrace{\left[-\frac{e^2}{4\pi\epsilon_0 r} + \frac{l(l+1)\hbar^2}{2mr^2}\right]}_{U_{\text{eff}}(r)} u(r) = E\,u(r) \qquad (r > 0,\ u(0) = 0)
$$

* **有效势 $U_{\text{eff}}(r)$ 的物理直觉**：
  * 第一项 $-\dfrac{e^2}{4\pi\epsilon_0 r} < 0$ 是库仑**吸引**；
  * 第二项 $+\dfrac{l(l+1)\hbar^2}{2mr^2} > 0$ 是**离心势垒（Centrifugal barrier）**，就像经典物体有角动量就甩不进原点一样。
  * **一眼看穿 $s$ 与 $p/d$ 的区别**：$s$ 态（$l = 0$）没有离心势垒，电子概率密度 $\lvert\psi_{ns}(0)\rvert^2$ 在原子核处**最大**（是电子俘获与超精细接触相互作用的来源）；而 $l \ge 1$ 的 $p, d, f$ 轨道在 $r \to 0$ 时被 $\propto 1/r^2$ 的高墙推开，波函数满足 $R_{nl}(r) \propto r^l$，在核处严格为零！
* **三个量子数限制的由来（不用死背！）**：
  * **$m_l = -l, \dots, +l$**：来源于球面谐函数单值性（绕 $z$ 轴转 $2\pi$ 必须复原，$e^{im_l(\phi+2\pi)} = e^{im_l\phi} \implies m_l \in \mathbb{Z}$）且投影不能超过总长（$\lvert m_l\rvert \le l$）；
  * **$l = 0, 1, \dots, n - 1$**：来源于径向方程无穷远收敛（波函数截断成有限阶多项式，需要 $n - l - 1 \ge 0$！），而主量子数 $n$ 决定径向波峰数与总能量 $E_n = -E_R/n^2$。

!!! note "原子轨道节点计数速查表（高频概念判断）"

    波函数 $\psi_{nlm_l}(r, \theta, \phi) = 0$ 的曲面称为节点（Node）。节点越多，波形弯折越剧烈，动能/总能量越高：

    | 节点类型 | 个数公式 | 形状 | 典型例子 |
    | :--- | :---: | :--- | :--- |
    | **径向节点（Radial nodes）** | $n - l - 1$ | 同心球面 | $1s$: $0$ 个；$2s$: $1$ 个；$3s$: $2$ 个；$2p$: $0$ 个；$3p$: $1$ 个 |
    | **角节点（Angular nodes）** | $l$ | 过原点的平面或圆锥面 | $s$: $0$ 个；$p$: $1$ 个（节面）；$d$: $2$ 个 |
    | **总节点数（Total nodes）** | $n - 1$ | 两者之和 | $n=1$: $0$；$n=2$: $1$；$n=3$: $2$（与 1D 势阱第 $n$ 态有 $n-1$ 个内部节点完全呼应！） |

### 4.2 基态波函数、径向概率密度与激发态

* **$1s$ 基态归一化波函数**（单简并，球对称）：

$$
\psi_{100}(\vec{r}) = R_{10}(r) = \frac{1}{\sqrt{\pi}\,a_B^{3/2}} e^{-r/a_B}
$$

* **径向概率密度 $P(r)$**：球壳体积元 $dV = 4\pi r^2 dr$，因此发现电子在半径 $r$ 到 $r + dr$ 球壳内的概率为 $P(r)dr = \lvert\psi_{100}(\vec{r})\rvert^2 dV$：

$$
P(r) = 4\pi r^2 \lvert\psi_{100}(r)\rvert^2 = \frac{1}{a_B}\left(\frac{2r}{a_B}\right)^2 e^{-2r/a_B}
$$

  求导 $\frac{dP}{dr} = 0$ 可验证 **$P(r)$ 在 $r = a_B = 0.529\text{ Å}$ 处取得极大值**（但在原点 $r = 0$ 处 $P(0) = 0$，尽管 $\lvert\psi_{100}(0)\rvert^2$ 最大）。

![氢原子径向概率密度曲线](assets/25/hydrogen_radial_prob.svg)

*图 25.2　氢原子 1s、2s、2p 态径向概率密度 P(r)（1s 极大位于 r = aB）*

* **$n = 2$ 激发态（$2s$ 与 $2p$）**：
  * **$s$ 态（$l = 0, m_l = 0$）**：$\psi = f(r)$，处处球对称，无特定对称轴；
  * **$p$ 态（$l = 1$）**：实轨道形式为 $p_x: g(r)x = \tilde{g}(r)\sin\theta\cos\phi$，$p_y: g(r)y = \tilde{g}(r)\sin\theta\sin\phi$，$p_z: g(r)z = \tilde{g}(r)\cos\theta$；角动量本征态 $m_l = \pm 1$ 为 $g(r)(x \pm iy) = \tilde{g}(r)\sin\theta e^{\pm i\phi}$，关于 $z$ 轴旋转对称但非球对称。
* **玻尔对应原理（里德伯圆态）**：当主量子数 $n$ 很大且取最大轨道量子数 $l = n - 1$（如教材 Fig. 7.2 中 $n=10, l=9, m_l=9$）时，概率密度集中在半径 $\langle r\rangle \simeq n^2 a_B$ 的圆环上并形成整数个德布罗意波长驻波，平滑逼近经典圆轨道图像。

<details markdown="1">
<summary>展开解答：随堂测验 Quiz 25-1（氢原子基态 $\bar{x}, \bar{p}_x, \Delta x, \Delta p_x$ 精确计算）</summary>

对于归一化基态波函数 $\psi_{100}(r) = \dfrac{1}{\sqrt{\pi}\,a_B^{3/2}} e^{-r/a_B}$：

1. **平均位置 $\bar{x}$**：因 $\lvert\psi_{100}(r)\rvert^2$ 为偶函数（球对称），$x\lvert\psi_{100}\rvert^2$ 为奇函数，故 **$\bar{x} = 0$**。
2. **平均动量 $\bar{p}_x$**：因 $\psi_{100}$ 为实偶函数，其导数 $\partial\psi_{100}/\partial x$ 为奇函数，故 $\bar{p}_x = \int \psi_{100}(-i\hbar\frac{\partial}{\partial x}\psi_{100})\,dV = \mathbf{0}$。
3. **位置不确定度 $\Delta x$**：由球对称性 $\overline{x^2} = \overline{y^2} = \overline{z^2} = \dfrac{1}{3}\overline{r^2}$。利用伽马积分 $\int_0^\infty u^n e^{-u}\,du = n!$（令 $u = 2r/a_B$）：

$$
\overline{r^2} = \int_0^\infty r^2 P(r)\,dr = \frac{4}{a_B^3}\int_0^\infty r^4 e^{-2r/a_B}\,dr = \frac{4}{a_B^3}\left(\frac{a_B}{2}\right)^5 \cdot 4! = 3a_B^2
$$

   故 $\overline{x^2} = \dfrac{1}{3}(3a_B^2) = a_B^2 \implies \mathbf{\Delta x = \sqrt{\overline{x^2} - \bar{x}^2} = a_B}$。

4. **动量不确定度 $\Delta p_x$**：利用维里关系 $\overline{E_K} = -E_1 = E_R = \dfrac{\hbar^2}{2ma_B^2}$ 及球对称性 $\overline{p_x^2} = \dfrac{1}{3}\overline{p^2} = \dfrac{2m}{3}\overline{E_K}$：

$$
\overline{p_x^2} = \frac{2m}{3}\cdot\frac{\hbar^2}{2ma_B^2} = \frac{\hbar^2}{3a_B^2} \implies \mathbf{\Delta p_x = \frac{\hbar}{\sqrt{3}\,a_B}}
$$

5. **检验海森堡不确定度**：$\Delta x \cdot \Delta p_x = a_B \cdot \dfrac{\hbar}{\sqrt{3}\,a_B} = \dfrac{\hbar}{\sqrt{3}} \approx 0.577\hbar > \dfrac{\hbar}{2}$，严格满足不确定度原理！

</details>

---

<details markdown="1">
<summary>手算示例：氢原子 $1s$ 态的平均半径 $\langle r\rangle$ 与 $r < a_B$ 内找到电子的概率</summary>

**题目**：已知氢原子 $1s$ 基态的径向概率密度为 $P(r) = \dfrac{4r^2}{a_B^3} e^{-2r/a_B}$。

1. 计算电子到原子核的**平均距离 $\langle r\rangle$**，并解释它为何不等于最概然半径 $r_{\text{mp}} = a_B$；
2. 计算电子出现在玻尔半径以内（$0 \le r < a_B$）的概率 $P(r < a_B)$。

**分步演算**：

1. **计算平均半径 $\langle r\rangle$**：
   做变量代换 $u = \dfrac{2r}{a_B}$（则 $r = \dfrac{a_B}{2}u, \ dr = \dfrac{a_B}{2}du$），利用伽马积分公式 $\displaystyle\int_0^\infty u^n e^{-u}\,du = n!$：

$$
\langle r\rangle = \int_0^\infty r\,P(r)\,dr = \frac{4}{a_B^3}\int_0^\infty r^3 e^{-2r/a_B}\,dr = \frac{4}{a_B^3}\left(\frac{a_B}{2}\right)^4 \int_0^\infty u^3 e^{-u}\,du
$$

$$
\langle r\rangle = \frac{4}{16}\,a_B \cdot 3! = \frac{6}{4}\,a_B = \mathbf{\frac{3}{2}\,a_B} = 1.5\,a_B
$$

   * **为什么 $\langle r\rangle = 1.5\,a_B > r_{\text{mp}} = a_B$？** 因为 $P(r)$ 分布明显**右偏**——左边在 $r = 0$ 被硬生生截断，右边却有一条一直拖到无穷远的指数尾巴 $e^{-2r/a_B}$，这条长尾巴把「平均值」向右拉大了 $50\%$！

2. **计算 $r < a_B$ 的概率**（上限 $r = a_B$ 对应 $u = 2$）：

$$
P(r < a_B) = \int_0^{a_B} P(r)\,dr = \frac{4}{a_B^3}\left(\frac{a_B}{2}\right)^3 \int_0^2 u^2 e^{-u}\,du = \frac{1}{2}\int_0^2 u^2 e^{-u}\,du
$$

   两次分部积分（可求导验证 $\frac{d}{du}\left[-(u^2 + 2u + 2)e^{-u}\right] = u^2 e^{-u}$）：

$$
P(r < a_B) = \left[-\frac{1}{2}(u^2 + 2u + 2)e^{-u}\right]_0^2 = -\frac{1}{2}(4 + 4 + 2)e^{-2} + \frac{1}{2}(2) = 1 - 5e^{-2}
$$

   代入 $e^{-2} \approx 0.13534$：

$$
P(r < a_B) = 1 - 5(0.13534) \approx \mathbf{0.3233} \quad (\mathbf{32.3\%})
$$

**物理直觉检验**：电子有高达 **$67.7\%$** 的概率跑到玻尔第一轨道「外面」去！量子电子云根本不是硬壳球面，而是一团外拖长尾的概率雾。

</details>

## 5 课后作业重点精解 (Homework 11: P11-2 & P11-3)

<details markdown="1">
<summary>P11-2: 从氢灯四条可见光谱线提取量子数对 $(n, m)$</summary>

**题目**：已知氢灯在可见光波段发射 4 条分立谱线：$\lambda = 656\text{ nm}, \ 486\text{ nm}, \ 434\text{ nm}, \ 410\text{ nm}$。根据玻尔氢原子理论：

$$
\frac{1}{\lambda} = \frac{E_R}{hc}\left(\frac{1}{n^2} - \frac{1}{m^2}\right), \qquad \frac{hc}{E_R} = 912\text{ Å} = 91.2\text{ nm}
$$

证明可由上述数据提取每条谱线对应的量子数对 $(n, m)$。

---

**详细解答**：

1. **先确定下能级 $n$**：
   将公式改写为：

$$
\frac{1}{n^2} - \frac{1}{m^2} = \frac{hc}{E_R}\cdot\frac{1}{\lambda} = \frac{91.2\text{ nm}}{\lambda}
$$

   由于 $m > n$ 满足 $0 < \frac{1}{m^2} < \frac{1}{n^2}$，故对 $n$ 的取值范围作检验：

   * 若 $n = 1$：最短可能波长（$m \to \infty$）为 $91.2\text{ nm}$，最长波长（$m = 2$）为 $\frac{4}{3}\times 91.2 = 121.6\text{ nm}$，全落在**紫外区**；
   * 若 $n = 3$：最短可能波长（$m \to \infty$）为 $9 \times 91.2 = 820.8\text{ nm}$，全落在**红外区**；
   * 因此四条可见光（410–656 nm）的下能级**唯一确定为 $n = 2$**（巴耳末系）。

2. **代入 $n = 2$ 反解上能级 $m$**：

$$
\frac{1}{m^2} = \frac{1}{4} - \frac{91.2\text{ nm}}{\lambda}
$$

   | 谱线颜色 | 实验波长 $\lambda$ (nm) | $91.2 / \lambda$ | $1/m^2 = 0.25 - 91.2/\lambda$ | 解出 $m$ | 量子数对 $(n, m)$ |
   | :--- | :---: | :---: | :---: | :---: | :---: |
   | 红 | $656$ | $0.1390$ | $0.1110 \approx 1/9$ | **$3$** | **$(2, 3)$** |
   | 蓝绿 | $486$ | $0.1877$ | $0.0623 \approx 1/16$ | **$4$** | **$(2, 4)$** |
   | 蓝紫 | $434$ | $0.2101$ | $0.0399 \approx 1/25$ | **$5$** | **$(2, 5)$** |
   | 紫 | $410$ | $0.2224$ | $0.0276 \approx 1/36$ | **$6$** | **$(2, 6)$** |

</details>

<details markdown="1">
<summary>P11-3: 用海森堡不确定度原理估算一维谐振子基态能量与尺度</summary>

**题目**：仿照课堂上用海森堡不确定度原理估算氢原子基态能量的方法，估算质量为 $m$ 的粒子在一维谐振子势 $V(x) = \dfrac{1}{2}kx^2$ 中的基态能量 $E_0$ 及基态波函数尺度 $\Delta x$。

---

**详细解答**：

1. **建立能量估算式**：设粒子基态波函数的空间尺度（位置不确定度）为 $\Delta x$。按课程估算方法取 **$\Delta p \sim \hbar / \Delta x$**，则动能与势能的典型值分别为 $K \sim \frac{(\Delta p)^2}{2m} = \frac{\hbar^2}{2m(\Delta x)^2}$ 与 $V \sim \frac{1}{2}k(\Delta x)^2$：

$$
E(\Delta x) \sim \frac{\hbar^2}{2m(\Delta x)^2} + \frac{1}{2}k(\Delta x)^2
$$

2. **对 $\Delta x$ 求导求极小值**：

$$
\frac{dE}{d(\Delta x)} = -\frac{\hbar^2}{m(\Delta x)^3} + k\Delta x = 0 \implies (\Delta x)^4 = \frac{\hbar^2}{mk}
$$

   引入谐振子固有角频率 $\omega \equiv \sqrt{k/m}$，得到基态波函数尺度估计：

$$
\Delta x = \left(\frac{\hbar^2}{mk}\right)^{1/4} = \sqrt{\frac{\hbar}{m\omega}}
$$

3. **代回求基态能量估计**：

$$
E_0 \sim \frac{\hbar^2}{2m}\sqrt{\frac{mk}{\hbar^2}} + \frac{1}{2}k\sqrt{\frac{\hbar^2}{mk}} = \frac{1}{2}\hbar\sqrt{\frac{k}{m}} + \frac{1}{2}\hbar\sqrt{\frac{k}{m}} = \hbar\sqrt{\frac{k}{m}} = \hbar\omega
$$

*(严谨下界说明：若改用严格标准差下界 $\Delta x \cdot \Delta p \ge \hbar / 2$，即 $\Delta p \ge \dfrac{\hbar}{2\Delta x}$，代入 $E \ge \dfrac{\hbar^2}{8m(\Delta x)^2} + \dfrac{1}{2}k(\Delta x)^2$ 极小化后，可得 $\Delta x = \sqrt{\dfrac{\hbar}{2m\omega}}$ 以及精确的一维谐振子零点能 **$E_0 = \dfrac{1}{2}\hbar\omega = \dfrac{1}{2}\hbar\sqrt{\dfrac{k}{m}}$**，恰好等于高斯基态波函数的严格结果！)*

</details>
