# Chapter 23: Schrödinger's Equation（薛定谔方程与量子隧穿）

!!! abstract
    General Physics II | 第二十三章课堂与教材整合笔记
    
    参考：
    
    - 课堂课件 `lecture23(2).pdf`: *Schroedinger's Equation*（Xin Lu / Gentaro Watanabe）
    - 配套教材 `quantum part textbook.pdf`, Chapter 3: *Schrödinger's Equation*（Xin Wan）
    - 延伸阅读：Halliday, Resnick & Krane, Chapter 46 (*The Nature of Matter*) & Chapter 47 (*Electrons in Potential Wells*)
    - 对应作业：`homework11_25.pdf`（P11-1：一维方势垒量子隧穿波函数衔接与透射率近似证明）

## 0 本章在解决什么问题？（衔接与直觉地图）

第 22 章说电子是概率波 $\psi(x, t)$，那它**到底服从哪条运动方程**（就像牛顿力学有 $F = ma$、电磁学有麦克斯韦方程）？答案就是 1926 年的**薛定谔方程**。

* **整章万能套路（所有势场题都按这 4 步走）**：
  1. 分段写出势能 $U(x)$；
  2. 在每段写出定态薛定谔方程的通解（$E > U$ 为振荡行波 $e^{\pm ikx}$；$E < U$ 为指数增减 $e^{\pm \kappa x}$）；
  3. 施加物理约束（无穷远不发散、无右方入射源）；
  4. 在分界点套用**波函数连续 $\psi$ 与一阶导数连续 $\psi'$**（唯一例外：$\delta$ 函数势的导数有跃变，见 §4.5！）。
* **学习路线**：薛定谔方程与定态（概率守恒）→ 势阶反射与透射 → 方势垒隧穿与 STM → S 矩阵与共振隧穿 → $\delta$ 函数势压轴专题。

---

## 1 薛定谔方程与定态解 (Schrödinger's Equation)

### 1.1 为何经典波动方程不适用于非相对论粒子？

经典波动方程 $\dfrac{\partial^2 \psi}{\partial t^2} = v^2 \nabla^2 \psi$ 对平面波 $\psi = e^{i(kx - \omega t)}$ 给出的是线性色散 $\omega^2 = v^2 k^2$（即 $E = vp$），与非相对论自由粒子的能量-动量关系 **$E = \dfrac{p^2}{2m}$** 不符。

借助德布罗意平面波 $\psi(x, t) = e^{i(kx - \omega t)}$（其中 $p = \hbar k, \ E = \hbar\omega$）作启发式替换：

$$
p = \hbar k = -i\hbar\frac{1}{\psi}\frac{\partial\psi}{\partial x}, \qquad p^2 = -\hbar^2\frac{1}{\psi}\frac{\partial^2\psi}{\partial x^2}, \qquad E = \hbar\omega = i\hbar\frac{1}{\psi}\frac{\partial\psi}{\partial t}
$$

代入 $E = \dfrac{p^2}{2m}$ 并推广到含势能 $U(x, t)$ 的情形（此时 $E = \dfrac{p^2}{2m} + U(x)$，总能量守恒但动量不再守恒，平面波不再是解），即得 **1926 年一维含时薛定谔方程**：

$$
i\hbar\frac{\partial\psi(x, t)}{\partial t} = -\frac{\hbar^2}{2m}\frac{\partial^2\psi(x, t)}{\partial x^2} + U(x, t)\psi(x, t)
$$

* **高维推广**：将 $\dfrac{\partial^2}{\partial x^2}$ 替换为拉普拉斯算符 $\nabla^2$，$U(x,t)$ 替换为 $U(\vec{r}, t)$ 即可。
* **理论地位**：薛定谔方程是量子力学的**基本公设**，**并非**由经典物理严格推导而来（上述平面波替换仅为启发式论证）。

### 1.2 定态假设与定态薛定谔方程

当势能不含时（$U = U(x)$）时，采用分离变量试探解（定态 ansatz）：

$$
\psi(x, t) = \phi(x) e^{-iEt/\hbar}
$$

时间演化只贡献全局相位因子 $e^{-i\omega t}$（$\omega = E/\hbar$），在求概率密度 $\lvert\psi\rvert^2 = \lvert\phi(x)\rvert^2$ 时自动消去。空间部分 $\phi(x)$ 满足**一维定态薛定谔方程**：

$$
\left[-\frac{\hbar^2}{2m}\frac{d^2}{dx^2} + U(x)\right]\phi(x) = E\phi(x) \iff \frac{d^2\phi(x)}{dx^2} + \frac{2m}{\hbar^2}\big[E - U(x)\big]\phi(x) = 0
$$

### 1.3 自由粒子解与波包 (Wave Packets)

在自由空间（$U(x) = 0$）中，定态通解与完整含时解为：

$$
\phi(x) = Ae^{ikx} + Be^{-ikx}, \qquad \psi(x, t) = Ae^{i(kx - \omega t)} + Be^{-i(kx + \omega t)}
$$

其中 $k = \dfrac{\sqrt{2mE}}{\hbar}$，$\omega = \dfrac{E}{\hbar} = \dfrac{\hbar k^2}{2m}$。两项分别代表**向右**与**向左**传播的粒子束，探测概率密度分别正比于 $\lvert A\rvert^2$ 与 $\lvert B\rvert^2$；单一右行波 $\lvert\psi_R\rvert^2 = \lvert A\rvert^2$ 处处均匀，位置完全不确定。

| 对比维度 | 单色定态平面波 $Ae^{i(kx - \frac{\hbar k^2}{2m}t)}$ | 高斯/局域波包 $\Psi(x, t) = \dfrac{1}{\sqrt{2\pi}}\displaystyle\int_{-\infty}^{\infty}\phi(k)e^{i(kx - \frac{\hbar k^2}{2m}t)}\,dk$ |
| :--- | :--- | :--- |
| **传播速度** | 相速度 $v_{\text{ph}} = \dfrac{\omega}{k} = \dfrac{\hbar k}{2m} = \sqrt{\dfrac{E}{2m}} = \dfrac{1}{2}v_{\text{cl}}$（仅经典速度一半） | 群速度 $v_g = \dfrac{d\omega}{dk} = \dfrac{\hbar k}{m} = \sqrt{\dfrac{2E}{m}} = v_{\text{cl}}$（**与经典速度一致**） |
| **归一化性** | $\displaystyle\int_{-\infty}^{\infty}\lvert A\rvert^2\,dx = \infty$（不可归一化） | 选取适当 $\phi(k)$（如高斯分布）时**可归一化** |
| **不确定度** | $\Delta p = 0, \ \Delta x = \infty$ | 叠加越宽的 $k$ 范围（$\Delta p$ 越大），空间包络越窄（$\Delta x$ 越小），满足 $\Delta x\Delta p \ge \hbar/2$ |
| **物理对应** | 理想化的纯粹波动极限（确定动量/能量） | 真实局域自由粒子（经典粒子轨迹对应波包中心 $x_0 + v_0 t$） |

---

!!! tip "为什么定态的概率密度 $|\Psi(x, t)|^2$ 不随时间变化？（概率守恒直觉）"

    将含时薛定谔方程乘以 $\psi^*$、其复共轭乘以 $\psi$ 后相减，可得**概率连续性方程**（形式与电荷守恒 $\partial_t\rho + \nabla\cdot\vec{j} = 0$ 完全一样！）：

    $$
    \frac{\partial \rho}{\partial t} + \frac{\partial j}{\partial x} = 0, \qquad \rho = \lvert\psi\rvert^2, \qquad j = \frac{\hbar}{2mi}\!\left(\psi^*\frac{\partial\psi}{\partial x} - \psi\frac{\partial\psi^*}{\partial x}\right)
    $$

    * **单个定态** $\psi_n(x, t) = \phi_n(x)e^{-iE_n t/\hbar}$：概率密度 $\rho = \lvert\phi_n(x)\rvert^2$ 处处与时间 $t$ 无关（$\partial_t\rho = 0$），就像一根恒定发光的驻波弦，所以才叫**「定态」**。
    * **两个定态的叠加** $\Psi(x, t) = c_1\phi_1 e^{-iE_1 t/\hbar} + c_2\phi_2 e^{-iE_2 t/\hbar}$：交叉项里会出现 $e^{\pm i(E_2 - E_1)t/\hbar}$，于是概率密度以**玻尔跃迁频率 $\omega_{21} = \dfrac{E_2 - E_1}{\hbar}$** 左右来回晃动！这正是原子受激发光与量子拍频的根源。

<details markdown="1">
<summary>手算模板：一维无限深势阱基态归一化与 $\langle x\rangle, \langle x^2\rangle, \langle p\rangle, \langle p^2\rangle, \Delta x\Delta p$ 全套演算</summary>

**背景**：在量子力学中，力学量 $A$ 的期望值（多次独立测量的平均值）用算符夹心计算：$\langle A\rangle = \int \psi^*\hat{A}\psi\,dx$，其中位置算符 $\hat{x} = x$，动量算符 $\hat{p} = -i\hbar\frac{d}{dx}$。以宽度为 $L$ 的无限深势阱基态（$0 \le x \le L$）作为标准演练模板（详述见第 24 章）：

$$
\psi_1(x) = A\sin\!\left(\frac{\pi x}{L}\right)
$$

**分步演算**：

1. **归一化求常数 $A$**：

$$
\int_0^L \lvert\psi_1(x)\rvert^2\,dx = \lvert A\rvert^2 \int_0^L \sin^2\!\left(\frac{\pi x}{L}\right)dx = \lvert A\rvert^2 \cdot \frac{L}{2} = 1 \implies A = \sqrt{\frac{2}{L}}
$$

2. **平均位置 $\langle x\rangle$**（对称性秒杀！）：
   概率密度 $\frac{2}{L}\sin^2(\frac{\pi x}{L})$ 关于势阱中心 $x = L/2$ 左右对称，因此直接得 **$\langle x\rangle = \dfrac{L}{2}$**。

3. **位置平方期望值 $\langle x^2\rangle$ 与位置不确定度 $\Delta x$**：
   利用半角公式 $\sin^2 u = \frac{1 - \cos 2u}{2}$ 并令 $u = \pi x / L$（$dx = \frac{L}{\pi}du$）：

$$
\langle x^2\rangle = \frac{2}{L}\int_0^L x^2 \sin^2\!\left(\frac{\pi x}{L}\right)dx = \frac{L^2}{\pi^3}\int_0^\pi u^2(1 - \cos 2u)\,du
$$

   其中 $\int_0^\pi u^2 du = \frac{\pi^3}{3}$，分部积分两次得 $\int_0^\pi u^2\cos 2u\,du = \left[\frac{u^2\sin 2u}{2} + \frac{u\cos 2u}{2} - \frac{\sin 2u}{4}\right]_0^\pi = \frac{\pi}{2}$，故：

$$
\langle x^2\rangle = L^2\!\left(\frac{1}{3} - \frac{1}{2\pi^2}\right)
$$

$$
\Delta x = \sqrt{\langle x^2\rangle - \langle x\rangle^2} = L\sqrt{\frac{1}{3} - \frac{1}{2\pi^2} - \frac{1}{4}} = L\sqrt{\frac{1}{12} - \frac{1}{2\pi^2}} \approx \mathbf{0.181\,L}
$$

4. **平均动量 $\langle p\rangle$ 与 $\langle p^2\rangle$**：

$$
\langle p\rangle = \frac{2}{L}\int_0^L \sin\!\left(\frac{\pi x}{L}\right)\!\left[-i\hbar\frac{\pi}{L}\cos\!\left(\frac{\pi x}{L}\right)\right]dx = \left.-\frac{i\hbar}{L}\sin^2\!\left(\frac{\pi x}{L}\right)\right|_0^L = \mathbf{0}
$$

   （物理意义：驻波是向右和向左等幅行波的叠加，平均动量为零！）对 $\hat{p}^2 = -\hbar^2\frac{d^2}{dx^2}$：

$$
\hat{p}^2\psi_1 = -\hbar^2\!\left(-\frac{\pi^2}{L^2}\right)\psi_1 = \left(\frac{\pi\hbar}{L}\right)^2\psi_1 \implies \langle p^2\rangle = \left(\frac{\pi\hbar}{L}\right)^2, \qquad \Delta p = \frac{\pi\hbar}{L}
$$

5. **检验海森堡不确定度**：

$$
\Delta x \cdot \Delta p = L\sqrt{\frac{1}{12} - \frac{1}{2\pi^2}}\cdot\frac{\pi\hbar}{L} = \hbar\sqrt{\frac{\pi^2}{12} - \frac{1}{2}} \approx \mathbf{0.568\,\hbar} > \frac{\hbar}{2}
$$

   *（注：仅高斯波包取等号 $\hbar/2$，势阱驻波略大一点，完全自洽！)*

</details>

## 2 一维势阶处的反射与透射 (Reflection from a Potential Step)

### 2.1 模型设定与边值条件

考虑总能量为 $E$ 的非相对论电子（电荷 $q = -e < 0$）沿 $+x$ 方向入射，在 $x = 0$ 处遇到负电势阶跃 $V_b < 0$，对应的阶跃势能高度为 $U_b = qV_b > 0$：

$$
U(x) = \begin{cases} 0, & x < 0 \quad (\text{区域 1}) \\ U_b, & x > 0 \quad (\text{区域 2}) \end{cases}
$$

* **分区定态解**（记 $k = \dfrac{\sqrt{2mE}}{\hbar}$，$k_b = \dfrac{\sqrt{2m(E - U_b)}}{\hbar}$）：

$$
\psi_1(x) = Ae^{ikx} + Be^{-ikx}, \qquad \psi_2(x) = Ce^{ik_b x} + De^{-ik_b x}
$$

  因为电子源位于**左侧**（右侧无穷远处无入射源，故区域 2 中不可能有向左传播的波），令 **$D = 0$**。

* **边界条件（$x = 0$ 处波函数值与一阶导数均连续）**：

$$
A + B = C, \qquad ik(A - B) = ik_b C \implies k(A - B) = k_b C
$$

  两个方程解出两个比值（绝对振幅由束流强度决定，不影响透射/反射概率）：

$$
\frac{B}{A} = \frac{k - k_b}{k + k_b}, \qquad \frac{C}{A} = \frac{2k}{k + k_b}
$$

### 2.2 概率流守恒、反射系数 $R$ 与透射系数 $T$

![一维势阶波函数对比](assets/23/potential_step.svg)

*图 23.1　一维势阶处 E > Ub（部分反射）与 E < Ub（全反射+衰减尾）对比*


类比电流密度 $J = nqv$（量子力学中严格的概率流密度为 $j = \frac{\hbar}{2mi}\left(\psi^*\frac{\partial\psi}{\partial x} - \psi\frac{\partial\psi^*}{\partial x}\right)$，对平面波 $Ae^{ikx}$ 给出 $j = \lvert A\rvert^2 \frac{\hbar k}{m} = \lvert\psi\rvert^2 v$），反射与透射系数定义为流密度之比：

$$
R \equiv \frac{J_{\text{ref}}}{J_{\text{inc}}} = \frac{\lvert B\rvert^2}{\lvert A\rvert^2} = \left\lvert\frac{k - k_b}{k + k_b}\right\rvert^2, \qquad T \equiv \frac{J_{\text{trans}}}{J_{\text{inc}}} = \frac{4k\operatorname{Re}(k_b)}{\lvert k + k_b\rvert^2} = 1 - R
$$

| 能量区间 | 区域 2 波矢 $k_b$ | 经典物理预期 | 量子力学结果与物理图像 |
| :--- | :--- | :--- | :--- |
| **$E > U_b$**（越阶入射） | 实数 $k_b = \dfrac{\sqrt{2m(E - U_b)}}{\hbar} < k$ | 100% 透过（$R = 0, \ T = 1$），动能与速度减小 | **存在概率反射**！$R = \left(\dfrac{k - k_b}{k + k_b}\right)^2$，$T = \dfrac{4kk_b}{(k + k_b)^2} = \dfrac{\lvert C\rvert^2 k_b}{\lvert A\rvert^2 k}$。<br>区域 1 出现驻波干涉；区域 2 波长变长（$2\pi/k_b$）、群速度变小（$\hbar k_b/m$） |
| **$E < U_b$**（低能撞阶） | 纯虚数 $k_b = i\kappa$，$\kappa = \dfrac{\sqrt{2m(U_b - E)}}{\hbar}$ | 100% 反射，电子严禁进入 $x > 0$ | **仍 100% 反射**（$R = \left\lvert\frac{k - i\kappa}{k + i\kappa}\right\rvert^2 = 1, \ T = 0$，因 $\operatorname{Re}(k_b) = 0$）；<br>但区域 2 存在**指数衰减波（倏逝波）** $\psi_2 = Ce^{-\kappa x}$（$\lvert C\rvert^2/\lvert A\rvert^2 = \frac{4k^2}{k^2 + \kappa^2} \neq 0$），净透射概率流为零 |

* **与波动光学的深刻类比**：
  * $E > U_b$ 的反射系数 $\left(\dfrac{k - k_b}{k + k_b}\right)^2$ 与光波垂直入射折射率突变界面（$n_1 \to n_2$）的菲涅尔反射率 $\left(\dfrac{n_1 - n_2}{n_1 + n_2}\right)^2$ **数学形式完全相同**；
  * $E < U_b$ 的指数衰减穿透则对应光学全内反射中的**倏逝波（Evanescent wave）**。
* **波包撞击势阶（教材 Fig. 3.2）**：波包撞到 $x = 0$ 后分裂为两股——动量分布 $\lvert\psi(k)\rvert$ 中一股位于 $k \approx -k_0$（反射波包），另一股位于 $k \approx +k_b < +k_0$（减速透射波包）。

---

## 3 方势垒量子隧穿与扫描隧道显微镜 (Tunneling & STM)

### 3.1 一维方势垒模型

势垒在 $0 < x < L$ 区间内具有高度 $U_b = qV_b > 0$（对电子而言即厚度为 $L$ 的负电势区 $V_b < 0$），两侧为零势区：

$$
U(x) = \begin{cases} 0, & x < 0 \quad (\text{区域 1}) \\ U_b, & 0 < x < L \quad (\text{区域 2}) \\ 0, & x > L \quad (\text{区域 3}) \end{cases}
$$

当入射电子能量 **$E < U_b$** 时，经典力学中电子被严禁进入势垒，透射率为零；但在量子力学中，如果势垒不够宽/高，区域 2 中指数衰减的波函数在 $x = L$ 处尚未衰减到零，就能继续衔接上区域 3 的行波，即**量子隧穿（Quantum Tunneling）**。

* **各区概率密度 $\lvert\psi(x)\rvert^2$ 特征**：
  * **区域 1（$x < 0$）**：入射波与振幅略小的反射波相向干涉，形成**振荡驻波图样**；
  * **区域 2（$0 < x < L$）**：概率密度大致按 $e^{-2\kappa x}$ **指数衰减**（其中衰减常数 $\kappa = \dfrac{\sqrt{2m(U_b - E)}}{\hbar}$）；
  * **区域 3（$x > L$）**：振幅极小但**恒定**的纯右行透射平面波。

![一维方势垒量子隧穿波函数](assets/23/potential_barrier_tunneling.svg)

*图 23.2　一维方势垒量子隧穿三区波函数衔接（E < Ub）*

* **精确与近似透射系数**（完整证明见 §5 **P11-1**）：
  * **精确解（$E < U_b$）**：

$$
T(E) = \frac{1}{1 + \dfrac{U_b^2}{4E(U_b - E)}\sinh^2(\kappa L)}
$$

  * **厚/高势垒近似（$\kappa L \gg 1$）**：

$$
T(E) \approx \frac{16k_0^2\kappa^2}{(k_0^2 + \kappa^2)^2}e^{-2\kappa L} = 16\frac{E}{U_b}\left(1 - \frac{E}{U_b}\right)e^{-2\kappa L} \sim e^{-2\kappa L}
$$

核心敏感性：指数因子 $e^{-2\kappa L}$ 对**势垒宽度 $L$、粒子质量 $m$ 和势垒高度差 $U_b - E$** 极其敏感；在 $E < U_b$ 区间内，$\ln T$ 随 $E/U_b$ 近似线性增长。

  * **势垒上方（$E > U_b$）**：令 $\kappa = -ik_b$（$k_b = \sqrt{2m(E - U_b)}/\hbar$），得 $T(E) = \dfrac{1}{1 + \frac{U_b^2}{4E(E - U_b)}\sin^2(k_b L)}$；随 $E/U_b$ 增大，$T(E)$ 围绕 1 振荡并渐近趋于 1，且在 **$k_b L = n\pi$**（$n = 1, 2, \dots$）处达到 **100% 透射**。

### 3.2 扫描隧道显微镜 (Scanning Tunneling Microscope, STM)

由宾尼（Binnig）和罗雷尔（Rohrer）于 **1982 年**发明，突破光学显微镜衍射极限（紫外光约 ~300 nm），实现**原子尺度成像与操控**。

* **物理机制**：极细金属探针（tip）逼近导电样品表面，两者间的真空间隙构成势垒（宽度 $L$）。施加微小偏压后产生隧穿电流 $I \propto T \approx e^{-2\kappa L}$，**针尖与表面间距 $L$ 每增大约 1 Å，隧穿电流就会剧烈衰减**（数量级变化）。
* **压电陶瓷控制与恒流模式**：探针安装在三根正交石英棒（quartz rods）上，利用石英的**压电效应（piezoelectricity）**——施加 $x, y$ 方向电场精确控制横向扫描位置，施加 $z$ 方向电场微调垂直间距以**保持隧穿电流恒定**，记录 $z(x, y)$ 反馈信号即可重建表面原子起伏图像。
* **原子操控**：STM 不仅能“看”到静态原子，还能推动单个原子或分子排布成特定结构（如 Crommie 等人在 *Science* **262**, 218, 1993 中构建的“量子围栏”电子驻波环）。

---

## 4 Appendix 23A: S 矩阵方法与共振隧穿 (S-Matrix & Resonant Tunneling)

### 4.1 单散射体的散射矩阵 (S-Matrix)

对于任意一维局域势垒（忽略内部细节），将左右两侧自由区的波函数（$k = \sqrt{2mE}/\hbar$）写为入射波（$a_1, a_2$）与出射波（$b_1, b_2$）的叠加：

$$
\psi_{\text{L}}(x) = a_1 e^{ikx} + b_1 e^{-ikx}, \qquad \psi_{\text{R}}(x) = b_2 e^{ikx} + a_2 e^{-ikx}
$$

**S 矩阵**将出射振幅线性映射到入射振幅：

$$
\begin{pmatrix} b_1 \\ b_2 \end{pmatrix} = \begin{pmatrix} r_{11} & t_{12} \\ t_{21} & r_{22} \end{pmatrix} \begin{pmatrix} a_1 \\ a_2 \end{pmatrix}
$$

* **对称性与守恒律**：若势垒具有左右反射对称性，则 $r_{11} = r_{22} = r$，$t_{12} = t_{21} = t$；由概率流（电荷）守恒要求 $S$ 矩阵为幺正矩阵（$S^\dagger S = I$），特别有 $\lvert r\rvert^2 + \lvert t\rvert^2 = 1$（以及 $r^* t + t^* r = 0$）。当只从左侧入射（$a_1 = 1, \ a_2 = 0$）时，$b_1 = r, \ b_2 = t$。

### 4.2 双势垒串联与共振隧穿 (Double Barrier)

S 矩阵的威力在于极易处理多个散射体串联。考虑两个间距为 $L$ 的势垒（单势垒散射振幅为 $r_1, t_1$ 与 $r_2, t_2$，各自反射/透射率 $R_{1,2} = \lvert r_{1,2}\rvert^2, \ T_{1,2} = \lvert t_{1,2}\rvert^2$），假设电子在两势垒之间完全相干传播，单程积累相位 $\theta = kL$：

$$
a_2 = b_3 e^{i\theta}, \qquad a_3 = b_2 e^{i\theta}
$$

<details markdown="1">
<summary>展开推导：双势垒透射率（S 矩阵代数法 & 多路径干涉级数法）</summary>

设仅从左侧单位振幅入射（$a_1 = 1, \ a_4 = 0$）：

1. **S 矩阵联立求解**：

$$
b_2 = t_1 + r_1 a_2, \qquad b_3 = r_2 a_3 = r_2 b_2 e^{i\theta} \implies a_2 = r_2 b_2 e^{2i\theta}
$$

   代回第一式得 $b_2(1 - r_1 r_2 e^{2i\theta}) = t_1$，从而出射振幅为：

$$
b_4 = t_2 a_3 = t_2 b_2 e^{i\theta} = \frac{t_1 t_2 e^{i\theta}}{1 - r_1 r_2 e^{2i\theta}}
$$

2. **多路径几何级数求和（物理等价视角）**：每次碰到势垒 $j$ 分别以 $t_j$ 透射、$r_j$ 反射，将所有来回反弹 $n$ 次的路径振幅相加：

$$
b_4 = t_1 e^{i\theta} t_2 + t_1 e^{i\theta} r_2 e^{i\theta} r_1 e^{i\theta} t_2 + \cdots = t_1 e^{i\theta}\left[\sum_{n=0}^{\infty}\big(r_1 r_2 e^{2i\theta}\big)^n\right] t_2 = \frac{t_1 t_2 e^{i\theta}}{1 - r_1 r_2 e^{2i\theta}}
$$

3. **计算总透射率 $T = b_4^* b_4$**：将 $r_1 r_2 = \sqrt{R_1 R_2}\,e^{i\arg(r_1 r_2)}$ 代入，记往返一次的总相位为 $\Theta \equiv 2\theta + \arg(r_1 r_2)$：

$$
T = \frac{T_1 T_2}{1 + R_1 R_2 - 2\sqrt{R_1 R_2}\cos\Theta}
$$

</details>

* **共振全透射现象**：对两个相同势垒（$R_1 = R_2 = R, \ T_1 = T_2 = 1 - R$）：
  * 当 $\cos\Theta = 1$（相长干涉）时，分母化为 $(1 - R)^2 = T_1 T_2$，**总透射率恒达 $T = 1$（100% 共振隧穿）**，哪怕单个势垒的透射率极低！
  * 当 $\cos\Theta = -1$（相消干涉）时，透射率取极小值 $T_{\min} = \left(\dfrac{1 - R}{1 + R}\right)^2$；单势垒反射率 $R$ 越高（例如教材 Fig. 3.7 中的 $R = 0.10, 0.45, 0.70$），共振峰越**尖锐**，谷底越低。
* **量子化预告（与第 24 章衔接）**：简化假设 $\arg(r_1 r_2) = 0$ 时，共振条件 $\Theta = 2\theta = 2n\pi$ 给出：

$$
\theta = kL = n\pi \iff n\frac{\lambda}{2} = L \implies E_n = \frac{n^2 h^2}{8mL^2}
$$

  这表明双势垒就是一台**电子版法布里-珀罗干涉仪**；同时它再次预示了第 24 章的核心结论——**把波限制在有限空间内必然导致驻波共振与能量量子化**。

---

## 4.5 专题补强：一维狄拉克 $\delta$ 函数势（25–26 `cc/llk` & `lx` 期末压轴考点！）

!!! warning "期末高频真题提示"
    2025–2026 秋冬 `cc/llk` 与 `lx` 同卷期末**第 4 题压轴大题**考察了一维狄拉克 $\delta$ 函数势（且与路欣班考前两天小测高度一致！），重点包括**导数跳跃条件**、**束缚态**与**散射态的 $R, T$ 及概率守恒检验 $\lvert B/A\rvert^2 + \lvert C/A\rvert^2 = 1$**。

设一维 $\delta$ 势为：

$$
U(x) = \gamma\,\delta(x)
$$

（$\gamma > 0$ 为**排斥** $\delta$ 势垒；$\gamma = -\alpha < 0$ 为**吸引** $\delta$ 势阱。）

### 1. $x = 0$ 处的两条边界衔接条件

1. **波函数连续**：$\psi(0^+) = \psi(0^-)$。
2. **一阶导数发生跳跃**（将定态薛定谔方程 $-\frac{\hbar^2}{2m}\psi'' + \gamma\delta(x)\psi = E\psi$ 在 $[-\varepsilon, +\varepsilon]$ 上积分并令 $\varepsilon \to 0^+$）：

$$
-\frac{\hbar^2}{2m}\big[\psi'(0^+) - \psi'(0^-)\big] + \gamma\psi(0) = 0 \implies \boxed{\psi'(0^+) - \psi'(0^-) = \frac{2m\gamma}{\hbar^2}\psi(0)}
$$

   *(注：因为 $E\psi$ 有限，其积分在 $\varepsilon \to 0$ 时趋于零；只有 $\delta(x)$ 项保留下来。)*

### 2. 吸引 $\delta$ 势阱（$\gamma = -\alpha < 0$）的唯一束缚态（$E < 0$）

令 $\kappa = \dfrac{\sqrt{-2mE}}{\hbar} > 0$。要求无穷远处衰减，则：

$$
\psi(x) = \begin{cases} A e^{\kappa x}, & x < 0 \\ A e^{-\kappa x}, & x > 0 \end{cases} = A e^{-\kappa\lvert x\rvert}
$$

* 导数跳跃：$\psi'(0^+) - \psi'(0^-) = (-\kappa A) - (+\kappa A) = -2\kappa A = -\dfrac{2m\alpha}{\hbar^2}A \implies \kappa = \dfrac{m\alpha}{\hbar^2}$。
* **唯一束缚态能量与归一化波函数**：

$$
E = -\frac{\hbar^2\kappa^2}{2m} = -\frac{m\alpha^2}{2\hbar^2}, \qquad \psi(x) = \frac{\sqrt{m\alpha}}{\hbar} e^{-\frac{m\alpha}{\hbar^2}\lvert x\rvert}
$$

  *(排斥 $\delta$ 势 $\gamma > 0$ 无束缚态。)*

![一维吸引 Dirac δ 势阱束缚态](assets/23/dirac_delta_potential.svg)

*图 23.3　一维吸引 Dirac δ 势阱的唯一束缚态波函数及导数跳跃尖角*


### 3. 散射态（$E > 0$）：反射率 $R$、透射率 $T$ 与概率守恒

粒子从左侧入射，令 $k = \dfrac{\sqrt{2mE}}{\hbar} > 0$：

$$
\psi(x) = \begin{cases} A e^{ikx} + B e^{-ikx}, & x < 0 \\ C e^{ikx}, & x > 0 \end{cases}
$$

代入两条边界条件（令无量纲参数 $\beta \equiv \dfrac{m\gamma}{\hbar^2 k}$）：

1. **连续性**：$A + B = C$；
2. **导数跳跃**：$ik C - ik(A - B) = \dfrac{2m\gamma}{\hbar^2} C = 2k\beta C \implies C - A + B = -2i\beta C$。

联立解出振幅比：

$$
\frac{C}{A} = \frac{1}{1 + i\beta}, \qquad \frac{B}{A} = \frac{-i\beta}{1 + i\beta}
$$

因两侧波数均为 $k$，直接得到**透射率 $T$ 与反射率 $R$**：

$$
T = \left\lvert\frac{C}{A}\right\rvert^2 = \frac{1}{1 + \beta^2} = \frac{1}{1 + \dfrac{m^2\gamma^2}{2mE\hbar^2}}, \qquad
R = \left\lvert\frac{B}{A}\right\rvert^2 = \frac{\beta^2}{1 + \beta^2}
$$

**概率守恒校验**（25–26 期末小问原题考点！）：

$$
R + T = \left\lvert\frac{B}{A}\right\rvert^2 + \left\lvert\frac{C}{A}\right\rvert^2 = \frac{\beta^2 + 1}{1 + \beta^2} = 1
$$

*(注：无论吸引 $\gamma < 0$ 还是排斥 $\gamma > 0$，$R$ 和 $T$ 只依赖 $\gamma^2$，完全相同！且当 $E \to \infty$ 时 $\beta \to 0, T \to 1$；当 $E \to 0^+$ 时 $\beta \to \infty, R \to 1$。)*

---

## 5 课后作业重点精解 (Homework 11: P11-1)

!!! success "已与 `homework11_25.pdf` 原件核对"
    已对照 `homework11_25.pdf` 第 2–3 页（P11-1a/b/c）：衰减长度记号 $\xi = \hbar/\sqrt{2m(U_b-E)} = 1/\kappa$，厚势垒近似目标式为 $T = 16\frac{E}{U_b}\left(1 - \frac{E}{U_b}\right)e^{-2L/\xi}$。

<details markdown="1">
<summary>P11-1: 一维方势垒波函数衔接与透射率 $T$ 近似证明</summary>

**题目（原题直译）**：考虑一维方势垒：

$$
U(x) = \begin{cases} 0, & x < 0 \text{ (区域 1)} \\ U_b, & 0 < x < L \text{ (区域 2)} \\ 0, & x > L \text{ (区域 3)} \end{cases}
$$

一束质量为 $m$ 的非相对论电子以能量 $0 < E < U_b$ 从 $x = -\infty$ 入射向势垒：

- **(a)** 写出三个区域的空间定态试探波函数；
- **(b)** 在 $x = 0$ 与 $x = L$ 处利用波函数值与斜率连续写出边界条件；
- **(c)** 当势垒足够厚/高时，区域 2 内 $x=0$ 附近近似取 $\psi_2(x) \propto e^{-x/\xi}$（其中 $\xi = \dfrac{\hbar}{\sqrt{2m(U_b - E)}}$），证明透射系数近似为 $T = 16\dfrac{E}{U_b}\left(1 - \dfrac{E}{U_b}\right)e^{-2L/\xi}$。

---

**问题**：能量为 $E$ 的非相对论粒子（质量 $m$）从左侧入射到宽度为 $L$、高度为 $U_b > E$ 的一维方势垒（$0 < x < L$ 处 $U = U_b$，其余处 $U = 0$）。写出三区定态波函数与边界衔接条件，推导精确透射率 $T(E)$，并证明厚/高势垒（$\kappa L \gg 1$）下的近似公式：

$$
T(E) \approx \frac{16k_0^2\kappa^2}{(k_0^2 + \kappa^2)^2}e^{-2\kappa L} \sim e^{-2\kappa L}
$$

---

#### 1. 分区定态波函数

记 $k_0 = \dfrac{\sqrt{2mE}}{\hbar} > 0$，$\kappa = \dfrac{\sqrt{2m(U_b - E)}}{\hbar} > 0$。因电子从左侧入射、$x > L$ 处无向左入射波，三区（共 5 个待定系数 $A, B, C, D, F$）通解为：

$$
\begin{aligned}
\text{区域 1 } (x < 0):\quad & \psi_1(x) = Ae^{ik_0 x} + Be^{-ik_0 x}, \\
\text{区域 2 } (0 < x < L):\quad & \psi_2(x) = Ce^{\kappa x} + De^{-\kappa x}, \\
\text{区域 3 } (x > L):\quad & \psi_3(x) = Fe^{ik_0 x}.
\end{aligned}
$$

*(注：因为 $0 < x < L$ 是**有限区间**，指数增长项 $Ce^{\kappa x}$ **不会发散**，不能直接丢弃！)*

#### 2. 边界连续性衔接条件（共 4 个线性方程）

波函数 $\psi$ 及其一阶导数 $\psi'$ 在 $x = 0$ 和 $x = L$ 处必须连续：

$$
\begin{aligned}
\text{在 } x = 0\text{（值连续）}:\quad & A + B = C + D \tag{1} \\
\text{在 } x = 0\text{（斜率连续）}:\quad & ik_0(A - B) = \kappa(C - D) \tag{2} \\
\text{在 } x = L\text{（值连续）}:\quad & Ce^{\kappa L} + De^{-\kappa L} = Fe^{ik_0 L} \tag{3} \\
\text{在 } x = L\text{（斜率连续）}:\quad & \kappa(Ce^{\kappa L} - De^{-\kappa L}) = ik_0 Fe^{ik_0 L} \tag{4}
\end{aligned}
$$

#### 3. 精确消元求解 $F/A$ 与 $T(E)$

1. 由 (3)、(4) 解出 $C$ 和 $D$（以 $F$ 表示）：
   * $\kappa \times (3) + (4)$：$2\kappa Ce^{\kappa L} = (\kappa + ik_0)Fe^{ik_0 L} \implies C = \dfrac{\kappa + ik_0}{2\kappa}Fe^{(ik_0 - \kappa)L}$
   * $\kappa \times (3) - (4)$：$2\kappa De^{-\kappa L} = (\kappa - ik_0)Fe^{ik_0 L} \implies D = \dfrac{\kappa - ik_0}{2\kappa}Fe^{(ik_0 + \kappa)L}$
   *(可见 $C/D = \frac{\kappa + ik_0}{\kappa - ik_0}e^{-2\kappa L}$；当 $\kappa L \gg 1$ 时在 $x = 0$ 处 $\lvert C\rvert \ll \lvert D\rvert$，但在 $x = L$ 处 $\lvert Ce^{\kappa L}\rvert = \lvert De^{-\kappa L}\rvert$ 两者严格同量级！)*

2. 由 (1)、(2) 消去 $B$，计算 $ik_0 \times (1) + (2)$：

$$
2ik_0 A = (ik_0 + \kappa)C + (ik_0 - \kappa)D = (\kappa + ik_0)C - (\kappa - ik_0)D
$$

   将 $C, D$ 代入：

$$
2ik_0 A = \frac{Fe^{ik_0 L}}{2\kappa}\Big[(\kappa + ik_0)^2 e^{-\kappa L} - (\kappa - ik_0)^2 e^{\kappa L}\Big]
$$

   展开平方项 $(\kappa \pm ik_0)^2 = (\kappa^2 - k_0^2) \pm 2ik_0\kappa$ 并合并为双曲函数：

$$
\begin{aligned}
(\kappa + ik_0)^2 e^{-\kappa L} - (\kappa - ik_0)^2 e^{\kappa L}
&= (\kappa^2 - k_0^2)\big(e^{-\kappa L} - e^{\kappa L}\big) + 2ik_0\kappa\big(e^{-\kappa L} + e^{\kappa L}\big) \\
&= 2(k_0^2 - \kappa^2)\sinh(\kappa L) + 4ik_0\kappa\cosh(\kappa L)
\end{aligned}
$$

   两边同除以 $2ik_0$ 得：

$$
\frac{A}{F} = e^{ik_0 L}\left[\cosh(\kappa L) - i\frac{k_0^2 - \kappa^2}{2k_0\kappa}\sinh(\kappa L)\right]
$$

3. 因区域 1 与区域 3 波矢均为 $k_0$（粒子速率相同），透射率为 $T = \lvert F/A\rvert^2$。取模平方并利用 $\cosh^2(\kappa L) = 1 + \sinh^2(\kappa L)$：

$$
\begin{aligned}
\left\lvert\frac{A}{F}\right\rvert^2 &= \cosh^2(\kappa L) + \frac{(k_0^2 - \kappa^2)^2}{4k_0^2\kappa^2}\sinh^2(\kappa L) \\
&= 1 + \frac{4k_0^2\kappa^2 + (k_0^2 - \kappa^2)^2}{4k_0^2\kappa^2}\sinh^2(\kappa L) = 1 + \frac{(k_0^2 + \kappa^2)^2}{4k_0^2\kappa^2}\sinh^2(\kappa L)
\end{aligned}
$$

   代回 $k_0^2 + \kappa^2 = \dfrac{2mU_b}{\hbar^2}$、$k_0^2\kappa^2 = \left(\dfrac{2m}{\hbar^2}\right)^2 E(U_b - E)$，即得**精确透射率**：

$$
T(E) = \frac{1}{1 + \dfrac{(k_0^2 + \kappa^2)^2}{4k_0^2\kappa^2}\sinh^2(\kappa L)} = \frac{1}{1 + \dfrac{U_b^2}{4E(U_b - E)}\sinh^2(\kappa L)}
$$

#### 4. 厚/高势垒近似（$\kappa L \gg 1$）

当 $\kappa L \gg 1$ 时，$\sinh(\kappa L) = \dfrac{e^{\kappa L} - e^{-\kappa L}}{2} \approx \dfrac{1}{2}e^{\kappa L}$，且分母中第二项远大于 1，因此：

$$
T(E) \approx \frac{1}{\dfrac{(k_0^2 + \kappa^2)^2}{4k_0^2\kappa^2}\cdot\dfrac{1}{4}e^{2\kappa L}} = \frac{16k_0^2\kappa^2}{(k_0^2 + \kappa^2)^2}e^{-2\kappa L} = 16\frac{E}{U_b}\left(1 - \frac{E}{U_b}\right)e^{-2\kappa L}
$$

*(注：若在教材的快速估算法中，先在 $x = 0$ 的方程 (1)、(2) 中略去 $C$ 得 $\lvert D/A\rvert^2 \approx \frac{4k_0^2}{k_0^2 + \kappa^2}$，再结合 $x = L$ 的精确解 $\lvert F/D\rvert^2 = \frac{4\kappa^2}{k_0^2 + \kappa^2}e^{-2\kappa L}$ 相乘，同样精确得到上式。当仅需数量级估算时，若指前因子 $16\frac{E}{U_b}(1 - \frac{E}{U_b}) \sim \mathcal{O}(1)$，可进一步简写为课件 p. 30 的主导指数形式 $T \approx e^{-2\kappa L}$。)*

</details>
