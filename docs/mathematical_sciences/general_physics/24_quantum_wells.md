# Chapter 24: Quantum Wells（量子阱与束缚态）

!!! abstract
    General Physics II | 第二十四章课堂与教材整合笔记
    
    参考：
    
    - 课堂课件 `lecture24(1).pdf`: *Quantum Wells*（Xin Lu / Gentaro Watanabe）
    - 配套教材 `quantum part textbook.pdf`, Chapter 4 (§4.2–§4.5): *Artificial Atoms*（Xin Wan）
    - 延伸阅读：Halliday, Resnick & Krane, Chapter 47: *Electrons in Potential Wells*
    - 对应作业：`homework11_25.pdf`（P11-5：三维立方势阱 8 电子基态能量，联动 `lecture27.pdf` 泡利不相容原理）

## 0 本章在解决什么问题？（衔接与直觉地图）

第 23 章的势阶和方势垒都是「开放」的，粒子还能跑到无穷远（能量连续）。本章把粒子**关进势阱里**——一旦波函数两端被约束，就只能挑出少数能「刚好塞下」的驻波波长，**能量量子化就这么自然冒出来了**！

* **为什么一定有零点能 $E_1 > 0$？** 若 $E_1 = 0$，则 $p = 0 \implies \Delta p = 0$，但粒子被关在宽度 $L$ 内（$\Delta x \lesssim L$），直接违背不确定度原理！
* **无限深 vs 有限深怎么记？** 有限深势阱的波函数会「渗出」井壁一点点，等效井宽变宽 $\implies$ 有效波长变长 $\implies$ **所有能级都比同宽度的无限深势阱更低**。
* **学习路线**：束缚原理 → 1D 无限深势阱 → **1D 有限深势阱完整超越方程与「必有束缚态」图解证明** → 2D/3D 势阱、简并度与量子点。

---

## 1 束缚原理：行波 vs. 驻波 (Confinement Principle)

在拉紧的弦上，无限长弦上的**行波**可以拥有连续任意频率；而两端固定在有限长度 $L$ 内的**驻波**只能取分立的固有频率。物质波遵循完全相同的规律，称为**束缚原理（Confinement Principle）**：

> 将波（弦波、物质波等任何波）限制在有限空间区域内，必然导致运动的**量子化**——只允许存在一组分立的量子态，对应分立的允许能量。

| 粒子状态 | 物理实例 | 允许能量谱 | 典型波函数形态 |
| :--- | :--- | :--- | :--- |
| **自由粒子（非束缚）** | 不受净力的运动电子 | **连续谱**（任意合理的正能量） | 延展平面波 $\psi(x) \sim e^{ikx}$ |
| **束缚粒子（受限于势阱）** | 原子核库仑势中的电子、纳米势阱中的电子 | **分立能级**（禁止中间能量） | 局域驻波/指数衰减态（如氢原子基态 $\psi \sim e^{-r/a_B}$） |

---

## 2 一维无限深势阱 (1D Infinite Potential Well / Particle in a Box)

### 2.1 模型构建与两种等价求解

考虑一个非相对论电子（电荷 $-e$）被囚禁在长为 $L$ 的空心金属圆筒（$V = 0$）内，两侧为电势趋于 $-\infty$ 的半无限长圆筒，对应的电子势能为 $U = -eV$：

$$
U(x) = \begin{cases} 0, & 0 < x < L, \\ +\infty, & x \le 0 \text{ 或 } x \ge L. \end{cases}
$$

由于势垒壁无限高，电子无法逃逸至阱外，概率密度在阱外恒为零，因此边界条件为波函数在两端形成**波节**：

$$
\psi_n(0) = \psi_n(L) = 0
$$

<details markdown="1">
<summary>展开推导：从定态薛定谔方程与驻波类比导出本征波函数及能级</summary>

1. **求解定态薛定谔方程**：在阱内 $0 < x < L$ 处 $U(x) = 0$，方程为：

$$
-\frac{\hbar^2}{2m}\frac{d^2\psi(x)}{dx^2} = E\psi(x) \implies \psi(x) = Ae^{ikx} + Be^{-ikx}, \qquad k = \frac{\sqrt{2mE}}{\hbar}
$$

   （单一右行或左行行波 $e^{\pm ikx}$ 均无法同时满足两端为零的边界条件，必须作特定线性组合形成驻波。）

2. **代入边界条件**：
   * $\psi(0) = 0 \implies A + B = 0 \implies B = -A$，因此 $\psi(x) = A\left(e^{ikx} - e^{-ikx}\right) = A'\sin(kx)$（其中 $A' = 2iA$）。
   * $\psi(L) = 0 \implies \sin(kL) = 0$（排除平凡解 $A' = 0$），故：

$$
k_n L = n\pi \implies k_n = \frac{n\pi}{L}, \qquad n = 1, 2, 3, \dots
$$

   * **与弦驻波与德布罗意波长一致**：由 $k_n = 2\pi/\lambda_n$ 得 **$L = \dfrac{n\lambda_n}{2}$**（阱宽恰好等于半波长的整数倍）。

3. **归一化确定振幅 $A'$**：

$$
\int_{-\infty}^{\infty}\lvert\psi_n(x)\rvert^2\,dx = \lvert A'\rvert^2 \int_0^L \sin^2\!\left(\frac{n\pi}{L}x\right)dx = \lvert A'\rvert^2 \cdot \frac{L}{2} = 1 \implies A' = \sqrt{\frac{2}{L}}
$$

   （在不计全局相位因子的约定下取正实数 $A' = \sqrt{2/L}$。）

4. **导出量子化能级**：阱内 $U = 0$，总能量 $E = K = \dfrac{p^2}{2m} = \dfrac{h^2}{2m\lambda^2} = \dfrac{\hbar^2 k^2}{2m}$，代入 $\lambda_n = \dfrac{2L}{n}$ 或 $k_n = \dfrac{n\pi}{L}$：

$$
E_n = \frac{h^2}{8mL^2}n^2 = E_L^\infty n^2, \qquad n = 1, 2, 3, \dots
$$

</details>

### 2.2 本征态、能级特征与核心物理概念

* **归一化本征波函数与概率密度**（$0 \le x \le L$，阱外为 $0$）：

$$
\psi_n(x) = \sqrt{\frac{2}{L}}\sin\!\left(\frac{n\pi}{L}x\right), \qquad \rho_n(x) = \lvert\psi_n(x)\rvert^2 = \frac{2}{L}\sin^2\!\left(\frac{n\pi}{L}x\right)
$$

  其中第 $n$ 态的概率密度在阱内恰有 **$n$ 个波包峰（鼓包）**和 $n - 1$ 个内部节点。

* **量子化能级**：

$$
E_n = \left(\frac{h^2}{8mL^2}\right)n^2 \equiv E_L^\infty n^2 \propto \frac{n^2}{L^2}, \qquad n = 1, 2, 3, \dots
$$

  * **标度律**：**势阱越窄（$L$ 越小），能级越高、间距越大**（$E_n \uparrow$）；能级间距随 $n$ 增大而拉宽（$E_{n+1} - E_n = (2n + 1)E_1$）。
  * **数值基准（$L = 100\text{ pm} = 1.00\text{ Å}$ 的电子）**：用 $hc \approx 12400\text{ eV}\cdot\text{Å}$、$m_e c^2 \approx 511{,}000\text{ eV}$ 计算：

$$
E_1 = \frac{(hc)^2}{8(m_e c^2)L^2} \approx 37.6\text{ eV}
$$

对应 $E_2 \approx 150\text{ eV}$、$E_3 \approx 338\text{ eV}$、$E_4 \approx 602\text{ eV}$、$E_5 \approx 940\text{ eV}$。

* **基态与零点能（Zero-Point Energy）**：
  * $n = 1$ 的最低能态 $E_1$ 称为**基态（Ground state）**；$n = 2, 3, 4, \dots$ 分别称为第 1、第 2、第 3 …… 激发态。
  * **为何不允许 $n = 0$？** 代入 $n = 0$ 虽给出 $E_0 = 0$，但此时 $\psi_0(x) \equiv 0 \implies \lvert\psi_0\rvert^2 \equiv 0$，意味着阱中根本不存在电子。因此**受限量子系统必然具有非零的最小能量，称为零点能**（也与不确定度原理 $\Delta x \sim L \implies \Delta p \gtrsim \hbar/L \implies K \gtrsim \hbar^2/(2mL^2)$ 一致）。
* **跃迁与光谱**：电子通过吸收或发射单个光子在两能级 $l$ 与 $n$（$n > l$）间跃迁，满足能量守恒：

$$
\hbar\omega_{ln} = \frac{hc}{\lambda} = \Delta E = E_n - E_l = E_L^\infty(n^2 - l^2)
$$

  高能级电子向低能级自发退激时有多条可能路径，具体走哪条路径由概率决定。

* **玻尔对应原理（Correspondence Principle）**：经典粒子在箱内来回匀速弹跳，各位置探测概率密度处处均匀（$1/L$）；量子力学中虽然低能态（$n = 1, 2, 3$）概率密度剧烈起伏，但当 **$n$ 足够大**（如 $n = 15$）时，波峰极其密集，在粗粒化（宏观分辨率）尺度下概率分布趋近均匀——**大数极限下量子预言平滑过渡到经典物理**。

---

<details markdown="1">
<summary>手算示例：一维无限深势阱跃迁光子波长 & 「井越窄能级越高」直觉验证</summary>

**题目**：一个电子被限制在宽度 $L = 1.0\text{ nm}$ 的一维无限深势阱中。

1. 求基态能量 $E_1$ 与第一激发态能量 $E_2$（单位：eV）；
2. 电子从 $n = 2$ 跃迁回 $n = 1$ 时发射的光子波长 $\lambda_{2\to 1}$ 位于哪个波段？
3. 若将势阱宽度压缩一半至 $L' = 0.5\text{ nm}$，$E_1$ 与发射波长如何变化？

**分步演算**：

1. **利用 $E_n = \dfrac{n^2 h^2}{8m_e L^2}$ 计算 $L = 1.0\text{ nm}$ 时的能级**：

$$
E_1 = \frac{(6.626 \times 10^{-34}\text{ J}\cdot\text{s})^2}{8 \times (9.109 \times 10^{-31}\text{ kg}) \times (1.0 \times 10^{-9}\text{ m})^2} \approx 6.025 \times 10^{-20}\text{ J} = \mathbf{0.376\text{ eV}}
$$

$$
E_2 = 2^2 E_1 = 4 \times 0.376 = \mathbf{1.504\text{ eV}}
$$

2. **跃迁光子波长**：

$$
\Delta E_{2\to 1} = E_2 - E_1 = 1.504 - 0.376 = 1.128\text{ eV}
$$

$$
\lambda_{2\to 1} = \frac{hc}{\Delta E_{2\to 1}} = \frac{1239.84\text{ eV}\cdot\text{nm}}{1.128\text{ eV}} \approx \mathbf{1099\text{ nm}}
$$

   位于**近红外波段**（$> 700\text{ nm}$）。

3. **势阱宽度减半至 $L' = 0.5\text{ nm}$**：
   因为 $E_n \propto 1/L^2$，宽度减半会让所有能级**暴涨 4 倍**：$E_1' = 4 \times 0.376 = \mathbf{1.504\text{ eV}}$，跃迁能 $\Delta E'_{2\to 1} = 4.512\text{ eV}$，发射波长缩短为原来的 $1/4$：**$\lambda'_{2\to 1} \approx 274.8\text{ nm}$**（跳进**紫外波段**！）。

**物理直觉检验**：这正是半导体**量子点（Quantum Dot）**调节发光颜色的原理——同一批纳米晶体，颗粒**越大**（$L$ 大），能级差越小，发光偏**红**；颗粒**越小**（$L$ 小），能级差越大，发光偏**蓝紫**！

</details>

## 3 一维有限深势阱 (1D Finite Potential Well)

真实物理系统中不存在无限高的势垒壁（如半导体异质结势阱或原子库仑势阱）。设有限深势阱高度为 $U_0 > 0$：

$$
U(x) = \begin{cases} U_0, & x < 0, \\ 0, & 0 < x < L, \\ U_0, & x > L. \end{cases}
$$

### 3.1 分区试探解与修正后的渐近条件

对于能量 $0 < E < U_0$ 的**束缚态**，记 $k = \dfrac{\sqrt{2mE}}{\hbar}$、$\kappa = \dfrac{\sqrt{2m(U_0 - E)}}{\hbar}$。由于波函数在无穷远处不能发散，**$x < 0$ 区必须舍弃 $e^{-\kappa x}$，$x > L$ 区必须舍弃 $e^{+\kappa x}$**，因此正确分段试探解为：

$$
\psi(x) = \begin{cases} D e^{+\kappa x}, & x < 0, \\ A e^{ikx} + B e^{-ikx}, & 0 < x < L, \\ C e^{-\kappa x}, & x > L. \end{cases}
$$

*(勘误提醒：`quantum part textbook.pdf` p. 36 式 (4.23) 将两侧指数符号写反为 $De^{-kx}$ 和 $Ce^{kx}$，且正文也误写了应舍弃的项；上式为正确收敛形式。)*

在 $x = 0$ 与 $x = L$ 处施加波函数值与一阶导数连续的 4 个边界条件，可得到超越方程（需借助图解法或数值法求解分立能量 $E_n$）。

![无限深与有限深势阱波函数对比](assets/24/infinite_vs_finite_well.svg)

*图 24.1　同宽度一维无限深与有限深势阱前三阶波函数及穿透尾*


### 3.1.5 深度推导：4 个连续性方程、偶/奇宇称超越方程与「必有束缚态」证明

为利用左右对称性简化代数，将坐标原点平移到势阱中心 $x' = x - L/2$，势阱区域变为 $-L/2 < x' < L/2$。因 $U(-x') = U(x')$，定态解可分类为**偶宇称**（$\psi(-x') = +\psi(x')$）与**奇宇称**（$\psi(-x') = -\psi(x')$），等价于把原来的 4 个衔接方程拆成两组各 2 个方程：

**① 一般形式的 4 个边界连续性方程**（原坐标 $[0, L]$ 下在 $x = 0$ 和 $x = L$ 处连续）：

$$
\begin{cases}
D = A + B & (x = 0,\ \psi \text{ 连续}) \\
\kappa D = ik(A - B) & (x = 0,\ \psi' \text{ 连续}) \\
A e^{ikL} + B e^{-ikL} = C e^{-\kappa L} & (x = L,\ \psi \text{ 连续}) \\
ik\big(A e^{ikL} - B e^{-ikL}\big) = -\kappa C e^{-\kappa L} & (x = L,\ \psi' \text{ 连续})
\end{cases}
$$

**② 中心对称坐标 $x' \in [-L/2, L/2]$ 下的宇称化简**：

* **偶宇称态**（阱内 $A\cos(kx')$，阱外 $C e^{-\kappa\lvert x'\rvert}$）：在 $x' = L/2$ 处施加连续条件：

$$
A\cos\!\left(\frac{kL}{2}\right) = C e^{-\kappa L/2}, \qquad -kA\sin\!\left(\frac{kL}{2}\right) = -\kappa C e^{-\kappa L/2}
$$

  两式相除消去 $A, C$：

$$
k\tan\!\left(\frac{kL}{2}\right) = \kappa \quad\Longleftrightarrow\quad \xi\tan\xi = \eta \qquad (\text{偶宇称})
$$

* **奇宇称态**（阱内 $A\sin(kx')$，阱外 $\pm C e^{-\kappa\lvert x'\rvert}$）：在 $x' = L/2$ 处施加连续条件：

$$
A\sin\!\left(\frac{kL}{2}\right) = C e^{-\kappa L/2}, \qquad kA\cos\!\left(\frac{kL}{2}\right) = -\kappa C e^{-\kappa L/2}
$$

  两式相除消去 $A, C$：

$$
-k\cot\!\left(\frac{kL}{2}\right) = \kappa \quad\Longleftrightarrow\quad -\xi\cot\xi = \eta \qquad (\text{奇宇称})
$$

**③ 无量纲图解法与「至少存在 1 个束缚态」定理**：

定义无量纲变量 $\xi \equiv \dfrac{kL}{2} > 0$ 与 $\eta \equiv \dfrac{\kappa L}{2} > 0$。由 $k^2 + \kappa^2 = \dfrac{2mU_0}{\hbar^2}$ 可得两者落在第一象限的**四分之一圆**上：

$$
\xi^2 + \eta^2 = R^2, \qquad R \equiv \frac{L}{2}\sqrt{\frac{2mU_0}{\hbar^2}} = \sqrt{\frac{mU_0 L^2}{2\hbar^2}}
$$

求束缚态能量 $E_n = \left(\dfrac{\xi_n}{R}\right)^2 U_0$，就等价于在第一象限数**圆弧 $\eta = \sqrt{R^2 - \xi^2}$ 与两族曲线（偶：$\xi\tan\xi$；奇：$-\xi\cot\xi$）有多少个交点**！

* **为什么一维对称有限深势阱「永远至少有一个束缚态」？**
  无论势阱有多浅（$U_0 > 0$ 多小）、多窄（$L > 0$ 多小），圆半径 $R > 0$ 恒大于零。偶宇称第一支曲线 $\eta = \xi\tan\xi$ 从原点 $(0, 0)$ 连续出发，在 $\xi \to \frac{\pi}{2}^-$ 处冲向 $+\infty$；因此**只要 $R > 0$，圆弧必定至少与第一支偶宇称曲线相交一次**！（*注：三维球对称有限深势阱没有这个福利，太浅可以一个束缚态都没有！*）
* **束缚态总数的快速公式**：每当 $R$ 跨过 $\frac{\pi}{2}$ 的整数倍就多出一个新交点（偶、奇交替），所以束缚态总数恰好为：

$$
N_{\text{bound}} = \left\lceil \frac{2R}{\pi} \right\rceil
$$

* **回扣课件数值实例**（$L = 100\text{ pm}, \ U_0 = 450\text{ eV}$）：代入电子质量算得 $R = 5.434$，$2R/\pi = 3.459 \implies N_{\text{bound}} = \lceil 3.459\rceil = \mathbf{4}$ 个束缚态！数值求根得到 $\xi_1 = 1.3246$（偶）, $\xi_2 = 2.6353$（奇）, $\xi_3 = 3.9094$（偶）, $\xi_4 = 5.0769$（奇），代回 $E_n = (\xi_n/R)^2 \times 450\text{ eV}$ 得 **$26.7,\ 105.8,\ 232.9,\ 392.8\text{ eV}$**——与课件 `27, 106, 233, 393 eV` 严丝合缝，且全部低于同宽度无限深势阱的 $37.6,\ 150.4,\ 338.4,\ 601.6\text{ eV}$！

### 3.2 无限深 vs. 有限深势阱核心对比（同宽度 $L$）

设想将阱外势垒 $U$ 从 $+\infty$ 绝热连续降到有限值 $U_0$，各量子态与能级一一对应地平滑演化：

| 对比维度 | 无限深势阱（$U_0 = \infty$） | 有限深势阱（有限 $U_0$） |
| :--- | :--- | :--- |
| **边界节点与穿透** | $\psi(0) = \psi(L) = 0$，严格为节点，无渗透 | 边界不再是节点，波函数以 $e^{-\kappa\lvert x\rvert}$ **渗入经典禁区** |
| **阱内波包数** | 第 $n$ 态有 $n$ 个鼓包 | 束缚态第 $n$ 态仍保持 **$n$ 个鼓包**（一一对应） |
| **渗透随 $n$ 的变化** | 无渗透 | $n$ 越大，$U_0 - E_n$ 越小，$\kappa$ 越小，**渗入壁内越深** |
| **有效波长 $\lambda$ 与能量 $E_n$** | 基准 $\lambda_n = 2L/n$，$E_n = E_L^\infty n^2$ | 波形向外“拉长”$\implies$ **$\lambda$ 变大 $\implies$ $E_n$ 降低**（如 $L=100\text{ pm}, U_0=450\text{ eV}$ 时课件给出 $E_1=27, E_2=106, E_3=233, E_4=393\text{ eV}$，均低于无限深对应值） |
| **束缚态数目** | 无穷多个分立能级 | **仅有限个**分立束缚态（$E < U_0$） |
| **高能区（$E > U_0$）** | 不存在 | 不再受束缚，形成**连续能谱** |

* **半导体量子阱实例（课件 p. 22）**：将 5 nm 厚的窄带隙 $\text{GaAs}$ 夹在两层宽带隙 $\text{AlAs}$ 之间，形成典型有限深量子阱，图中可见 3 个分立束缚态（`ev1`, `ev2`, `ev3`），各自的概率密度呈现 1、2、3 个波峰并带有渗入 $\text{AlAs}$ 层的指数尾巴。

---

## 4 高维势阱、分离变量与量子点 (2D/3D Wells & Quantum Dots)

### 4.1 分离变量法 (Separation of Variables)

以二维自由区（$U = 0$）定态薛定谔方程为例：

$$
-\frac{\hbar^2}{2m}\left(\frac{\partial^2}{\partial x^2} + \frac{\partial^2}{\partial y^2}\right)\Psi(x, y) = E\Psi(x, y)
$$

代入乘积形式 $\Psi(x, y) = X(x)Y(y)$ 并两边同除以 $X(x)Y(y)$：

$$
E = \underbrace{-\frac{\hbar^2}{2m}\frac{1}{X(x)}\frac{d^2 X(x)}{dx^2}}_{F(x)} + \underbrace{-\frac{\hbar^2}{2m}\frac{1}{Y(y)}\frac{d^2 Y(y)}{dy^2}}_{G(y)}
$$

因左侧为常数 $E$，右侧分别只依赖独立变量 $x$ 与 $y$，必然满足 $F(x) = E_x$（常数）与 $G(y) = E_y = E - E_x$（常数），从而将偏微分方程拆解为两个独立的常微分方程（该技巧最初由洛必达 L'Hospital 于 1750 年使用，广泛应用于拉普拉斯、亥姆霍兹和薛定谔方程）。

!!! note "回应课件 p. 24 提问：何时 $\Psi(x, y)$ 能 / 不能写成乘积 $X(x)Y(y)$？"

    * **可以分离成乘积态**：势能在所选坐标系下可加分离（如直角坐标 $U(x, y) = U_x(x) + U_y(y)$ 且边界沿坐标轴独立，或球坐标中心力场 $U(r, \theta, \phi) = V(r)$），此时存在完备的乘积形式**能量本征态**。
    * **不能写成单个乘积态**：
      1. 势能存在不可分离的交叉耦合项（如 $U(x, y) = \lambda xy$、斜置/椭圆边界，或多体粒子相互作用 $V(\lvert\vec{r}_1 - \vec{r}_2\rvert)$）；
      2. 即便势能完全可分离，**不同本征态（尤其简并能级）的线性叠加态**（如方势阱中 $\frac{1}{\sqrt{2}}[\psi_{1,2}(x,y) + \psi_{2,1}(x,y)]$）通常也不能因式分解为 $X(x)Y(y)$（在两粒子系统中，这正对应**量子纠缠**）。

### 4.2 二维与三维无限深势阱及简并度

| 维度与尺寸 | 归一化本征波函数（阱内） | 量子化能级公式 | 量子数范围 |
| :--- | :---: | :---: | :--- |
| **1D**（宽 $L$） | $\psi_n(x) = \sqrt{\dfrac{2}{L}}\sin\!\left(\dfrac{n\pi}{L}x\right)$ | $E_n = \dfrac{h^2}{8m}\dfrac{n^2}{L^2}$ | $n = 1, 2, \dots$ |
| **2D**（$L_x \times L_y$） | $\psi_{n_x,n_y}(x,y) = \dfrac{2}{\sqrt{L_x L_y}}\sin\!\left(\dfrac{n_x\pi}{L_x}x\right)\sin\!\left(\dfrac{n_y\pi}{L_y}y\right)$ | $E_{n_x,n_y} = \dfrac{h^2}{8m}\left(\dfrac{n_x^2}{L_x^2} + \dfrac{n_y^2}{L_y^2}\right)$ | $n_x, n_y = 1, 2, \dots$ |
| **3D**（$L_x \times L_y \times L_z$，$V = L_x L_y L_z$） | $\psi_{n_x,n_y,n_z} = \sqrt{\dfrac{8}{V}}\sin\!\left(\dfrac{n_x\pi}{L_x}x\right)\sin\!\left(\dfrac{n_y\pi}{L_y}y\right)\sin\!\left(\dfrac{n_z\pi}{L_z}z\right)$ | $E_{n_x,n_y,n_z} = \dfrac{h^2}{8m}\left(\dfrac{n_x^2}{L_x^2} + \dfrac{n_y^2}{L_y^2} + \dfrac{n_z^2}{L_z^2}\right)$ | $n_x, n_y, n_z = 1, 2, \dots$ |

* **对称性与能级简并（Degeneracy，教材 §4.4）**：当不同量子态具有相同能量时称为简并。在二维**方形**势阱（$L_x = L_y = L$）中，$E_{n_x, n_y} = \dfrac{h^2}{8mL^2}(n_x^2 + n_y^2)$，只要 $n_1 \neq n_2$ 必有 $E_{n_1, n_2} = E_{n_2, n_1}$（由正方形绕中心旋转 $90^\circ$ 的四重旋转对称性保证）。
  * 低能级序列（以 $E_0 = h^2/(8mL^2)$ 为单位，呼应第 27 章多电子填充）：
    $(1,1) \to 2E_0$（1 态）；$(2,1), (1,2) \to 5E_0$（2 简并）；$(2,2) \to 8E_0$（1 态）；$(3,1), (1,3) \to 10E_0$（2 简并）。

![二维无限深方势阱能级与简并](assets/24/well_2d_levels.svg)

*图 24.2　二维正方形无限深势阱低能级分布与简并度示意*


### 4.3 纳米半导体异质结与量子点 (Artificial Atoms — 教材 §4.5)

利用半导体带隙工程（如在两层宽带隙 $\text{Al}_{0.3}\text{Ga}_{0.7}\text{As}$ 之间夹入窄带隙 $\text{GaAs}$ 薄层，可构造深约 0.3 eV 的势阱），在低温下（$k_B T \ll E_L^\infty$）受限方向的激发被冻结：

| 纳米结构 | 受限维度 | 自由运动维度（有效维度） | 能谱特征 |
| :--- | :---: | :---: | :--- |
| **量子阱（Quantum Well）** | **1 个方向**（膜厚方向） | **2D**（平面内自由运动） | 因存在自由方向，总能谱仍连续（子带结构） |
| **量子线（Quantum Wire）** | **2 个方向** | **1D**（沿线方向自由运动） | 总能谱仍连续 |
| **量子点（Quantum Dot）** | **3 个方向全部受限** | **0D** | **完全分立的类原子能谱**（称“**人工原子**”） |

* **量子点 vs. 真实原子**：真实原子靠原子核库仑引力束缚电子，尺寸约 **0.1 nm**，典型能级间距约 **1 eV**；半导体量子点靠背景电荷与门电压静电场束缚电子，尺寸约 **100 nm 或更小**，典型能级间距仅 **$\sim 10^{-4}\text{ eV}$**。因此量子点可用更弱的电磁场高度调控，广泛用于高色域显示、太阳能电池、生物医学成像、激光器及**量子比特**（详见第 29 章）。

---

## 5 课后作业重点精解 (Homework 11: P11-5)

<details markdown="1">
<summary>P11-5: 三维立方无限深势阱中 8 个含自旋电子的基态能量</summary>

**题目（原题直译）**：边长为 $L_x = L_y = L_z = L$ 的立方势阱中装有 8 个电子。假设电子之间**无相互作用**，且**不可忽略电子自旋**，求该系统基态能量是 $\dfrac{h^2}{8mL^2}$ 的多少倍？

---

**详细解答**：

1. **单电子能级**：对于边长为 $L$ 的三维立方无限深势阱，记能量单位 $E_0 \equiv \dfrac{h^2}{8mL^2}$，单电子能级为：

$$
E_{n_x, n_y, n_z} = (n_x^2 + n_y^2 + n_z^2)E_0, \qquad n_x, n_y, n_z \in \{1, 2, 3, \dots\}
$$

2. **泡利不相容原理（Pauli Exclusion Principle）**：电子是自旋 $s = 1/2$ 的费米子，每个电子由 $(n_x, n_y, n_z, m_s)$ 四个量子数唯一标识（$m_s = \pm 1/2$，即自旋向上/向下）。因此**每一个空间轨道 $(n_x, n_y, n_z)$ 最多只能容纳 2 个自旋相反的电子**。

3. **按能量由低到高逐壳层填充**：

   | 能量值 $E / E_0 = n_x^2 + n_y^2 + n_z^2$ | 对应空间轨道 $(n_x, n_y, n_z)$ | 空间简并度 | 最多容纳电子数（含自旋） | 实际填入电子数 | 累计电子数 | 能量贡献（$/ E_0$） |
   | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
   | **$3$** | $(1, 1, 1)$ | $1$ | $2$ | **$2$** | $2$ | $2 \times 3 = 6$ |
   | **$6$** | $(2, 1, 1), \ (1, 2, 1), \ (1, 1, 2)$ | $3$ | $6$ | **$6$** | $8$（已填满） | $6 \times 6 = 36$ |
   | $9$ | $(2, 2, 1), \ (2, 1, 2), \ (1, 2, 2)$ | $3$ | $6$ | $0$ | $8$ | $0$ |

   *(核对：由于 $n_i \ge 1$，不存在满足 $3 < n_x^2 + n_y^2 + n_z^2 < 6$ 的整数组合。)*

4. **基态总能量求和**：

$$
E_{\text{GS}} = 2 \times 3E_0 + 6 \times 6E_0 = (6 + 36)E_0 = \mathbf{42}\,\frac{h^2}{8mL^2}
$$

   故基态能量是 $\dfrac{h^2}{8mL^2}$ 的 **42** 倍。

   *(易错对比：若错误忽略自旋、每个空间轨道只填 1 个电子，则会一路填到 $(3,1,1)$ 得到 $59\,E_0$，与题意不符。)*

</details>
