# Chapter 20: Polarization and Birefringence（光的偏振与双折射）

!!! abstract
    General Physics II | 第二十章课堂、讲义与双折射教案整合笔记
    
    参考：
    
    - 课堂课件 `lecture20(2).pdf`: *Polarization*（Xin Lu / Gentaro Watanabe）
    - 配套讲义 `optics_part.pdf`, Chapter 6: *Polarization*（Lih-King Lim） & Halliday, Resnick & Krane, Chapter 44: *Polarization*
    - 中文补充教案 `双折射.pdf`（§18-4～§18-8：双折射、波片、椭圆偏振光、偏振光干涉、人为双折射与旋光效应）
    - 对应作业：`homework10_25.pdf`（P10-1 ～ P10-3）

## 0 本章在解决什么问题？（衔接与直觉地图）

前面 17–19 章讨论干涉和衍射时，我们几乎都把光当成标量波（只看相位差，不管电场往哪个方向振）。本章把**光的矢量横波性**请回舞台中央：电场在垂直传播方向的平面内怎么振动？怎么人为产生、旋转、检测和利用它？

* **为什么要学琼斯矢量？** 二维复列矢量 $\begin{pmatrix} E_x \\ E_y \end{pmatrix}$ 不仅能一口气写清线/圆/椭圆偏振，更是衔接第 21 章**光子自旋**与第 26 章**电子自旋二能级系统（量子比特）**的数学热身！
* **考场核心陷阱**：**相位因子约定**！本课程主流使用 $e^{i(kz-\omega t)}$，而中文双折射补充教案用 $e^{i(\omega t - \dots)}$，两者的左/右旋圆偏振符号刚好相反。做题一定把复矢量乘回时间因子取实部核验。
* **学习路线**：偏振态与琼斯矢量 → 自然光与相干性 → 偏振片（马吕斯）与布儒斯特角 → 双折射与波片（含琼斯矩阵手算）→ 偏振光干涉与旋光效应。

---

## 1 偏振态与琼斯矢量描述 (Polarization & Jones Representation)

### 1.1 横波性、线偏振与圆偏振

电磁波满足高斯定律约束 $\vec{k}\cdot\vec{E} = 0$，因此是**横波**（Transverse wave），电场振幅的独立自由度落在垂直于传播方向 $\vec{k}$ 的二维平面内。以沿 $+z$ 方向传播的同频简谐平面波为例，可分解为两个正交分量：

$$
\vec{E}_x(z, t) = \hat{i}E_{0x}\cos(kz - \omega t), \qquad \vec{E}_y(z, t) = \hat{j}E_{0y}\cos(kz - \omega t + \epsilon)
$$

**偏振（Polarization）**描述的就是合成电场矢量 $\vec{E} = \vec{E}_x + \vec{E}_y$ 的振动方向及端点轨迹。其中**相对相位差 $\epsilon$** 决定了偏振态，而对 $x, y$ 分量同时附加相同的常数相位不改变偏振态。

| 偏振态 | 振幅与相对相位差 $\epsilon$ | 合成电场表达式（沿 $+z$ 传播） | 固定 $z$ 处迎光看（向 $-z$ 望）的轨迹 |
| :--- | :--- | :--- | :--- |
| **线偏振 (Linear)** | $E_{0x}, E_{0y}$ 任意；$\epsilon = 2m\pi$ 或 $(2m+1)\pi$ | $(\hat{i}E_{0x} \pm \hat{j}E_{0y})\cos(kz - \omega t)$ | 沿固定直线往复振荡 |
| **右旋圆偏振 (R-state)** | $E_{0x} = E_{0y} = E_0$；$\epsilon = -\dfrac{\pi}{2} + 2m\pi$ | $E_0\big[\hat{i}\cos(kz - \omega t) + \hat{j}\sin(kz - \omega t)\big]$ | 模长恒定，**顺时针**匀速旋转 |
| **左旋圆偏振 (L-state)** | $E_{0x} = E_{0y} = E_0$；$\epsilon = +\dfrac{\pi}{2} + 2m\pi$ | $E_0\big[\hat{i}\cos(kz - \omega t) - \hat{j}\sin(kz - \omega t)\big]$ | 模长恒定，**逆时针**匀速旋转 |
| **椭圆偏振 (Elliptical)** | 其他一般振幅比与相位差 | 端点轨迹一般为椭圆（详见 §4.4） | 随相位差顺/逆时针扫过椭圆 |

![常用偏振基态与圆偏振光转向](assets/20/polarization_states.svg)

*图 20.1　常用正交偏振基态（迎光向 −z 观察，行波因子 e^{i(kz−ωt)}）*


* **螺旋结构**：圆偏振光的 $\vec{E}$ 矢量每传播一个波长 $\lambda$ 恰好旋转一周。
* **合成视角**：一束线偏振光可以由两束等振幅、旋向相反的圆偏振光叠加而成（例如 $E_0[\hat{i}\cos\phi + \hat{j}\sin\phi] + E_0[\hat{i}\cos\phi - \hat{j}\sin\phi] = 2E_0\hat{i}\cos\phi$）。
* **衔接第 21 章（光学 vs. 量子手性）**：在光学（Hecht）约定中，**左旋圆偏振（L-state）**对应自旋沿传播方向（$+\hbar$）的**右手光子**，**右旋圆偏振（R-state）**对应自旋反向（$-\hbar$）的**左手光子**。

### 1.2 琼斯矢量 (Jones Vector) 与狄拉克符号

1941 年 R. Clark Jones 提出用二元复列矢量描述相干偏振光。将 $\hat{i} \doteq \begin{pmatrix} 1 \\ 0 \end{pmatrix}, \ \hat{j} \doteq \begin{pmatrix} 0 \\ 1 \end{pmatrix}$ 并采用复指数形式（最终物理场取实部）：

$$
\vec{E} \doteq \begin{pmatrix} E_{0x}e^{i(kz - \omega t + \phi_x)} \\ E_{0y}e^{i(kz - \omega t + \phi_y)} \end{pmatrix} = e^{i(kz - \omega t)} \begin{pmatrix} E_{0x}e^{i\phi_x} \\ E_{0y}e^{i\phi_y} \end{pmatrix}
$$

只关心偏振态时，略去公共传播相位因子 $e^{i(kz - \omega t)}$ 并归一化（$E_{0x}^2 + E_{0y}^2 = 1$），结合狄拉克右矢（ket）符号可写出常用正交完备基：

| 偏振态名称 | 狄拉克记号 | 归一化琼斯矢量 | 与 $\lvert H\rangle, \lvert V\rangle$ 的关系 | 对应正交态 |
| :--- | :---: | :---: | :---: | :---: |
| 水平线偏振 (Horizontal) | $\lvert H\rangle$ | $\begin{pmatrix} 1 \\ 0 \end{pmatrix}$ | 基底 1 | $\lvert V\rangle$ |
| 竖直线偏振 (Vertical) | $\lvert V\rangle$ | $\begin{pmatrix} 0 \\ 1 \end{pmatrix}$ | 基底 2 | $\lvert H\rangle$ |
| $+45^\circ$ 对角线偏振 (Diagonal) | $\lvert D\rangle$ | $\dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ 1 \end{pmatrix}$ | $\dfrac{1}{\sqrt{2}}(\lvert H\rangle + \lvert V\rangle)$ | $\lvert A\rangle$ |
| $-45^\circ$ 反对角线偏振 (Anti-diagonal) | $\lvert A\rangle$ | $\dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -1 \end{pmatrix}$ | $\dfrac{1}{\sqrt{2}}(\lvert H\rangle - \lvert V\rangle)$ | $\lvert D\rangle$ |
| 右旋圆偏振 (Right-circular) | $\lvert R\rangle$ | $\dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -i \end{pmatrix}$ | $\dfrac{1}{\sqrt{2}}(\lvert H\rangle - i\lvert V\rangle)$ | $\lvert L\rangle$ |
| 左旋圆偏振 (Left-circular) | $\lvert L\rangle$ | $\dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ i \end{pmatrix}$ | $\dfrac{1}{\sqrt{2}}(\lvert H\rangle + i\lvert V\rangle)$ | $\lvert R\rangle$ |

!!! warning "考场防错：圆偏振光琼斯矢量中的 $1 - i$ 与 $1 + i$（25–26 选择第 8 题考点！）"
    在**本课程约定**（行波相位因子取 **$e^{i(kz - \omega t)}$**，沿 $+z$ 传播，迎光向 $-z$ 看）下：

    - **右旋圆偏振（顺时针）** $\lvert R\rangle = \dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -i \end{pmatrix}$：取实部得 $E_x = E_0\cos(kz-\omega t), \; E_y = E_0\sin(kz-\omega t)$（$t$ 增大时 $\theta = kz-\omega t$ 减小，**顺时针**）。
    - **左旋圆偏振（逆时针）** $\lvert L\rangle = \dfrac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ +i \end{pmatrix}$：取实部得 $E_x = E_0\cos(kz-\omega t), \; E_y = -E_0\sin(kz-\omega t)$（$t$ 增大时**逆时针**）。
    - **速检方法（别死背！）**：若某题改用 $e^{i(\omega t - kz)}$ 约定，符号恰好**全部反号**！做题时务必**把列矢量乘回时间因子并取实部**，代入 $t=0$ 和 $\omega t = \pi/2$ 看 $(E_x, E_y)$ 指针转向，3 秒稳拿分。

* **数学空间推广**：第 17 章的干涉叠加位于二维实空间 $\mathbb{R}^2$（等价于 $\mathbb{C}^1$）；引入偏振自由度后，态空间推广为由 $\lvert H\rangle, \lvert V\rangle$ 张成的**二维复矢量空间 $\mathbb{C}^2$**（即直和 $\mathbb{C}^1 \oplus \mathbb{C}^1$；*注：原课件/讲义中误印为张量积 $\mathbb{C}^1 \otimes \mathbb{C}^1$*）。
* **复内积与正交性**：定义 $\langle A \vert B \rangle \equiv \tilde{A}^* \cdot \tilde{B}$。三组典型基底均满足正交归一关系：

$$
\langle H \vert V \rangle = \langle D \vert A \rangle = \langle L \vert R \rangle = 0
$$

  任意偏振态均可表示为任一组正交基的复线性组合——这一数学结构直接预告了量子力学中的态矢量与叠加原理。

<details markdown="1">
<summary>展开推导：用对角基 $\lvert D\rangle, \lvert A\rangle$ 表示右旋圆偏振光 $\lvert R\rangle$（讲义 §6.1.1）</summary>

1. 先反解 $\lvert H\rangle, \lvert V\rangle$：

$$
\lvert H\rangle = \frac{1}{\sqrt{2}}(\lvert D\rangle + \lvert A\rangle), \qquad \lvert V\rangle = \frac{1}{\sqrt{2}}(\lvert D\rangle - \lvert A\rangle)
$$

2. 代入 $\lvert R\rangle = \dfrac{1}{\sqrt{2}}(\lvert H\rangle - i\lvert V\rangle)$：

$$
\lvert R\rangle = \frac{1}{2}\big[(1 - i)\lvert D\rangle + (1 + i)\lvert A\rangle\big] = \frac{1}{\sqrt{2}}\left(e^{-i\pi/4}\lvert D\rangle + e^{i\pi/4}\lvert A\rangle\right)
$$

3. 展开为实电场检验（可见单独的整体相位常被忽略，但两分量之间的**相对相位**叠加时至关重要）：

$$
\begin{aligned}
\vec{E}_D &= \frac{E_0}{\sqrt{2}}(\hat{i} + \hat{j})\cos\!\left(kz - \omega t - \frac{\pi}{4}\right), \\
\vec{E}_A &= \frac{E_0}{\sqrt{2}}(\hat{i} - \hat{j})\cos\!\left(kz - \omega t + \frac{\pi}{4}\right).
\end{aligned}
$$

   利用和差化积相加即得 $\vec{E}_D + \vec{E}_A = E_0\big[\hat{i}\cos(kz - \omega t) + \hat{j}\sin(kz - \omega t)\big]$，确为右旋圆偏振光。

</details>

---

## 2 光波列、相干性与自然光 (Light Trains, Coherence & Natural Light)

### 2.1 准单色波列与理想单色光

* **非激光光源（准单色波列，Quasimonochromatic light trains）**：真实光源发射的是一系列相位随机衔接的有限长波列，其频谱振幅（或光强）大致呈钟形高斯分布（谱宽 $\Delta\omega = 2\pi\Delta\nu$）。单段波列的平均持续时间称为**相干时间（Coherence time）**：

$$
\Delta t_c = \frac{1}{\Delta\nu}
$$

* **理想单色平面波**：对应无限长波列，分解为任意两个正交分量后必然同频且保持恒定相位差 $\epsilon$，因此**理想单色平面波必定是完全偏振光**。
* **激光实例**：在严格控温与减振条件下，连续波 He-Ne 气体激光器（$\lambda_0 = 1153$ nm）曾实现约 $8 \times 10^{-14}$ 的短期频率稳定度（Jaseja et al., *PRL* **10**, 165, 1963），对应极窄线宽约 $\Delta\nu \approx 20$ Hz。

### 2.2 自然光、部分偏振光与相干性分类

* **自然光（非偏振光 / 随机偏振光）**：由偏振态随时间高速随机切换（特征时间约 $10^{-8}$ s）的波列组成。数学上可等效表示为**两束任意方向、彼此非相干、正交且等振幅的线偏振光**。
* **部分偏振光（Partially polarized light）**：介于完全偏振与完全非偏振之间，通常建模为**一束自然光与一束完全偏振光的非相干叠加**（总光强 $I = I_u + I_p$）。
* **相干性（Coherence）**：衡量波在不同点之间的相位关联程度：
  * **时间相干性（Temporal coherence）**：衡量沿**传播方向**不同点间的相位关联 $\longleftrightarrow$ 反映光源的**单色性**（可用滤光片提高）；
  * **空间相干性（Spatial coherence）**：衡量**横向**（波阵面不同点间）的相位关联 $\longleftrightarrow$ 反映波阵面相位均匀度（可用针孔/单缝过滤提高，见杨氏双缝实验）。

---

**部分偏振光的等效分解与偏振度（对应 P10-1 / P10-3）**：

* **自然光 + 线偏振光分解**：任一束总光强为 $I_0$ 的部分偏振光，均可等效看成线偏振光分量（$I_p$）与非偏振自然光分量（$I_u$）的非相干叠加，满足 $I_0 = I_p + I_u$。
* **旋转偏振片一周的极值**：检偏器透光轴与 $I_p$ 平行时透射最强，垂直时透射最弱（自然光无论怎么转都只透过一半）：

$$
I_{\max} = I_p + \frac{I_u}{2}, \qquad I_{\min} = \frac{I_u}{2}
$$

* **偏振度（Degree of Polarization）**（即线偏振光强占总光强的比例）：

$$
P \equiv \frac{I_p}{I_p + I_u} = \frac{I_{\max} - I_{\min}}{I_{\max} + I_{\min}}
$$

* **正交分量振幅比写法**（如海面/沙滩反射光，对应 **P10-1**）：若两个正交非相干电场分量满足 $E_\parallel / E_\perp = r$，则光强比 $I_\parallel / I_\perp = r^2$，水平与竖直分量分别占总光强的 $\dfrac{r^2}{1 + r^2}$ 与 $\dfrac{1}{1 + r^2}$。

---

## 3 起偏方法：偏振片与反射起偏 (Polarizers & Brewster's Law)

### 3.1 偏振片与马吕斯定律 (Malus's Law)

偏振片（Polaroid sheet，由 Edwin Land 于 1932 年在本科期间发明）通过在塑料基底中嵌入定向排列的长链分子，**透射平行于偏振化方向（透光轴）的电场分量，吸收垂直分量**。

1. **自然光通过单个偏振片**：因任意正交分解下两分量平均光强相等，出射光变为沿透光轴的线偏振光，光强减半：

$$
I = \frac{I_0}{2}
$$

2. **线偏振光通过检偏器（马吕斯定律）**：设入射偏振光偏振方向与透光轴夹角为 $\theta$，仅分量 $E_\parallel = E_0\cos\theta$ 透过，故出射光强为：

$$
I = I_0\cos^2\theta
$$

3. **起偏器 $P_1$ 与检偏器 $P_2$ 组合**：
   * 透光轴**平行**（$\theta = 0^\circ$）：透过 $P_1$ 的光全部透过 $P_2$（$I_2 = I_1 = I_0/2$）；
   * 透光轴**正交（Crossed，$\theta = 90^\circ$）**：理想情况下无光透过（$I_2 = 0$）。

### 3.2 反射起偏与布儒斯特角 (Brewster's Angle)

自然光在空气—电介质界面反射时，可将入射电场分解为**垂直入射面（s 分量）**与**平行入射面（p 分量）**两个等强分量。一般入射角下反射光为**部分偏振光**（富含垂直分量）。

当入射角取特定的**布儒斯特角 $\theta_B$** 时，实验发现**反射光线与折射光线恰好相互垂直**：

![布儒斯特角偏振反射](assets/20/brewster_angle.svg)

*图 20.2　布儒斯特角入射：反射光与折射光垂直且反射光为完全线偏振*


$$
\theta_B + \theta_r = 90^\circ
$$

此时平行入射面分量（p 分量）的反射振幅为零，**反射光成为垂直于入射面的完全线偏振光**（折射光仍为部分偏振光，富含平行分量）。结合斯涅尔定律 $n_i\sin\theta_B = n_r\sin\theta_r = n_r\cos\theta_B$，得**布儒斯特定律**：

$$
\theta_B = \arctan\!\left(\frac{n_r}{n_i}\right)
$$

* **空气入射特例**（$n_i \approx 1$）：$n_r = \tan\theta_B$。
* **典型数值**：光从空气（$n_i \approx 1$）射向玻璃（$n_r = 1.5$）时，$\theta_B = \arctan(1.5) \approx 56.3^\circ$（约 56°）。

<details markdown="1">
<summary>展开解答：随堂测验 Quiz 23-1（双偏振片排序 & 三偏振片透光率）</summary>

#### 第 1 题：四组双偏振片透光率排序（方法提示）

设每组两片偏振片透光轴相对于参考轴的方向角统一换算到同一坐标（如均以 $+x$ 轴逆时针为正）后为 $\theta_1, \theta_2$，则相邻夹角 $\Delta\theta = \lvert\theta_2 - \theta_1\rvert$（取锐角或直角）。自然光入射后的最终透光率为：

$$
\frac{I_2}{I_0} = \frac{1}{2}\cos^2\Delta\theta
$$

$\Delta\theta$ 越小，透过光强比越大（$\Delta\theta = 0^\circ$ 最大为 $1/2$，$\Delta\theta = 90^\circ$ 为 $0$）。*（注：课件第 25 页图 `(a)–(d)` 中各虚线的顺/逆时针倾角及基准轴需直接对照原图读出 $\theta_1, \theta_2$ 后代入比较，避免误判方向。）*

#### 第 2 题：三偏振片系统（精确计算）

**题意**：自然光（光强 $I_0$）依次穿过三片偏振片：$P_1$ 透光轴平行 $y$ 轴；$P_2$ 透光轴相对 $y$ 轴逆时针转过 60°；$P_3$ 透光轴平行 $x$ 轴。求出射光强占比 $I_3 / I_0$。

**解答**：

1. 穿过 $P_1$（自然光起偏）：

$$
I_1 = \frac{1}{2}I_0
$$

2. 穿过 $P_2$（与 $P_1$ 夹角 $\theta_1 = 60^\circ$）：

$$
I_2 = I_1\cos^2 60^\circ = \frac{1}{2}I_0 \cdot \left(\frac{1}{2}\right)^2 = \frac{1}{8}I_0
$$

3. 穿过 $P_3$（与 $P_2$ 夹角 $\theta_2 = 90^\circ - 60^\circ = 30^\circ$）：

$$
I_3 = I_2\cos^2 30^\circ = \frac{1}{8}I_0 \cdot \left(\frac{\sqrt{3}}{2}\right)^2 = \frac{3}{32}I_0 \approx 0.0938\,I_0
$$

*(物理趣点：原本 $P_1 \perp P_3$ 会完全挡光，但夹入斜置的 $P_2$ 后透光率变为 3/32 ≈ 9.38%，这是因为 $P_2$ 对偏振态作了投影旋转。)*

</details>

---

## 4 光的双折射、波片与椭圆偏振光 (Birefringence & Waveplates)

### 4.1 o 光、e 光、光轴与正/负晶体

一束光进入各向异性晶体（如方解石）后会分裂成两束沿不同方向折射的线偏振光，称为**双折射（Birefringence）**。

* **晶体光轴（Optic axis）**：晶体内光沿之传播时不发生双折射的特殊方向（平行于光轴的所有直线均代表光轴）。只有一个光轴的称**单轴晶体**，有两个的称双轴晶体。
  * **方解石几何**：菱形六面体有两个钝角顶点 $A, D$，汇交的三条棱边两两夹角均为 102°（相邻面钝角 102°、锐角 78°）；过 $A$ 或 $D$ 与三条棱边等角的直线即为光轴。
* **主平面（Principal plane）**：光线与光轴构成的平面。当光轴位于入射面内时，o 光与 e 光的主平面重合。

| 比较维度 | 寻常光（o 光，Ordinary） | 异常光（e 光，Extraordinary） |
| :--- | :--- | :--- |
| **是否遵守斯涅尔折射定律** | 遵守 | 一般不遵守（主截面外可不共面） |
| **晶体中波速与波阵面** | 各向同性（恒为 $v_o$），次波面为**球面** | 随方向变化（沿光轴等于 $v_o$，垂直光轴取极值 $v_e$），次波面为**旋转椭球面** |
| **主折射率定义** | $n_o = c / v_o$ | $n_e = c / v_e$（垂直光轴方向） |
| **偏振振动方向** | **垂直**于 o 光主平面 | 位于 e 光主平面**内** |

* **正晶体 vs. 负晶体**：
  * **正晶体**（如石英）：垂直光轴方向 $v_e < v_o \iff n_e > n_o$（椭球面内切于球面）；
  * **负晶体**（如方解石）：垂直光轴方向 $v_e > v_o \iff n_e < n_o$（球面内切于椭球面）。

![单轴负晶体 o 光与 e 光波面](assets/20/birefringence_huygens.svg)

*图 20.3　单轴负晶体（如方解石）中 o 光球面与 e 光椭球面子波示意*


### 4.2 惠更斯作图法的四种典型情形

| 入射方式 | 光轴取向 | o 光与 e 光的传播特征 |
| :--- | :--- | :--- |
| 斜入射 | 在入射面内，且与晶面斜交 | o、e 光传播方向分离，双折射明显 |
| 正入射 | 在入射面内，且**垂直**于晶面 | o、e 光沿光轴同向、**同速**传播，无双折射 |
| 正入射 | 在入射面内，且**平行**于晶面 | o、e 光传播方向**重合**，但**波速不同**（产生相位差，即**波晶片原理**） |
| 斜入射 | **垂直**于入射面，且平行于晶面 | 入射面内 e 波面截面亦为圆（半径 $v_e\Delta t$），两者分别按固定 $n_o, n_e$ 折射但方向分离 |

### 4.3 尼科耳棱镜 (Nicol Prism)

将两块按特定角度切割的方解石晶体用加拿大树胶粘合而成（双折射 + 全反射起偏）：

* **折射率参数**：加拿大树胶 $n = 1.55$；方解石 $n_o = 1.658$，$n_e = 1.486$。
* **工作原理**：对 o 光而言是从光密射向光疏介质，临界角 $\theta_c = \arcsin(1.55 / 1.658) \approx 69.2^\circ$。设计切角使 o 光以约 76°（大于临界角）射向树胶层而发生**全内反射**被旁路吸收；e 光（有效折射率低于树胶）直接透射而出，获得高质量的线偏振光。

### 4.4 波晶片与椭圆/圆偏振光 (Waveplates & Elliptical Polarization)

**波晶片（Waveplate）**是光轴平行于表面的均匀双折射晶体薄片，厚度为 $d$。单色光（真空波长 $\lambda$）垂直入射后，分解为振动正交的 o 光与 e 光，两者同向行进并积累光程差 $\delta$ 与相位差 $\Delta\varphi$：

$$
\delta = \lvert n_o - n_e \rvert d, \qquad \Delta\varphi = \frac{2\pi}{\lambda}\lvert n_o - n_e \rvert d
$$

| 波晶片类型 | 光程差 $\delta$ | 相位差 $\lvert\Delta\varphi\rvert$ | 最小（零级）厚度公式 | 典型光学效果 |
| :--- | :---: | :---: | :---: | :--- |
| **$\lambda/4$ 波片**（四分之一波片） | $\dfrac{\lambda}{4}$（或 $(2k+1)\dfrac{\lambda}{4}$） | $\dfrac{\pi}{2}$（或 $(k+\frac{1}{2})\pi$） | $d_{1/4} = \dfrac{\lambda/4}{\lvert n_o - n_e \rvert}$ | 线偏振光与光轴成 **45°** 入射时变为**圆偏振光**；一般角度变为椭圆偏振光 |
| **$\lambda/2$ 波片**（二分之一波片） | $\dfrac{\lambda}{2}$（或 $(2k+1)\dfrac{\lambda}{2}$） | $\pi$（或 $(2k+1)\pi$） | $d_{1/2} = \dfrac{\lambda/2}{\lvert n_o - n_e \rvert}$ | 线偏振光与光轴成 $\alpha$ 入射时仍为线偏振光，偏振方向对称翻转，**与原方向夹角为 $2\alpha$** |

* **椭圆/圆偏振光参数**（以 `双折射.pdf` 负晶体 $n_o > n_e$、$A\cos(\omega t + \varphi)$ 符号约定为例）：线偏振光与光轴成 $\alpha$ 角入射，分解振幅为 $A_e = A\cos\alpha, \ A_o = A\sin\alpha$，相位差 $\Delta\varphi = \varphi_o - \varphi_e = \frac{2\pi}{\lambda}(n_o - n_e)d$（*注：该约定时间项为 $+\omega t$，若换回 `lecture20` 的 $kz - \omega t$ 约定则旋向判定相位符号相反*）。
  * 一般 $\Delta\varphi$：**椭圆偏振光**；
  * $\Delta\varphi = \pi/2$ 或 $3\pi/2$ 且 $\alpha = 45^\circ$（$A_e = A_o$）：**圆偏振光**；
  * $\Delta\varphi = k\pi$（$k \in \mathbb{Z}$）：**线偏振光**（偶数 $k$ 保持原方向，奇数 $k$ 相对光轴镜像翻转 $2\alpha$）。

<details markdown="1">
<summary>考点速记：如何用「偏振片 + $\lambda/4$ 波片」完整鉴别五种偏振态？</summary>

1. **先只旋转一只偏振片**观察透射光强变化：
   * 出现**消光**（光强可降至 0）$\implies$ **线偏振光**；
   * 光强**完全不变** $\implies$ **自然光** 或 **圆偏振光**；
   * 光强呈周期性起伏但**最小光强非零**（$I_{\max} > I_{\min} > 0$）$\implies$ **部分偏振光** 或 **椭圆偏振光**。
2. **再在偏振片前加入一片 $\lambda/4$ 波片**进行二级区分：
   * 对「自然光 / 圆偏振光」：旋转偏振片，若仍**不变**为**自然光**；若出现**消光**为**圆偏振光**。
   * 对「部分偏振光 / 椭圆偏振光」：先将 $\lambda/4$ 波片光轴对齐步骤 1 中测得的 **$I_{\max}$ 方向**（即椭圆长轴或部分偏振光主振方向），再旋转偏振片，若出现**消光**则为**椭圆偏振光**（相位差已被补偿为 $0$ 或 $\pi$）；若仍有非零 $I_{\min}$ 则为**部分偏振光**。

</details>

---

!!! note "常用琼斯矩阵算符速查表（本课程约定：沿 $+z$ 传播，相位因子 $e^{i(kz-\omega t)}$）"

    光学元件的作用等价于用一个 $2\times 2$ 复矩阵左乘入射琼斯矢量：$\lvert E_{\text{out}}\rangle = J \lvert E_{\text{in}}\rangle$。

    | 光学元件（轴向约定） | 琼斯矩阵 $J$ | 核心作用 |
    | :--- | :---: | :--- |
    | 水平偏振片（透光轴沿 $x$） | $\begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix}$ | 只保留 $E_x$ 分量，消去 $E_y$ |
    | 竖直偏振片（透光轴沿 $y$） | $\begin{pmatrix} 0 & 0 \\ 0 & 1 \end{pmatrix}$ | 只保留 $E_y$ 分量，消去 $E_x$ |
    | 任意相位延迟波片（快轴沿 $x$，慢轴延迟 $\delta$） | $\begin{pmatrix} 1 & 0 \\ 0 & e^{+i\delta} \end{pmatrix}$ | 略去公共相位 $e^{ikn_f d}$，慢轴 $y$ 多积累 $+\delta$ |
    | **$\lambda/4$ 波片**（快轴沿 $x$，$\delta = \pi/2$） | $\begin{pmatrix} 1 & 0 \\ 0 & i \end{pmatrix}$ | 将 $\pm 45^\circ$ 线偏振与左/右旋圆偏振互转 |
    | **$\lambda/2$ 波片**（快轴沿 $x$，$\delta = \pi$） | $\begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}$ | 将 $y$ 分量反相，相当于偏振方向关于 $x$ 轴镜像 |
    | **$\lambda/2$ 波片**（快轴与 $+x$ 成角 $\theta$） | $\begin{pmatrix} \cos 2\theta & \sin 2\theta \\ \sin 2\theta & -\cos 2\theta \end{pmatrix}$ | 线偏振方向相对快轴镜像翻转，总偏转角为 $2\theta$ |

    *(注：若题目采用 $e^{i(\omega t - kz)}$ 约定，则需将上表波片矩阵中的所有 $i$ 替换为 $-i$，且 $e^{+i\delta}$ 改为 $e^{-i\delta}$。)*

<details markdown="1">
<summary>手算琼斯矩阵演练：① $|D\rangle$ 过快轴水平 $\lambda/4$ 波片；② $|H\rangle$ 过倾角 $\theta$ 的 $\lambda/2$ 波片</summary>

**演练 ①：$+45^\circ$ 线偏振光 $\lvert D\rangle$ 穿过快轴沿 $x$ 轴的 $\lambda/4$ 波片**

1. **矩阵乘法**（$e^{i(kz-\omega t)}$ 约定，快轴 $n_x < n_y$，慢轴 $y$ 积累额外正相位 $+\pi/2$）：

$$
\lvert E_{\text{out}}\rangle = J_{\lambda/4, H}\,\lvert D\rangle = \begin{pmatrix} 1 & 0 \\ 0 & i \end{pmatrix}\cdot\frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ 1 \end{pmatrix} = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ i \end{pmatrix} = \lvert L\rangle
$$

2. **用实部验证旋向（考场保命检验！）**：
   乘回时间因子 $e^{i(kz-\omega t)}$ 并取实部：

$$
E_x = E_0\cos(kz - \omega t), \qquad E_y = E_0\operatorname{Re}\!\left[i\,e^{i(kz-\omega t)}\right] = -E_0\sin(kz - \omega t)
$$

   固定 $z = 0$，随着时间 $t$ 增大：

* $\omega t = 0$：$(E_x, E_y) = (E_0, 0)$（指向 $+x$，3 点钟方向）；
* $\omega t = \pi/2$：$(E_x, E_y) = (0, +E_0)$（指向 $+y$，12 点钟方向）。

   迎着光（朝 $-z$）观察，电场矢量从 3 点钟转到 12 点钟，为**逆时针旋转 = 左旋圆偏振光（L-state）**，与表 20.1 完全一致！

---

**演练 ②：水平线偏振光 $\lvert H\rangle$ 穿过快轴与 $+x$ 轴成 $\theta$ 角的 $\lambda/2$ 波片**

1. **构造旋转后的波片矩阵**：坐标旋转矩阵 $R(\theta) = \begin{pmatrix} \cos\theta & \sin\theta \\ -\sin\theta & \cos\theta \end{pmatrix}$ 把实验室 $(x, y)$ 投影到波片（快轴, 慢轴）基，作用 $J_{\lambda/2}(0)$ 后再用 $R(-\theta) = R(\theta)^T$ 转回实验室基：

$$
J_{\lambda/2}(\theta) = \begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix}\begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}\begin{pmatrix} \cos\theta & \sin\theta \\ -\sin\theta & \cos\theta \end{pmatrix} = \begin{pmatrix} \cos\theta & \sin\theta \\ \sin\theta & -\cos\theta \end{pmatrix}\begin{pmatrix} \cos\theta & \sin\theta \\ -\sin\theta & \cos\theta \end{pmatrix}
$$

   展开乘积并使用倍角公式 $\cos^2\theta - \sin^2\theta = \cos 2\theta$、$2\sin\theta\cos\theta = \sin 2\theta$：

$$
J_{\lambda/2}(\theta) = \begin{pmatrix} \cos 2\theta & \sin 2\theta \\ \sin 2\theta & -\cos 2\theta \end{pmatrix}
$$

2. **作用于水平线偏振光 $\lvert H\rangle = \begin{pmatrix} 1 \\ 0 \end{pmatrix}$**：

$$
\lvert E_{\text{out}}\rangle = \begin{pmatrix} \cos 2\theta & \sin 2\theta \\ \sin 2\theta & -\cos 2\theta \end{pmatrix}\begin{pmatrix} 1 \\ 0 \end{pmatrix} = \begin{pmatrix} \cos 2\theta \\ \sin 2\theta \end{pmatrix} = \cos 2\theta\,\lvert H\rangle + \sin 2\theta\,\lvert V\rangle
$$

**物理结论**：出射光依然是**线偏振光**，但偏振方向从原来的 $0^\circ$ 被旋转到了 **$2\theta$**！特别地，当 $\theta = 45^\circ$ 时，$2\theta = 90^\circ$，半波片把水平偏振 $\lvert H\rangle$ 干净利落地变成竖直偏振 $\lvert V\rangle$（这是激光实验台上调节线偏振方向的常用手法）。

</details>

## 5 偏振光干涉、人为双折射与旋光效应 (Interference & Optical Effects)

### 5.1 偏振光的干涉 ($P_1$ — 波晶片 — $P_2$)

仅让两束相互正交的 o 光与 e 光直接相遇不会产生光强干涉条纹；在波晶片前后各放偏振片 $P_1$（与光轴成角 $\alpha$）和检偏器 $P_2$（与光轴成角 $\beta$），可将两者投影到同一偏振方向上实现**相干干涉**。设透过 $P_1$ 的线偏振光振幅为 $A$（光强 $I_1$），波片自身引入 $\Delta\varphi = \frac{2\pi}{\lambda}\lvert n_o - n_e \rvert d$：

| 检偏器排布 | 透射分振幅 $A_{e2}, A_{o2}$ | 总相位差 | 相长 / 相消条件（$k = 0, 1, 2, \dots$） | 出射光强表达式 |
| :--- | :--- | :--- | :--- | :--- |
| **$P_1 \perp P_2$**（正交，$\alpha + \beta = \pi/2$） | $A_{e2} = A_{o2} = A\cos\alpha\sin\alpha$（方向相反，附加 **$\pi$** 相移） | $\Delta\varphi_\perp = \Delta\varphi + \pi$ | 相长：$\Delta\varphi_\perp = 2k\pi$（即 $\Delta\varphi = (2k-1)\pi$）<br>相消：$\Delta\varphi_\perp = (2k+1)\pi$（即 $\Delta\varphi = 2k\pi$） | $I_\perp = I_1\sin^2(2\alpha)\sin^2\!\left(\dfrac{\Delta\varphi}{2}\right)$ |
| **$P_1 \parallel P_2$**（平行，$\beta = \alpha$） | $A_{e2} = A\cos^2\alpha, \ A_{o2} = A\sin^2\alpha$（同向，无附加相移） | $\Delta\varphi_\parallel = \Delta\varphi$ | 相长：$\Delta\varphi_\parallel = 2k\pi$<br>相消：$\Delta\varphi_\parallel = (2k+1)\pi$ | $I_\parallel = I_1\left[1 - \sin^2(2\alpha)\sin^2\!\left(\dfrac{\Delta\varphi}{2}\right)\right]$ |

*(验证能量守恒：$I_\perp + I_\parallel = I_1$；当 $d = 0$ 时 $\Delta\varphi = 0$，给出 $I_\perp = 0$、$I_\parallel = I_1$。)*

<details markdown="1">
<summary>展开解答：`双折射.pdf` 例题 2（圆偏振光入射检偏器 $P_2$）</summary>

**题目**：在 $P_1$ 与 $P_2$ 正交的偏振光干涉实验中，若波晶片出射并射入 $P_2$ 的光恰好为圆偏振光，求视场处合振幅 $A_2$；若 $P_1$ 与 $P_2$ 不正交，结果又如何？

**解答**：
圆偏振光要求 $\alpha = \pi/4$（即 $A_{o1} = A_{e1} = \frac{\sqrt{2}}{2}A$），且 $\Delta\varphi = k\pi + \pi/2$，故 $\cos(\Delta\varphi + \pi) = \cos(\Delta\varphi) = 0$。

1. **$P_1 \perp P_2$ 时**：$A_{e2} = A_{o2} = A\sin\alpha\cos\alpha = \frac{1}{2}A$，由余弦叠加公式：

$$
A_2 = \sqrt{A_{e2}^2 + A_{o2}^2 + 2A_{e2}A_{o2}\cos(\Delta\varphi + \pi)} = \sqrt{2}A\sin\alpha\cos\alpha = \frac{\sqrt{2}}{2}A
$$

2. **$P_1$ 与 $P_2$ 不正交时**（设 $P_2$ 与波晶片光轴夹角为任意 $\beta$）：

$$
A_{e2} = A_{e1}\cos\beta = \frac{\sqrt{2}}{2}A\cos\beta, \qquad A_{o2} = A_{o1}\sin\beta = \frac{\sqrt{2}}{2}A\sin\beta
$$

   仍因 $\cos(\Delta\varphi + \pi) = 0$，交叉干涉项为零：

$$
A_2 = \sqrt{A_{e2}^2 + A_{o2}^2} = \sqrt{\frac{A^2}{2}(\cos^2\beta + \sin^2\beta)} = \frac{\sqrt{2}}{2}A
$$

   **结论**：圆偏振光通过旋转的检偏器 $P_2$ 时，透射振幅与光强保持恒定（$I_2 = I_1/2$），与 $\beta$ 无关。

</details>

### 5.2 人为双折射 (Artificial Birefringence)

部分原本各向同性的非晶体或液体，在外场作用下可产生双折射：

| 效应名称 | 触发外场 | 折射率差公式 | 典型参数与工程应用 |
| :--- | :--- | :---: | :--- |
| **光弹性效应 (Photoelasticity)** | 机械应力 $p = F/S$（塑料等） | $n_e - n_o = kp$ | 受力方向等价于光轴；置于正交偏振片间形成彩色应力干涉条纹（**光测弹性**） |
| **克尔电光效应 (Kerr Effect, 1875)** | 强电场 $E$（液体或非晶体） | $n_e - n_o = kE^2$ | $k$ 为克尔系数（与液体和波长有关）；响应时间仅约 **$10^{-9}$ s**，用作高速**电光开关**（如脉冲激光调 Q） |

### 5.3 旋光效应 (Optical Activity / Rotatory Power, Arago 1811)

线偏振光穿过某些透明旋光介质（如石英晶体、糖溶液）后，偏振振动面会以传播方向为轴旋转一定角度 $\varphi$：

$$
\varphi = ad
$$

其中 $a$ 为旋光率（部分教材记作 $\alpha$），$d$ 为介质厚度。

* **色散特征**：沿光轴方向，1 mm 厚石英片对红光、黄光、紫光的旋光角分别约为 **15°**、**21.7°**、**51°**。
* **溶液浓度测定**：对糖溶液等旋光溶液，旋转角还与溶液浓度成正比（可用于旋光仪测糖度）。

---

## 6 课后作业重点精解 (Homework 10: P10-1 ～ P10-3)

<details markdown="1">
<summary>P10-1: 海滩部分偏振光与偏振太阳镜 `(a)` 站立 / `(b)` 侧躺</summary>

**题目（原题直译）**：海滩上由于沙子和海面反射，光通常是部分偏振的。某日傍晚，电场矢量的**水平分量振幅是竖直分量振幅的 $2.3$ 倍**（$E_h = 2.3 E_v$）。一位站立的游客戴上能**完全消除水平分量**的偏振太阳镜（即透光轴竖直）。求：

- **(a)** 戴上太阳镜后进入眼睛的光强占原来的几分之几？
- **(b)** 若游客仍戴着这副眼镜**侧躺**下来，进入眼睛的光强占原来的几分之几？

**解题思路**：光强正比于电场振幅的平方（$I \propto E^2$），切忌误用振幅比 $1 : 2.3$ 直接当光强比！

**详细解答**：
设竖直分量振幅为 $E_v$，则水平分量振幅 $E_h = 2.3 E_v$。未戴太阳镜时总光强为：

$$
I_0 \propto E_v^2 + E_h^2 = E_v^2 + (2.3 E_v)^2 = (1 + 5.29)E_v^2 = 6.29\,E_v^2
$$

- **(a) 站立（太阳镜透光轴竖直，仅透过 $E_v$）**：

$$
\frac{I_a}{I_0} = \frac{E_v^2}{E_v^2 + E_h^2} = \frac{1}{1 + 2.3^2} = \frac{1}{6.29} \approx \mathbf{0.159 \;(15.9\%)}
$$

- **(b) 侧躺（太阳镜随之旋转 $90^\circ$，透光轴变水平，仅透过 $E_h$）**：

$$
\frac{I_b}{I_0} = \frac{E_h^2}{E_v^2 + E_h^2} = \frac{5.29}{6.29} \approx \mathbf{0.841 \;(84.1\%)}
$$

> **物理洞察**：歪头看水面反光时偏振太阳镜反而会“失效”放进 84.1% 的强眩光，正是因为透光轴跟着头部转成水平方向了！（两结果之和恰好 $15.9\% + 84.1\% = 100\%$，可快速验算。）

</details>

<details markdown="1">
<summary>P10-2: 三偏振片马吕斯定律曲线读图（$\theta_2 = 90^\circ$ 透射比例）</summary>

**题目（原题直译，据 `homework10_25.pdf` p. 3 原图读取）**：自然光（初始光强 $I_0$）依次穿过三片偏振片 $P_1, P_2, P_3$，它们的透光轴相对 $+y$ 轴逆时针转角为 $\theta_1, \theta_2, \theta_3$。其中 $\theta_1, \theta_3$ 固定，$\theta_2$ 可变。右图给出出射光强 $I$ 随 $\theta_2$（$0^\circ \sim 180^\circ$，每格 $20^\circ$）的变化曲线：曲线在 **$\theta_2 = 60^\circ$** 与 **$\theta_2 = 140^\circ$** 两处降为零，较大峰位于约 $10^\circ$ 处、较小峰位于约 $100^\circ$ 处（峰高比约 $2:1$）。求当 **$\theta_2 = 90^\circ$** 时，透射光强占初始光强 $I_0$ 的百分比。

**解题思路**：连续两次应用马吕斯定律得 $I(\theta_2) = \frac{1}{2}I_0\cos^2(\theta_2 - \theta_1)\cos^2(\theta_3 - \theta_2)$；**两个零点恰好对应 $\theta_2$ 分别垂直于 $P_1$ 与 $P_3$**，立刻反解出 $\theta_1$ 与 $\theta_3$！

**详细解答**：

1. **由零点反解固定角度 $\theta_1, \theta_3$**：
   曲线在 $\theta_2 = 60^\circ$ 和 $\theta_2 = 140^\circ$ 处为零，因此两固定透光轴（取模 $180^\circ$）必与它们各差 $90^\circ$：

$$
60^\circ + 90^\circ = \mathbf{150^\circ}, \qquad 140^\circ - 90^\circ = \mathbf{50^\circ}
$$

   *(注意：对称性使 $(\theta_1, \theta_3) = (50^\circ, 150^\circ)$ 与 $(150^\circ, 50^\circ)$ 给出完全相同的透射光强函数！)*

2. **用双峰比值校验读图无误**：
   - 较小峰 $\theta_2 = 100^\circ$（平分 $50^\circ$ 与 $150^\circ$）：$\frac{1}{2}\cos^2(50^\circ)\cos^2(50^\circ) = 0.5\cos^4(50^\circ) \approx 8.54\%$；
   - 较大峰 $\theta_2 = 10^\circ$（平分 $50^\circ$ 与 $-30^\circ$）：$\frac{1}{2}\cos^2(-40^\circ)\cos^2(140^\circ) = 0.5\cos^4(40^\circ) \approx 17.22\%$；
   - 两峰高度比 $17.22 / 8.54 \approx \mathbf{2.02}$，与原图比例（约 $2.7 : 1.35$）完全一致！

3. **代入 $\theta_2 = 90^\circ$ 计算透射百分比**：

$$
\frac{I(90^\circ)}{I_0} = \frac{1}{2}\cos^2(90^\circ - 50^\circ)\cos^2(150^\circ - 90^\circ) = \frac{1}{2}\cos^2(40^\circ)\cos^2(60^\circ)
$$

$$
= 0.5 \times (0.76604)^2 \times (0.5000)^2 = 0.5 \times 0.58682 \times 0.2500 \approx \mathbf{0.0734 = 7.34\%}
$$

</details>

<details markdown="1">
<summary>P10-3: 部分偏振光经旋转偏振片光强变化 5 倍，求偏振光占比</summary>

**题目（原题直译）**：一束部分偏振光可视为**线偏振光（光强 $I_p$）与非偏振光（光强 $I_u$）的混合**。将其垂直射入偏振片并绕光束旋转 $360^\circ$，若透射光强在旋转过程中**变化了 $5.0$ 倍**（即 $I_{\max} / I_{\min} = 5.0$），求原光束中**偏振光分量**占总光强的比例。

**解题思路**：自然光过偏振片恒透一半（$\frac{1}{2}I_u$），线偏振光按 $\cos^2\theta$ 变化（最大 $I_p$、最小 $0$）。

**详细解答**：

1. 写极值表达式：

$$
I_{\max} = \frac{1}{2}I_u + I_p, \qquad I_{\min} = \frac{1}{2}I_u
$$

2. 代入比值条件 $I_{\max} / I_{\min} = 5.0$：

$$
\frac{\frac{1}{2}I_u + I_p}{\frac{1}{2}I_u} = 1 + \frac{2I_p}{I_u} = 5.0 \implies \frac{2I_p}{I_u} = 4.0 \implies I_p = 2I_u
$$

3. 计算偏振光分量占总光强 $I_{\text{total}} = I_p + I_u$ 的比例（即**偏振度 $P$**）：

$$
\frac{I_p}{I_p + I_u} = \frac{2I_u}{2I_u + I_u} = \mathbf{\frac{2}{3} \approx 66.7\%}
$$

*(快捷记忆公式：偏振度 $P = \dfrac{I_{\max} - I_{\min}}{I_{\max} + I_{\min}} = \dfrac{5 - 1}{5 + 1} = \dfrac{4}{6} = \dfrac{2}{3}$！)*

</details>
