# Chapter 16: Geometrical Optics（几何光学）

!!! abstract
    General Physics II | 第十六章课堂与讲义整合笔记
    
    参考：
    
    - 课堂课件 `lecture16(1).pdf`: *Geometrical Optics*（Lih-King Lim）
    - 配套讲义 `chap16.pdf` & Halliday, Resnick & Krane, Chapter 40: *Mirrors and Lenses*
    - 对应作业：`homework08_25.pdf`（P8-4 ～ P8-5）

## 1 平面镜与理想抛物面反射镜 (Plane Mirrors & Parabolic Reflector)

### 1.1 平面镜成像与实/虚像判别

当点光源 $O$ 置于平面镜前垂直距离 $p$ 处时，发出的光线经平面镜遵循反射定律（$\theta_r = \theta_i$）反射。将反射光线向镜后反向延长，交于镜后垂直距离 $\lvert i \rvert = p$ 的像点 $I$。

* **成像公式与符号**：按约定物距 $p > 0$，虚像像距为负，故平面镜满足：
  $$
  i = -p, \qquad m = -\frac{i}{p} = +1
  $$
* **扩展物体**：可视为表面无数点光源的集合，每个点各自在镜后等距处成虚像，合成为正立、等大的虚像。
* **实像 vs. 虚像经验判据（讲义补充）**：想象在像的交点位置放置一块纸板，看光线是否真实汇聚到该处——**实像（Real image）**会在纸板上留下亮斑，而**虚像（Virtual image）**不会。

### 1.2 费马原理再探：理想望远镜抛物面镜（讲义 §2 补充）

为了把来自遥远恒星的平行光线全部无像差地反射汇聚到同一个焦点 $O$，反射镜面应采用什么形状？答案不是圆弧，而是**抛物面（Paraboloid）**。

<details markdown="1">
<summary>展开推导：利用费马原理证明理想聚焦反射面为抛物面 $y = \dfrac{x^2}{4f}$</summary>

1. 设远方平行光线沿垂直方向入射到镜面 $M, M', M'', \dots$，反射后全部汇聚于焦点 $O$（镜面顶点到焦点 $O$ 的最短距离记为焦距 $f$）。
2. 根据费马原理，在均匀介质中各条光线从初始波阵面直线 $L$ 出发、经镜面反射到达焦点 $O$ 的用时应当相同，即总光程相等：
   $$
   \overline{LM} + \overline{MO} = \overline{L'M'} + \overline{M'O} = \overline{L''M''} + \overline{M''O}
   $$
3. 在镜面后方取一条平行于 $L$、距焦点 $O$ 为 $2f$ 的基准直线 $\bar{L}$（准线），将每条反射段 $\overline{MO}$ 向镜后“展开”为平行直线段 $M\bar{L}$。总光程相等即等价于镜面上每一点到焦点 $O$ 的距离等于它到准线 $\bar{L}$ 的垂直距离：
   $$
   \overline{MO} = \overline{M\bar{L}}, \qquad \overline{M'O} = \overline{M'\bar{L'}}, \qquad \overline{M''O} = \overline{M''\bar{L''}}
   $$
4. 以镜面顶点为原点、对称轴为 $y$ 轴（焦点在 $(0, f)$，准线为 $y = -f$），轨迹方程为：
   $$
   \sqrt{x^2 + (y - f)^2} = y + f \implies x^2 = 4fy \implies y = \frac{1}{4f}x^2
   $$
   此即以焦距 $f$ 为参数的**抛物线**（三维空间旋转成抛物面）。

</details>

---

## 2 球面镜成像 (Spherical Mirrors)

### 2.1 凹面镜与凸面镜对比

将平面镜分别向内凹折或向外凸折，可得到**凹面镜（Concave mirror）**与**凸面镜（Convex mirror）**。两者相对平面镜的性质变化如下：

| 特性维度 | 平面镜 (Plane) | 凹面镜 (Concave) | 凸面镜 (Convex) |
| :--- | :---: | :---: | :---: |
| **曲率中心 $C$ 位置** | 无穷远 | 镜前（与物体同侧） | 镜后（与物体异侧） |
| **视野 (Field of view)** | 基准 | **变小** | **变大** |
| **焦点 $F$ 性质** | 无 | **实焦点 (Real focus)** | **虚焦点 (Virtual focus)** |
| **曲率半径 $r$ 与焦距 $f$** | $r = \infty, \ f = \infty$ | $r > 0, \ f > 0$ | $r < 0, \ f < 0$ |
| **近处虚像的变化** | $\lvert i \rvert = p$, 等大 | 像移远（$\lvert i \rvert$ 变大），**放大** | 像移近（$\lvert i \rvert$ 变小），**缩小** |
| **典型日常应用** | 梳妆镜 | 化妆镜、剃须镜 | 超市/路口广角监控镜 |

### 2.2 旁轴近似 $f = r/2$ 与球面像差

![凹球面镜旁轴反射聚焦](assets/16/spherical_mirror_focus.svg)

*图 16.1　凹球面镜旁轴光线反射与焦距 f = r/2*


实际制造球面镜比抛物面镜容易得多，且球面法线总过球心 $C$ 便于分析。在**旁轴近似**（光线靠近主光轴、夹角很小）下，用半径为 $r$ 的球面去逼近焦点距离为 $f$ 的抛物面底部，得：

$$
f = \frac{r}{2}
$$

* **球面像差（Spherical Aberration，讲义补充）**：球面毕竟不是严格的抛物面，远离光轴的边缘光线会偏离理想焦点，造成成像模糊，即球面像差。

<details markdown="1">
<summary>展开证明：用抛物面与球面的顶点曲率匹配证明 $f = r/2$（对应课件 p. 13 习题）</summary>

按 `lecture16(1).pdf` 第 13 页坐标系（顶点在原点 $O$，对称轴为 $x$ 轴向右打开，焦点 $F = (f, 0)$，球心 $C = (r, 0)$）：

1. **抛物面方程**：
   $$
   x = \frac{1}{4f}y^2
   $$
2. **球面（圆弧）方程**：
   $$
   (x - r)^2 + y^2 = r^2 \implies x = r - \sqrt{r^2 - y^2}
   $$
3. **小孔径 / 近轴展开（$y \ll r$）**：利用二项式展开 $\sqrt{1 - u} \approx 1 - \frac{1}{2}u$：
   $$
   x = r\left[1 - \left(1 - \frac{y^2}{2r^2} + \cdots\right)\right] \approx \frac{1}{2r}y^2
   $$
4. **令顶点附近两曲线重合**：比较 $y^2$ 项系数：
   $$
   \frac{1}{2r} = \frac{1}{4f} \implies f = \frac{r}{2}
   $$
   （亦可直接由平面曲线曲率半径公式 $r = \left.\frac{(1 + x'^2)^{3/2}}{\lvert x'' \rvert}\right|_{y=0} = \frac{1}{1/(2f)} = 2f$ 得到。）

</details>

### 2.3 球面镜成像公式、放大率与四条作图光线

在光线与主光轴夹角均很小（旁轴近似）的条件下，物距 $p$、像距 $i$ 与焦距 $f$ 满足统一公式（适用于凹面镜 $f > 0$、凸面镜 $f < 0$ 及平面镜 $f = \infty$）：

$$
\frac{1}{p} + \frac{1}{i} = \frac{1}{f}
$$

**横向放大率（Lateral Magnification）**：定义像高 $h'$ 与物高 $h$ 之比（正立为正，倒立为负）：

$$
m \equiv \frac{h'}{h} = -\frac{i}{p}
$$

* **成像规律速览（实物 $p > 0$）**：
  * **凸面镜（$f < 0$）与平面镜（$f = \infty$）**：由 $\frac{1}{i} = \frac{1}{f} - \frac{1}{p} < 0$，**始终只成正立虚像**（$i < 0$；凸面镜还恒有 $0 < m < 1$ 缩小）。
  * **凹面镜（$f > 0$）**：$p = f$ 为虚实转折点（$i \to \pm\infty$，出射平行光）；
    * $p < f$（焦点以内）：$i < 0$，成**正立放大虚像**（位于镜后）；
    * $p > f$（焦点以外）：$i > 0$，成**倒立实像**（位于镜前；$f < p < 2f$ 放大，$p = 2f$ 等大，$p > 2f$ 缩小）。

**四条特征作图光线（任取两条交点即可定位像点）**：
1. 平行于主光轴的入射光线，反射后通过焦点 $F$（凸面镜为反向延长线过 $F$）；
2. 经过焦点 $F$（或延长线指向 $F$）的入射光线，反射后平行于主光轴；
3. 经过球心 $C$（或延长线指向 $C$）的入射光线，沿原路垂直反射返回；
4. 射到镜面顶点 $c$ 的入射光线，关于主光轴对称反射。

<details markdown="1">
<summary>展开证明：球面镜成像公式 $\dfrac{1}{p} + \dfrac{1}{i} = \dfrac{1}{f}$ 与放大率 $m = -\dfrac{i}{p}$（对应课件 p. 15–17）</summary>

参照 `lecture16(1).pdf` 第 16 页图 (b)（凹面镜，物体 $ab$ 位于 $C$ 之外，实像 $de$ 倒立位于 $F$ 与 $C$ 之间）：

1. **证明放大率公式**：光线 4 从物顶 $b$ 射向镜面顶点 $c$ 并关于主光轴对称反射到达像顶 $e$。因此直角三角形 $\triangle abc \sim \triangle dec$，有：
   $$
   \frac{\lvert de \rvert}{\lvert ab \rvert} = \frac{\overline{dc}}{\overline{ac}} = \frac{i}{p}
   $$
   因像倒立，约定 $h' = -\lvert de \rvert$、$h = \lvert ab \rvert$，故 $m = \dfrac{h'}{h} = -\dfrac{i}{p}$。
2. **证明成像公式**：光线 3 从 $b$ 过球心 $C$ 原路返回，形成另一对相似三角形 $\triangle abC \sim \triangle deC$，因此：
   $$
   \frac{\lvert de \rvert}{\lvert ab \rvert} = \frac{\overline{dC}}{\overline{aC}} = \frac{r - i}{p - r}
   $$
3. **联立两式**：
   $$
   \frac{i}{p} = \frac{r - i}{p - r} \implies i(p - r) = p(r - i) \implies 2ip = r(p + i)
   $$
   两边同除以 $ipr$ 并代入 $f = r/2$：
   $$
   \frac{2}{r} = \frac{1}{p} + \frac{1}{i} \implies \frac{1}{p} + \frac{1}{i} = \frac{1}{f}
   $$
   （严格来说，若考虑顶点与球面边缘的矢高差 $\delta = \frac{h^2}{2r}$，该关系在旁轴小角近似下成立。）

</details>

---

## 3 球面折射与薄透镜 (Spherical Refraction & Thin Lenses)

### 3.1 球面折射成像

当点光源 $O$ 位于折射率为 $n_1$ 的介质中，光线经曲率半径为 $r$ 的球面折射进入折射率为 $n_2$ 的介质时（旁轴小角近似 $\sin\theta \approx \theta$），满足**球面折射公式**（严格推导见 §5 **P8-4**）：

![凸球面折射成像公式光路](assets/16/spherical_refraction.svg)

*图 16.2　凸球面折射成像光路与旁轴角度关系（n1/p + n2/i = (n2 − n1)/r）*


$$
\frac{n_1}{p} + \frac{n_2}{i} = \frac{n_2 - n_1}{r}
$$

* **实/虚像位置（与球面镜恰好相反！）**：折射后光线穿过界面到另一侧，因此**实像（$i > 0$）形成在折射面异侧（$n_2$ 侧），虚像（$i < 0$）形成在物所在同侧（$n_1$ 侧）**。
* **曲率半径 $r$ 符号规则**：当**物体面对凸起的折射面**（即球心 $C$ 在折射面后方/$n_2$ 侧）时 **$r > 0$**；当**物体面对凹入的折射面**（球心 $C$ 在物所在同侧/$n_1$ 侧）时 **$r < 0$**。
* **平面折射特例（$r \to \infty$）**：$\frac{n_1}{p} + \frac{n_2}{i} = 0 \implies i = -\frac{n_2}{n_1}p$（即日常观察水底物体“变浅”的视深公式）。
* **光路可逆性（讲义补充）**：将空气→玻璃的凸面/凹面折射情形直接反向追踪光线，即可自动得到玻璃→空气对应的全部折射情形。

### 3.2 薄透镜与磨镜者公式

**透镜（Lens）**是由两个共轴折射面组成的透明光学元件，只有当透镜折射率 $n$ 与周围介质折射率 $n_{\text{medium}}$ 不同时才能使光线偏折成像。**薄透镜（Thin lens）**指透镜最大厚度远小于物距 $p$、像距 $i$ 以及两表面曲率半径 $\lvert r_1 \rvert, \lvert r_2 \rvert$。

**1. 磨镜者公式（Lens Maker's Equation，推导见 §5 P8-5）**：
* 置于**空气中**（$n_{\text{medium}} \approx 1$）：
  $$
  \frac{1}{f} = (n - 1)\left(\frac{1}{r_1} - \frac{1}{r_2}\right)
  $$
* 置于**一般介质中**（折射率 $n_{\text{medium}}$，如玉米油、水）：将 $n$ 替换为相对折射率 $n / n_{\text{medium}}$：
  $$
  \frac{1}{f} = \left(\frac{n}{n_{\text{medium}}} - 1\right)\left(\frac{1}{r_1} - \frac{1}{r_2}\right)
  $$
  其中 $r_1$ 为**靠近物体一侧**表面的曲率半径，$r_2$ 为另一侧表面的曲率半径；正负号沿用球面折射规则（面对入射光凸起为正，凹陷为负）。

**2. 薄透镜成像公式与放大率（形式与球面镜完全相同）**：

$$
\frac{1}{p} + \frac{1}{i} = \frac{1}{f}, \qquad m = -\frac{i}{p}
$$

* **会聚透镜（Converging lens，$f > 0$）**：当 $p > f$ 时成倒立实像（异侧，$i > 0$）；当 $p < f$ 时成正立放大虚像（同侧，$i < 0$）。
* **发散透镜（Diverging lens，$f < 0$）**：对实物（$p > 0$）恒有 $i < 0$，**只能成正立、缩小的虚像**（同侧）。
* *(注：若周围介质折射率高于透镜材料 $n_{\text{medium}} > n$，因子 $(n/n_{\text{medium}} - 1) < 0$，原本双凸的会聚透镜会反转为发散透镜！)*

**3. 薄透镜三条特征作图光线**（对会聚透镜直接适用；发散透镜将焦点换作反向/正向延长线过虚焦点）：
1. 平行于主光轴的光线，折射后通过像方焦点 $F_2$（发散透镜为反向延长线过物侧虚焦点 $F_2$）；
2. 经过物方焦点 $F_1$（发散透镜为延长线指向异侧虚焦点 $F_1$）的光线，折射后平行于主光轴；
3. 指向透镜中心（光心）的光线，因两表面在该处近乎平行，折射方向**基本不变**（直线穿过）。

### 3.3 几何光学符号约定全景速查表（考试防错核心！）

| 光学元件 | 成像公式 | 实物物距 $p$ | 像距 $i > 0$（实像位置） | 像距 $i < 0$（虚像位置） | 曲率半径 $r$ 正负号 | 焦距 $f$ 正负号 |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- |
| **平面镜** | $i = -p$ | $p > 0$ | 无实物实像 | 镜后（异侧） | $r = \infty$ | $f = \infty$ |
| **球面镜** | $\dfrac{1}{p} + \dfrac{1}{i} = \dfrac{1}{f}$ | $p > 0$ | **镜前（同侧）** | **镜后（异侧）** | 凹面 $r > 0$；凸面 $r < 0$ | $f = r/2$<br>凹 $f>0$；凸 $f<0$ |
| **球面折射** | $\dfrac{n_1}{p} + \dfrac{n_2}{i} = \dfrac{n_2 - n_1}{r}$ | $p > 0$ | **折射面后（异侧）** | **折射面前（同侧）** | **面向物体凸起** $r > 0$；<br>面向物体凹陷 $r < 0$ | — |
| **薄透镜** | $\dfrac{1}{p} + \dfrac{1}{i} = \dfrac{1}{f}$ | 实物 $p > 0$<br>虚物 $p < 0$ | **透镜后（异侧）** | **透镜前（同侧）** | 同球面折射规则：<br>双凸：$r_1>0, r_2<0$<br>双凹：$r_1<0, r_2>0$ | 会聚 $f > 0$<br>发散 $f < 0$ |

*(横向放大率统一为 $m = h'/h = -i/p$：实物成**实像**时 $i>0 \implies m<0$ 倒立；成**虚像**时 $i<0 \implies m>0$ 正立。)*

---

## 4 人眼成像、透镜组合与光学仪器 (Human Eyes & Optical Instruments)

### 4.1 人眼成像与常见视力缺陷（讲义 §8 补充）

* **正常眼睛**：角膜（cornea）主要负责会聚光线，虹膜（iris）控制进光孔径（涉及后续衍射极限），调节肌肉改变晶状体/角膜等效焦距，将像精确成在固定距离（约眼球直径）处的**视网膜（retina）**上。看无穷远平行光时肌肉处于放松状态。正常人眼明视**近点（near point）**约 **$25\text{ cm}$**。
* **三种常见视力缺陷**：
  * **近视眼（Nearsighted eye）**：远处物体的像成在视网膜**前方**（焦距过短）；能清晰成像的最大物距称为**远点（far point）**，需配戴发散（凹）透镜矫正。
  * **远视眼（Farsighted eye）**：近处物体的像成在视网膜**后方**（焦距过长）；能清晰成像的最小物距称为**近点（near point）**（大于正常 25 cm），需配戴会聚（凸）透镜矫正。
  * **散光（Astigmatism）**：最简单情形下角膜折射面呈椭球形而非正球形，竖直与水平方向曲率半径不同，导致竖直面与水平面焦距不等，点光源无法在视网膜上聚焦为单一点而模糊。

### 4.2 薄透镜组合规则与虚物处理

对双透镜（或透镜+反射镜、多透镜）系统，**按光线传播顺序逐个应用单透镜公式**：
1. 先用透镜 1 求出第一级像 $I_1$ 的位置 $i_1$ 及放大率 $m_1 = -i_1/p_1$；
2. 将 $I_1$ 当作透镜 2 的物体：
   * 若 $I_1$ 位于透镜 2 **左侧（入射侧）**，为正常实物，物距 $p_2 = d - i_1 > 0$（$d$ 为两透镜间距）；
   * **唯一例外——虚物**：若 $I_1$ 落在透镜 2 **右侧（出射侧）**，仍将其作为透镜 2 的物体，但**物距取负值 $p_2 = -(i_1 - d) = d - i_1 < 0$**；
3. **系统总横向放大率**等于各元件横向放大率之积：
   $$
   M = m_1 m_2 \cdots m_k
   $$

### 4.3 复式显微镜 (Compound Microscope)

复式显微镜由两片会聚透镜组成：**物镜（Objective，焦距 $f_{\text{ob}}$）**与**目镜（Eyepiece，焦距 $f_{\text{ey}}$）**，实现“**先成放大倒立实像，再对实像成放大虚像**”：

* **物镜**：物体放在略大于焦距处（$p_1 \gtrsim f_{\text{ob}}$），在镜筒内形成远大于物距的倒立放大实像 $I$（像距 $i_1 \approx f_{\text{ob}} + s$，其中 $s$ 为两透镜内焦点 $F_2$ 与 $F_1'$ 的间距，即镜筒光学长度）。
* **目镜**：实像 $I$ 位于目镜焦距以内（$p_2 \le f_{\text{ey}}$，理想情况置于 $F_1'$ 上以向无穷远发出平行光线，减轻眼疲劳），充当放大镜提供约 $25\text{ cm} / f_{\text{ey}}$ 的角放大率。
* **两镜间距与总放大率**：两镜间距为 $f_{\text{ob}} + s + f_{\text{ey}}$，总放大率为：
  $$
  M = m_1 m_2 \approx -\frac{f_{\text{ob}} + s}{f_{\text{ob}}} \cdot \frac{25\text{ cm}}{f_{\text{ey}}} \xrightarrow{s \gg f_{\text{ob}}} -\frac{s}{f_{\text{ob}}} \cdot \frac{25\text{ cm}}{f_{\text{ey}}}
  $$
  负号表示最终虚像 $I'$ 相对原物体 $O$ 是倒立的。

### 4.4 复杂透镜组与厚透镜（光线追迹）

现代手机多片式镜头（如 4P、5P、7P）通过多枚透镜组合来同时校正**色差（chromatic aberration）**与**球面像差（spherical aberration）**。其精确设计依赖计算机追迹大量虚拟光线，在每一个折射界面上逐次应用第 15 章的矢量斯涅尔定律：

$$
n_i(\hat{k}_i \times \hat{u}_n) = n_t(\hat{k}_t \times \hat{u}_n)
$$

---

## 5 课后作业重点精解 (Homework 08: P8-4 & P8-5)

<details markdown="1">
<summary>P8-4: 球面折射成像公式 $\dfrac{n_1}{p} + \dfrac{n_2}{i} = \dfrac{n_2 - n_1}{r}$ 推导</summary>

**题目**：点光源 $O$ 位于折射率为 $n_1$ 的介质中，距球面顶点 $c$ 距离为 $p$；光线经曲率半径为 $r$、球心为 $C$（位于 $n_2 > n_1$ 介质中）的球面折射后，在 $n_2$ 介质中形成实像 $I$，像距为 $i$。证明在光线与主光轴夹角均很小的旁轴近似下，有：

$$
\frac{n_1}{p} + \frac{n_2}{i} = \frac{n_2 - n_1}{r}
$$

---

**证明**：
1. **外角定理建立角度关系**：设从 $O$ 发出的光线与主光轴夹角为 $\alpha$，在点 $a$ 处入射球面（入射角 $\theta_1$，折射角 $\theta_2$），法线 $aC$ 与主光轴夹角为 $\beta$，折射光线 $aI$ 与主光轴夹角为 $\gamma$。

![凸球面折射成像公式光路](assets/16/spherical_refraction.svg)

*图 16.2（复引）　球面折射外角定理与旁轴角度 α, β, γ, θ1, θ2 定义*

   * 在 $\triangle OaC$ 中，外角等于两不相邻内角之和：
     $$
     \theta_1 = \alpha + \beta
     $$
   * 在 $\triangle aCI$ 中，外角 $\beta = \theta_2 + \gamma$，故：
     $$
     \theta_2 = \beta - \gamma
     $$
2. **斯涅尔定律与小角近似**：
   由斯涅尔定律 $n_1 \sin\theta_1 = n_2 \sin\theta_2$，在旁轴小角近似（$\sin\theta \approx \theta$）下化为：
   $$
   n_1 \theta_1 \approx n_2 \theta_2 \implies n_1(\alpha + \beta) \approx n_2(\beta - \gamma)
   $$
   整理得：
   $$
   n_1 \alpha + n_2 \gamma \approx (n_2 - n_1)\beta
   $$
3. **几何长度替换**：从入射点 $a$ 向主光轴作垂线，设垂足距顶点 $c$ 的水平小偏移为 $\delta$、垂线高为 $h$。因角均很小，$\delta \approx h^2/(2r)$ 为高阶小量可忽略（$\tan\theta \approx \theta$）：
   $$
   \alpha \approx \tan\alpha = \frac{h}{p + \delta} \approx \frac{h}{p}, \qquad \beta \approx \tan\beta = \frac{h}{r - \delta} \approx \frac{h}{r}, \qquad \gamma \approx \tan\gamma = \frac{h}{i - \delta} \approx \frac{h}{i}
   $$
4. **代入消去 $h$**：
   $$
   n_1\frac{h}{p} + n_2\frac{h}{i} = (n_2 - n_1)\frac{h}{r} \implies \frac{n_1}{p} + \frac{n_2}{i} = \frac{n_2 - n_1}{r}
   $$
   （按§3.3 的符号规则，该公式可推广到任意凹凸组合以及虚像 $i < 0$ 的情况。）

</details>

<details markdown="1">
<summary>P8-5: 一般介质中薄透镜的磨镜者公式推导</summary>

**题目**：折射率为 $n$ 的薄透镜置于折射率为 $n_{\text{medium}}$ 的均匀介质中，靠近物体一侧表面的曲率半径为 $r_1$，另一侧表面的曲率半径为 $r_2$。证明其焦距 $f$ 满足：

$$
\frac{1}{f} = \left(\frac{n}{n_{\text{medium}}} - 1\right)\left(\frac{1}{r_1} - \frac{1}{r_2}\right)
$$

---

**证明**：
将光线穿过薄透镜的过程拆解为两次连续的球面折射，设透镜厚度为 $t$（最终取薄透镜极限 $t \to 0$）：

1. **第一次折射（表面 1：由 $n_{\text{medium}}$ 进入 $n$，曲率半径 $r_1$）**：
   设实物距表面 1 为 $p$，经表面 1 折射后形成中间像 $I_1$，像距记为 $i_1$。由 P8-4 的球面折射公式：
   $$
   \frac{n_{\text{medium}}}{p} + \frac{n}{i_1} = \frac{n - n_{\text{medium}}}{r_1} \tag{1}
   $$
2. **第二次折射（表面 2：由 $n$ 回到 $n_{\text{medium}}$，曲率半径 $r_2$）**：
   中间像 $I_1$ 作为表面 2 的物体，其相对表面 2 的物距 $p_2$ 统一满足：
   $$
   p_2 = t - i_1
   $$
   * 验证：若 $i_1 > 0$ 且 $I_1$ 位于表面 2 后方（$i_1 > t$），则 $I_1$ 是表面 2 的**虚物**，物距 $p_2 = -(i_1 - t) = t - i_1 < 0$；若 $i_1 < 0$（虚像在表面 1 前方），则是表面 2 的**实物**，物距 $p_2 = t + \lvert i_1 \rvert = t - i_1 > 0$。
   * 取薄透镜近似 $t \to 0$，得 **$p_2 = -i_1$**。
   * 对表面 2 再次应用球面折射公式（注意此时光线由 $n$ 射向 $n_{\text{medium}}$，且 $r_2$ 仍沿用“面对入射光凸起为正、凹陷为负”的统一规则）：
     $$
     \frac{n}{p_2} + \frac{n_{\text{medium}}}{i} = \frac{n_{\text{medium}} - n}{r_2} \implies -\frac{n}{i_1} + \frac{n_{\text{medium}}}{i} = -\frac{n - n_{\text{medium}}}{r_2} \tag{2}
     $$
3. **两式相加消去中间像距 $i_1$**：
   (1) + (2) 得：
   $$
   \frac{n_{\text{medium}}}{p} + \frac{n_{\text{medium}}}{i} = (n - n_{\text{medium}})\left(\frac{1}{r_1} - \frac{1}{r_2}\right)
   $$
   两边同除以 $n_{\text{medium}}$：
   $$
   \frac{1}{p} + \frac{1}{i} = \left(\frac{n}{n_{\text{medium}}} - 1\right)\left(\frac{1}{r_1} - \frac{1}{r_2}\right)
   $$
4. **取平行光入射定义焦距**：令物距 $p \to \infty$，此时像距即为焦距 $i = f$，立即得到磨镜者公式（同时验证了薄透镜成像公式 $\frac{1}{p} + \frac{1}{i} = \frac{1}{f}$）：
   $$
   \frac{1}{f} = \left(\frac{n}{n_{\text{medium}}} - 1\right)\left(\frac{1}{r_1} - \frac{1}{r_2}\right)
   $$

   *(验算特例：双凸透镜在空气中 $r_1 > 0, \ r_2 < 0, \ n > 1$，则 $\frac{1}{r_1} - \frac{1}{r_2} > 0 \implies f > 0$，确为会聚透镜。)*

</details>

### 5.1 补充：三棱镜最小偏向角（HW8 P8-3）与薄透镜作图速查

<details markdown="1">
<summary>P8-3: 三棱镜对称光路与最小偏向角公式证明</summary>

**题目**：光线以入射角 $\theta$ 射入空气中顶角为 $\phi$、折射率为 $n$ 的玻璃三棱镜，并恰好以**相同角度 $\theta$** 从另一侧出射。证明：

$$
n = \frac{\sin\frac{1}{2}(\psi + \phi)}{\sin\frac{1}{2}\phi}
$$

其中 $\psi$ 为总偏向角（最小偏向角）。

![三棱镜对称光路与最小偏向角](assets/16/prism_min_deviation.svg)

*图 16.4（习题 P8-3）　三棱镜对称入射与最小偏向角几何关系*


**证明**：
1. 设两折射面内的折射角分别为 $\theta_1', \theta_2'$。由对称出射与斯涅耳定律 $\sin\theta = n\sin\theta_1' = n\sin\theta_2'$，得 $\theta_1' = \theta_2' \equiv \theta'$。
2. 由棱镜内部三角形（两法线夹角为 $\pi - \phi$）：$\theta_1' + \theta_2' = \phi \implies \theta' = \dfrac{\phi}{2}$。
3. 总偏向角为两界面偏折角之和：$\psi = (\theta - \theta_1') + (\theta - \theta_2') = 2\theta - \phi \implies \theta = \dfrac{\psi + \phi}{2}$。
4. 代回斯涅耳定律 $n = \dfrac{\sin\theta}{\sin\theta'}$ 即得证：
   $$
   n = \frac{\sin\frac{1}{2}(\psi + \phi)}{\sin\frac{1}{2}\phi}
   $$

</details>

!!! tip "薄透镜作图三条主光线速查（24–25 / 25–26 期末高频！）"
    画图时务必标清**虚线（反向延长线）**与**焦点 $F$、$F'$**，切忌把凹透镜画成会聚：

    ![薄透镜三条主光线成像作图对比](assets/16/thin_lens_ray_tracing.svg)

    *图 16.3　凸透镜（实像）与凹透镜（虚像）三条主光线作图对比*


    - **凸透镜（会聚，$f > 0$）**：
      1. 平行主轴入射 $\to$ 折射后**穿过像方实焦点 $F'$**；
      2. 过物方焦点 $F$ 入射 $\to$ 折射后**平行主轴**出射；
      3. 过光心 $O$ $\to$ **方向不变**直线穿过。
    - **凹透镜（发散，$f < 0$）**：
      1. 平行主轴入射 $\to$ 折射光线的**反向延长线过物方虚焦点 $F$**；
      2. 延长线指向像方虚焦点 $F'$ 的入射光 $\to$ 折射后**平行主轴**出射；
      3. 过光心 $O$ $\to$ **方向不变**直线穿过。
    - *注意：凹透镜对实物（$p > 0$）**只能成正立缩小虚像**（$i < 0, \; 0 < m < 1$），但对虚物（$p < 0$）可以成实像！*
