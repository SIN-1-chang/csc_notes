# Final Review: 普通物理学Ⅱ（H）期末总复习与高频考点速查

!!! abstract
    **适用班级**：路欣 / 渡边玄太郎（lx / Watanabe）班 & 曹超 / Lim Lih King（cc / llk）班（近两年**期末同卷**）

    **综合来源**：
    - 官方复习提纲 `review.pdf`（Electromagnetism, EM Waves, Optics, Old Quantum Theory, QM, EM in Matter）
    - 课堂课件 `lecture01`–`lecture27`（含 Appendix）及作业 `homework08_25`–`homework11_25`
    - CC98 2023–2026 秋冬历年经验与回忆帖汇总（`topic/6412878`, `6398190`, `6395471`, `6400053`, `6085951`, `6096055`, `5799577`, `6395025`）

---

## 1 考试结构、分值与考场规则

| 项目 | 历年实测（24–25 / 25–26 `cc/llk` & `lx` 同卷） |
| :--- | :--- |
| **总题型** | **8 道选择 × 3' = 24'** + **4 道大题（16' + 20' + 20' + 20' = 76'）** |
| **分值分布** | 选择题参考（25–26）：3 电磁 + 2 光学 + 3 量子；大题典型：1 电磁 + 2 光学 + 1 量子 |
| **期中前占比** | 电磁学期中前内容在期末总分 **≤ 30'**，**复习绝对重心在光学与量子物理** |
| **考场规则** | 试卷会**提供部分公式**；允许携带**纸质字典**；难度显著温和于期中 |
| **最高回报策略** | **重做全部作业 + 课堂小测（Quiz）**（原题/改写命中率极高！）+ **通读英文 PPT 与 Appendix** + **补齐最后两讲（第 26、27 章）** |

---

## 2 近三年期末高频考点地图（23–24 / 24–25 / 25–26）

| 学年 | 选择题高频 / 陷阱 | 大题核心主题 | 复习对应章节 |
| :--- | :--- | :--- | :--- |
| **25–26** | 光栅主极大条件含 $N$ 干扰项；圆偏振 Jones 矢量 $1-i$ / $1+i$ 左右旋辨析；凹凸透镜作图 | ① 电磁 ② 几何光学（含作图）③ 波动光学 ④ **一维 Dirac $\delta$ 势**（与考前两天小测高度一致，含 $\lvert B/A\rvert^2 + \lvert C/A\rvert^2 = 1$） | [16](16_geometrical_optics.md) · [19](19_grating_spectra.md) · [20](20_polarization_birefringence.md) · [23 §4.5](23_schrodinger_eq.md) |
| **24–25** | 概念广度与英文题干理解 | ① 电磁 ② 几何光学（**作图**）③ 波动光学（**长符号推导**）④ **高维量子力学（含作业题）** | [16](16_geometrical_optics.md) · [18](18_diffraction.md) · [19](19_grating_spectra.md) · [24](24_quantum_wells.md) |
| **23–24** | 电流密度相关辨析；**傅立叶变换**视角 | 螺线管（**无图需自行建模**）、双缝衍射/干涉（求 $m, a, d$ 关系）、二维无限深势阱 | [09](09_magnetic_field_of_current.md) · [18](18_diffraction.md) · [19](19_grating_spectra.md) · [24](24_quantum_wells.md) |

---

## 3 全课程核心公式速查表

### 3.1 电磁学与麦克斯韦方程组（≤ 30' 保分核心）

| 物理定律 | 积分形式 | 微分形式 | 物理含义 |
| :--- | :--- | :--- | :--- |
| 电场高斯定律 | $\displaystyle\oiint \vec{E}\cdot d\vec{S} = \frac{q_{\mathrm{enc}}}{\epsilon_0}$ | $\nabla\cdot\vec{E} = \dfrac{\rho}{\epsilon_0}$ | 电荷激发有源电场 |
| 磁场高斯定律 | $\displaystyle\oiint \vec{B}\cdot d\vec{S} = 0$ | $\nabla\cdot\vec{B} = 0$ | 无磁单极子，磁感线闭合 |
| 法拉第定律 | $\displaystyle\oint \vec{E}\cdot d\vec{\ell} = -\frac{d}{dt}\iint \vec{B}\cdot d\vec{S}$ | $\nabla\times\vec{E} = -\dfrac{\partial\vec{B}}{\partial t}$ | 变化磁场感生涡旋电场 |
| 安培-麦克斯韦定律 | $\displaystyle\oint \vec{B}\cdot d\vec{\ell} = \mu_0 I_{\mathrm{enc}} + \mu_0\epsilon_0\frac{d\Phi_E}{dt}$ | $\nabla\times\vec{B} = \mu_0\vec{J} + \mu_0\epsilon_0\dfrac{\partial\vec{E}}{\partial t}$ | 电流与位移电流激发磁场 |

* **毕奥-萨伐尔定律**：$d\vec{B} = \dfrac{\mu_0}{4\pi}\dfrac{I\,d\vec{\ell}\times\hat{r}}{r^2}$；长直导线 $B = \dfrac{\mu_0 I}{2\pi r}$；理想长螺线管内部 $B = \mu_0 nI$。
* **霍尔效应**：$R_H = \dfrac{E}{BJ} = \dfrac{1}{nq}$（注意载流子符号）。
* **真空电磁波**：$c = \dfrac{1}{\sqrt{\mu_0\epsilon_0}}$，$\vec{k}\cdot\vec{E} = \vec{k}\cdot\vec{B} = 0$，$\vec{B} = \dfrac{1}{c}\hat{k}\times\vec{E}$，$\vec{S} = \left(\dfrac{\epsilon_0 E^2}{2} + \dfrac{B^2}{2\mu_0}\right)c\hat{k}$。

#### 电偶极子 vs. 磁偶极子对称表（`review.pdf` p. 29）

| 物理量 | 电偶极子 | 磁偶极子 |
| :--- | :---: | :---: |
| 偶极矩定义 | $\vec{p} = q\vec{d}$（**从负指向正**） | $\vec{\mu} = Ni\vec{A}$ |
| 均匀场力矩 | $\vec{\tau}_E = \vec{p}\times\vec{E}$ | $\vec{\tau}_B = \vec{\mu}\times\vec{B}$ |
| 相互作用势能 | $U_E = -\vec{p}\cdot\vec{E}$ | $U_B = -\vec{\mu}\cdot\vec{B}$ |
| 非均匀场受力 | $F_z = p_z\dfrac{dE}{dz}$ | $F_z = \mu_z\dfrac{dB}{dz}$ |
| 电子角动量磁矩 | — | $\vec{\mu} = -g\dfrac{e}{2m}\vec{J}$（轨道 $g=1$，自旋 $g=2$） |

---

### 3.2 光学（几何光学 + 干涉/衍射/光栅/偏振）

* **几何光学**：
  * 折射定律：$n_1\sin\theta_1 = n_2\sin\theta_2$；球面折射：$\dfrac{n_1}{p} + \dfrac{n_2}{i} = \dfrac{n_2 - n_1}{r}$。
  * 成像公式：$\dfrac{1}{p} + \dfrac{1}{i} = \dfrac{1}{f}$，放大率 $m = -\dfrac{i}{p}$；球面镜 $f = r/2$；薄透镜 $\dfrac{1}{f} = \left(\dfrac{n}{n_{\mathrm{med}}}-1\right)\left(\dfrac{1}{r_1}-\dfrac{1}{r_2}\right)$。
  * 三棱镜最小偏向角：$n = \dfrac{\sin\frac{1}{2}(\psi+\phi)}{\sin\frac{1}{2}\phi}$。

| 现象 | 核心光强 / 位置公式 | 关键条件与备注 |
| :--- | :--- | :--- |
| **双缝干涉** | $I = 4I_0\cos^2\beta$，$\beta = \dfrac{\pi d\sin\theta}{\lambda}$ | 亮纹 $d\sin\theta = m\lambda$；暗纹 $(m+\frac{1}{2})\lambda$ |
| **薄膜干涉** | 光程差含 $2n_2 d\cos\theta_2$ 与反射半波损失 | 低→高折射率反射突变 $\pi$（$+\lambda/2$）；高→低无突变 |
| **单缝衍射** | $I = I_m\left(\dfrac{\sin\alpha}{\alpha}\right)^2$，$\alpha = \dfrac{\pi a\sin\theta}{\lambda}$ | 暗纹 $a\sin\theta = m\lambda$（$m\neq 0$）；次极大满足 $\tan\alpha = \alpha$ |
| **双缝衍射** | $I = I_{\max}\cos^2\beta\left(\dfrac{\sin\alpha}{\alpha}\right)^2$ | **缺级**：$\dfrac{d}{a} = \dfrac{m}{m'}$（$m' = \pm 1, \pm 2, \dots$） |
| **多缝光栅** | $I \propto \left(\dfrac{\sin(N\delta/2)}{\sin(\delta/2)}\right)^2$，$\delta = \dfrac{2\pi d\sin\theta}{\lambda}$ | **主极大** $d\sin\theta = m\lambda$；**零点** $Nd\sin\theta = m'\lambda$（$m'\neq mN$） |
| **圆孔瑞利判据** | $\theta_R = 1.22\dfrac{\lambda}{D}$ | 分辨两相邻点源的最小角距 |
| **马吕斯定律** | 自然光过第一片 $I_1 = I_0/2$；过第二片 $I_2 = I_1\cos^2\theta$ | 布儒斯特角 $\tan\theta_B = n_2/n_1$ |
| **波晶片** | $\Delta\varphi = \dfrac{2\pi}{\lambda}\lvert n_o - n_e\rvert d$ | $\lambda/4$ 片 $\Delta\varphi = \pi/2$；$\lambda/2$ 片 $\Delta\varphi = \pi$ |

---

### 3.3 量子物理（旧量子论 + 薛定谔方程 + 原子与多电子）

* **旧量子论常用数**：
  * 光子：$E = hf = \hbar\omega$，$p = h/\lambda = \hbar k$；康普顿散射 $\Delta\lambda = \dfrac{h}{mc}(1-\cos\phi)$。
  * 德布罗意波：$\lambda = h/p$；海森堡不确定度：$\Delta x\,\Delta p_x \ge \hbar/2$（估算基态能量常用 $\Delta p \sim \hbar/\Delta x$）。
  * 玻尔氢原子：$L = n\hbar$，$E_n = -\dfrac{E_R}{n^2}$（$E_R = 13.6\ \mathrm{eV}$），$r_n = n^2 a_B$（$a_B = 0.529\text{ \AA}$），$\dfrac{hc}{E_R} = 912\text{ \AA}$。
* **一维分段势定态薛定谔方程四步求解法（`review.pdf` p. 24）**：
  1. 分区写通解：允许区（$E > U$）写 $Ae^{ikx} + Be^{-ikx}$，$k = \sqrt{2m(E-U)}/\hbar$；禁区（$E < U$）写 $Ce^{\kappa x} + De^{-\kappa x}$，$\kappa = \sqrt{2m(U-E)}/\hbar$。
  2. 边值衔接：有限跳变处匹配 $\psi$ 与 $\psi'$ 连续；无限高壁处 $\psi = 0$；**$\delta$ 势 $U = \gamma\delta(x)$ 处 $\psi$ 连续、$\psi'(0^+) - \psi'(0^-) = \frac{2m\gamma}{\hbar^2}\psi(0)$**。
  3. 散射态：解系数比，算 $R = \lvert B/A\rvert^2$ 与 $T = \frac{k_R}{k_L}\lvert C/A\rvert^2$，**必验 $R + T = 1$**。
  4. 束缚态：由无穷远收敛 + 边值条件求分立能级 $E_n$，再归一化 $\int\lvert\psi\rvert^2 dx = 1$。
* **势阱与自旋/多电子速记**：
  * 1D/2D/3D 无限深势阱：$E = \left(\frac{n_x^2}{L_x^2} + \frac{n_y^2}{L_y^2} + \frac{n_z^2}{L_z^2}\right)\dfrac{h^2}{8m}$，**多电子填充每个空间态可放 2 个自旋相反电子**。
  * 角动量与自旋：$L = \sqrt{\ell(\ell+1)}\hbar$，$L_z = m_\ell\hbar$；$S = \frac{\sqrt{3}}{2}\hbar$，$S_z = \pm\frac{\hbar}{2}$；$\mu_B = \frac{e\hbar}{2m}$；$\mu_{s,z} = \mp\mu_B$（$g=2$）。
  * 泡利矩阵：$S_x = \frac{\hbar}{2}X, S_y = \frac{\hbar}{2}Y, S_z = \frac{\hbar}{2}Z$，测量 $S_x$ 会破坏原有的 $S_z$ 确定态。
  * 原子与激光：X 射线截止波长 $\lambda_{\min} = hc/K_0$；莫塞莱定律 $K_\alpha$ 取 $Z_{\mathrm{eff}} = Z - 1$；He–Ne 激光 $632.8\ \mathrm{nm}$（Ne 发光，He 碰撞泵浦）。

---

## 4 CC98 勘误与考场十大高频踩坑点

1. **坡印廷矢量介质适用范围**：$\vec{S} = \vec{E}\times\vec{B}/\mu_0$ 仅限真空或无磁化介质；一般介质写作 **$\vec{S} = \vec{E}\times\vec{H}$**。
2. **电偶极矩方向**：永远是**从负电荷指向正电荷（$- \to +$）**。
3. **圆偏振光复数约定（25–26 MCQ #8）**：先看题目行波因子是 $e^{i(kz-\omega t)}$ 还是 $e^{i(\omega t - kz)}$，把列矢量乘回时间因子取实部判转向，**不要死背 $1-i$ 是左还是右**！
4. **光栅主极大 vs. 极小（25–26 MCQ #4）**：主极大 $d\sin\theta = m\lambda$ **不含 $N$**；零点条件才是 $Nd\sin\theta = m'\lambda$（$m' \neq mN$）。
5. **薄膜干涉半波损失**：不仅看空气/膜界面，**还要看膜/基底界面**的折射率大小关系（$n_1 < n_2 < n_3$ 两次都突变抵消，与 $n_1 > n_2 > n_3$ 等价！）。
6. **几何光学虚物与凹透镜作图**：前一块透镜成的实像若在后一块透镜**后方**，对后者为**虚物（$p < 0$）**；作图务必区分实线与反向延长虚线。
7. **无图题建模（23–24 螺线管）**：遇到无图电磁题先画截面图，标清正法向、安培环路绕行方向与右手定则。
8. **高维势阱简并度**：做多电子填充（如 `HW11 P11-5`）时极易漏数 $(2,1,1), (1,2,1), (1,1,2)$ 这类三重简并轨道，务必列表写出全部排列。
9. **$\delta$ 势导数跳跃符号**：$\psi'(0^+) - \psi'(0^-) = +\dfrac{2m\gamma}{\hbar^2}\psi(0)$——吸引势阱 $\gamma < 0$ 导数向下折，排斥势垒 $\gamma > 0$ 导数向上折；散射态务必代回检验 $\lvert B/A\rvert^2 + \lvert C/A\rvert^2 = 1$。
10. **不要忽略 PPT Appendix 与最后两讲**：`Appendix 21A (BB84)`、`Appendix 23A (S-matrix)`、`Appendix 26A (自旋-轨道耦合/Na D线)`、`Appendix 27A/27B (单三重态/洪特规则)` 以及 `Lec26–27` 都是课程明确覆盖范围。

---

## 5 考前 48 小时冲刺自查清单

- [ ] 完整过一遍 **`homework08_25`–`homework11_25`** 与**全部课堂小测 Quiz**（重点盯 `δ` 势、级联 SG、三维势阱、双缝衍射缺级、薄膜干涉）。
- [ ] 通读 `lecture15`–`lecture27` 英文 PPT 标题与 Appendix（确认专业英文术语，必要时备好纸质字典）。
- [ ] 手写默写一遍：麦克斯韦方程组（积分+微分）、双缝衍射包络公式、Jones 矢量 6 个基态、一维势阶/方势垒/$\delta$ 势衔接、巴耳末系与不确定度估算。
- [ ] 练完 23–24 / 24–25 / 25–26 至少一套 `cc/llk & lx` 回忆卷，**严格卡时**（避免最后大题只剩 10 分钟）。
- [ ] 带齐文具（作图直尺！）、计算器（若允许）与纸质字典。
