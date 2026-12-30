# Final Review: 数值分析（许威威班）全开卷速查与作业题号总表

!!! abstract
    **适用班级**：许威威（Weiwei Xu）秋冬班（Burden & Faires *Numerical Analysis* 第 7 版）

    **综合来源**：全套 26 份官方课件、CC98 历年经验与回忆帖（`topic/6600115`, `6408935`, `6089776`, `5797803`, `5511167`, `5504400`, `4902888`）以及两位学长笔记网站。

## 1 全开卷考场策略与高频考点

- **考试规则**：**全开卷**（可携带任意纸质资料：教材、打印 PPT、本速查笔记、作业与历年卷）+ **允许携带科学计算器**（强烈推荐带能解线性方程组/矩阵运算的 Casio 计算器）。
- **题型趋势**：选择 / 判断 / 填空 + 6 道左右计算/应用大题（重方法计算与误差分析，少纯定理长证明）。
- **打印建议**：将本页作为首页索引，连同第 1–9 章笔记、课后作业解答和 PPT 中的 `Discussion` / `Example` 一起装订并贴好章节标签。

| 高频考点章节 | 历年真题最常考操作 | 快速跳转 |
| :--- | :--- | :--- |
| **Ch 1 误差** | 绝对 vs. 相对误差限、IEEE 754、Horner 算法 | [01_numerical_errors.md](01_numerical_errors.md) |
| **Ch 2 求根** | 不动点收敛区间验证、牛顿法/重根修正、Aitken/Steffensen | [02_nonlinear_equations.md](02_nonlinear_equations.md) |
| **Ch 6 直接法** | 列主元消去、$LU$ / Cholesky 分解、严格对角占优 | [03_direct_linear_solvers.md](03_direct_linear_solvers.md) |
| **Ch 7 迭代法** | $1/2/\infty$ 范数、Jacobi/GS 矩阵形式、$\rho(T)<1$、条件数 | [04_iterative_linear_solvers.md](04_iterative_linear_solvers.md) |
| **Ch 9 特征值** | 归一化幂法、**降阶/正交化求 $\lambda_2$**、带位移反幂法 | [05_eigenvalues.md](05_eigenvalues.md) |
| **Ch 3 插值** | 拉格朗日、均差表、Hermite、**自然三次样条 $S''(x_0)=S''(x_n)=0$** | [06_interpolation.md](06_interpolation.md) |
| **Ch 8 逼近** | 正交多项式构造、加权最小二乘、切比雪夫零点与缩减 | [07_approximation.md](07_approximation.md) |
| **Ch 4 微积分** | 三点求导、Romberg 外推、**高斯求积与切比雪夫权反常积分** | [08_diff_and_integration.md](08_diff_and_integration.md) |
| **Ch 5 ODE** | RK4 vs. Adams 计算量对比、待定系数凑最高阶、**隐式欧拉稳定域** | [09_ode_ivp.md](09_ode_ivp.md) |

---

## 2 CC98 十大易错点与勘误清单

1. **相对误差限忘除以 $\lvert p\rvert$**（`topic/5504400`）：先圈出题干是 absolute 还是 relative！
2. **自然三次样条边界**：**$S''(x_0) = S''(x_n) = 0$**（二阶导为零，切勿抄成一阶导为零！）。
3. **PPT 每节最后几页陷阱**（`topic/5511167`）：例如 `NA12_Ch4_B.ppt` S5 的 **Gauss–Chebyshev 求积**、`NA15_Ch5_B.pptx` 的 **`Discussion 35` 刚性方程**、`NA06_Ch9_B.ppt` 的最优位移 $p = (\lambda_2+\lambda_n)/2$。
4. **不动点收敛定理两条缺一不可**：不仅要 $\lvert g'(x)\rvert < 1$，还要证**自映射 $g([a,b]) \subseteq [a,b]$**！
5. **重根时标准牛顿法降阶为线性**：必须乘重数 $m$ 或用 $\mu(x) = f(x)/f'(x)$。
6. **幂法求 $\lambda_2$**：不能直接套原矩阵幂法；须先降阶或每步对 $\vec{v}_1$ 正交化。
7. **反幂法最后别忘反解**：$\mu$ 是 $(A-qI)^{-1}$ 的主特征值，原特征值是 **$q + 1/\mu$**！
8. **切比雪夫零点索引**：$T_n$ 零点是 $\cos\frac{(2k-1)\pi}{2n}$，别与极值点 $\cos\frac{k\pi}{n}$ 混淆。
9. **ODE 稳定性测试变量**：$H = \lambda h$；显式欧拉要求 $\lvert 1+H\rvert < 1$，隐式欧拉要求 $\lvert 1-H\rvert > 1$。
10. **参考外部笔记注意勘误**：`topic/6600115` 提醒 `note.jiepeng.tech` 个别公式有小笔误，考前务必对照教材与课件复核。

---

## 3 许威威课件全部课后作业题号总表（Burden & Faires 第 7 版 · 待补题解）

> **说明**：下表题号直接提取自 `E:\课程笔记\大二上学期\数值分析` 中 26 份官方课件，已对照桌面 `Numerical Analysis.pdf`（Burden & Faires 第 7 版）逐章补齐作业题解与典型拓展例题。

| 章节 | 对应课件 | 作业页码与题号 | 题解状态 |
| :--- | :--- | :--- | :---: |
| **Ch 1** | `NA01_Ch1_B(2).ppt` | p.27–28 `#3, 11, 17(b)`；p.38 `#7` | **已补精解** |
| **Ch 2** | `NA02_Ch2_B.ppt` / `NA03_Ch2_B(2).ppt` | p.54 `#13, 15`；p.64 `#3`；p.65 `#19`；p.86 `#11` | **已补精解** |
| **Ch 6** | `NA03_Ch6_AB(1).ppt` / `NA04_Ch6_B.ppt` | p.357 `#8`；p.358 `#11`；p.397 `#7`；p.401–402 证明；p.412 `#17` | **已补精解** |
| **Ch 7** | `NA04_Ch7_B.ppt` / `NA05_Ch7_B(1).ppt` / `NA06_Ch7_B.ppt` | Thm 7.7 (p.423)；p.429–430 `#5(a), 7, 13`；p.436 `#3`；p.453 `#13`；p.462–464 `#1, 9` | **已补精解** |
| **Ch 9** | `NA06_Ch9_B.ppt` | 课件未单独列题号（已补幂法/反幂法 3×3 范例） | **已补范例** |
| **Ch 3** | `NA07_Ch3_AB.ppt` / `NA08_Ch3_B.ppt` | p.119 `#5`；p.120 `#17`；p.131 `#5(a)(b)`；p.132 `#13`；p.140 `#7`；p.153–154 `#9, 17` | **已补精解** |
| **Ch 8** | `NA08_Ch8_B.ppt` / `NA09_Ch8_B.ppt` / `NA10_Ch8_B.ppt` | p.494 `#5`；p.506 `#3, 11`；p.517 `#3, 7, 9` | **已补精解** |
| **Ch 4** | `NA10_Ch4_B.ppt` / `NA11_Ch4_B.ppt` / `NA12_Ch4_B.ppt` | p.176–177 `#7, 13`；p.195 `#7, 9, 11, 13`；p.204 `#7(a)(b)`；p.226 `#1, 5` | **已补精解** |
| **Ch 5** | `NA12_Ch5_B.ppt` / `NA14_Ch5_B(3).ppt` / `NA15_Ch5_B.pptx` | p.271 `#5(a)(b)`；p.301 `#10`；p.323 `#5`；p.334 `#7` | **已补精解** |
