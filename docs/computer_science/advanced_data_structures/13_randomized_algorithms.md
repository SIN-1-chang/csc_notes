# Chapter 13: Randomized Algorithms（随机算法）

!!! abstract
    Advanced Data Structures and Algorithm Analysis (ADS) | 第十三章综合笔记

    参考：

    - Course Slides `ADS13RandomizedAlgorithms_Stu.ppt`: *Randomized Algorithms*
    - 学长讲义 `wyy讲义/随机算法.pdf`
    - *CLRS* (3rd Ed.), Ch. 5; *Weiss* (2nd Ed.), Ch. 10

## 1 基本概念：平均情况分析 vs. 随机算法

- **平均情况分析（Average-case Analysis）**：算法本身是**确定性的**，需要**假设输入服从某种分布**（例如“所有排列等可能”）。若对手给出有序数组，快排照样退化成 $\Theta(n^2)$。
- **随机算法（Randomized Algorithm）**：**不假设输入分布**，由**算法内部主动抛硬币/随机选枢轴**！因此对于**任意固定输入**（包括最坏的有序数组），期望运行时间都有保证。

### Las Vegas vs. Monte Carlo（必考概念辨析！）

| 类型 | 结果正确性 | 运行时间 | 典型例子 |
| :--- | :---: | :---: | :--- |
| **Las Vegas（拉斯维加斯）** | **永远 100% 正确** | 随机（分析期望时间，概率 1 终止） | 随机快速排序、随机选择、跳表 |
| **Monte Carlo（蒙特卡洛）** | **允许以有界概率出错** | 确定（规定时间内必返回） | Miller–Rabin 素性检验、Karger 最小割 |

*(基础引理：独立重复成功概率为 $p$ 的试验直到首次成功，期望次数 $E[T] = \mathbf{1/p}$。)*

---

## 2 雇佣问题与随机排列 (Hiring Problem & Random Permutation)

**问题**：连续 $N$ 天面试 $N$ 位能力互异的候选人；每次面试成本 $c_i$，每次**雇佣/更换**成本 $c_h$（$c_h \gg c_i$）。一旦发现比现任更优秀就立即雇佣。

- **确定性最坏情况**：候选人按能力递增到达，雇佣 $N$ 次，总成本 $O(Nc_i + Nc_h)$。
- **随机顺序到达（指示随机变量法）**：
  令 $X_i = \mathbf{1}[\text{第 } i \text{ 人被雇佣}]$。第 $i$ 人被雇佣 $\iff$ 他是前 $i$ 人中最强者 $\implies \Pr[X_i = 1] = \dfrac{1}{i}$。由**期望线性性**（无需独立性！）：

$$
E[X] = \sum_{i=1}^{N} E[X_i] = \sum_{i=1}^{N} \frac{1}{i} = H_N = \ln N + O(1)
$$

  故随机雇佣总期望成本降至 **$O(Nc_i + c_h \ln N)$**！

### 两种均匀随机排列算法

1. **Fisher–Yates 洗牌（`PermuteInPlace`）**：从 $i = N$ 递减到 $2$，随机选 $j \in [1, i]$ 并交换 `A[i]` 与 `A[j]`。
   - **时间 $O(N)$**；每个排列出现概率严格为 $\frac{1}{N}\cdot\frac{1}{N-1}\cdots\frac{1}{2} = \frac{1}{N!}$。
2. **PPT 经典 `PermuteBySorting`**：给每个 `A[i]` 独立随机分配优先级 $P[i] \in [1, N^3]$，再按 $P$ 排序。
   - **时间 $O(N\log N)$**；
   - **为什么范围取 $N^3$？** 用并集界（Union Bound）估计至少有一对优先级冲突的概率：

$$
\Pr[\text{存在重复}] \le \binom{N}{2}\frac{1}{N^3} = \frac{N-1}{2N^2} < \frac{1}{2N}
$$

   （确保以至少 $1 - \frac{1}{N}$ 的高概率所有优先级互异，从而产生均匀随机排列！）

---

## 3 在线雇佣问题 / 秘书问题 (Online Hiring / Secretary Problem)

**规则**：**只能雇佣一次**，拒绝后不能回头！策略：**先观察并拒绝前 $k$ 人**，记住其中最高水平 `BestQ`；此后从第 $k+1$ 到第 $N$ 人中，一旦遇到第一个比 `BestQ` 更强的人立即雇佣（若全未遇到，被迫选第 $N$ 人）。

**成功选中全局最强者的概率 $p_N(k)$**：

记 $S_i$ 为“最强者恰在第 $i$ 位**且**被成功选中”的事件。对 $i \le k$ 概率为 $0$；对 $i \ge k+1$：

- 事件 $A_i$：最强者在位置 $i$，概率 $\dfrac{1}{N}$；
- 事件 $B_i$：前 $i-1$ 人中最强者落在了前 $k$ 个观察位里（故 $k+1\dots i-1$ 没人打破 `BestQ`），概率 $\dfrac{k}{i-1}$。

两事件独立，故：

$$
p_N(k) = \sum_{i=k+1}^{N} \frac{1}{N}\cdot\frac{k}{i-1} = \frac{k}{N}\sum_{j=k}^{N-1}\frac{1}{j}
$$

用积分上下界放缩 $\ln\frac{N}{k} \le \sum_{j=k}^{N-1}\frac{1}{j} \le \ln\frac{N-1}{k-1}$，令 $\alpha = k/N$，大 $N$ 极限为：

$$
p(\alpha) \approx \alpha \ln\frac{1}{\alpha} = -\alpha \ln\alpha
$$

求导 $p'(\alpha) = -\ln\alpha - 1 = 0 \implies \mathbf{\alpha^* = \dfrac{1}{e} \approx 0.368}$！

![秘书问题成功概率曲线](assets/13/secretary_prob_curve.svg)

*图 13.1　在线雇佣（秘书问题）成功概率随观察比例 $\alpha = k/N$ 的变化：在 $k \approx N/e$ 处取得最大值 $1/e \approx 36.8\%$*

> **结论（期末必背数字！）**：先观察拒绝前 **$\approx N/e$** 人，再选第一个超越前期最优者，选中全局最优者的成功概率趋近于 **$1/e \approx 36.8\%$**！

---

## 4 随机选择与随机快速排序

### 4.1 中央划分元 (Central Splitter) 与 Modified Quicksort

**定义（PPT Slide 13–14）**：若一个枢轴将当前含 $m$ 个元素的集合划分后，**左右两侧各包含至少 $m/4$ 个元素**（即任一侧均 $\le 3m/4$），称其为 **Central Splitter**。

- 排序后的中间一半位置都满足条件，故单次随机选中 Central Splitter 的概率 **$\ge 1/2$**；
- 期望只需尝试 **$\le 2$ 次**随机划分就能拿到一个好枢轴！

**Modified Quicksort**：每层若没选到 Central Splitter 就重新抽枢轴再划，直到成功才递归。

- 递归树每层工作量 $O(n)$；每向下一层子问题规模至少缩为 $\frac{3}{4}n$，层数 **$O(\log_{4/3} n) = O(\log n)$**；
- 总期望运行时间 **$O(n\log n)$**（对任意输入均成立，以概率 1 终止）。

### 4.2 标准随机快速排序的精确期望比较次数

将排序后的元素记为 $z_1 < z_2 < \cdots < z_n$。任意两人 $z_i, z_j$（$i < j$）会发生比较，当且仅当**子集 $\{z_i, z_{i+1}, \dots, z_j\}$ 中第一个被选为枢轴的元素恰好是 $z_i$ 或 $z_j$**，其概率严格为 $\dfrac{2}{j - i + 1}$！

$$
E[C] = \sum_{1\le i < j \le n} \frac{2}{j - i + 1} = 2(n+1)H_n - 4n = \Theta(n\log n)
$$

*(同理，**随机选择第 $k$ 小**每次只递归一侧，遇到好划分规模缩为 $\le 3/4$，期望时间 $\sum_{j=0}^\infty 2cn(3/4)^j = 8cn = \mathbf{O(n)}$！)*

---

## 5 进阶经典模型速查（讲义补充）

### 5.1 球入箱模型 (Balls into Bins)：$m$ 球独立均匀投入 $n$ 箱

| 问题 | 核心公式 / 结论 |
| :--- | :--- |
| 指定箱子期望负载 | $E[L_j] = \dfrac{m}{n}$ |
| 期望碰撞球对数 | $E[C] = \dfrac{1}{n}\binom{m}{2}$ |
| **至少一箱被占用（空箱反面）** | $E[U] = n\!\left(1 - \left(1 - \frac{1}{n}\right)^m\right)$ |
| **生日悖论**（$n=365$） | $m = \mathbf{23}$ 人时至少两人同生日概率 $\approx 50.7\% > 50\%$（量级 $\Theta(\sqrt{n})$） |
| **优惠券收集**（填满全部 $n$ 箱） | $E[T] = \mathbf{n H_n} = \Theta(n\ln n)$（最后一个空箱期望等 $n$ 次！） |
| **$m=n$ 时最大负载高概率上界** | $M = \mathbf{O\!\left(\dfrac{\ln n}{\ln\ln n}\right)}$（概率 $\ge 1 - 1/n$） |

### 5.2 蓄水池抽样 (Reservoir Sampling)

单遍扫描**未知总长度 $n$** 的数据流，要求等概率均匀抽出 $k$ 项（每 $k$ 元子集概率 $1/\binom{n}{k}$）：

- 前 $k$ 项直接放入蓄水池 `R[1..k]`；
- 对第 $i > k$ 项，从 $[1, i]$ 中均匀抽整数 $j$：若 $j \le k$，则用第 $i$ 项替换 `R[j]`（即以 **$k/i$** 的概率接受新项并随机顶掉旧项）。

### 5.3 随机增量法最近点对（期望 $O(n)$！）

先把点随机打乱；维护当前最小距离 $\delta$，并把平面划分为边长为 **$\delta/2$** 的正方形网格存入哈希表：

- 格子的对角线长 $\delta/\sqrt{2} < \delta \implies$ **每个格子至多包含 1 个旧点**；
- 新点 $p$ 到旧点距离 $< \delta$ 只可能落在以 $p$ 所在格为中心的 **$5 \times 5 = 25$ 个格子**内（$O(1)$ 次距离检查！）。

![随机最近点对 delta/2 网格检查 25 格示意图](assets/13/closest_pair_grid.svg)

*图 13.2　边长 $\delta/2$ 的网格中，距离新点 $p$ 不超过 $\delta$ 的旧点必然位于周围 $5\times 5 = 25$ 个格子里*

- 若产生更小距离 $\delta'$，则重建哈希表（耗时 $O(i)$）。由反向分析，第 $i$ 个点恰好属于前 $i$ 点最近点对之一的概率 $\le \dfrac{2}{i}$！
- **期望总重建代价**：$\sum_{i=3}^{n} i \cdot \dfrac{2}{i} = 2(n - 2) = \mathbf{O(n)}$！
