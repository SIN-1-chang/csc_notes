# Chapter 11: Approximation Algorithms（近似算法）

!!! abstract
    Advanced Data Structures and Algorithm Analysis (ADS) | 第十一章综合笔记

    参考：

    - Course Slides `ADS11Approximation_Stu.ppt`: *Approximation*
    - 学长讲义 `wyy讲义/近似算法.pdf`
    - 课堂手写板书 `ADS26W11.pdf`（含 Load Balancing 简洁证法！）
    - *CLRS* (3rd Ed.), Ch. 35; *Algorithm Design* (Kleinberg & Tardos), Ch. 11

## 1 基本概念：权衡三要素与近似比

对于 NP-Hard 优化问题，我们希望同时满足三件事：① **最优性（Optimality）**、② **高效性（Efficiency，多项式时间）**、③ **普适性（All instances）**。除非 $P = NP$，三者不可兼得——**近似算法**放弃严格最优性，换取多项式时间内**有理论保证的近优解**。

### 1.1 绝对近似比与渐近近似比

设算法 $A$ 在合法实例 $I$ 上的目标值为 $A(I)$，最优解目标值为 $\text{OPT}(I)$：

- **最小化问题**：若对任意 $I$ 有 $A(I) \le r \cdot \text{OPT}(I)$（$r \ge 1$），称 $A$ 是 **$r$-近似算法**；最紧界 $\rho = \sup_I \frac{A(I)}{\text{OPT}(I)}$。
- **最大化问题**：若对任意 $I$ 有 $\text{OPT}(I) \le r \cdot A(I)$（$r \ge 1$），称 $A$ 是 **$r$-近似算法**；最紧界 $\rho = \sup_I \frac{\text{OPT}(I)}{A(I)}$。
- **统一写法**：$\rho = \sup_I \max\!\left(\dfrac{\text{OPT}(I)}{A(I)},\; \dfrac{A(I)}{\text{OPT}(I)}\right) \ge 1$。
- **渐近近似比（Asymptotic Approximation Ratio）**：允许多出与实例无关的常数 $K \ge 0$，满足 $A(I) \le \alpha\,\text{OPT}(I) + K$（最小化），此时 $\alpha$ 的下确界记为 $R_A^\infty$。*(典型例子：FFD 绝对近似比 $3/2$，渐近近似比 $11/9$！)*

> **证明近似比的标准两步**：
>
> 1. 找 $\text{OPT}(I)$ 的一个可计算界（最小化找下界 $\text{LB} \le \text{OPT}$），证明 $A(I) \le r\cdot\text{LB} \le r\cdot\text{OPT}$；
> 2. **紧性证明（Tightness）**：构造一族实例使比值达到 $r$（或任意逼近 $r$），证明 $r$ 无法再改进。

### 1.2 近似方案：PTAS、EPTAS 与 FPTAS

输入除了实例 $I$，还包含精度参数 $\varepsilon > 0$，返回解满足 $(1+\varepsilon)$-近似：

| 类别 | 运行时间要求（$n$ 为输入编码长度） | 示例 |
| :--- | :--- | :--- |
| **PTAS**（多项式时间近似方案） | 对**每个固定 $\varepsilon > 0$**，时间关于 $n$ 多项式 | $O(n^{1/\varepsilon})$ |
| **EPTAS**（高效 PTAS） | $O(f(1/\varepsilon)\,n^c)$，$c$ 与 $\varepsilon$ 无关 | $O(2^{1/\varepsilon} n^3)$ |
| **FPTAS**（完全多项式时间近似方案） | **关于 $n$ 和 $1/\varepsilon$ 均为多项式** | $O(n^3/\varepsilon)$（0-1 背包！） |

包含关系：

$$
\text{PO} \subseteq \text{FPTAS} \subseteq \text{EPTAS} \subseteq \text{PTAS} \subseteq \text{APX} \subseteq \text{NPO}
$$

*(注：若某 NP-Hard 优化问题的目标值恒为整数且 $\text{OPT} \le \text{poly}(n)$，则除非 $P = NP$，**不可能存在 FPTAS**——只需取 $\varepsilon = \frac{1}{2B(n)}$ 即可把误差压到 $< 1/2$，迫使整数输出精确等于最优解！如装箱问题。)*

---

## 2 负载均衡 / 最小化工时调度 (Load Balancing / Makespan)

**问题**（课堂手写板书 `ADS26W11.pdf` 重点！）：$n$ 个作业，运行时间 $p_1, \dots, p_n > 0$，分配给 $m \ge 1$ 台相同机器 $\sigma: \{1,\dots,n\}\to\{1,\dots,m\}$。定义机器 $i$ 负载 $L[i] = \sum_{j:\sigma(j)=i} p_j$，目标最小化最大工时（**makespan**）$\max_i L[i]$。

两个**天然下界**（必背！）：

$$
\text{OPT} \ge \max_j p_j, \qquad \text{OPT} \ge \frac{1}{m}\sum_{j=1}^{n} p_j
$$

*(该问题在 $m=2$ 时即可由 **Partition 问题**归约证为 NP-Complete：将整数 $c_1,\dots,c_n$ 转为作业长度 $2c_i$，阈值 $T = \sum c_i$。)*

### 2.1 Graham 列表调度算法（Greedy List Scheduling）：$2 - \frac{1}{m}$ 近似

依次处理每个作业，每次分配给**当前负载最小**的机器。

**定理 11.1**：Graham 列表调度满足 $\text{Greedy}(I) \le \left(2 - \dfrac{1}{m}\right)\text{OPT}(I)$（紧界！）。

<details markdown="1">
<summary>点击展开：完整证明 + 紧例（含板书 `2OPT − 1` 图解）</summary>

1. **上界证明**：设最终达到最大工时 $M = \text{Greedy}$ 的机器为 $i^*$，**最后**分配给 $i^*$ 的作业为 $j$。就在放入 $j$ 之前，$i^*$ 是当时负载最小的机器，故其负载 $M - p_j$ 不超过当时所有机器平均负载：

$$
M - p_j \le \frac{1}{m}\sum_{k=1}^{j-1} p_k \le \frac{1}{m}\sum_{k\neq j} p_k = \frac{1}{m}\sum_{k=1}^{n} p_k - \frac{p_j}{m}
$$

   移项得 $M \le \left(1 - \frac{1}{m}\right)p_j + \frac{1}{m}\sum p_k \le \left(1 - \frac{1}{m}\right)\text{OPT} + \text{OPT} = \left(2 - \dfrac{1}{m}\right)\text{OPT}$。（板书简化放缩得 $M \le 2\,\text{OPT}$。）

2. **紧性实例**：$m$ 台机器，输入 **$m(m-1)$ 个长为 `1` 的小作业 + 最后 1 个长为 `m` 的大作业**。
   - 最优解：1 台机器独享大作业，其余 $m-1$ 台各分 $m$ 个小作业 $\implies \text{OPT} = m$；
   - 贪心解：前 $m(m-1)$ 个小作业均匀铺满每台机器各 $m-1$，最后大作业随便落一台 $\implies \text{Greedy} = 2m - 1 = \left(2 - \frac{1}{m}\right)\text{OPT}$！

</details>

![Graham 列表调度紧界示例](assets/11/load_balancing_tight.svg)

*图 11.1　Graham 列表调度紧界构造（$m=3$）：大作业放在最后导致工时达 $2m-1$，而 $\text{OPT}=m$*

### 2.2 LPT 算法（最长作业优先）：$3/2$（紧界 $\frac{4}{3} - \frac{1}{3m}$）

先将作业按 $p_1 \ge p_2 \ge \cdots \ge p_n$ **降序排序**，再执行列表调度。

- **板书简洁 $3/2$-近似证明**（`ADS26W11.pdf` S3）：设最后放入最重机器的作业是 $j$：
  - 若 $n \le m$，每台最多 1 个作业，已最优；
  - 若 $n > m$ 且作业排在 $j > m$ 位置，由于前 $m+1$ 个作业按鸽巢原理必有两个落入同一台机器，它们每个长度都 $\ge p_j$，故 **$2p_j \le \text{OPT} \implies p_j \le \frac{1}{2}\text{OPT}$**！
  - 代入前面的不等式立得：$M \le \text{OPT} + p_j \le \mathbf{\frac{3}{2}\text{OPT}}$！
- **精确紧界（定理 11.2）**：LPT 实际近似比为 **$\dfrac{4}{3} - \dfrac{1}{3m}$**（紧例：$m>1$ 时取长度 $m+1,\dots,2m-1$ 各 2 个及长度为 $m$ 的 3 个，$\text{OPT}=3m$ 而 $\text{LPT}=4m-1$）。

---

## 3 装箱问题 (Bin Packing)

给定 $n$ 个物品，大小 $s_i \in (0, 1]$，用**最少数量**的单位容量箱子全部装下（判定能否装入 2 箱即可由 Partition 归约证为 NPC）。

### 3.1 常见算法近似比汇总（期末选择题最高频！）

| 算法 | 在线 / 离线 | 时间复杂度 | 上界公式 | 渐近 / 绝对近似比 |
| :--- | :---: | :---: | :--- | :---: |
| **Next Fit (NF)** | 在线 | $O(N)$ | $\le 2M - 1$ | 绝对 **$2$** / 渐近 **$2$** |
| **Worst Fit (WF)** | 在线 | $O(N\log N)$ | $\le 2M - 1$ | 渐近 **$2$** |
| **First Fit (FF)** | 在线 | $O(N\log N)$ | $\le \frac{17}{10}M + \frac{4}{5}$（PPT 写 $\le 1.7M$） | 渐近 **$1.7$** |
| **Best Fit (BF)** | 在线 | $O(N\log N)$ | $\le 1.7M$（与 FF **互有胜负**） | 渐近 **$1.7$** |
| **Almost Worst Fit (AWF)** | 在线 | $O(N\log N)$ | 属 Almost Any Fit | 渐近 **$\le 1.7$** |
| **First Fit Decreasing (FFD)** | **离线** | $O(N\log N)$ | **$\le \frac{11}{9}M + \frac{6}{9}$** | 绝对 **$3/2$** / 渐近 **$11/9$** |

![同一输入下 NF/FF/BF/FFD 装箱对比](assets/11/bin_packing_comparison.svg)

*图 11.2　输入 `0.2, 0.5, 0.4, 0.7, 0.1, 0.3, 0.8` 时，NF 用 5 箱，FF/BF 用 4 箱，FFD 降序后仅用 3 箱（最优）*

- **NF 证明要点**：相邻两箱装载量之和 $s(B_i) + s(B_{i+1}) > 1$（否则后箱第一件本可塞进前箱）。若用了 $2M$ 箱，则总物品体积 $> M$，矛盾！
- **FF vs. BF 互有胜负例子**：
  - 输入 `0.5, 0.7, 0.1, 0.4, 0.3`：FF 用 **2 箱** `(0.5,0.1,0.4),(0.7,0.3)`，BF 用 **3 箱** `(0.5,0.4),(0.7,0.1),(0.3)`；
  - 输入 `0.5, 0.7, 0.3, 0.5`：FF 用 **3 箱**，BF 用 **2 箱**。
- **FFD 绝对近似比 $3/2$ 证明关键例**：输入 `1/2, 1/4, 1/4, 1/3, 1/3, 1/3`，FFD 装出 3 箱，最优仅 2 箱！

### 3.2 在线算法下界定理（必背经典构造！）

**定理 11.3（在线装箱下界）**：任何确定性在线装箱算法的绝对竞争比**至少为 $5/3$**；并且除非 $P = NP$，**任何多项式时间装箱算法**的绝对近似比都不能小于 **$3/2$**（由 Partition 归约：若 $\text{OPT}=2$ 则 $r\cdot 2 < 3$ 迫使返回 2）。

**$5/3$ 对抗构造（`ADS11Approximation_Stu.ppt` Slide 8–9，取 $\varepsilon = 0.001$）**：

- 依次送入 6 个 $\frac{1}{7}+\varepsilon$、6 个 $\frac{1}{3}+\varepsilon$、6 个 $\frac{1}{2}+\varepsilon$；
- 在线算法（NF/FF/BF 均如此）分别开 `1 + 3 + 6 = 10` 个箱子；
- 最优离线方案把每组各取一个装一箱，仅需 **`6` 个箱子**，比值 **$10/6 = 5/3$**！

---

## 4 0-1 背包问题的 2-近似与 FPTAS

1. **为什么纯贪心（按价值密度 $v_i/w_i$）不行？**
   取容量 $C$，两物品 $(1, 1)$ 与 $(C, C-1)$：贪心只拿价值 `1`，最优拿 `C-1`，近似比**无界**！

2. **改进的 2-近似算法**：分别跑一次“按 $v_i/w_i$ 贪心（到第一件装不下停止）”得价值 $v(P)$，再取能单独装下的最大单件价值 $v_{\max}$，返回 **$\max\{v(P), v_{\max}\}$**。
   - **证明**：$\text{OPT} \le P_{\text{frac}} \le v(P) + v_j \le v(P) + v_{\max} \le 2\max\{v(P), v_{\max}\}$！
3. **FPTAS（$O(n^3/\varepsilon)$）**：
   - 先做**价值作下标的 DP**：$D[i, p]$ 表示前 $i$ 件凑出**恰好价值 $p$** 所需的最小重量，时间 $O(n^2 v_{\max})$；
   - 定义缩放因子 **$b = \dfrac{\varepsilon v_{\max}}{n}$**，将价值缩放取整为 $q_i = \lceil v_i / b \rceil$（PPT 版）后跑 DP 得集合 $S$，再与最大单件比较取大者；
   - **误差界**：因 $v_i \le b q_i < v_i + b$，总误差 $< nb = \varepsilon v_{\max}$，故 $\text{OPT} \le v(S) + \varepsilon v_{\max} \le (1+\varepsilon)A$；
   - **时间**：$q_i \le \lceil n/\varepsilon \rceil \implies Q = \sum q_i \le n^2/\varepsilon + n \implies$ 总时间 **$O(n^3/\varepsilon)$**！

---

## 5 $k$-中心点选择问题 (Center Selection / $k$-Center)

在满足**三角不等式**的度量空间中，给定 $n$ 个点 $S$，选最多 $k$ 个中心 $C$ 使覆盖半径 $r(C) = \max_{s\in S} d(s, C)$ 最小。

- **朴素逐个选最佳单中心**：**无常数近似比**（如直线上 $\{-D, -D+1, D-1, D\}$，先选 0 后半径为 $D$，最优为 $0.5$）。
- **思维实验 `Greedy-2r`（配合二分半径 $r$）**：每次任取一未覆盖点 $s$ 作中心，删掉距离 $\le 2r$ 的所有点。若此时选出 $> k$ 个中心，则必有 $r(C^*) > r$！

![三角不等式证明 2r 覆盖圆](assets/11/kcenter_2r_proof.svg)

*图 11.3　用点 $s$ 替代其所属最优中心 $c^*$，以 $2r^*$ 为半径的圆必然覆盖原 $c^*$ 服务的全部点*

- **最远点优先算法（`Greedy-Kcenter`，无需二分）**：任选第 1 个中心，此后每次把**距当前中心集 $C$ 最远**的点加入 $C$，直到 $|C| = k$。
  - **2-近似证明**：设最终最远未覆盖点 $x$ 的距离为 $R$，则 $\{k\text{ 个中心}\} \cup \{x\}$ 共 **$k+1$ 个点两两距离 $\ge R$**；由抽屉原理必有两点归属同一最优中心，据三角不等式 $R \le 2r^*$！
- **不可近似性下界**：除非 $P = NP$，一般度量空间 $k$-中心问题**不存在 $\rho < 2$ 的多项式近似算法**（由 **Dominating Set** 归约：邻接边距离 1、非邻接距离 2，则有 $k$-支配集 $\iff r^* = 1$，否则 $r^* = 2$）。

---

## 6 度量 TSP 与集合覆盖 (Metric TSP & Set Cover)

1. **一般 TSP 不可近似**：除非 $P = NP$，不存在任何常数 $k$-近似算法（由 HC 归约：原边权 $1$，非原边权 $2 + (k-1)n$）。
2. **度量 TSP（满足三角不等式）— 倍树算法 2-近似**：
   - 求最小生成树 $T$（显然 $w(T) \le \text{OPT}$）；
   - 从根做 DFS 绕树一圈（每条边走两次，总长 $2w(T)$）；
   - 按**顶点首次访问次序**直连跳过重复点（由三角不等式总长只减不增），得哈密顿回路代价 $\le 2w(T) \le \mathbf{2\,\text{OPT}}$。
   *(进阶：Christofides 算法仅对奇度顶点做最小权完美匹配，可达 **$3/2$-近似**。)*

3. **带权集合覆盖（Set Cover）— 贪心 $H_d$-近似**：
   - 每次选择单位新覆盖元素代价 $\dfrac{c_i}{|S_i \cap R|}$ 最小的集合 $S_i$；
   - 总代价 $\le H_d \cdot \text{OPT}$，其中 $d = \max_i |S_i|$，$H_d = 1 + \frac{1}{2} + \cdots + \frac{1}{d} \le 1 + \ln d$。
   *(特例：边集作为全集、顶点作为集合即为顶点覆盖；若改用“每次任选一条未覆盖边并把**两个端点都加入**”，可得顶点覆盖更紧的 **2-近似**。)*
