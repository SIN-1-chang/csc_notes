# Chapter 12: Local Search（局部搜索）

!!! abstract
    Advanced Data Structures and Algorithm Analysis (ADS) | 第十二章综合笔记

    参考：

    - Course Slides `ADS12LocalSearch_TS.ppt`: *Local Search*
    - 学长讲义 `wyy讲义/局部搜索.pdf`
    - *Algorithm Design* (Kleinberg & Tardos), Ch. 12; CC98 易错陷阱（MDST 势函数构造）

## 1 基本框架与终止性条件

局部搜索从一个可行解 $S$ 出发，在预先定义的**邻域** $N(S) = \{S' : S' \sim S\}$ 中反复寻找**严格更优**的邻居替换当前解，直到无更好邻居为止（**局部最优解**）。

![局部最优 vs 全局最优与能量势垒示意图](assets/12/local_vs_global.svg)

*图 12.1　纯粹“下坡”的梯度下降法容易陷在局部谷底，需要扩大邻域或模拟退火才能越过势垒*

**保证局部搜索必然终止的两大前提**（缺少任一条都可能死循环！）：

1. **可行解空间有限**（如连续函数 $f(x)=x^2$ 每次减半永不停止）；
2. **每步目标值严格改善**（等值移动可能导致环路）。

> **核心痛点**：**“一定终止” $\neq$ “多项式时间终止”！** 因为可行域往往有指数多个解，势函数的单调步数可能是 $O(W)$（伪多项式）甚至 $O(2^n)$。

---

## 2 顶点覆盖、Metropolis 与模拟退火

### 2.1 删点局部搜索的反例

对无向图 $G=(V, E)$ 的顶点覆盖问题，取初始解 $S = V$，邻域定义为“删去一个顶点后仍能覆盖全部边”（等价于该顶点所有邻居都在 $S$ 中）。

- 扫描一轮即终止，总时间 $O(|V| + |E|)$；
- **星形图致命反例**：中心连接 $r$ 个叶子。若先删叶子得大小 **`1`**（最优）；若不小心**先删中心**，则 $r$ 个叶子一个都删不了，得到大小 **`r`**！因此单纯删点局部搜索**没有任何常数近似比**！

### 2.2 Metropolis 算法与模拟退火 (Simulated Annealing)

允许搜索**暂时变差**（例如在星形图里先把中心“加回来”），以逃离糟糕的局部最优。把目标值视作能量 $E(S)$，在温度 $\theta = kT > 0$ 下，能量变化 $\Delta = E(S') - E(S)$：

- 若 $\Delta \le 0$（更好或相等）：以概率 **$1$** 接受；
- 若 $\Delta > 0$（变差）：以 Boltzmann 概率 **$e^{-\Delta / \theta}$** 接受！

**细致平衡（Detailed Balance）与平稳分布**：在对称提议 $q(S, S') = q(S', S)$ 且每步 $1/2$ 概率原地停留（惰性）下，Boltzmann 分布 $\pi_\theta(S) = \dfrac{e^{-E(S)/\theta}}{Z_\theta}$ 满足：

$$
\pi_\theta(S)P(S, S') = \frac{q(S, S')}{2Z_\theta}\min\!\left\{e^{-E(S)/\theta},\; e^{-E(S')/\theta}\right\} = \pi_\theta(S')P(S', S)
$$

因此长期访问分布收敛到 $\pi_\theta$（低温时极大概率停留在低能量全局最优附近）。若提议不对称，则改用 **Metropolis–Hastings** 接受率 $\min\!\left\{1,\; e^{-\Delta/\theta}\frac{q(S',S)}{q(S,S')}\right\}$。

**模拟退火**：引入逐步降温的温度表 $\theta[t] = \theta_0 \alpha^{\lfloor(t-1)/b\rfloor}$（$0 < \alpha < 1$），**高温阶段广域探索越过势垒，低温阶段精细收敛至低能量解**。

---

## 3 旅行商问题：Held–Karp 精确 DP 与 2-opt 邻域

### 3.1 Held–Karp 精确动态规划（顺带补全 DP 专题！）

固定从城市 `1` 出发，记 $D[S, j]$ 为“从 `1` 出发、恰好访问集合 $S \subseteq \{2,\dots,n\}$ 中各点一次并停在 $j \in S$”的最短路径：

$$
D[\{j\}, j] = w(1, j), \qquad D[S, j] = \min_{k \in S \setminus \{j\}}\big\{D[S\setminus\{j\}, k] + w(k, j)\big\}
$$

- **复杂度**：状态数 $(n-1)2^{n-2}$，转移 $O(n)$，总时间 **$O(n^2 2^n)$**（远优于暴力枚举 $O(n!)$）。

### 3.2 2-变换（2-opt Move）

无向回路删去 1 条边只能原样接回；至少同时**删去两条不相邻的边** $(p_i, p_{i+1})$ 与 $(p_j, p_{j+1})$（$i < j$），然后**交叉重连**为 $(p_i, p_j)$ 与 $(p_{i+1}, p_{j+1})$（本质上是**翻转子段 $p[i+1..j]$**）：

![TSP 2-opt 合法与非法重连示意图](assets/12/tsp_2opt.svg)

*图 12.2　删去两条不相邻边后只有一种合法重连方式保持单一哈密顿回路，另一种会分裂成两个独立环*

- **代价增量**（只需算 4 条边！）：

$$
\Delta = w(p_i, p_j) + w(p_{i+1}, p_{j+1}) - w(p_i, p_{i+1}) - w(p_j, p_{j+1})
$$

- 每轮检查 $O(n^2)$ 对边；若执行 $t$ 次改进，总时间 $O(n^2(t+1))$（仍无多项式步数上界保证）。

---

## 4 Hopfield 神经网络的稳定构型与势函数法

**模型**：无自环无向图 $G=(V, E)$，边权 $w_e \in \mathbb{R}\setminus\{0\}$（可正可负），顶点状态 $s_u \in \{-1, +1\}$：

- **好边（Good Edge）**：$w_{uv} s_u s_v < 0$（负权希望同号，正权希望异号！）；否则为**坏边（Bad Edge）**；
- **满意节点（Satisfied）**：与 $u$ 相连的好边权重绝对值之和 $g_u \ge$ 坏边绝对值之和 $b_u$（即 $h[u] = \sum_{v\in N(u)} w_{uv}s_u s_v = b_u - g_u \le 0$）；
- **稳定构型（Stable Configuration）**：**所有节点同时满意**。

**状态翻转算法（State-flipping）**：只要存在不满意节点 $u$，就翻转 $s_u \leftarrow -s_u$。

**势函数严格终止性证明（期末必背！）**：定义好边总权重：

$$
\Phi(S) = \sum_{e \text{ is good}} \lvert w_e \rvert, \qquad W = \sum_{e \in E} \lvert w_e \rvert
$$

1. 显然有界：$0 \le \Phi(S) \le W$；
2. 每次翻转不满意节点 $u$，仅改变与 $u$ 相连的边（好变坏、坏变好），增量严格为正：

$$
\Phi(S') - \Phi(S) = b_u - g_u = h[u] > 0
$$

3. 因此同一构型绝不重复出现！
   - **任意实数边权**：至多翻转 **$2^n - 1$** 次必停；
   - **整数边权**：每次至少 $+1$，至多翻转 **$W = \sum |w_e|$** 次必停！
4. **任何单点翻转局部极大值都是稳定构型**（故任意 Hopfield 网络**必存在**稳定构型）。*注：能否在与 $W$ 无关的多项式时间内找到稳定构型仍是开放问题（属 PLS 类）。*

---

## 5 最大割问题 (Maximum Cut)

给定正权无向图 $G=(V, E)$，求顶点二分 $(A, B)$ 最大化跨割边总权 $w(A, B) = \sum_{u\in A, v\in B} w_{uv}$。

- **与 Hopfield 的联系**：令 $A$ 中点为 $-1$、$B$ 中点为 $+1$，所有边权为正，则 **MAX-CUT 恰是全正权 Hopfield 网络的特例**！状态翻转直接最大化 $w(A, B) = \Phi(S)$。

### 5.1 局部最优就是 2-近似！（必会证明）

**定理 12.1**：若单点翻转局部最优划分为 $(A, B)$，全局最优割为 $\text{OPT}$，则：

$$
w(A, B) \ge \frac{1}{2}W \ge \frac{1}{2}\,\text{OPT}
$$

<details markdown="1">
<summary>点击展开：MAX-CUT 单点翻转 2-近似三行证明</summary>

对任意 $u \in A$，把它移到 $B$ 不会增加割权，说明它连向 $A$ 内部的总权 $\le$ 连向 $B$ 的总权：

$$
\sum_{v\in A} w_{uv} \le \sum_{v\in B} w_{uv}
$$

对所有 $u \in A$ 求和，注意 $A$ 内部每条边被计算了**两次**：$2I_A \le w(A, B)$。同理对所有 $u \in B$ 求和得 $2I_B \le w(A, B)$。因此：

$$
\text{OPT} \le W = I_A + I_B + w(A, B) \le \frac{w(A,B)}{2} + \frac{w(A,B)}{2} + w(A, B) = 2w(A, B)
$$

</details>

### 5.2 大改进翻转（Big-Improvement-Flip）：真正的多项式时间 $(2+\varepsilon)$-近似

因为普通翻转可能耗 $O(W)$ 步（非多项式），规定仅当某次翻转能使割权至少提升 **$\dfrac{\varepsilon}{n} w(A, B)$** 时才接受！

- **近似比**：停止时每点 $u\in A$ 满足 $\sum_{v\in A}w_{uv} \le \sum_{v\in B}w_{uv} + \frac{\varepsilon}{n}w(A,B)$，求和得 $2I_A \le (1+\varepsilon)w(A,B)$，最终 $\text{OPT} \le W \le \mathbf{(2 + \varepsilon)w(A, B)}$。
- **步数上界**：每翻转 $\lceil n/\varepsilon \rceil$ 次割权至少翻倍（因 $(1+\varepsilon/n)^{n/\varepsilon} \ge 2$），故总步数为 **$O\!\left(\frac{n}{\varepsilon}\log W\right)$**（若初始化选度权最大单点作 $A_0$，则 $w(A_0, B_0) \ge 2W/n$，步数进一步压到与 $W$ 无关的 **$O\!\left(\frac{n}{\varepsilon}\log n\right)$**！）。

### 5.3 经典结论与 Kernighan–Lin (K-L) 启发式

- **重要理论里程碑**（`ADS12LocalSearch_TS.ppt` Slide 17）：
  - `[Sahni-Gonzales 1976]`：2-近似算法；
  - `[Goemans-Williamson 1995]`：半定规划（SDP）**1.1382-近似**（$1/0.878$）；
  - `[Håstad 1997]`：除非 $P = NP$，**不存在 $17/16$-近似算法**。
- **K-L 启发式**（平衡扩大邻域与搜索开销）：每轮分 $n$ 步，每次在**未标记**顶点中选当前收益最大（允许暂时变负！）的一个翻转并标记，产生候选序列 $(A_1,B_1),\dots,(A_{n-1},B_{n-1})$，最后取其中最好的一步作为本轮移动！

> **CC98 期末难题提醒（MDST 势函数构造）**：局部搜索选择题常问“以下哪个函数可以作为算法终止性的势函数”。检验法则只有两条：① **值域有界**；② **每次合法操作后严格单调变化**。遇到反例题时，构造**“一个极高阶中心节点挂大量叶子节点”**的星形/菊花图，往往能一招击破错误势函数！
