# Chapter 14: Parallel Algorithms（并行算法）

!!! abstract
    Advanced Data Structures and Algorithm Analysis (ADS) | 第十四章综合笔记

    参考：

    - Course Slides `ADS14Parallel_Stu.ppt`: *Parallel Algorithms*
    - 学长讲义 `wyy讲义/并行算法.pdf`
    - Uzi Vishkin, *Thinking in Parallel* (2010)

## 1 并行计算模型：PRAM 与加速比定律

### 1.1 并行层次与 PRAM 共享内存冲突模型

并行分为指令级（ILP：流水线/VLIW）、数据级（DLP：SIMD）、线程级（TLP：多核/SMT）。理论分析采用 **PRAM（Parallel Random Access Machine）** 共享内存模型：所有处理器共享统一内存，单位时间读写/运算。

按**读写冲突处理规则**分为三类（能力依次增强）：

![PRAM 三种读写冲突模型示意图](assets/14/pram_conflict_models.svg)

*图 14.1　PRAM 内存冲突处理模型：`EREW ⊂ CREW ⊂ CRCW`（写冲突规则按 `Common ⊂ Arbitrary ⊂ Priority` 依次变强）*

- **EREW**：同一步内同一单元**既不能并发读，也不能并发写**；
- **CREW**：允许并发读，写入必须互斥；
- **CRCW**：允许并发读与并发写，冲突解决三规则：
  - **Common**：仅当所有并发写入的值**完全相同**时合法；
  - **Arbitrary**：随机保留其中一个写入值（算法必须对任意选择都正确）；
  - **Priority**：保留**处理器编号最小/优先级最高**者写入的值。

### 1.2 三大加速比定律（讲义重点！）

定义加速比 $S(p) = \dfrac{T_1}{T_p}$：

| 定律 | 假设 | 加速比公式 | 极限行为 |
| :--- | :--- | :--- | :---: |
| **Amdahl 定律** | **问题规模固定**，串行占比 $f$ | $S(p) = \dfrac{1}{f + (1-f)/p}$ | $p\to\infty$ 时上限 **$1/f$** |
| **Gustafson 定律** | **扩大问题规模**（串行时间 $f_1$ 固定，并行时间随 $p$ 扩展） | $S(p) = \dfrac{f_1 + p f_2}{f_1 + f_2}$ | 可随 $p$ 线性增长 |
| **Sun–Ni 定律** | 内存受限扩展（并行工作放大 $G(p)$ 倍） | $S(p) = \dfrac{f + (1-f)G(p)}{f + (1-f)G(p)/p}$ | $G(p)=1\to$ Amdahl；$G(p)=p\to$ Gustafson |

---

## 2 Work–Depth (WD) 表示法与 Brent 定理

直接绑定具体处理器编号写 PRAM 代码非常繁琐。**Work–Depth（WD）表示法**只描述每个时间步并行做哪些事：

- **工作量 $W(n)$（Work）**：全部操作总数（$= T_1$）；
- **深度 $D(n)$（Depth / Span）**：DAG 上最长依赖链（关键路径）长度（$= T_\infty$）。

**定理 14.1（Brent 定理 / WD-presentation Sufficiency Theorem）**：一个工作量为 $W(n)$、深度为 $D(n)$ 的 WD 算法，可以用任意 $p$ 个处理器（保持相同 CRCW 写规则）在如下时间界内模拟执行：

$$
\frac{W(n)}{p} \le T_p(n) \le \frac{W(n) - D(n)}{p} + D(n) = O\!\left(\frac{W(n)}{p} + D(n)\right)
$$

*(由此可知：要实现“**工作最优（Work-optimal）**”，目标是让 $W(n)$ 与最优串行时间同阶，同时尽可能压低深度 $D(n)$！)*

---

## 3 五大经典并行范式（期末必背复杂度表！）

### 3.1 范式一：平衡二叉树 — 求和与前缀和 (Prefix-Sums)

1. **求和（Summation）**：建高度 $H = \log_2 n$ 的平衡二叉树，自底向上 $B(h, i) = B(h-1, 2i-1) + B(h-1, 2i)$。
   - 仅需 **EREW**，$W(n) = O(n)$，$D(n) = O(\log n)$。
2. **前缀和（Prefix-Sums）**：求全部 $S[k] = \sum_{j=1}^k A[j]$。在自底向上算出 $B(h, i)$ 后，再**自顶向下**计算节点前缀和 $C(h, i) = \sum_{j=1}^{i\cdot 2^h} A[j]$：
   - 若 $i = 1$：$C(h, 1) = B(h, 1)$；
   - 若 $i$ 为**偶数**（父的右孩子，与父共享最右叶）：$C(h, i) = C(h+1, i/2)$；
   - 若 $i > 1$ 为**奇数**（父的左孩子，补上左边父前缀）：$C(h, i) = C(h+1, (i-1)/2) + B(h, i)$。

![平衡二叉树并行前缀和示例](assets/14/prefix_sum_tree.svg)

*图 14.2　数组 `(1, 1, 2, 3, 6, 2, 0, 1)` 的并行求和与前缀和：圆内为自底向上 $B(h,i)$，方括号为自顶向下 $C(h,i)$*

- **复杂度**：分开执行偶/奇位置即可避免并发读，故仅需 **EREW**，**$W(n) = O(n),\; D(n) = O(\log n)$**（工作最优！）。

### 3.2 范式二：划分范式 — 并行归并 (Parallel Merging)

合并有序数组 $A[1..n]$ 与 $B[1..m]$（总长 $L = n+m$）：

- **Ranking 归约**：若已知每个 $A[i]$ 在 $B$ 中的排名 $\text{RANK}(i, B)$ 及反之，则只需 **$O(1)$ 时间、$O(L)$ 工作量** 写入 $C[i + \text{RANK}(i, B)] = A[i]$ 和 $C[j + \text{RANK}(j, A)] = B[j]$！
- **朴素并行二分 Ranking**：对全部 $L$ 个元素并行二分 $\implies W = O(L\log L)$（不够好！）, $D = O(\log L)$。
- **划分优化（`PartitionMerge`）**：每隔 **$b = \lceil \log_2 L \rceil$** 项挑选一个分界元素（共 $O(L / \log L)$ 个）：
  1. 只对这些分界元素并行二分查找排名：$W = O\!\left(\frac{L}{\log L}\cdot\log L\right) = O(L)$，$D = O(\log L)$；
  2. 每个分界元素负责的局部归并段最多含 $2b$ 个元素，各段并行顺序归并：$W = O(L)$，$D = O(b) = O(\log L)$。

![划分范式并行归并示意图](assets/14/parallel_merge_partition.svg)

*图 14.3　每隔 $b = \log L$ 选出分界元素，同时兼顾线性总工作量与对数深度*

- **复杂度**：**CREW**，**$W(L) = O(L),\; D(L) = O(\log L)$**（工作最优！）。

### 3.3 范式三：双对数范式 — 寻找最大值 (Maximum Finding)

先看两个极端：

- **二叉树取 max**：$W = O(n),\; D = O(\log n)$（EREW）；
- **全两两比较**（每个元素配标记 `B[i]=0`，若输给别人则置 `1`，**Common CRCW**）：**$D = O(1)$**，但 **$W = \Theta(n^2)$**！

**双对数递归（Doubly-logarithmic Paradigm）**：把长为 $n$ 的数组分为 $\sqrt{n}$ 组，每组 $\sqrt{n}$ 项递归求最大值；返回后用“两两比较法”合并这 $\sqrt{n}$ 个最大值（深度 $O(1)$，工作量 $O((\sqrt{n})^2) = O(n)$）！

$$
D(n) = D(\sqrt{n}) + O(1) \implies D(n) = \mathbf{O(\log\log n)}
$$

$$
W(n) = \sqrt{n}\,W(\sqrt{n}) + O(n) \implies W(n) = \mathbf{O(n\log\log n)}
$$

### 3.4 范式四：加速级联范式 — 最优工作量最大值

把前面多余的 $\log\log n$ 因子消掉！

1. 先把数组分成 $n / \log\log n$ 组，每组 $\log\log n$ 项，**组内并行顺序扫描**求最大值：$D = O(\log\log n),\; W = O(n)$（EREW）；
2. 对剩下的 $n / \log\log n$ 个组最大值再调用双对数算法：$D = O(\log\log n),\; W = O\!\left(\frac{n}{\log\log n}\cdot\log\log n\right) = \mathbf{O(n)}$！

总复杂度：**Common CRCW**，**$W(n) = O(n),\; D(n) = O(\log\log n)$**！

### 3.5 随机采样法（`O(1)` 深度、`O(n)` 工作量！）

在 **Arbitrary CRCW** 上实现极高概率常数深度求最大值：

1. 从 $A$ 中随机有放回抽 $n^{7/8}$ 项存入 $B$；
2. 对 $B$ 做**三轮淘汰赛两两比较**求出样本最大值 $M$（每轮工作量均为 $O(n)$：第 1 轮 $n^{3/4}\cdot(n^{1/8})^2=n$，第 2 轮 $n^{1/2}\cdot(n^{1/4})^2=n$，第 3 轮 $(n^{1/2})^2=n$！）；
3. 清空 $B$ 填满 $M$；让所有**大于 $M$ 的元素**各自随机选一个位置写入 $B$（冲突按 Arbitrary），再做一次三轮比较输出最大值。

- **定理**：以极高概率 **$1 - O(n^{-3/8})$**（即失败概率 $\le e^{-n^{1/8}} + n^{-3/8}$）在 **$D(n) = O(1),\; W(n) = O(n)$** 内找到真最大值！

### 全章复杂度速查总表（期末选择必背！）

| 问题 / 算法 | PRAM 模型 | 工作量 $W(n)$ | 深度 $D(n)$ |
| :--- | :---: | :---: | :---: |
| 求和 / 前缀和（平衡二叉树） | **EREW** | $O(n)$ | $O(\log n)$ |
| 并行归并（朴素二分 Ranking） | CREW | $O(L\log L)$ | $O(\log L)$ |
| **并行归并（划分优化）** | **CREW** | **$O(L)$** | **$O(\log L)$** |
| 最大值（二叉树） | EREW | $O(n)$ | $O(\log n)$ |
| 最大值（全两两比较） | Common CRCW | $\Theta(n^2)$ | $O(1)$ |
| 最大值（双对数范式） | Common CRCW | $O(n\log\log n)$ | $O(\log\log n)$ |
| **最大值（加速级联范式）** | **Common CRCW** | **$O(n)$** | **$O(\log\log n)$** |
| **最大值（随机采样）** | **Arbitrary CRCW** | **$O(n)$** | **$O(1)$ (w.h.p.)** |

---

## 4 分布式框架简介：MapReduce

用于海量数据集集群处理的编程模型（Dean & Ghemawat, 2004）：

- **`Map`**：每台机器并行处理分片文档，输出中间键值对 `(key, value)`（如词频统计输出 `(word, 1)`）；
- **`Shuffle`（框架自动完成）**：按 `hash(key) mod R` 将相同 `key` 的所有值汇集并排序发送到同一台 Reduce 节点；
- **`Reduce`**：对每个 `key` 的值列表聚合（如相加得到总词频）；
- **容错机制**：主节点监控心跳，失效任务自动重试（幂等性确保结果不重不漏）。
