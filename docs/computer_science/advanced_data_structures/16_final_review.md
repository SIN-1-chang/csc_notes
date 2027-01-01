# 期末总复习、复杂度速查表与 CC98 易错陷阱

!!! abstract
    Advanced Data Structures and Algorithm Analysis (ADS) | 全课程总复习速查手册

    融合：陈越官方 PPT (`ADS00–ADS15`) + 课堂板书 (`ADS26W1C–W15`) + `wyy讲义` + CC98 历年高分经验帖

## 1 考试形式与抢分策略（CC98 2022–2026 汇总）

- **考试方式**：**PTA 上机闭卷**，**不能带书或 A4 纸**（与数分/数值分析不同，务必考前强化记忆核心结论与代码细节！）。
- **硬性斩杀线**：往年多为 **40 分**（部分学期/教学班调为 **35 分**）。
- **题型分布**：**约 90% 理论客观题 + 程序填空题**（判断 / 单选 / 程序填空），**代码编程/函数题仅占约 8–10 分**。
- **复习优先级**：
  1. **保底防斩杀（Ch 01–09）**：树/堆旋转与势能、二项队列代码填空、DP 状态转移、主定理与贪心反例——这部分最稳拿分！
  2. **拉分关键（Ch 10–15）**：NP 归约方向、近似比常数与紧例、局部搜索势函数与 `2-approx`、秘书问题 `1/e`、PRAM `W/D` 表、外部排序趟数与双缓冲。
  3. **代码必看**：逐页通读陈越官方 PPT 中的 C 代码（尤其是 **AVL 旋转、左式堆 `Merge`、二项队列 `Merge` 的 `Carry`、回溯剪枝、外部排序双缓冲**）。

---

## 2 高级数据结构复杂度总表（Ch 01–05）

| 数据结构 | 查找 | 插入 | 删除 | 合并 (`Merge`) | 关键性质 / 旋转次数 |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **AVL 树** | $O(\log N)$ | $O(\log N)$ | $O(\log N)$ | — | 树高 $\approx 1.44\log_2 N$；插入 $\le 2$ 旋，**删除 $O(\log N)$ 旋** |
| **Splay 树** | 摊还 $O(\log N)$ | 摊还 $O(\log N)$ | 摊还 $O(\log N)$ | — | 单次最坏 $O(N)$；`zig-zag` / `zig-zig`；势能 $\sum\log S(x)$ |
| **红黑树** | $O(\log N)$ | $O(\log N)$ | $O(\log N)$ | — | 树高 $\le 2\log_2(N+1)$；插入 **$\le 2$ 旋**，删除 **$\le 3$ 旋** |
| **B+ 树（$M$ 阶）** | $O(\log N)$ | $O(M\log_M N)$ | $O(M\log_M N)$ | — | 磁盘 I/O $O(\log_M N)$；**数据仅在叶子**且链表串联 |
| **左式堆 (Leftist)** | 查最小 $O(1)$ | $O(\log N)$ | 删最小 $O(\log N)$ | **最坏 $O(\log N)$** | 右路径长 $r \le \lfloor\log_2(N+1)\rfloor$；存 `Npl` |
| **斜堆 (Skew)** | 查最小 $O(1)$ | 摊还 $O(\log N)$ | 摊还 $O(\log N)$ | **摊还 $O(\log N)$** | 无需存 `Npl`，合并时**无条件交换左右子** |
| **二项队列 (Binomial)** | 查最小 $O(\log N)$ | **摊还 $O(1)$** | $O(\log N)$ | **$O(\log N)$** | $B_k$ 有 $2^k$ 个节点；合并等价二进制加法 |

---

## 3 高级算法与核心结论速查（Ch 10–15）

### 3.1 近似算法近似比一览

| 问题 | 算法 | 近似比 / 竞争比 | 下界（除非 $P=NP$） |
| :--- | :--- | :---: | :---: |
| 负载均衡（Makespan） | Graham 列表调度 | **$2 - 1/m$**（紧） | NP-Hard ($m\ge 2$) |
| 负载均衡（Makespan） | LPT（降序列表调度） | **$4/3 - 1/(3m)$**（紧） | — |
| 装箱（Bin Packing） | Next Fit / Worst Fit | 渐近 **$2$**（$\le 2M-1$） | 在线 **$\ge 5/3$** |
| 装箱（Bin Packing） | First Fit / Best Fit | 渐近 **$1.7$** | 离线多项式 **$\ge 3/2$** |
| 装箱（Bin Packing） | **FFD（降序）** | 绝对 **$3/2$**，渐近 **$11/9$** | — |
| 0-1 背包 | 密度贪心 vs 最大单件 | **$2$** | 无 |
| 0-1 背包 | 缩放价值 DP | **FPTAS**: $O(n^3/\varepsilon)$ | — |
| $k$-中心点 | 最远点优先 / Greedy-2r | **$2$** | **$< 2$ 不存在** |
| 度量 TSP | 倍树 / Christofides | **$2$** / **$3/2$** | 一般 TSP 无常数近似 |
| 集合覆盖 | 贪心最小平均代价 | **$H_d \le 1 + \ln d$** | — |
| MAX-CUT | 单点翻转局部搜索 | **$2$**（大改进 $2+\varepsilon$） | **$< 17/16$ 不存在** |

### 3.2 并行算法 `W / D` 与外部排序公式一览

- **并行算法**：
  - 前缀和（平衡二叉树）：**EREW**，$W=O(n),\; D=O(\log n)$；
  - 并行归并（划分 $b=\log L$）：**CREW**，$W=O(L),\; D=O(\log L)$；
  - 最大值：双对数 $O(n\log\log n)/O(\log\log n)$ → 加速级联 **$O(n)/O(\log\log n)$（Common CRCW）** → 随机采样 **$O(n)/O(1)$ w.h.p.（Arbitrary CRCW）**。
- **外部排序**：
  - $k$-路平衡归并（$2k$ 磁带）：总趟数 **$1 + \lceil\log_k r_0\rceil$**；
  - $k$-路双缓冲块数：**$2k + 2 = 2(k+1)$**；
  - $k$-路多相归并磁带数：**$k + 1$**（$k$ 阶广义斐波那契分布，注意 $\gcd$）；
  - 替换选择随机平均顺串长：**$2m$**（第 1 段 $m=1$ 时为 $e-1$）。

---

## 4 CC98 历年高频失分陷阱清单（考前必过一遍！）

1. **二项队列 `Merge` 代码填空坑**：`case 3` / `case 7` 等进位分支里极易写漏 `Carry = CombineTrees(T1, T2);` 与 `H1->TheTrees[i] = Carry;` 的顺序！
2. **C 语言位运算优先级陷阱**：`<<`、`>>` 优先级**低于** `+`、`-`（如 `1 << k + 1` 实际是 `1 << (k+1)`！）。
3. **NP 归约方向搞反**：证 $B$ 是 NP-Hard 要从**已知 NPC 问题 $A$ 归约到 $B$（$A \le_P B$）**，不是 $B \le_P A$！
4. **补语言逻辑陷阱**：$A$ 决定 $X \iff$ 翻转输出的 $B$ 决定 $\bar X$；但 **$X \in NP \not\Rightarrow \bar X \in NP$**（只能推 $\bar X \in \text{co-}NP$）。
5. **PPT 已知小笔误**：`ADS02` Slide 3 红黑树高度写 `2ln(N+1)`，严格结论为 **$2\log_2(N+1)$**；Slide 12 说 “best $M$ is 3 or 4” 仅针对**内存**，外存数据库里 $M$ 应匹配磁盘页（数百~数千）。
6. **AVL 删除 vs. 红黑树删除**：只有红黑树删除旋转次数是 $O(1)$（$\le 3$）；**AVL 删除最多 $O(\log N)$ 次旋转**。
7. **局部分析势函数反例**：遇到“下列哪个函数可作为势函数证明终止”选择题时，检查**有界性**和**严格单调性**，常用**“高阶中心挂大量叶子”**的星形图构造反例。
8. **函数/编程题 `#define MAXN 10` 陷阱**：不要拿题目样例上限当真实测试规模；另外务必注意往年曾有突袭考 **AVL 树插入实现**！
9. **秘书问题数字**：观察比例 **$k/N \approx 1/e$**，成功概率 **$\approx 1/e \approx 36.8\%$**。
10. **外部排序趟数**：一定记住加上**生成初始顺串的第 1 趟（`1 + ⌈log_k r_0⌉`）**！

---

## 5 推荐刷题与补充参考（来自 CC98）

- **在线模拟 PTA 刷题站（含 25-26 期末卷及真题）**：<https://escape-victor.github.io/zju-ads-practice/>
- **NoughtQ 的 ADS 笔记（高度拟合陈越 PPT）**：<https://note.noughtq.top/algorithms/ads/>
- **Isshiki 修佬笔记（前半及证明极细）**：<https://note.isshikih.top/cour_note/D2CX_AdvancedDataStructure/>
- **WintermelonC 总结与 PTA 习题详解**：<https://wintermelonc.github.io/WintermelonC_Docs/zju/compulsory_courses/ADS/>
- **zhoutimemachine PTA 平时作业解析**：<https://zhoutimemachine.github.io/note/courses/ads-hw-review/>
- **咸鱼暄按考点整理的历年卷**：[ads_exam_1](https://www.yuque.com/xianyuxuan/coding/ads_exam_1#ilZRY) · [ads_exam_2](https://www.yuque.com/xianyuxuan/coding/ads_exam_2#ilZRY)
