我们已经正确实现了 
1. $H\ket{\psi_{nk}}$： @src/H_psi/hamiltonian_callable.cpp 
2. $H^\alpha \ket{\psi_{nk}} := \frac{\partial H}{\partial k_\alpha} \ket{\psi_{nk}}$ ：@src/H_psi/hamiltonian_gradient.cpp

借由此，现在已经可以计算 $\frac{\partial \varepsilon_{nk}}{\partial k_\alpha}$: @test/H_psi/test_hgrad_eigen_fd.cpp 

接下来，我们来完成计算 $\psi_{nk}^\alpha := \frac{\partial \psi_{nk}}{\partial k_\alpha}$ 的代码。其中 $\psi_{nk}$ 是非简并态，我们在这里把它当作 WG 文件中的平面波系数向量。

$$
\hat P_{n} := \ket{\psi_{n}}\bra{\psi_{n}};\quad \hat Q_n :=1-P_n
$$


$\psi_{nk}^\alpha$ 的线性方程是
$$
(\hat{H}-\varepsilon_n)  \ket{\hat Q\psi_{n}^\alpha} = \hat Q \hat H^\alpha \ket{\psi_{n}}
$$

$\ket{\hat Q\psi_{n}^\alpha}$ 可以直接从上面的表达式解出
$$
\ket{\hat Q\psi_{n}^\alpha} = \sum_{n',n'\ne n} \frac{ \bra{\psi_{n'}} \hat H^\alpha \ket{\psi_{n}}}{\varepsilon_{n'}-\varepsilon_{n}} \ket{\psi_{n'}}
$$
然而这个表达式中包含无穷个 $n'$. 随着 $n'$ 增加, 该表达式收敛很慢, 同时计算大量的 $\ket{\psi_{n'}}$ 也非常昂贵. 

另一个解法是用共轭梯度下降法直接直接解上述线性方程. 然而当包含 $n'<n$ 的态时, 该方程并非正定方程, 不能使用共轭梯度下降.

处理方法是, 
$$
\hat P_{<n} := \sum_{n'<n}\ket{\psi_{n'}}\bra{\psi_{n'}};\quad \hat Q_{<n} :=1-P_{<n}
$$
对于 $n'<n$, 采用直接解出的表达式; 对于 $n'>n$, 解线性方程
$$
(\hat{H}-\varepsilon_n)  \ket{\hat Q_{<n} \psi_{n}^\alpha} = \hat Q_{<n} \hat H^\alpha \ket{\psi_{n}}
$$


---

## 2026-09-06 非局域项性能优化（sf 去 k 化 + 投影子缓存 + 相位提取）

背景：`ideas.md` 记录了 Gradient/H|ψ⟩ 的 `operator()` 每次调用（矩阵元 workload 下每 band 一次）都重建 β/β′ 插值表和结构因子。本次实施并实测，发现原归因不准，遂追加了更有效的优化。

### 修改内容

1. **StructureFactor 去 k 化**（@src/H_psi/structure_factor.cppm）：新增 `operator()(g)`（无 k 部分 $S_g = e^{-i2\pi g\cdot\tau}$，Separable 模式下纯查表零 exp）与 `k_phase(k)`（单独的 k 相位）。依据：KB 矩阵元 $\langle G+k|V_{NL}|G'+k\rangle = \sum_a e^{-i2\pi(G-G')\tau_a} f(G)\lambda f(G')$ 中 k 相位完全抵消（bra/ket 投影子相位成对；τ-平移不变性同时消去梯度 product-rule 中的 ∂S/∂k 项）。同 k 点算符作用（H|ψ⟩、梯度、Hessian）只需 S_g；跨 k 矩阵元（e-ph、微扰论有效质量）只需相位**比值** $e^{-i2\pi(k_2-k_1)\tau_a}$，由 `k_phase` 组合。
2. **投影子缓存**（@src/H_psi/hamiltonian.cppm + 三个 hamiltonian_*.cpp）：`Gradient::Callable` 与 `Callable` 在 `set_ikpt` 中预构建 per-type 的 β/β′/β-over-q 表和 per-atom 的 S_g 值（无 k 查表），`operator()` 直接读缓存。guard（`current_ikpt` 检查）保证缓存一致性。
3. **相位提取重写**（两个 operator() 的非局域部分）：利用 $p = f\cdot S$、$\partial p/\partial k_\alpha = g_\alpha\cdot S$（$f=\beta\,Y_{lm}$ 为实形状因子、$g_\alpha$ 为其实梯度；符号 B 留给 NCPP 的 KB 系数矩阵 $B_{ij}$——$\lambda$ 即由其对角化得到），每原子算一次相位旋转波函数 `psi_rot` $= S^*\psi$（命名避开 χ——该符号留给 Vanderbilt 赝势理论中的残量 $\chi = (\epsilon-T-V)|\phi\rangle$ 及 UPF 的赝波函数），G 循环全部化为实数×复数的逐分量运算，相位 S 只在每原子收尾乘回一次。避开 `std::complex` complex×complex 乘法的 C99 Annex-G NaN 回退（标量、阻碍向量化）。

### 实测（test-hgrad-momentk，2 k 点 × 26 band）

| 版本 | Debug 总时长 | 说明 |
|------|------------|------|
| 优化前 | 6.05 s | 基线 |
| +sf/β 缓存 | 5.68 s | 仅 ~6%，原 ideas.md 归因（19/20 s）不成立 |
| +单次求值、β/q 表 | ~4.5 s | |
| +相位提取 | **2.97 s**（gradient 5.07→2.48 s） | Debug 下 ~2× |
| Release（-O3） | **0.22 s** | `cmake -B build-release -DCMAKE_BUILD_TYPE=Release` |

残差不变（~2.4e-3，与 PWmat 交叉验证），23/23 测试通过（Debug 与 Release）。

### 教训

- ideas.md 的"19/20 s 在 sf"是推断而非实测；真实分布：gradient operator() 本体占 5.07/6.05 s，其中 sf+β 重建仅 ~0.35 s。
- **默认构建目录是 Debug（`-g` 无优化）**，性能问题务必先确认 `CMAKE_BUILD_TYPE`。

### 追加：set_ikpt 缓存命中跳过重建

`Callable::set_ikpt` 与 `Gradient::Callable::set_ikpt` 原先无条件 clear+重建投影子缓存；现在用哨兵成员 `cached_ikpt_`（初值 −1，仅在完整重建后赋值，异常安全）判断命中——同 k 重绑定只重绑 GKK（`loadKPoint` 内部自有 fast path）并跳过 Ylm reinit 与缓存重建。现有调用方均为"每 k 构造一次"，行为不变；本改动面向 band 外层循环 / 防御性重绑定等未来用法。注意不能用 `ikpt_` 做命中键（构造函数在首次 `set_ikpt` 前已赋值 `ikpt_`）。23/23 测试通过。

### 追加：生命周期门控 + epoch 失效（loadXxx → finalize → 算符服务）

在与用户讨论后确定的设计：`set_ikpt` 升级为**无条件"与 parent 当前状态重同步"入口**，配套两级机制：

- `finalized_` 门：每个 `loadXxx()` 清除，`finalize()` 成功结尾置位；`at_k()`/`set_ikpt()`/`operator()` 未定版即抛异常。"loadXxx → finalize → 使用"成为唯一合法路径。
- `epoch_` 数据代：仅当加载阶段被（重）打开后的 finalize 自增（无 load 介入的重复 finalize 不自增，避免虚假失效）；Callable 在重建后快照 `epoch_at_build_`，守卫与命中键均比对。

失效矩阵：k 指针被切走 → 守卫抛、`set_ikpt(同k)` 命中缓存只重绑；loadXxx 未 refinalize → 服务直接拒绝；loadXxx + refinalize → 守卫抛、`set_ikpt(同k)` 检测换代自动重建。test_hamiltonian 新增 5b 节覆盖全部场景（含"重复 finalize 不失效"性质），23/23 通过。设计细节见 `docs/design/hamiltonian.md` 的 finalize() 一节。

---

## 2026-09-07 sf 缓存回退：去物化 + StructureFactor 无分支组合

背景：上一条目新增的 `sf_cache_`（`[ityp][atom][ig]` 的 S_g 物化值）经评估收益不抵成本——sf 物化对总时长贡献仅占实测 6% 缓存收益的一小部分（大头是 β 样条插值），却占用 natoms×ng×16 B 内存。去掉物化，回归 Separable 现场组合。

### 修改内容

1. **StructureFactor 无分支组合**（@src/H_psi/structure_factor.cppm）：Separable 求值原为 `p_x_[ix]*p_y_[iy]*p_z_[iz]`（两次 `std::complex::operator*`，各带 C99 Annex-G NaN 分支），改为显式实数分量两步组合（~12 FLOP，无分支、可向量化，有限输入下逐位等值）。曾考虑"g·τ 内积 + 单次复数 exp"方案，但复数 exp = cos+sin+范围归约+特例检查，比复数乘法更慢（等价于 `CacheMode::None`），弃用——复数乘法慢的是 Annex-G 分支，不是算术量。
2. **去 sf 物化**（@src/H_psi/hamiltonian.cppm + hamiltonian_callable/gradient.cpp）：`sf_cache_` 删除；`operator()` 的 psi_rot 与收尾 fold-back 逐 ig 现场组合 S_g。fold-back 顺带从 `std::complex` 乘法改为实数分量写法（原实现仍带 Annex-G 分支）。β/β′/βq 表维持缓存不变。

### 追加：sf 缓存状态全部移除

初版实现保留了 per-atom `StructureFactor` 对象（`set_ikpt` 构建三条 1D 表）。复核后进一步移除：`operator()` 每原子现场构造 `StructureFactor`（≈3×(n_i+8) 个 exp/原子/调用），hamiltonian.cppm 接口单元随之不再 import `H_psi.structure_factor`，Callable 中与 sf 相关的缓存状态与 epoch 覆盖面归零——sf 每次现读 parent 数据，自动一致。

### 实测（test-hgrad-momentk）

| 构建 | 改动前 | 去物化（保留 per-atom 表） | 全部移除（最终） |
|------|--------|--------------------------|------------------|
| Debug | 3.14 s | 3.24 s | 3.25–3.28 s |
| Release（-O3） | 0.21–0.22 s | 0.21–0.23 s | 0.21–0.22 s |

残差与改动前逐位一致（max 2.5e-03，fitted c = 1.0005）——验证无分支组合数值等价；Release 下现场组合的代价不可测。23/23 测试通过（Debug 与 Release）。
