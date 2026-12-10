# Hamiltonian 模块设计与一致性检查架构

## 接口设计

Hamiltonian 作为纯粹的数据综合，通过 `.at_k(ikpt)` 返回内嵌 functor 类 Hamiltonian::Callable，可作为参数传入其他函数。
callable functor 访问/使用 Hamiltonian 中的数据。

此外，还有两个 `Gradient`、`Hessian` 内嵌类，有别于 $H \ket{\psi}$，它们代表操作 $\frac{\partial H}{\partial k_\alpha} \ket{\psi}$、$\frac{\partial^2 H}{\partial k_{\alpha}\partial k_{\beta} } \ket{\psi}$，二者内部也有类似 `at_k` 成员函数返回内嵌 `Callable` 类作为 functor。

### H|ψ⟩ 计算接口

```cpp
auto op = h.at_k(ikpt);      // → Callable
op(psi, hpsi);                // H|ψ⟩
op.set_ikpt(jkpt);            // rebind to a different k-point (reconstructs Ylm)

auto grad = h.gradient();
auto g_op = grad.at_k(ikpt);  // → Gradient::Callable
std::vector<std::complex<double>> dx(ng), dy(ng), dz(ng);
g_op(psi, GradHPsi{dx, dy, dz});  // ∂H/∂k_α|ψ⟩, 一次算全部请求的方向

auto hess = h.hessian();
auto h_op = hess.at_k(ikpt);  // → Hessian::Callable
h_op(psi, HessHPsi{...});     // ∂²H/∂k_α∂k_β|ψ⟩, 一次算全部请求的分量
```

#### Ylm 缓存

`RealSphericalHarmonics` (Ylm) 在 Callable 构造时一次构建并缓存，而非在每次 `operator()` 中重新构造。Ylm 依赖 k 点（`theta/phi` 来自 GKK），因此 Callable 绑定到一个 k 点。`set_ikpt()` 可切换 k 点并触发 Ylm 重建。

Ylm 内部向量预分配到 `ng_max_`（所有 k 点的最大 G 矢量数），使 k 点切换时不触发堆重分配。若无需非局域部分（`psp_features_` 未含 `PSPFeature::Nonlocal`），Ylm 不构造。

#### 非局域投影子缓存

`Callable` 与 `Gradient::Callable` 在 `set_ikpt()` 中预构建与波函数无关、仅依赖 k 点的查表，`operator()`（矩阵元 workload 下每 band 调用一次）直接读取：

- per-type：β(q)、β′(q)、β/q 表（含 q→0 极限 β′(0)），由 `BetaqTables`/`DBetaqTables` 对该 k 点全部 G 的 q 值插值——样条插值是重建成本的大头，故物化。

结构因子**不入缓存**：`operator()` 每原子现场构造 Separable `StructureFactor`（三条 1D 相位表，≈3×(n_i+8) 个 exp），并在 psi_rot 与收尾 fold-back 循环中逐 ig 组合无 k 的 S_g（见下文「k 相位的抵消」）——实测重算（~12 FLOP/ig，无分支）比维持任何缓存状态（物化 `[atom][ig]` 表或跨 band 保管 1D 表）更划算。

guard（`operator()` 入口检查 `current_ikpt() == ikpt_` 与数据代 `epoch_`）保证缓存与 GKK 当前数据一致；`set_ikpt()` 的命中键为 `(ikpt, epoch)` —— 同 k 同代只重绑 GKK 不重建，换 k 或换代才全量重建（见下文 `finalize()` 的生命周期语义）。

非局域求值采用**相位提取**：投影子值 = (实数径向-角度部分) × S，每原子先把波函数旋入原子相位框架（`psi_rot = S*·ψ`，共轭来自左矢 ⟨p| 一侧，收尾乘回的是右矢一侧的 S；命名避开 χ —— 该符号留给 Vanderbilt 赝势理论中的残量函数 χ = (ε−T−V)|φ⟩），G 循环化为实数×复数的逐分量运算（可向量化），相位 S 仅在每原子收尾乘回一次。S 的组合与 fold-back 均为实数分量写法——`std::complex::operator*` 携带 C99 Annex-G NaN 回退（标量分支，阻碍向量化），对有限输入显式实数展开逐位等价。

#### FFT plan 缓存

`FFT3D` plan 在 `finalize()` 中由 canonical FFT 网格维度构造，存储在 Hamiltonian 的 `fft_` 成员中。`Callable::operator()` 通过 `*parent_->fft_` 引用缓存的 plan，避免每次调用时重新分配内部的 `scratch_` vector。

`Callable` 自身还持有一组从 canonical FFT 网格尺寸和非局域投影的 `ng_max` 构造的工作区：完整 FFT 网格、`psi_rot`、`vnl_acc_rot` 与 `beta_ylm`。因此重复处理不同 band 时不再逐次申请/释放这些数组；每次调用只重置 FFT 网格和非局域累加器。工作区属于单个 `Callable`，同一个对象不可并发重入。

`Gradient::Callable` 采用相同的生命周期策略，按 `ng_max` 持有 `psi_rot`、三个方向的 `dvnl_acc_rot` 以及 `beta_ylm/gx/gy/gz` 实数表。它不持有 FFT 网格（局部势对 k 的导数为零）；每次 action 只清零本次请求方向的累加器。


### 数据加载
#### `.loadXxx()` — 逐步加载模式

`Hamiltonian` 采用**逐步加载**（incremental loading）模式，每个数据文件通过独立的 `loadXxx()` 方法加载：

```cpp
auto h = Hamiltonian("path/to/calc");
h.loadGKK("OUT.GKK");   // 加载波函数 G 矢量数据
h.loadWG("OUT.WG");     // 加载波函数系数
h.loadATOM("atom.config");
h.loadNCPP("Al.SG15.PBE.UPF");  // 加载单个赝势（自动检查 Z 冲突）
// ...
```

**设计要点：**

- **路径解析**：相对路径基于构造时指定的 `base_dir` 解析，绝对路径原样使用。调用者无需要 `chdir` 即可加载不同目录的数据。
- **自动一致性检查**：每个 `loadXxx()` 调用末尾自动触发 `checkConsistency()`，验证新加载的数据与已有数据是否来自同一次计算。错误尽早暴露。
- **可选依赖**：部分文件是可选的（如 `VR`、`RHO`），未加载时对应的访问器会抛出异常，但不会影响其他功能。

#### `loadFromDirectory()` — 批量加载

```cpp
auto h = Hamiltonian("path/to/calc");
h.loadFromDirectory();
```

PWmat 的计算结果存放在一个文件夹下，所以也应该可以 load Directory。
按固定顺序加载标准文件，每步之后都触发一致性检查，让检查逐步覆盖更多交叉验证对：

1. `atom.config` → 设定晶格、原子数等基础信息
2. UPF 文件 → 逐个加载，自动检测 Z 冲突（同名元素重复）
3. `OUT.GKK` → 设定 k 网格、FFT 网格、Ecut 等核心参数
4. `OUT.WG` → 波函数系数，验证 nband 等
5. `OUT.VR` → 局域势
6. `OUT.RHO` → 电荷密度
7. `OUT.EIGEN` → 本征值，验证 k 点坐标
8. `OUT.OCC` → 占据数

#### 数据访问

```cpp
auto& gkk = h.gkk();    // 返回 const GKK&
auto& wg  = h.wg();
auto& occ = h.occ();
```

未加载时抛出 `std::runtime_error`。支持通过 `hasGKK()`、`hasWG()` 等查询是否存在。

#### `finalize()` — 后处理初始化与生命周期门控

所有 `loadXxx()` 完成后，应该调用finalize()：
这在语义上很明确；同时以下需求需要在这里计算：

1. ncpp:Betaq 缓存 BetaqTables 构造
2. 因为 loadXxx 的不确定性，有些 Hamiltonian 的成员变量不方便在 load 时初始化，在这里初始化
3. Extended consistency checks

当 `loadXxx()` 重新打开了加载阶段（`finalized_ == false`）时，`finalize()` 会先调用 `checkConsistency()`，重新执行 Part 1/Part 2 轻量检查；其中 lattice 基准值会在此时再次设定/比对，保证 `lattice()`/`cellVolume()` 的可用性建立在已验证的一致数据上。无 load 介入的重复 `finalize()` 不重复这些轻量检查。

**生命周期状态机（`finalized_` + `epoch_`）：**

- 每个 `loadXxx()` 清除 `finalized_`（重新打开加载阶段）；
- `finalize()` 在**成功结尾**置位 `finalized_`，且仅当加载阶段曾被（重）打开时自增数据代计数 `epoch_` —— 无 load 介入的重复 finalize 不自增；
- 算符服务（`at_k()` / `set_ikpt()` / `operator()`）要求 `finalized_ == true`，未定版时抛出带指引的异常。

这样"loadXxx → finalize → 使用算符"成为唯一的合法路径，重载数据无法在 finalize 与算符求值之间悄悄插入。存活于重载之前的 Callable 通过 `(ikpt, epoch)` 二元组感知失效：

| 场景 | Callable 反应 |
|------|--------------|
| GKK 当前 k 点被切走（数据未变） | `operator()` 守卫抛异常；`set_ikpt(同k)` 命中缓存，只重绑 |
| `loadXxx` 后未重新 finalize | `operator()`/`set_ikpt` 抛异常（未定版） |
| `loadXxx` + 重新 finalize（epoch 已变） | `operator()` 守卫抛异常；`set_ikpt(同k)` 检测到换代，自动全量重建 |

epoch 的语义是"Callable 缓存依赖闭包（GKK k 点数据、NCPP 表、原子位置、canonical 网格）的数据代"；`loadVR`/`loadWG`/`loadEIGEN` 虽不在闭包内（operator() 每次现读），但同样参与门控 —— 简单优先，过度失效的代价只是一次重建。



#### checkConsistency 三部分架构

一致性检查分三部分，按计算成本和语义区分：

```
checkConsistency()  ← 每个 loadXxx() 后自动调用
├── Part 1  基准物理量（量级检查，O(1)）
├── Part 2  文件间完整性检查（pair 风格，O(1)）
└── checkConsistencyExtended()  ← 用户按需调用
    └── Part 3  高级计算性检查（FFT/积分，重量级）
```

##### Part 1: 基准物理量（canonical quantities）

**定义**：在多个文件中出现、且应该在 Hamiltonian 层面提供统一接口的物理量。

**判定原则**：如果一个变量出现在多个文件中，且 H|ψ⟩ 计算（Callable／gradient／hessian）需要从某处读取它，那么这个变量就应该进入 Part 1 作为基准值存储在 Hamiltonian 中。内部计算通过 `canonical_*` 访问，而非从 `gkk_`、`atom_` 等文件对象中临时获取。

**机制**：首个加载文件设定基准值，后续文件必须与之匹配。

```cpp
// 错误：直接从文件对象取用（如果它出现在多个文件中）
use(gkk_->meta.lattice);

// 正确：从 Hamiltonian 基准值取用（统一来源）
use(*canonical_lattice_);
```

**当前 Part 1 量集（9 个）：**

| 基准量 | 出现在 | 用途 |
|--------|--------|------|
| `lattice` | GKK, WG, VR, RHO, ATOM | 坐标变换、倒格子构造 |
| `nkpt` | GKK, WG, EIGEN, OCC | k 点循环维度 |
| `nband` | WG, EIGEN, OCC | 能带循环维度 |
| `n1,n2,n3` | GKK, WG, VR, RHO | FFT 网格 |
| `is_SO` | GKK, WG, EIGEN | 自旋轨道耦合分支 |
| `islda` | GKK, WG, EIGEN, OCC | 自旋极化分支 |
| `Ecut` | GKK, WG | 截断能 |
| `natom` | EIGEN, ATOM | 原子数 |
| `kpt_vec` | GKK, EIGEN, OCC | k 点坐标（分数坐标） |

**新量放置指南**：当一个物理量在 ≥ 2 个文件中出现，且 H|ψ⟩ 计算需要访问它时，应：
1. 在 `hamiltonian.cppm` 中添加 `std::optional<T> canonical_` 成员；需要对外提供时，再加 `xxx()`/`hasXxx()` 公共查询接口（如 `canonical_lattice_` → `lattice()`/`hasLattice()`）
2. 在 `checkPart1()` 中添加设定/比对逻辑
3. 内部代码通过 `canonical_*` 而非文件对象的元数据访问该量

##### Part 2: 文件间完整性检查

**定义**：纯验证文件间数据一致性的检查，不涉及计算语义。

**判定原则**：该量只用于"文件是否来自同一次计算"的验证，H|ψ⟩ 计算不需要直接访问它。

**执行策略**：每组文件对儿仅检查一次——首次两个文件都存在时执行。`part2_done_` bitmask 追踪哪些对儿已完成检查；当某文件被重新加载时，`loadXxx()` 重置涉及其的对儿的标志位，使其在下一次 `checkConsistency()` 中重新检查。

**Bitmask 操作拆解**（以 `loadGKK` 为例）：

```cpp
part2_done_ &= ~(PART2_GKK_WG | PART2_GKK_EIGEN);
```

- `PART2_GKK_WG | PART2_GKK_EIGEN` — **按位或**：将两个标志位组合成一个位域值，表示"GKK↔WG 检查"和"GKK↔EIGEN 检查"两个位
- `~(PART2_GKK_WG | PART2_GKK_EIGEN)` — **按位取反**：将上一步得到的位域翻转，生成一个"除这两位为 0，其余位为 1"的掩码，用于清除这两个位而不影响其他位（下一步 & 时，0位会被清除）。
- `part2_done_ &= ~(...)` — **按位与赋值**：将 `part2_done_` 中 GKK↔WG 和 GKK↔EIGEN 对应的位置 0（重置），其他对儿的标志位保持不变。这样下次 `checkConsistency()` 中 `checkPart2()` 会重新检查这两组对儿

对应地，在 `checkPart2()` 中每完成一组检查时用 `|=` 设置标志位：

```cpp
part2_done_ |= PART2_GKK_WG;   // 置位：标记 GKK↔WG 已检查，后续不再重复
part2_done_ |= PART2_GKK_EIGEN; // 置位：标记 GKK↔EIGEN 已检查
```

**当前 Part 2 检查（4 组）：**

| 组 | 检查内容 | 涉及文件 | 说明 |
|----|---------|---------|------|
| 1 | `mg_nx`, `ng_tot_per_kpt` | GKK ↔ WG | 最大 G 矢量数、每 k 点 G 矢量总数 |
| 2 | `nnode` | GKK ↔ WG ↔ EIGEN | 并行节点数三方一致（VR/RHO 豁免） |
| 3 | `nstate` | VR ↔ RHO | 状态数 |
| 4 | 元素覆盖 | NCPP ↔ ATOM | 每类原子有对应 UPF |

**新量放置指南**：若一个量：
- 只出现在 1–2 个文件中（大概率），或
- 其唯一用途是验证文件一致性

则放入 Part 2。如果后续发现 H|ψ⟩ 计算需要它，再提升到 Part 1。

##### Part 3: 高级计算性检查

`checkConsistencyExtended()` — 用户按需调用，不自动触发。

**选择性执行**：通过 `ExtendedCheck` 枚举指定要跑的检查，内部用 `std::uint64_t` bitmask 去重：

```cpp
// 全部重检查（数据未加载的 check 自动跳过）
h.checkConsistencyExtended();

// 只跑子集
h.checkConsistencyExtended({
    ExtendedCheck::RHOReconstruct,
    ExtendedCheck::NCPPZVal,
});
```

**定义**：需要通过 FFT、积分、或其他复杂计算才能验证物理自洽性的检查。

**判定原则**：
- 计算量远超 O(1)，不适合每次 `loadXxx()` 后自动执行
- 验证的是物理自洽性而非文件一致性（例如"从 OCC+WG+GKK 重建的 RHO 是否与文件 RHO 一致"）
- 通常是端到端的数据链路验证

**Part 3 检查清单：**

| 检查 | 依赖数据 | 算法 | 容差 |
|------|---------|------|------|
| RHO 重建 | GKK+WG+OCC+RHO | OCC × |WG|² → FFT → 实空间 → vs 文件 RHO | RMSE < 1e-2 |
| 价电子数 | ATOM+RHO+NCPPs | Σ(NCPP.z_val × count) ≈ ∫RHO d³r | diff ≤ 1.0 |
| NCPP 价电子合理性 | NCPPs（及 ATOM 元素名） | 0 < z_val ≤ atomic_number | — |

**实现模块**：重量级计算逻辑（`reconstructRHO`、`integrateRHO`、`compareRHO`）封装在 `H_psi.density_reconstruction` 模块中，可独立导入复用：

##### 三部分判定速查表

| 新检查的特征 | 放置 |
|-------------|------|
| 同一个量出现在不同文件 | **Part 2**（ pair 检查） |
| 量出现在 ≥ 2 个文件；H|ψ⟩ 等计算需要访问 | **Part 1**|
| 验证涉及复杂计算 | **Part 3**（单独方法） |

## 设计要点总结

- **逐步加载 + 自动检查**：尽早暴露数据不一致问题，且不强制所有文件同时加载
- **基准量集中存储**：避免 H|ψ⟩ 计算在多个文件对象间查找所需数据
- **三部分分离**：轻量级自动检查与重量级计算验证解耦
- **可扩展**：新数据类型只需在对应 Part 的检查块中增加条目，无需新增 N 个 pair









# 结构因子（StructureFactor）

在原点的原子见到的平面波是 $\exp(iqr)$。在 $\tau$ 处看到的这个平面波，等价于在原点看到的 $\exp(iq(r+\tau))$（平面波向 $-\tau$ 平移）。
因此对于通用程序，应该为位于 $\tau$ 的原子引入结构因子 $\exp(iq\tau)$。

`StructureFactor`（`H_psi.structure_factor`）用于非局域赝势计算中的结构因子项：

$$S(g,k) = \exp(-i \cdot 2\pi \cdot (k+g) \cdot \tau)$$

其中 $\tau$ 为原子位置（分数坐标），$k$ 为 k 点（分数坐标），$g$ 为整数 G 矢量三元组。

## k 相位的抵消与接口分工

$S$ 可分解为 k 相位与无 k 部分：

$$S(g,k,\tau) = \varphi(k)\cdot S_g(g,\tau),\qquad \varphi(k)=\exp(-i2\pi k\cdot\tau),\quad S_g=\exp(-i2\pi g\cdot\tau)$$

**同 k 点的算符作用（H|ψ⟩、∂H/∂k|ψ⟩、∂²H/∂k²|ψ⟩）只需要 $S_g$**。两条性质不同的论据——一条是代数验证，一条是物理必然：

- **矩阵元视角（代数验证）**：$\langle G+k|V_{NL}|G'+k\rangle = \sum_a e^{-i2\pi(G-G')\tau_a}\,B(G)\,\lambda\,B(G')$，k 相位从不出现（$B=\beta(q)Y_{lm}$，k 依赖全部经由 $q=|G+k|$ 与 $(\theta,\phi)$）。这是"展开后恰好成对"的事后验证。
- **平移对称性视角（物理必然）**：把全部原子平移同一格矢 $\tau_a \to \tau_a + R$ 得到的是**同一个晶体**，同 k 算符的矩阵元必须严格不变。若某处 k 相位未配对抵消，平移会带来形如 $e^{-i2\pi k\cdot R}$ 的因子（$k\cdot R\notin\mathbb{Z}$），同一个晶体会因原点标定的不同给出不同的 $H(k)$——不物理。因此抵消由对称性**强制**，无需展开计算。事实上单个投影子的平面波分量 $\langle G+k|p_a\rangle \propto e^{-i2\pi(k+G)\cdot\tau_a}$ 在此平移下**确实**获得 $e^{-i2\pi k\cdot R}$ 相位：k 相位本就不是晶体的性质，而是原子跟随函数在固定平面波基下的表示细节，只有 bra/ket 成对出现（即算符本身）才是物理量。

对称性论证自动覆盖任意阶同 k 导数：$H(k)$ 作为 k 的函数在晶格平移下不变（$e^{-i2\pi(G-G')\cdot R}=1$ 对每个 k 成立，动能项无 τ 依赖），故 $\partial^n H/\partial k^n$ 同样不变——这正是 Gradient/Hessian 复用无 k $S_g$ 缓存的依据。作用形式下的具体体现：投影子 $|p_a\rangle = B\cdot\varphi_a\cdot S_g$（$B$ 实）在任意阶 k 导数的完整项中 $\varphi_a$ 与 $\overline{\varphi_a}$ 成对（$|\varphi_a|^2=1$），梯度情形 $\partial S/\partial k$ 项在 product-rule 两分支间抵消。

接口对应：

| 接口 | 返回 | 适用 |
|------|------|------|
| `operator()(g)` | $S_g$（无 k） | 同 k 点算符作用（主路径；Separable 模式下 3 次查表 + 2 次复数乘，零 exp） |
| `k_phase(k)` | $\varphi(k)$ | 跨 k 矩阵元的相位比值 |
| `operator()(g, k)` | $\varphi(k)\cdot S_g$ | 需要完整相位的场合 |

## 缓存策略

**`CacheMode::None`** — 每次求值直接调用 `std::exp` 计算复数相位。适合原子数少、调用次数不频繁的场景。

**`CacheMode::Separable`**（默认）— 利用指数函数的可分离性将 3D 计算拆为 3 个 1D 查表：

```
S_g(g)  = p_x[g.x] × p_y[g.y] × p_z[g.z]
S(g,k)  = k_phase(k) × S_g(g)
p_x[i]  = exp(-i·2π·(i - n₁/2)·τ_x)
```

缓存数组大小为 `n_i + 2·CACHE_BUFFER`（`CACHE_BUFFER = 4`），构造时通过 `buildCache()` 预计算全部 `p_x_, p_y_, p_z_`。G 矢量分量到索引的映射：

```
cacheIndex(g, n) = static_cast<size_t>(g + n/2 + CACHE_BUFFER)
```

`CACHE_BUFFER` 为两侧各预留 4 个额外槽位，防止 G 矢量分量恰好等于边界值（`±n/2`）时越界。调用者需保证 G 分量在 `[-n/2 - B, n/2 - 1 + B]` 范围内。

## 使用方式

```cpp
// Separable 模式（默认）：构造时预计算 1D 相位表
StructureFactor sf(tau, n1, n2, n3, StructureFactor::CacheMode::Separable);

// None 模式：每次调用直接 exp
StructureFactor sf(tau, n1, n2, n3, StructureFactor::CacheMode::None);

// 计算 S_g(g)（无 k，同 k 点算符作用的主路径）
auto sg = sf(g);

// k 相位单独取用（跨 k 矩阵元的相位比值）
auto ratio = sf.k_phase(k2) * std::conj(sf.k_phase(k1));

// 计算 S(g, k) = k_phase(k) × S_g(g)
auto s = sf(g, k);

// 更新原子位置（Separable 模式下自动重建缓存）
sf.reset_tau(new_tau);
sf.reset_frac_atomic_position(new_tau);  // 语义别名
```

## 设计要点

- **分离式缓存仅在构造时构建**：缓存内容完全由 `τ` 和 FFT 网格 `n1,n2,n3` 决定，因此 `reset_tau()` 时必须重建
- **`CACHE_BUFFER` 是边界安全垫**：不是可调参数（`constexpr`），因为 G 矢量的合理范围由物理截断保证，Buffer 仅防止极端边界情况
- **None 模式零额外内存**：不分配 p_x/y/z 缓存，适合一次性使用或内存敏感场景
