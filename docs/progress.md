我们已经正确实现了 
1. $H\ket{\psi_{nk}}$： @src/H_psi/hamiltonian_callable.cpp 
2. $H^\alpha \ket{\psi_{nk}} := \frac{\partial H}{\partial k_\alpha} \ket{\psi_{nk}}$ ：@src/H_psi/hamiltonian_gradient.cpp

借由此，现在已经可以计算 $\frac{\partial \varepsilon_{nk}}{\partial k_\alpha}$: @test/H_psi/test_hgrad_eigen_fd.cpp 

接下来，我们来完成计算 $\psi_{nk}^\alpha := \frac{\partial \psi_{nk}}{\partial k_\alpha}$ 的代码。其中 $\psi_{nk}$ 是非简并态，我们在这里把它当作 WG 文件中的平面波系数向量。

$$
\hat P_{n} := \ket{\psi_{n}}\bra{\psi_{n}};\quad \hat Q_n := 1-\hat P_n
$$

对 $H(k)\ket{\psi_n(k)}=\varepsilon_n(k)\ket{\psi_n(k)}$ 关于 $k_\alpha$ 求导，得 $\psi_{nk}^\alpha$ 的线性方程
$$
(\hat{H}-\varepsilon_n)  \ket{\psi_{n}^\alpha} = -\hat Q_n \hat H^\alpha \ket{\psi_{n}}
= -\left(\hat H^\alpha - \tfrac{\partial\varepsilon_n}{\partial k_\alpha}\right)\ket{\psi_n}
$$
（右端与 $\ket{\psi_n}$ 正交：$\bra{\psi_n}\hat H^\alpha\ket{\psi_n}=\tfrac{\partial\varepsilon_n}{\partial k_\alpha}$，这正是 Sternheimer 速度项的来历）

$\ket{\hat Q_n\psi_{n}^\alpha}$ 可以直接从上面的表达式解出
$$
\ket{\hat Q_n\psi_{n}^\alpha} = \sum_{n',n'\ne n} \frac{ \bra{\psi_{n'}} \hat H^\alpha \ket{\psi_{n}}}{\varepsilon_{n}-\varepsilon_{n'}} \ket{\psi_{n'}}
$$
然而这个表达式中包含无穷个 $n'$. 随着 $n'$ 增加, 该表达式收敛很慢, 同时计算大量的 $\ket{\psi_{n'}}$ 也非常昂贵. 

另一个解法是用共轭梯度法直接解上述线性方程. 然而空间中含 $n'<n$ 的态时, $\hat H-\varepsilon_n$ 在那些态上取负值, 并非正定方程, 不能使用共轭梯度.

处理方法是取排除集 $E$, 定义
$$
\hat P_{E} := \sum_{b\in E}\ket{\psi_{b}}\bra{\psi_{b}}
$$
余项 $\ket{x}$ 是 $\psi_n^\alpha$ 在 $E\cup\{n\}$ 补集上的分量，其投影子 $1-\hat P_{E\cup\{n\}}$ 有两种形态：$n\notin E$ 时为两块之和 $1-\hat P_E-\ket{\psi_n}\bra{\psi_n}$；$n\in E$ 时 $\ket{\psi_n}\bra{\psi_n}$ 已是 $\hat P_E$ 的一个求和项，塌缩为 $\hat Q_E := 1-\hat P_E$（此时再显式减 $\ket{\psi_n}\bra{\psi_n}$，沿 $\ket{\psi_n}$ 方向特征值为 $-1$，不再是投影子）。$E$ 内 $n'\ne n$ 的态用直接求和；其余部分解线性方程。实现取 $E=\{0,\dots,n\}$，guard 强制 $E\supseteq\{b:\varepsilon_b\le\varepsilon_n+tol\}\ni n$（调用方传入缺 $n$ 或缺低带的 $E$，会在数学开始前被拒绝或自动补齐），于是单一投影子 $\hat Q_E$ 足够：
$$
\hat Q_E(\hat{H}-\varepsilon_n)  \ket{x} = -\hat Q_E \hat H^\alpha \ket{\psi_{n}}, \qquad \ket{x}\in \operatorname{ran}(\hat Q_E)
$$
$\hat Q_E(\hat H-\varepsilon_n)$ 在 $\operatorname{ran}(\hat Q_E)$ 上正定，CG 可解；右端的 Sternheimer 速度项 $\tfrac{\partial\varepsilon_n}{\partial k_\alpha}\ket{\psi_n}$ 被 $\hat Q_E\ket{\psi_n}=0$ 自动消灭，无需显式出现。（若允许 $n\notin E$——正定性本身并不禁止，两块投影子 $1-\hat P_E-\ket{\psi_n}\bra{\psi_n}$ 同样移除 $\ket{\psi_n}$——则速度项必须在右端保留、投影子必须分成两块；单一投影子的公式正是 guard 坚持 $n\in E$ 的原因。）

## 已实现的接口（2026-09-09 重构：重载按梯度所有权分层）

@src/support/psi_derivative.cppm 的两个原语各有一对重载，**分界线是谁拥有 (∂H/∂k_α)|ψ_n⟩ 的求值**——而梯度算符的高效求值方式是"一次算所有请求方向"（非局域项的球谐梯度在 x/y/z 间共享）：

- `addSingleStateContribution` — 单个 $n'$ 的直接求和项 `out[ig] += Ω·⟨ψ_{n'}|H^α|ψ_n⟩/(ε_n−ε_{n'})·ψ_{n'}[ig]`：
  - **自足版**（`GradPsi out`，多方向）：内部 `computeGradHPsi` 一次批量梯度，再对每个请求方向调 grad 内核；方便入口；
  - **grad 版**（`span<const complex> gradHPsiAlpha` + `span<complex> out`）：单方向内核，一次调用处理一个 α，接收调用方已算好的 $H^\alpha\ket{\psi_n}$；批量入口——编排层一次批量梯度跨所有 $n'$、所有阶段复用。
- `solveRemainderCg` — 排除集 $E$ 补集上的 CG 余项，matvec（$H-\varepsilon_n$ + $\hat Q_E$ 投影）保证正定性；重载切分同上：自足版（`GradPsi out`，返回 `CgResults`）与 grad 版（span 对，返回该方向裸 `CGResult`）。guard 检查 $E$ 覆盖所有 $\varepsilon \le \varepsilon_n$ 的 band（正定性前提），`autoIncludeLower=true` 可自动补齐。余项实际生活在 $E\cup\{n\}$ 的补集上——$n\in E$ 时其投影子塌缩为 $\hat Q_E = 1-\hat P_E$（guard 顺带保证 $n\in E$，故无需两块的 $1-\hat P_E-\ket{\psi_n}\bra{\psi_n}$，右端也无需 Sternheimer 速度项；详见下方推导）。
- `computePsiDerivative` — 多方向编排：内部 `computeGradHPsi` 一次批量 ∂H/∂k 求值（结果装进 owning 的 `GradHPsiStorage { vec, view }`——GradHPsi 本身是非持有的 view 协议类型，按值返回必须有 owner 陪跑）服务全部方向，逐方向调两个 grad 内核（$\varepsilon_b<\varepsilon_n-tol$ 的能带直接求和 + 能量集 $E=\{b:\varepsilon_b\le\varepsilon_n+tol\}$ 的 CG 余项），最后逐方向 ψ_n 投影强制平行输运规范。返回 `CgResults { std::optional<CGResult> x, y, z }`（复用 `math.linalg::CGResult`），未请求方向为 `std::nullopt`。

grad 内核不接受方向集合，"gradAlpha 与 out 方向集不一致"在类型层面不可表示——`checkMatchingSelection`/`checkRequestSizes` 随之删除，代之以单方向 `checkSpanSizes`；多方向入口的空请求不再报错，由 `hasAnyDirectionRequested` 判空后通过 `warnIfEmptyRequest` 打 warning 并提前返回（no-op，原先内联在 computePsiDerivative 的空请求 guard 先被提取为 `checkAnyDirectionRequested`，后按此删除）。入参 span 顺带升为 `span<const complex>`，修掉 `axisSpan(const&)` 返回可变 span 的 const 泄漏。代价：编排层与自足版的逐方向内核调用使直接求和 $|\psi_{n'}\rangle$ 加载、CG 排除带缓存与 guard ×方向数，由 WG 缓存吸收、相对 CG matvec 可忽略；真正贵的共享——批量梯度——一处不落（自足版与编排入口各自批量求值一次）。grad 内核保持导出与原名（不加 `_` 前缀）：测试是它们的直接客户（分解恒等式、guard、全排除集都靠内核级访问），且模块顶层导出名位于全局命名空间，下划线开头是保留标识符。

类型命名：多方向入口的输出容器用别名 `using GradPsi = GradHPsi`——`GradHPsi` 的物理含义是 $\hat H^\alpha\ket{\psi_n}$（流入的梯度），而这些入口的输出是 $\psi^\alpha = \partial\psi/\partial k_\alpha$，并非 H 梯度；同类型双名让签名自带物理含义（别名不产生新类型，重载与调用点无需改动）。

其他约定：

- 简并容差：`ENERGY_DEGENERACY_TOL` 常量改为参数 `energyDegeneracyTol`（默认值 `DEFAULT_DEGENERACY_TOL` = 1e-8 Hartree，定义在导出块之前——默认实参在声明点解析名字）。
- 归一化：单态项系数与 E-集投影权重均使用 `Hamiltonian::cellVolume()`（$\Omega\braket{\psi|\psi}=1 \Rightarrow 1/\braket{\psi_{n'}|\psi_{n'}} = \Omega$），不再计算逐带内积；`ExcludedBand` 结构随之退化为系数副本向量（`index` 字段在上次归一化修复后已无读者）。
- 对角 guard 并入简并 guard：$n'=n$（零间隙）违反 $|\varepsilon_n-\varepsilon_{n'}|>tol$ 同一条件，由同一检查拒绝，报错信息同时说明两种情形。
- 库内不再打印计时（原 `std::chrono::steady_clock` + `std::println` 段删除）；性能测量由调用方（测试）在外部进行。

错误检查：除原有的范围/简并/正定性 guard 外，grad 重载检查 `gradHPsiAlpha.size() ≥ ng` 与 `out.size() ≥ ng`（尺寸 guard 在加载得到 ng 之后执行；其余 guard 均在加载之前）；自足版与编排入口把空请求当作 no-op（`hasAnyDirectionRequested` 判空后由 `warnIfEmptyRequest` 打 warning 并提前返回，不加载波函数、不求梯度）。

测试 @test/support/test_psi_derivative.cpp 覆盖：正交性、投影关系、分解恒等式（$\sum_{n'<n} f_1 + f_2(\{0..n\}) = $ `computePsiDerivative`）、自足版与 grad 版一致性、各类 guard 与尺寸 guard、空请求 warning+no-op，以及新增的 x|y|z 批量调用（x 与单向调用结果逐元素一致到 0；y/z 通过正交性与投影关系）。


## 2026-09-10 P̂_E/Q̂_E 注释澄清：E ∋ n 与补集投影子 1 − P̂_{E∪{n}}（TODO #7）

- 动机（TODO #7）：matvec 代码（ε_n 移位 + P̂_E 投影）引出"排除集是否包含 |ψ_n⟩"这一前提。核实结论：guard（ε_n−ε_n = 0 落入 ε ≤ ε_n+tol 的必排除清单）保证后置 E 恒含 n——"E 不含 ψ_n"只可能出现在调用方传入的参数上，到不了数学层（被 throw 或 auto-include 拦下）。
- 余项真正生活的空间是 E∪{n} 的补集，投影子 1 − P̂_{E∪{n}} 分两种形态：n ∉ E 时是两块之和 1 − P̂_E − |ψ_n⟩⟨ψ_n|；n ∈ E 时 |ψ_n⟩⟨ψ_n| 已是 P̂_E 的一个求和项，塌缩为 Q̂_E = 1 − P̂_E（此时再显式减 |ψ_n⟩⟨ψ_n|，沿 |ψ_n⟩ 特征值 −1，不是投影子——注释不能无条件写成两块形式）。n ∈ E 让单一投影子 Q̂_E 同时完成三件事：移除 H−ε_n 的零方向 |ψ_n⟩（正定性）、维持 x ⊥ ψ_n（平行输运规范）、消灭右端 Sternheimer 速度项 ∂ε_n/∂k_α·|ψ_n⟩——b = −Q̂_E(∂H/∂k_α)|ψ_n⟩ 不带速度项正因于此；若 n ∉ E（正定性本身并不禁止，两块投影子同样移除 |ψ_n⟩），速度项必须保留、投影子必须两块，这是 guard 坚持 n ∈ E 的原因。
- 修改（代码行为不变，纯注释/文档）：@src/support/psi_derivative.cppm `solveRemainderCg` 头注释按"一般投影子 → 塌缩与 guard 契约 → CG 系统与速度项"重写；`projectOntoExcluded` / b / matvec 三处行内注释补 n ∈ E 的作用。顺带修正本文件开头推导与代码相反的符号：线性方程右端缺负号、谱展开分母误为 ε_{n'}−ε_n（两处自洽地整体差一符号，与代码 `denom = e_n - e_c` / `b = −Q̂_E H^α|ψ_n⟩` 相反），CG 切分从 Q̂_{<n}（E 不含 n，与实现不符）改为实际的 E = {0,…,n}；修掉"直接直接"笔误；接口摘要 solveRemainderCg 条目补 E ∋ n 一句。
- 回归：纯注释与文档改动，Release 构建 + ctest 23/23 通过（无行为变化）。

## 2026-09-10 多方向入口空请求改为 warning + no-op

- 解决 TODO #3 前半：删除 `checkAnyDirectionRequested` 的空请求 throw，新增匿名 namespace 谓词 `hasAnyDirectionRequested` 与 `warnIfEmptyRequest`；`addSingleStateContribution`/`solveRemainderCg` 的自足版与 `computePsiDerivative` 在判空后打 warning 并立即返回（前两者分别返回 `void` / 全 `std::nullopt` 的 `CgResults`），不加载波函数、不求梯度，也不执行随后的 range/degeneracy/positive-definite guard。
- 文档与测试同步：模块头注释不再写"至少请求一个方向"；@test/support/test_psi_derivative.cpp 新增空请求 warning+no-op 断言（`addSingleStateContribution(GradPsi{})`、`solveRemainderCg(GradPsi{})`、`computePsiDerivative(GradPsi{})`）。
- 回归：Release 构建 + ctest 23/23 通过（test-support-psi-derivative 1.6 s）。

## 2026-09-10 投影断言换带：按方向取最强耦合带（TODO #2）

- 动机（TODO #2 / ideas.md）：kpt=1 在 Γ–X 对称线上，k·p 选择定则把 ∂H/∂k_x 与多数存储带的矩阵元压到数据地板。实测耦合谱（26 带全扫，度量 = 单复数内积 |Σ conj(ψ_{n'})·H^α|·Ω）：
  - x：band 1 = 0.21 Ha（谱系数 X/gap = 0.6），其余全部 ≤ 4e-7 Ha；
  - y/z：横方向 Δ₁↔Δ₅，band 12/11 = 0.40/0.32 Ha（y 与 z 镜像），其余 ≤ 3e-7 Ha；
  - 上带全部方向无一真实耦合（最大 band 25-x = 4e-7 Ha）。
  - band 0（Δ₂ 对称性使 16↔0 禁阻）与 band 20 落在噪声区：投影期望值 ~1e-12 / ~1e-8 ≪ 容差 1e-6，可漏过 10³–10⁴ 倍错误——08-27 ν-bug 的 band-0 误差 1.9e-11 正是这样漏过的；换 band 1 后同类 bug 的误差 ~5.6e-4，当场抓住。
- 测试改动（@test/support/test_psi_derivative.cpp，纯选带，无新数据）：§6 `{0,20}` → `{1,20}`；§7 单态项 n'=0 → n'=1（变量 contrib1_x 等同步改名）；§12c y/z 投影带 0 → 12/11（`check_axis` 增加按方向参数）。
- 换带后断言检验力：diff = 6.85e-11（x, band 1，信号 5.6e-4）/ 1.3e-10（y, band 12，信号 3.1e-3）/ 2.9e-10（z, band 11）——相对精度 ~1e-7，比原来高 4–5 个量级。
- 上带侧定位明确为数据属性：存储上带对 band 16 无真实耦合，band 20 断言降级为 CG 路径回归哨兵，CG 路径的绝对验证仍由 §13 FD 参考（band 25 target）承担；y/z 耦合谱的镜像结构顺带构成一个对称性自检。

## 2026-09-10 Hamiltonian lattice 一等成员与 cellVolume

- 保留 Part 1 的 `canonical_lattice_` 作为内部基准值，新增公共查询 `hasLattice()` 与 `lattice()`；`cellVolume()` 不再绕道 `gkk().meta.lattice.volume()`，改为 `lattice().volume()`，而 `lattice()` 内部返回 `canonical_lattice_`。
- `finalize()` 在关闭一个被 `loadXxx()` 重新打开的加载阶段时，先调用 `checkConsistency()`；其中的 Part 1 lattice 检查会重新设定/比对 GKK、WG、VR、RHO、ATOM 的晶格，因此 `lattice()`/`cellVolume()` 只在一致性通过后才可用。无 load 介入的重复 `finalize()` 不重复执行轻量检查，保持 no-op 语义。
- 热路径/调试输出中仍直接读 `gkk().meta.lattice.volume()` 的两处改为 `parent_->lattice().volume()`，统一以 Hamiltonian 基准晶格为来源。
- 测试 @test/H_psi/test_hamiltonian.cpp 增加：`hasLattice()`/`lattice()` 生命周期、`cellVolume() == lattice().volume()`、`lattice().volume()` 与 GKK 一致、未加载时 `lattice()` 抛错。

## 2026-09-10 波函数内积记号统一：inner → cdot，⟨a|b⟩ = 物理内积

- 动机：匿名 namespace 的 `inner` 计算裸系数和 Σ a*_g·b_g，注释却写 `⟨a|b⟩ = Σ...`，而其全部 3 个调用点都紧跟 `* omega`（物理内积的半成品）。代码库对 ⟨⟩ 记号已分裂——hamiltonian_callable 调试输出与 momentK 测试按物理内积使用，psi_derivative / test_wg 等按裸和使用；2026-08-27 的归一化 bug（Dirac 公式照字面翻译丢失归一化）正是这种歧义的实际后果。
- `inner` → `cdot`（BLAS zdotc 语义：共轭取第一个参数）：定义与 3 个调用点同步改名；×Ω 保持在调用点显式（不新增把 Ω 折入的物理内积函数）。
- 记号约定全代码库统一：**波函数上的 ⟨a|b⟩ = Ω·Σ_g conj(a_g)·b_g（物理内积）**，裸系数和只叫 cdot。新增 **[Convention-003]**（docs/design/conventions.md，含豁免清单：linalg CG 抽象向量、KB 投影通道 ⟨p|ψ⟩、历史文档条目）。
- 注释同步（不改行为/断言）：psi_derivative.cppm（谱项公式、P̂_E 投影与缓存说明——`Ω·⟨⟩` 写法收敛为 `⟨⟩`，Ω 移到"物理内积 = cdot × Ω"的措辞里）；hamiltonian.cppm `cellVolume()` 注释重写（原 `Ω·⟨ψ|ψ⟩=1` / `_orthonormal` 措辞在新约定下同义反复）；test_wg.cpp、test_hpsi_eigen.cpp、test_hgrad_eigen_fd.cpp、test_psi_derivative.cpp 中 "⟨ψ|ψ⟩ × Ω" 类标签改为 "⟨ψ|ψ⟩"（代码的 norm² × Ω 不变）。尺度无关的比值/期望值/矩阵元写法在新旧语义下形式不变，未动。
- 回归：Release 构建 + ctest 23/23 通过（test-support-psi-derivative 1.4 s）；grep 复核 `cdot(` 调用点全部紧跟 `* omega`，裸和语义陈旧模式（`Ω·⟨`、`_orthonormal`、`*Omega`）零残留。

## 2026-09-10 grad 家族命名统一

- 动机（原 TODO #6）：模块内 "grad" 有两个不同对象在流动——$\psi^\alpha = \partial\psi/\partial k_\alpha$（流出）与 $H^\alpha\ket{\psi_n} = (\partial H/\partial k_\alpha)\ket{\psi_n}$（流入）——`gradAlpha` 读不出"对谁的梯度"；局部 `g_a` 又与 G 空间量（gkk/ig/ng）的命名地盘冲突。
- 参数 `gradAlpha` → `gradHPsiAlpha`：camelCase 对应 `GradHPsi`/`computeGradHPsi` 家族 + 方向后缀 α，名字与公式 $H^\alpha\ket{\psi_n}$ 同构（测试侧的对应物是按具体方向命名的 `Hx`/`Hy`/`Hz`）。`checkSpanSizes` 的参数与错误消息同步——消息文本是测试断言的可观察接口，断言与注释一并更新。
- 局部 `g_a`（原为 `gradAlpha.first(ng)` 截断视图）取消中间名：整 span 传入处（`inner`/`projectOntoExcluded`）内联 `gradHPsiAlpha.first(ngs)`，有界循环内直接下标 `gradHPsiAlpha[ig]`（ig < ng ≤ size，逐元素访问无需截断）。
- 拼写统一：局部 `gradHpsi` → `gradHPsi`（3 处，对齐类型/函数的大写 P）；`axisSpan` 参数 `g` → `grad`（`g`/`G` 是倒格子矢量的约定名）。历史小节中旧名保持原样（记录当时的事实）。

## 2026-09-10 axisSpan/axisResult 显式方向分支

- 解决 TODO #4：`axisSpan` 两个重载与 `axisResult` 不再用 `default:` 悄悄落到 z，而是显式 `case 0/1/2`，`default` 抛 `std::out_of_range`（消息含非法 axis 值与合法区间 `[0, 3)`）。x/y/z 三者语义等价，非法 axis 应作为编程错误立即暴露，而不是被静默当成 z。
- 回归：Release 构建 + ctest 23/23 通过（test-support-psi-derivative 1.9 s）。

## 2026-09-09 原语单方向 span 化

- `addSingleStateContribution` / `solveRemainderCg` 的 grad 重载从 `(GradHPsi gradAlpha, GradPsi out)` 改为 `(span<const complex> gradAlpha, span<complex> out)`；`solveRemainderCg` 的 grad 版返回裸 `CGResult`（三 optional `CgResults` 退为自足版与编排函数的返回类型）。方向循环上移到 `computePsiDerivative`（其签名与返回不变）。
- 修正（同日第二轮）：自足版一度同步改成了 `span<complex> out`，但这浪费了批量梯度——自足版拥有梯度求值，而梯度算符天然批量求值（x/y/z 共享球谐梯度），遂改回 `GradPsi out`（多方向，内部一次批量梯度 + 逐方向调内核），并恢复空请求 guard（提取为 `checkAnyDirectionRequested`，编排入口内联检查一并复用）。最终形态：**重载按梯度所有权分层**——拥有梯度者说多方向语言（`GradPsi`），接收梯度输出者说单方向语言（span）。
- 动机：08-28 的 GradHPsi 协议把两件事绑在一起——(a) 批量 ∂H/∂k 求值（值得多方向：球谐梯度 x/y/z 共享），(b) 每方向独立的求和项/CG 求解（方向间无共享）。原语吃方向集合引入了"两结构体方向集必须一致"的 guard（`checkMatchingSelection`）与空 span 隐式协议；span 化后该 bug 类在类型层面不可表示。这不是 08-28 TODO #4 的回退——批量梯度仍在编排层，且以 span 而非 `CartAxis` 枚举实现，无掩码/span 不一致问题。
- 命名：不加 `_solveRemainderCg` 之类的内部前缀——测试是原语的直接客户，导出是必要的，`_` 前缀与"导出"语义矛盾；且模块顶层导出名位于全局命名空间，下划线开头的标识符保留给实现，正式属于禁用名。
- `GradStorage` → `GradHPsiStorage`（字段 `.span` → `.view`），`computeGradAlpha` → `computeGradHPsi`，局部 `grad` → `gradHpsi`；wrapper 必须保留——GradHPsi 是非持有的 view 协议类型，按值返回必须有 owner 陪跑（"算子层说 view 语言 + 便捷层按值返回"的必然接缝）。结构体自引用：move 安全（vector 移动保留堆缓冲区），copy 会静默别名原对象——已 `= delete` copy，类型 move-only，不变量由类型系统执法。
- 2026-09-09 全量回归：23/23 测试通过（test-support-psi-derivative 1.5 s；分解恒等式与 CG 迭代数一致性断言不变——逐方向求解系统未变）。

## 2026-08-28 接口重构（解决原 TODO #1–#4、#5.1、#6）

原 TODO 列表逐项落点：

1. **命名**：`PsiDerivativeConvergence` 删除。其字段与 `math.linalg::CGResult`（`converged`/`iterations`/`residual_norm`）逐字段重复，直接复用求解器自身的返回类型；多方向结果装进 `CgResults`（见上节）。
2.1. **注释语病**：重写为"Valid for any n' non-degenerate with the target band n (|ε_n − ε_n'| > energyDegeneracyTol)"——"non-degenerate"必须相对目标带 n 而言。
2.2. **guard 归并**：`ibandContributor ≠ iband` 不再单列（代码与文档均并入简并 guard）。
3. **简并容差参数化**：`energyDegeneracyTol` 参数（默认 `DEFAULT_DEGENERACY_TOL` = 1e-8），三个入口的所有重载一致。
4. **批量方向**：放弃单方向 `CartAxis` 枚举，改用 GradHPsi 协议（方向选择 = 对应 span 非空，选择与输出合一，无需额外掩码枚举，也无"掩码与 span 不一致"的新 guard）。`computeGradAlpha` 内部一次 `H.gradient().at_k(ik)(ψ, GradHPsi)` 批量求值；`solveRemainderCg` 的 matvec 跨方向共享。实测批量调用与单向调用结果**逐元素一致**（diff = 0），CG 迭代数不变（63）。
5.1. **Ω 接口**：`Hamiltonian::cellVolume()` 新增（读 GKK lattice）；`addSingleStateContribution` / E-集投影 / 最终规范投影的全部 `norm2` 内积代码删除。
6. **计时**：库内计时代码（`steady_clock` + 打印）删除；测试保留外部计时。

2026-08-28 全量回归：22/22 测试通过（test-support-psi-derivative 20.6s，含新增批量测试）。

## 2026-08-27 归一化修复（解决更早 TODO #5）

调查"投影为什么只归一化目标带（`if (eb.index == iband)`）"时确认：所有带的离散范数一致为 ν = ⟨ψ|ψ⟩ = 1/Ω ≈ 9.25e-4（Si 数据实测 7 个带一致到 1.6e-7），该 if 无数据依据（注释自述是复现重构前算术），且伴随**一对几乎抵消的错误**（NumPy 合成算例逐项验证）：

1. `addSingleStateContribution` 的谱系数少了 `/⟨ψ_{n'}|ψ_{n'}⟩`——每个直接求和项被 ν（≈1/1081）欠缩放。根因：头注释的 Dirac 公式默认 ⟨ψ|ψ⟩=1，照字面翻译到非单位范数的存储向量时丢失归一化；
2. E-集投影算子未按带归一化 → Q̂ = 1−P̂_E 泄漏，CG 余项反而足额带回 E-集分量（⟨u_b|f2⟩ = X_b 精确成立），与错误 1 部分抵消：下带项净输出 (1+ν)X_b，应 为 X_b。

修复（@src/support/psi_derivative.cppm）：

- `projectOntoExcluded`：每个带除以自身范数（`ExcludedBand` 增加 `norm2` 缓存字段），删除 if；
- `addSingleStateContribution`：factor 补上 `/⟨ψ_{n'}|ψ_{n'}⟩`，两处展开公式（模块头注释）同步；
- `solveRemainderCg`：CG 结束后显式投影清除一次——正确投影下算符沿 ran(P̂_E) 严格奇异，零空间分量以残差级漂入（修复后实测 6e-14）；
- `computePsiDerivative`：最终 ψ_n 投影强制平行输运规范 ⟨ψ_n|∂ψ_n/∂k_α⟩=0——数据级带间非正交性（~1e-7）经谱系数（最大 ≈0.6）放大，否则正交性只能到 ~1e-8。

效果（Si, kpt=1, band=16, x 方向）：CG 142 → 63 迭代（泄漏消除后算符恢复正定形态，条件变好；总时长 5.3s → 2.3s）；⟨ψ|∂ψ⟩ 正交性 8.2e-14 → 1.4e-16；band-0 投影 diff 1.9e-11 → 9.8e-17；22/22 测试通过。

测试检验力注记：kpt=1=(0.15,0,0) 在 Γ–X 对称线上，梯度与多数存储带的重叠为 ~1e-10 噪声级（band 1 例外，真实耦合 factor ≈ 0.6），故下带投影断言大多恒真——改进方向见 @docs/ideas.md。

另外顺手修正了 TODO 2.1 指出的注释语病（"Valid for ANY non-degenerate band n' — ε_n' may lie…"，原句缺破折号）。



## TODO
1. cellVolume 的实现方式有问题, 正确的做法应该是给 Hamiltonian 一个 lattice 的成员变量和成员函数, 和 gkk_/gkk() 等成员变量/函数同等地位
  既然这里出现了 lattice, 它同时又是 gkk 等数据在也会出现的数据, 那么我们需要检查 lattice 数据的一致性, 使得 finalize 的时候会被调用和检查
  → 已解决（2026-09-10）：保留 `canonical_lattice_` 作为 Part 1 基准，新增 `hasLattice()`/`lattice()` 公共查询；`cellVolume()` 改读 `lattice()`；`finalize()` 在加载阶段重开后调用 `checkConsistency()`。详见"2026-09-10 Hamiltonian lattice 一等成员与 cellVolume"。
2. 我看到 ideas.md 新增的内容, 说是"硬编码 band 0 / band 20 的投影断言基本恒真（容差 1e-6 ≫ 噪声）", 
  首先, 什么是投影断言, 是在判断 d psi_i/dk 与 psi_i 正交的断言吗? 
  为什么要做投影断言, 这是在检测什么
  你建议我补充数据, 我想先知道, 目前的投影断言测试找到了正确的带, 以至于能满足我们的测试需要吗? 如果可以的话就保持现状吧
  → 已解决（2026-09-10）：不用补数据，换带即可。实测 kpt=1 耦合谱（26 带全扫）：band 0/20 确为对称性压制的噪声带（投影期望值 ~1e-12/~1e-8 ≪ 容差 1e-6）；真实耦合带 x→1（|X|=0.21 Ha，谱系数 0.6）、y→12、z→11（Δ₁↔Δ₅ 横向耦合）；上带全部方向无一真实耦合（数据属性），band 20 保留作 CG 路径回归哨兵。换带后投影断言相对精度 ~1e-7。详见"2026-09-10 投影断言换带"。
3. "`out` requests at least one direction", 或许这个约束可以去掉, 没有方向就提前返回嘛
  "gradAlpha and out must request the same set", 不一定需要它们大小相等. 如果都是以span的形式传入别的函数, 只要比 ng 大, 满足需要就好了. 我看 checkRequestSizes 函数没有问题, 改一些这里的说法就好了.
  → 已解决：后半（2026-09-09 span 化重构）原语不再接受方向集合，"same set" guard 与 checkRequestSizes/checkMatchingSelection 一并删除；前半（2026-09-10）空请求改为 warning + no-op，`hasAnyDirectionRequested` 判空后由 `warnIfEmptyRequest` 打 warning 并提前返回。
4. 匿名 namespace 中 axisSpan 等函数, 三个方向是等价的, 不应该给z default case, default case 感觉应该是报错用的
  → 已解决（2026-09-10）：`axisSpan` 两重载与 `axisResult` 改为显式 `case 0/1/2`，`default` 抛 `std::out_of_range`。详见"2026-09-10 axisSpan/axisResult 显式方向分支"。
5. 我看到 solveRemainderCg 里面有 ng 和ngs, 我觉得只需要一个 ngs 就够了. 这里给两个量是出于什么目的? 如果没有强力的保留这两个量的理由的话, 我觉得只需要一个 size_t ng 就够了
6. gradAlpha 不符合这个变量的功能, g_a 让人以为是和 gkk/ig/ng 有关的量, 我们讨论一下它的命名
  → 已解决（2026-09-10）：`gradAlpha` → `gradHPsiAlpha`，`g_a` 取消中间名（内联），顺带统一 `gradHpsi` → `gradHPsi`、`axisSpan` 参数 `g` → `grad`。详见"2026-09-10 grad 家族命名统一"。
7. 
```
            for (int ig = 0; ig < ng; ++ig)
                Av[ig] -= e_n * v[ig];
            projectOntoExcluded(Av, proj_scratch);
            for (int ig = 0; ig < ng; ++ig)
                Av[ig] -= proj_scratch[ig];
```
  这段代码让我意识到, 有时候 excluded bands 并不包含 |ψ_n⟩, 所以我们关于 Q̂_E 的注释或许有些应该写成 1 - P̂_E - |ψ_n⟩⟨ψ_n| (或许 b = − Q̂_E (∂H/∂k_α)|ψ_n⟩ 不需要)
  检查出现 P̂_E 和 Q̂_E 的注释, 让这些解释变得清晰
  → 已解决（2026-09-10）：核实 guard 保证后置 E 恒含 n（ε_n−ε_n=0 进必排除清单），"E 不含 ψ_n"只存在于调用方输入。b 公式保留且正确，注释补上速度项被 Q̂_E 消灭的解释；补集投影子按 1 − P̂_{E∪{n}} 两形态写清（n ∈ E 塌缩为 Q̂_E；再显式减 |ψ_n⟩⟨ψ_n| 会得特征值 −1 的非投影子）。顺带修正本文件开头推导的整体符号错误与 Q̂_{<n} 切分描述。详见"2026-09-10 P̂_E/Q̂_E 注释澄清"。
8. projectOntoExcluded和matvec 这两个lambda函数里面, 都涉及让span置零, 这个步骤是否重复? 因为它们是内部函数, 不被外面的函数调用, 如果确保别人给它置0了, 就不需要再做一次了
9. computePsiDerivative — the orchestrator, split 的时候哪些给 CG 的时候, 现在的做法, 如果 iband+1 和 iband 是简并的, 那传入的参数就是错误的, 应该再加入更多的检查代码
10. auto grad = computeGradAlpha(h, ikpt, iband, out); 这里 gradstorage 和 grad 都不是好名字, 这么多grad我哪知道它是什么? 名字应该叫 gradHpsi 和它的变体
  进一步, 这里需要 用一个 gradStorage 包装一下吗? 为什么不直接是一个 gradHPsi
  → 已解决（2026-09-09）：`GradStorage.span` → `GradHPsiStorage.view`，`computeGradAlpha` → `computeGradHPsi`，局部 `grad` → `gradHpsi`。wrapper 必须保留：GradHPsi 是非持有的 view 协议类型（H_psi 算子接口的通货），函数不能返回指向自己局部量的视图——owner 与 view 必须成对出行，否则悬垂。
11. 我在考虑让 
```
auto solveRemainderCg(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    std::span<const int> excluded,
    GradHPsi gradAlpha,
    GradPsi out,
    bool autoIncludeLower = false,
    double energyDegeneracyTol = DEFAULT_DEGENERACY_TOL
) -> CgResults;
```
的函数签名变成
```
auto solveRemainderCg(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    std::span<const int> excluded,
    span<complex> gradHPsiAlpha,
    span<complex> gradPsiAlpha,
    bool autoIncludeLower = false,
    double energyDegeneracyTol = DEFAULT_DEGENERACY_TOL
) -> CgResults;
```
, 这样的话它的功能就是最小的, 无需处理 GradHPsi 和 GradPsi 之间的匹配的问题的代码了
  → 已解决（2026-09-09）：按此方案落地（入参为 `span<const complex> gradAlpha` + `span<complex> out`，返回裸 `CGResult`），`addSingleStateContribution` 同步 span 化，`computePsiDerivative` 保持多方向编排接口。详见上节"2026-09-09 原语单方向 span 化"。
1. 你认为这种做法和过去的做法哪个更好? 
2. addSingleStateContribution 也同步修改
3. 这样一来 是否有必要把后者命名为 _solveRemainderCg 之类的名字? 
