# docs/ 目录索引

## 开发规划

- `roadmap.md`：项目整体开发路线图（IO → 线性代数 → 非局域势）
- `progress.md`：当前进度与修改说明
- `ideas.md`：和 AI 工作中临时笔记
- `proposal/`：潜在的改进方向与技术债务记录

## 知识笔记（note/）

- `note/atomic_units.md`：Hartree 原子单位制的约定与单位转换
- `note/fortran_record_format.md`：Fortran unformatted binary 的 record 格式
- `note/file_formats.md`：OUT.GKK、OUT.WG、OUT.EIGEN、OUT.OCC、OUT.KPT 的文件格式解析
- `note/upf_format.md`：UPF v.2 赝势格式的字段含义、变量说明、束缚态波函数归一化条件
- `note/plane_wave_sign_conventions.md`：平面波波矢相关符号约定。涉及 GKK；FFT forward/backward，及其归一化系数约定；PWmat WG2RHO 程序、数据分析与参考。
- `note/clangd_cpp23_modules.md`：clangd 如何通过 `compile_commands.json` 自动解析 `import std`，无需硬编码 `std.pcm` 路径

## 设计决策（design/）

- `design/cpp_conventions.md`：C++ 编码约定（命名规范、函数返回类型写法等）
- `design/conventions.md`：**[Convention-001/002/003]** 晶格矢量索引约定/物理量命名规范/波函数内积记号 ⟨a|b⟩ 与裸系数和 `cdot`
- `design/physical_constants.md`：物理常量命名规范与 `constexpr` 使用约定
- `design/io_module.md`：`io` 总模块及子模块 `io.GKK`、`io.WG`、`io.EIGEN`、`io.OCC`、`io.lattice` 的接口设计与实现细节
- `design/pseudo_module.md`：赝势读取模块的接口设计、`NCPPUPF` 类结构与 UPF 文件 tag 的映射
- `design/io_file_lifecycle.md`：IO 模块各类的文件句柄生命周期策略对比（一次性读取 vs 延迟加载）与设计取舍
- `design/utils_types.md`：通用工具类型 `array2d`（动态/静态 2D 数组）和 `vector3d`（3 维向量）的设计与接口
- `design/hamiltonian.md`：Hamiltonian 模块接口设计：Functor作为算符、数据加载（逐步加载 `loadXxx()`、checkConsistency）；结构因子（StructureFactor）缓存策略
- `design/real_spherical_harmonics.md`：RealSphericalHarmonics 类的接口设计：CacheMode、get/compute/operator() 三层访问路径、构造器生命周期

## 实现的模块

| 模块 | 路径 | 功能 |
|------|------|------|
| `io` | `src/io.cppm` + `src/io/` | 读取 OUT.GKK、OUT.WG 等文件，提供 K 矢量、晶格、波函数系数 |
| `pseudo` | `src/pseudo.cppm` + `src/pseudo/` | UPF 赝势文件解析（NCPPUPF） |
| `math` | `src/math.cppm` + `src/math/` | 球贝塞尔函数、实球谐函数、1D/3D FFT、线性代数求解器 |
| `H_psi` | `src/H_psi.cppm` + `src/H_psi/` | Hamiltonian（H|ψ⟩ 算符、gradient/Hessian、一致性检查） |
| `support` | `src/support/density.cppm` | 密度构造与比较（buildDensity、integrateDensity、compareDensity） |
| `support` | `src/support/psi_derivative.cppm` | 波函数 k 导数 ∂ψ_nk/∂k_α（直接求和 + CG 求解 Sternheimer 方程）。|
