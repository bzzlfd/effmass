# 项目约定（Conventions）

## [Convention-001] 晶格矢量索引语义 - 向量紧密安排

### 问题

从 Fortran 读取存储晶格矢量的 `AL(3,3)` 到 C++ 时有两种约定可选，新来者无法从代码中直接判断采用了哪种。

> 注：在 Fortran 代码中，这三个晶格矢量以 `AL(3,3)` 的变量名、按 column-major 的方式存储。

### 本项目的约定（约定 B：向量紧密安排）

- `lattice.A()[n][c]` 中，**n 对应晶格矢量编号 (a1/a2/a3)，c 对应分量 (x/y/z)**
- 即 `lattice.A()[n][0..2]` = 第 n 个晶格矢量的三个分量（内存连续）
- 这种约定符合 C 语言习惯，`A()[n]` 可直接作为 `double[3]` 使用

### 关键代码

```cpp
// 约定: A[n][c] 其中 n=vector, c=component
std::span<const double, 9> flat;
for (int n = 0; n < 3; ++n) {
    for (int c = 0; c < 3; ++c) {
        A_[n][c] = flat[n * 3 + c];
    }
}
```

### 使用示例

```cpp
// 获取第 n 个晶格矢量 (a1/a2/a3) 的 x, y, z 分量
double an[3] = {lattice.A()[n][0], lattice.A()[n][1], lattice.A()[n][2]};

// 获取所有晶格矢量的 x 分量
double ax[3] = {lattice.A()[0][0], lattice.A()[1][0], lattice.A()[2][0]};
```

---

## [Convention-002] 倒空间物理量命名

| 符号 | 一般含义 | 代码命名 |
|------|----------|----------|
| `k` | k 点分数坐标 | `k_frac` |
| `G` | 倒格子矢量 | `g_vec_cart` |
| `K` | 语义解释为 $-(G+k)$，由 `io.GKK` 管理 | `Kx`, `Ky`, `Kz` |
| 动能 | 平面波动能项 $\|G+k\|^2 / 2$ | `kinetic` |

### 整数索引前缀

| 含义 | 前缀 |
|------|------|
| k 点索引 | `ikpt` |
| 能带索引 | `iband` |
| 节点索引 | `inode` |
| G 向量索引 | `ig` |

---

## [Convention-003] 波函数内积记号 ⟨a|b⟩ 与裸系数和 cdot

### 问题

系数向量上因此有两种"内积"：

- 裸系数和 `Σ_ig conj(a[ig])·b[ig]` —— 纯线性代数的共轭点积，无物理度规；
- 物理内积 `Ω·Σ_ig conj(a[ig])·b[ig]` —— 波函数在希尔伯特空间的真实内积。当对使用平面波和平面波系数表达的波函数做内积时, 相同的平面波共轭相乘才不会正交抵消, 在晶胞内的积分为 Ω, 权重为两个平面波系数的共轭乘积. 

历史注释曾把 ⟨a|b⟩ 写成裸和（psi_derivative 早期版本），而 H_psi 调试输出与 momentK 测试按物理内积使用同一记号（"Ω-normalized"）——记号分裂曾是归一化 bug 的直接根源（progress.md 2026-08-27：Dirac 公式照字面翻译到非单位范数的存储向量时丢失归一化）。

### 本项目的约定

- **波函数上的 ⟨a|b⟩ 一律指物理内积**：⟨a|b⟩ = Ω·Σ_ig conj(a[ig])·b[ig]。
- **裸系数和一律叫 `cdot(a, b)`**，不写 ⟨a|b⟩（BLAS zdotc 语义：共轭取第一个参数）。canonical 定义：`src/support/psi_derivative.cppm` 匿名 namespace。
- Ω 不折入函数：调用点显式写 `cdot(a, b) * h.cellVolume()`。
- 归一化文件波函数满足 ⟨ψ|ψ⟩ = 1；裸和是"离散范数²" ν = 1/Ω ≠ 1。
- 推论：把 ⟨a|b⟩ 直接翻译成 `cdot` 而漏乘 Ω 的代码会 ν-缩放——review 时盯住 `cdot(` 调用点是否紧跟 `* omega`。

### 例外（⟨·|·⟩ 不按物理内积理解）

- `math.linalg`（CG）与 `docs/memo-cg.md`：抽象向量空间 ⟨r, r⟩ = Σ r*_i r_i，无度规；
- KB 投影通道 ⟨p_i|ψ⟩（hamiltonian_callable / hamiltonian_gradient）：实×复的投影子系数，另一空间，不涉及 Ω；
- ket-only 记号（H|ψ⟩、Q̂_E|x⟩）不涉及内积，不受约束；


### 关键代码

```cpp
// src/support/psi_derivative.cppm
auto cdot(std::span<const std::complex<double>> a,
          std::span<const std::complex<double>> b) -> std::complex<double>;

// ⟨a|b⟩ 的代码形态：
std::complex<double> ov = cdot(a, b) * h.cellVolume();
```
