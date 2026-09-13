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

我们已经按上述分解实现了 `computePsiDerivative`（@src/support/psi_derivative.cppm），
并将两半抽象为独立导出的原语：

1. `addPsiDerivativeStateContribution(h, ikpt, n, n', H^α|ψ_n⟩, out)` —— 单态贡献
   $$
   \frac{\bra{\psi_{n'}}\hat H^\alpha\ket{\psi_n}}{\varepsilon_n-\varepsilon_{n'}}\ket{\psi_{n'}}
   $$
   对任意非简并 $n'$（可高于或低于目标能级）成立；$n'=n$ 与简并对抛错。

2. `solvePsiDerivativeCgRemainder(h, ikpt, n, E, H^α|ψ_n⟩, out, autoIncludeLower=false)` ——
   在排除集 $E$ 的补空间 $\hat Q_E$ 上用 CG 解 $(\hat H-\varepsilon_n)\ket{x} = \hat Q_E \hat H^\alpha\ket{\psi_n}$。

**分解恒等式**（`computePsiDerivative` 即 $E=\{0,\dots,n\}$ 的特例）：
$$
\ket{\psi_{n}^\alpha} = \sum_{n'\in E,\,n'\ne n} \text{原语1}(n') + \text{原语2}(E),
\qquad \text{要求 } E \supseteq \{\text{所有 }\varepsilon\le\varepsilon_n\text{ 的态}\}
$$

**守卫**（为保证 CG 在补空间上正定，即上面"要求"的落实）：
- excluded 中每个带索引必须属于数据文件提供的带（$0\le b<\text{nband}$），否则抛错；内部去重。
- 默认严格：若 $E$ 未覆盖所有 $\varepsilon_b\le\varepsilon_n$ 的带（含目标带与简并伙伴），抛错并列出缺失带；
  `autoIncludeLower=true` 时打印信息并自动并入。判断按能量而非带序，为推翻"能级升序 $\varepsilon_1\le\varepsilon_2\le\dots$"的
  工作假定做好准备（该假定仅供按带序取 $E$ 的调用方使用，已在代码注释中说明）。
- 简并容差 `ENERGY_DEGENERACY_TOL = 1e-8` Ha（操作守卫）。

两个原语均以三方向结构体 `GradHPsi`（输入，$(∂H/∂k_\alpha)|ψ_n⟩$）与 `PsiDerivativeOut`（输出，累加语义）暴露，
空 span = 跳过该方向；`computePsiDerivative` 对请求方向只算一次梯度、多次复用。

测试（@test/support/test_psi_derivative.cpp）验证：单态贡献公式（低于/高于目标能级）、分解恒等式
$\sum_{n'<n}\text{原语1} + \text{原语2}(\{0..n\})$ 与 `computePsiDerivative` 逐元素 bit-exact、
严格守卫抛错与 autoIncludeLower 恢复、简并对守卫、全带排除为良定义查询。
