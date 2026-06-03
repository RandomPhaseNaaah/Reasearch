# Science 2023 时域晶格中的反射边界与有效子空间

# Reflective Boundary and Effective Subspace in the Science 2023 Time Mesh

这条笔记记录当前关于 Science 2023 时域 mesh lattice MATLAB 模拟中反射边界和 Floquet 算符幺正性检查的约定。

This note records the current convention for treating reflective boundaries and checking the unitarity of Floquet operators in the local Science 2023 time-domain mesh MATLAB simulations.

## 核心结论

## Core Point

在交错的时域晶格中，边界振幅 `v_1` 和 `u_L` 可以理解为非物理传播通道，而不是有效的动力学自由度。在当前记号下，下一步的 `v_j` 来自相邻的 `v_{j+1}` 方向，因此最左端的 `v_1` 没有有效的入射格点；同理，最右端的 `u_L` 也没有有效的入射格点。

In the staggered time-domain mesh, the boundary amplitudes `v_1` and `u_L` should be interpreted as non-physical channels rather than active dynamical degrees of freedom. In the current convention, `v_j` at the next step is sourced from the neighboring `v_{j+1}` side, so the leftmost `v_1` has no valid incoming lattice site. Similarly, the rightmost `u_L` has no valid incoming site.

因此，当前反射边界约定自然要求

Therefore, the natural boundary convention is

```text
v_1 = 0,    u_L = 0.
```

如果仍然把这两个通道包含在完整嵌入向量中，

If these two channels are still included in the full embedded vector,

```text
psi_full = [v_1, u_1, v_2, u_2, ..., v_L, u_L]^T,
```

那么完整嵌入矩阵 `UF_full` 不应被要求满足

then the full embedded matrix `UF_full` should not be expected to satisfy

```text
UF_full' * UF_full = I_full.
```

正确的幺正性检查应当在去掉这两个无效边界通道后的物理有效子空间中进行。

The correct unitarity check should be performed in the physical effective subspace obtained after removing these two invalid boundary channels.

## MATLAB 检查方式

## Practical MATLAB Check

对于当前交错排序，需要去掉第 `1` 个自由度 `v_1` 和最后一个自由度 `u_L`，再检查幺正性：

For the current interleaved ordering, remove index `1` (`v_1`) and the last index (`u_L`) before checking unitarity:

```matlab
valid = true(size(UF,1),1);
valid([1,end]) = false;

UF_phys = UF(valid,valid);
unitary_err_phys = norm(UF_phys'*UF_phys - eye(size(UF_phys)));
eig_abs_err_phys = max(abs(abs(eig(UF_phys)) - 1));
```

在 `Science2023_20260602.m` 中，这个有效子空间检查给出机器精度量级的幺正性：

For `Science2023_20260602.m`, this reduced-subspace check gives machine-precision unitarity:

```text
norm(UF_phys' * UF_phys - I) ~= 2e-16
max(abs(abs(eig(UF_phys)) - 1)) ~= 3e-15
```

相比之下，完整嵌入空间中的结果

By contrast, the full-space result

```text
norm(UF_full' * UF_full - I_full) = 1
```

并不表示存在物理损耗。它主要说明 `UF_full` 包含两个由交错晶格边界条件约束为零的嵌入通道。

does not indicate physical loss. It mainly reflects that `UF_full` contains two embedded channels that are constrained to vanish by the staggered boundary geometry.

## 对模式计算的影响

## Consequence for Mode Calculations

用于热力学投影的线性 Floquet 模式应当从约化后的物理算符 `UF_phys` 中求解：

The linear Floquet modes used for thermodynamic projection should be computed from the reduced physical operator `UF_phys`:

```matlab
[V_phys, lambda_phys] = eig(UF_phys,'vector');
```

如果后续需要把本征模画回完整的 `u/v` 实空间网格，可以将约化本征模重新嵌入完整向量：

If the eigenmodes need to be plotted back on the full `u/v` real-space grid, each reduced eigenmode can be embedded into the full vector:

```matlab
psi_full = zeros(size(UF,1),1);
psi_full(valid) = psi_phys;
```

这样既保留了时域因果边界条件，又避免了完整嵌入矩阵中的非物理零通道污染本征谱和模式投影。

This keeps the time-domain causal boundary convention while avoiding contamination of the eigenspectrum and modal projection by non-physical zero channels in the full embedded matrix.

## 物理解释

## Physical Interpretation

反射边界本身不是非幺正性的来源。表观非幺正性只是在一个过大的嵌入状态空间中检查矩阵时出现的，因为这个空间包含了由交错时域晶格几何约束为零的边界通道。

The reflective boundary itself is not the source of non-unitarity. The apparent non-unitarity appears only when the matrix is tested in an enlarged embedded state space that includes boundary channels constrained to vanish by the staggered time-mesh geometry.

因此，正确的表述是：

The correct statement is therefore:

```text
UF_full is a constrained embedded map.
UF_phys is the unitary Floquet map on the physical subspace.
```

中文表述为：

Equivalently, in Chinese:

```text
UF_full 是带有边界约束的嵌入映射。
UF_phys 才是物理有效子空间上的幺正 Floquet 映射。
```
