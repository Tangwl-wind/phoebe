# 外部导入的 magnons 能带结构接入指南

为了解决当前代码无法像声子一样在程序内部计算 magnons 能带结构的问题，可以使用新增的 `ActiveBandStructure::fromTabulatedData` 接口，把外部计算好的能量与本征矢量直接灌入散射矩阵构建流程。

## 需要准备的数据
- 与目标声子 `q` 网格兼容的 magnon k 点列表（使用 `Points` 构造）。
- 每个 k 点的能带能量 `Eigen::VectorXd`，长度等于 magnon 能带数，所有 k 点长度必须一致。
- 若需要对称化/耦合计算的本征矢量（可选）：每个 k 点的方阵 `Eigen::MatrixXcd`（大小为 `nbands × nbands`）。

> 已提供一个最小可运行示例，见 `example/magnon-tabulated/` 目录，包含 k 点、能量、本征矢量的文本输入模板。

> 注意：`fromTabulatedData` 是在驱动程序里调用的 C++ 接口，不是 `*.in` 输入文件的关键字。需要在构建 `PhScatteringMatrix` 之前完成加载与注册。

> 若需要通过 `phMagJFileName` 输入 J 张量（磁交换常数对位移的导数），可参考 `example/magnon-j/` 中的 J 文件格式示例。

## 如何构建 magnon BandStructure
```c++
// 1) 准备晶格与 k 网格
Crystal crystal = /* 用户自备的晶格 */;
Eigen::Vector3i magMesh(/* nkx, nky, nkz */);
Points magPoints(crystal, magMesh);

// 2) 读取或生成外部能量/本征矢量数组
std::vector<Eigen::VectorXd> magEnergies(magPoints.getNumPoints());
std::vector<Eigen::MatrixXcd> magEigenvectors(magPoints.getNumPoints());
// ...填充每个 k 点的数据...

// 3) 构建 magnon band structure（不需要 Hamiltonian）
Particle magnon(Particle::magnon); // 使用外部定义的粒子类型
ActiveBandStructure magBand = ActiveBandStructure::fromTabulatedData(
    magnon, magPoints, magEnergies, magEigenvectors);

// 4) 将 magBand 传入 PhScatteringMatrix
phScatteringMatrix.setPhononMagnonCoupling(&magBand, phMagCoupling);
```

> 提示：如果暂时没有本征矢量数据，可以传入空的 `eigenvectorsByPoint` 向量；接口会仅使用能量完成构造。

## 输入格式建议
- 建议在前处理阶段将外部计算（如自旋波理论、格林函数或第一性原理磁激发）得到的频率与本征矢量保存为易于解析的文本/二进制文件（例如 `npz` 或 `hdf5`）。随后在 C++ 层读取为 `std::vector<Eigen::VectorXd>` 与 `std::vector<Eigen::MatrixXcd>` 即可，无需修改 BTE 主流程。`example/magnon-tabulated/` 中的示例文本可以直接改写为你自己的数据。
- 若存在 MPI 并行，`fromTabulatedData` 会自动在各进程间归约数据，无需额外同步。
