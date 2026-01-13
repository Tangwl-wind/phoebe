# 示例：外部 tabulated magnon 能带输入

本目录提供可直接喂给 `ActiveBandStructure::fromTabulatedData` 的最小输入样例，包含 magnon k 点、能量以及本征矢量。所有文件均为文本格式，便于在 C++ 或 Python 侧解析。

## 文件列表
- `kpoints.txt`：以晶格倒格矢为单位的分数坐标，顺序即 `Points` 内部索引顺序。
- `energies_meV.txt`：按 k 点顺序排列的能量，单位为 meV（使用前请转换为代码约定的能量单位）。每行对应一个 k 点，列为各能带能量。
- `eigenvectors_complex.txt`：可选的复数本征矢量，按 k 点分块。每个 k 点用两行给出 2×2 矩阵：`re11 im11 re12 im12` / `re21 im21 re22 im22`，其他带数可类推。

## 如何加载（C++）
```c++
// 读取 k 点与能量（示例）
std::vector<Point> kpoints;
std::vector<Eigen::VectorXd> energies;
std::vector<Eigen::MatrixXcd> eigenvectors;

// 假设已读入 4 个 k 点、2 条能带的数据
for (int ik = 0; ik < 4; ++ik) {
  kpoints.push_back(Point(/* crystal */, Eigen::Vector3d(kx, ky, kz)));
  energies.push_back(Eigen::Vector2d(e1, e2) * EnergyConversion);

  Eigen::Matrix2cd ev;
  // 按文件格式填充 ev(...)
  eigenvectors.push_back(ev);
}

Points magPoints(crystal, kpoints);
Particle magnon(Particle::magnon);
ActiveBandStructure magBand = ActiveBandStructure::fromTabulatedData(
    magnon, magPoints, energies, eigenvectors);
```

## 如何加载（Python 原型）
```python
import numpy as np

ekpts = np.loadtxt('kpoints.txt')
energies = np.loadtxt('energies_meV.txt')  # meV -> 转成内部能量单位
with open('eigenvectors_complex.txt') as f:
    blocks = f.read().strip().split('\n\n')
    evs = []
    for block in blocks:
        rows = [list(map(float, r.split())) for r in block.split('\n')]
        mat = np.array(rows).reshape(2, 2, 2)  # (re/imag) 解析后转复数
        evs.append(mat[...,0] + 1j*mat[...,1])
```

> 提示：如果没有本征矢量，可将 `eigenvectors` 传空向量，`fromTabulatedData` 会仅使用能量完成构造。
