# `ph_scattering.cpp` 中新增声子-磁振子散射实现说明

## 背景
在 `ph_scattering.cpp` 里新增了 `addPhMagScattering` 函数，用于在波尔兹曼输运流程中把声子与磁振子的相互作用写入散射矩阵或线宽。它复用现有声子-声子框架的接口（`BasePhScatteringMatrix`、`Context`、BTE 人口向量）并调用新增的 `InteractionPhMag` 耦合器获取声子-磁振子的矩阵元。

## 主要流程
1. **初始化与循环控制**：使用 `LoopPrint` 统计进度，并通过 `mpi->divideWorkIter` 将声子态平均分配到各 MPI rank，保持与原声子-声子散射相同的并行策略。【F:src/bte/ph_scattering.cpp†L595-L614】
2. **目标态检索**：对每个声子态，提取能量、特征向量和波矢，随后遍历所有磁振子初态（在各 rank 上并行迭代）。【F:src/bte/ph_scattering.cpp†L604-L625】
3. **动量守恒匹配**：根据 `k±q` 计算吸收和发射两种磁振子末态的候选点，利用磁振子网格的 `isPointStored` 判断是否落在离散网格上；若两者都不合法则跳过。【F:src/bte/ph_scattering.cpp†L626-L637】
4. **耦合获取**：调用 `InteractionPhMag::getCouplingsSquared` 一次性返回吸收（`k+q`）与发射（`k−q`）过程的耦合常数张量，输入包括声子/磁振子特征向量和对应波矢。【F:src/bte/ph_scattering.cpp†L638-L665】
5. **吸收过程写入**：遍历可用的 `k+q` 末态，使用 `DeltaFunction` 对能量守恒进行展宽，计算速率 `π |g|² n_k (n_{k+q}+1) δ / N_k`。根据 `matrixCase` 写入线宽、对角矩阵元或矩阵-向量乘积，保持与现有声子-声子路径一致。【F:src/bte/ph_scattering.cpp†L671-L705】
6. **发射过程写入**：对 `k−q` 末态重复能量守恒与速率计算，权重为 `π |g|² n_{k−q} (n_k+1) δ / N_k`，同样区分矩阵构建或乘积模式写回结果。【F:src/bte/ph_scattering.cpp†L707-L739】

## 关键点
- **占据处理**：声子占据由目标声子态隐含，函数接口中的 `phBose` 未直接使用；磁振子占据通过 `magBose` 提供，用于吸收和发射的玻色因子组合。【F:src/bte/ph_scattering.cpp†L585-L704】
- **并行与归约**：声子态在 rank 间分片，而磁振子态在每个 rank 全量遍历，保持线宽/矩阵写回在调用端统一归约的设计假设。【F:src/bte/ph_scattering.cpp†L599-L746】
- **对称与索引**：当前实现仅更新声子对角块（`iBtePh`），未执行声子-磁振子的交叉对称化，符合“耦合块写回声子方程右侧”这一初始需求。【F:src/bte/ph_scattering.cpp†L686-L739】
