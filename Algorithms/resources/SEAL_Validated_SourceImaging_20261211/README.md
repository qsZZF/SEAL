# SEAL 源成像算法快照

本目录提供按类别存放的 MATLAB 源码。保留各算法的目录层级，以及私有函数和共享依赖。

[Monte Carlo 模拟与复现](../../../SEAL_MonteCarlo/README.md) 提供球模型和 BEM 生成脚本、参数预设与批量评估示例。从仓库根目录运行 `addpath('SEAL_MonteCarlo'); example_monte_carlo();` 可检查一轮完整的生成、求解和复现。

从仓库根目录启动 MATLAB 后，可运行以下命令加入这份快照。

    snapshot = fullfile(pwd, 'Algorithms', 'resources', 'SEAL_Validated_SourceImaging_20261211');
    addpath(genpath(snapshot), '-begin');

在 MATLAB R2021b Update 1 上验证。FAST-IRES 的默认噪声界使用 Statistics and Machine Learning Toolbox，uSTAR 的微状态平滑使用 Signal Processing Toolbox。具体输入与选项见各入口的帮助文本。

## 2026-12-13 更新

- [VSSI-GGD](SpatioTemporal/seal_VSSI_GGD.m) 支持非凸变分稀疏估计，包含自适应 ρ、停滞时的备选更新及联合收敛检查。请保留 [私有线性求解函数](SpatioTemporal/private/seal_ggd_system.m)。默认外层上限仍为 10 轮，内层达到容差时还需要检查返回参数中的 `Converged` 和 `ExitReason`。
- [STOUT](SpatioTemporal/seal_STOUT.m) 与 TFMxNE 共用 [时频块坐标求解函数](SpatioTemporal/private/seal_tfmxne_bcd.m)。STOUT 的字典系数会映射回源空间。
- [Lq-ADMM](Sparsity/seal_Lq_ADMM.m) 修正分数阶近端更新和残差判断。默认数据项为 L2，可通过 `'DataFidelity','L1'` 选择平滑 L1 数据项。
- [FOCUSS](Sparsity/seal_FOCUSS.m) 保留零正则残差容差修复，并复用活跃源块计算组能量。优化前后的默认源估计与迭代历史在球模型、BEM 和 DBS 共 27 例中逐元素一致。

SEAL 的许可见 LICENSE_SEAL.txt。Dependencies/invertmeeg 包含上游源代码及其许可。其他来源和署名随对应源文件保留。
