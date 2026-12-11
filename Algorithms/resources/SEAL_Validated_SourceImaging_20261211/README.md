# SEAL 源成像算法快照

本目录提供按类别存放的 MATLAB 源码。保留各算法的目录层级，以及私有函数和共享依赖。

从仓库根目录启动 MATLAB 后，可运行以下命令加入这份快照。

    snapshot = fullfile(pwd, 'Algorithms', 'resources', 'SEAL_Validated_SourceImaging_20261211');
    addpath(genpath(snapshot), '-begin');

在 MATLAB R2021b Update 1 上验证。FAST-IRES 的默认噪声界使用 Statistics and Machine Learning Toolbox，uSTAR 的微状态平滑使用 Signal Processing Toolbox。具体输入与选项见各入口的帮助文本。

FOCUSS 包含零正则残差容差修复。使用默认参数复跑球模型、BEM 和 DBS 共 27 例，与上一修复版的源估计、迭代历史和指标逐例一致。

SEAL 的许可见 LICENSE_SEAL.txt。Dependencies/invertmeeg 包含上游源代码及其许可。其他来源和署名随对应源文件保留。
