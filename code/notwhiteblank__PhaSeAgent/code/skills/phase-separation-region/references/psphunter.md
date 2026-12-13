# PSPHunter：区域与突变模块

## 依据与模型

Sun et al.，Nature Communications，2024，DOI 10.1038/s41467-024-46901-9；[作者仓库](https://github.com/jsun9003/PSPHunter)、[网页入口](http://psphunter.stemcellding.org/)。

完整模型整合序列及功能特征，使用 RF 判断相分离蛋白；区域通过缺失后重评分定位。仓库独立演示使用 **word2vec 子模型**，不能与完整模型不加说明地互换，也不能写成用实验关键区域标签训练的区域分类器。

## 安装与调用

克隆仓库后，按对应版本 README 准备 Python／Perl 依赖、`datasets/wordvec/` 及 `Trained_model/`。区域独立脚本还检查 `bedtools`、`sort` 与 Perl `Data::Printer`。完整特征模型另外涉及 BLAST、HH-suite、SPINE-D、SNBRFinder、GPS 等，独立子模型运行成功不代表完整特征链已准备好。

作者 README 给出的独立示例为：

```bash
git clone https://github.com/jsun9003/PSPHunter.git
cd PSPHunter/Test
perl ../scripts/Standalone/predict_proteinProb.pl -i seq.fasta
perl ../scripts/Standalone/predict_DrivingRegion.pl -i seq.fasta -o driving_regions.tsv
```

commit `4c18731ae869baf35bfdfd21446ca235b6318045` 的 `pixi.toml` 记录 Python 3.10、scikit-learn 1.2.0、joblib 1.4 系列、Perl、bedtools 等依赖。其 `predict` task 指向 `predict_proteinProb.pl`，不是完整特征合并模型或区域／突变模块；任务命令还带有 `xargs` 字样，需运行前核对参数传递。因此按独立脚本明确调用，并核对 Perl 模块是否齐备。

输入 `seq.fasta` 是经核对的 WT；每次使用一条记录和独立工作目录，并记录实际模型目录。脚本使用固定临时目录并清理中间文件，不在同一目录并发运行。需要保留原始窗口表时，在经过核对的工作副本中管理输出；改过脚本要注明补丁。

突变扫描入口为：

```bash
perl ../scripts/Standalone/predict_MutationEffect.pl -i seq.fasta -o mutation_raw.tsv
```

这个入口不接收“仅指定几个变体”的参数，会生成每个常规残基的 20 种替换，包含原残基自身。少量指定变体可用相同子模型分别给 WT／Mut 评分，固定模型与设置分别保存 WT／Mut 原始分数，再计算 `S_mut − S_wt`，不冒称运行了选择性原生扫描。

## 区域输出

按 [DrivingRegion 源码](https://github.com/jsun9003/PSPHunter/blob/main/scripts/Standalone/predict_DrivingRegion.pl) 核对：当前脚本使用 20 aa 连续缺失，步长 1；计算一组缺失序列的评分，再按“删除后得分较低”筛选并合并候选。其比较基线包含所有删除窗口的平均分，并非直接逐窗口计算 WT 减删除后的差值。

结果列为 `Pos`、`AA`、`Prob`、`DRegion`。`Pos` 是输入中的 1-based 残基位置；`Prob` 来自映射到该位置的删除窗口评分，缺失记为 `-`；`DRegion` 是脚本筛选出的区域标记。**低 `Prob` 才可能对应删除后模型评分降低，不应按高分定位驱动位点。** `DRegion=1` 是模型候选，不是实验标签。

当前实现有长度相关的候选窗口比例及最多 3 个合并区的规则；这些是启发式筛选，不是通用统计显著性阈值。`-t` 虽出现在参数说明中，循环内部又固定窗口为 20，不能仅传参就声称改变了窗口。内部 BED 中间坐标与最终逐残基标记还须核对端点；保留最终原生 `Pos` 并核验序列，不直接按标准 BED 转换所有中间区间。

## 突变输出

[MutationEffect 源码](https://github.com/jsun9003/PSPHunter/blob/main/scripts/Standalone/predict_MutationEffect.pl) 另写 `<FASTA_ID>.InProbAVG.txt`，包含 `SeqIndex`、`AA` 及按字母排序的 20 个替换列。`-o` 文件只有内部行号与分数，不能单独据它恢复变体；保留带位点与替换列的矩阵。

同一行原残基对应的列是该位点 WT 对照，可计算 `S_mut − S_same-residue`。核对各行 WT 对照一致性、缺失列和原始精度后再判读。原生分数先格式化为 3 位小数，因此显示差值为 0 不代表模型或真实效应精确为零。

**突变显著效应的统一阈值：未核实。** 分数差仅表示该子模型的相对变化，不直接换算增强／减弱幅度。当前源码写临时 FASTA 的一处换行表达存在疑点，正式运行前应检查实际临时序列和版本；不能只因命令退出成功就接受结果。这些限制对应上述固定版本；采用作者修复版或补丁时记录版本，先核验实际序列和坐标再交付结果。
