# PSPire

## 依据与适用侧重

Hou et al. (2024)，DOI：10.1038/s41467-024-46445-y；[作者仓库](https://github.com/TongjiZhanglab/PSPire)。

从 LLPSDB、PhaSePro、PhaSepDB、DrLLPS 整理蛋白标签，整合残基和结构表面特征，使用 XGBoost。它补充识别缺少 IDR 的相分离蛋白，也能处理含 IDR 的蛋白；不要把“能预测无 IDR 蛋白”扩大为已解决所有膜蛋白或胞外蛋白的预测。

## 安装与调用

下面按作者 Conda 路线整理；版本属于模型兼容要求，不能直接改为全部最新版：

```bash
git clone https://github.com/TongjiZhanglab/PSPire.git
conda create -n pspire python=3.8
conda activate pspire
conda install -c salilab dssp=2.2.1
conda install -c conda-forge pymol-open-source
conda install xgboost=1.6.2 scikit-learn=1.1.2 biopython numpy pandas requests
cd PSPire
python PSPire.py -u P09651 -o /absolute/path/pspire.csv
```

也支持 `-p` 指定本地 PDB、`-f` 指定 ID／PDB 路径清单、`-d` 指定结构目录。必须核对 PDB 序列与分析对象，不能给截短序列配全长结构。原训练使用 PSAIA 计算 RSA；无法使用时程序可改用 DSSP，报告标明实际来源。

`--ignore`、`--mobidb`、磷酸化 `-s` 等属于不同输入／特征选择，按实际任务使用。结构 pLDDT 阈值 `-t` 和 RSA `-c` 都不是最终 LLPS 分类阈值。

## 结果与阈值

CSV 的 `Score` 越高，模型越支持相分离。保留 `Include_IDRs`、`SSUP_regions`、正负 sticker 区段。`Include_IDRs=No` 只是无序区域分类，不是 LLPS 阴性。

README 给出了高分示例，但示例值不构成分类界线。没有核实到可跨模型／特征设置复用的固定 `Score` 界线，因此保留连续值，不自行补 0.5。文中的 pLDDT <50 是结构特征定义。

作者预计算评分应按物种、人类是否使用磷酸化特征、AlphaFold 版本分别读取。没有匹配的完整评分表时，跳过分位判读，不据几个示例估计。
