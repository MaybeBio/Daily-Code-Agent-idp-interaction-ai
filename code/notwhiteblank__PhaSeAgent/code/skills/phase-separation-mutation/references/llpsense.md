# LLPSense

## 依据与适用范围

Nature Communications，2026，DOI 10.1038/s41467-026-76248-2；[仓库与 README](https://github.com/NearNiah/LLPSense)。模型以 LLPSDB v2 的单蛋白体外体系为基础，组合 ProtT5 序列表征和 13 项环境变量，使用 XGBoost 预测给定条件下的 LLPS。它不是由全部增强／减弱突变标签训练的独立效应分类器。

适用于固定环境下的 WT／Mut 比较及环境响应扫描。不能把单蛋白条件模型直接解释成 RNA／多蛋白共凝聚模型；LLPSeq 是仓库中另一个序列模型，与 LLPSense 分开记录。

## 安装与输入

作者测试环境包含 Python 3.10.14、CUDA 11.8，容器基础镜像为 `pytorch/pytorch:2.3.1-cuda11.8-cudnn8-devel`。已有兼容环境时：

```bash
git clone https://github.com/NearNiah/LLPSense.git
cd LLPSense
python -m pip install -r requirements.txt
```

依赖安装之后，检查配置指定的预测权重、ProtT5 模型／缓存和特征资源是否存在。接口按 commit `deddce28b2895c23cf564fbe7f8de53a2a679b58` 整理。默认配置是 `configs/LLPSense.yaml`，`standalone.model_path` 指向 `models/LLPSense.pkl`；T5 入口默认从 `Rostlab/prot_t5_xl_half_uniref50-enc` 加载 tokenizer 与编码器。配置改为本地权重／缓存时记录实际位置与版本；不要混入 LLPSeq 的权重。不要通过运行训练脚本弥补缺失权重。记录资源与配置版本；嵌入计算的资源需求与最后 XGBoost 推理分别估算。

使用作者 `data/raw/Data_template.xlsx`，每行一条序列和一组条件。WT／Mut 比较通常直接准备成对的行，经标准预处理进入预测，无需展开所有替换。列名保持模板原样：

| 列 | 单位 |
| --- | --- |
| `Protein_name`、`Sequence` | 唯一记录名、实际氨基酸序列 |
| `Conc` | µM |
| `pH`、`temp` | pH、°C |
| `MgCl2`、`NaCl`、`KCl` | mM |
| `PEG300-1k`、`PEG3k-6k`、`PEG8k-20k`、`Ficoll`、`Dextran -40`、`Dextran 70-`、`Glycerol` | %，按模板分类 |

`label` 与 `cluster/group` 在新样本预测时可以留空；未知条件不要自行填零，零表示该成分不存在。README 的字段允许范围不等于整个范围都有充分训练支持。

## 调用

以下命令在仓库根目录运行，文件名对应模板；使用自己的文件时同步修改 basename：

```bash
python -m preprocess.process_db --srcfilename=Data_template.xlsx
python -m preprocess.extract_feat --feature_type=t5 --srcfilename=Data_template.npz
python LLPSense_standalone.py standalone.exp_task=predict data.test_file=data/processed/Data_template.npz expname=paired_variants
```

标准预测写入 `outputs/results/LLPSense_<expname>/predict.xlsx` 的 `Results` 工作表；字段含 `Protein_Name`、`Sequence`、条件列及 `Predicted_Probability`。全替换任务对应 `mutation.xlsx`。保留完整表和日志，确认序列、条件与每行输出一一对应。

用户明确要求原生完整突变扫描时，预处理入口与任务为：

```bash
python -m preprocess.process_mut --srcfilename=Data_template.xlsx
python -m preprocess.extract_feat --feature_type=t5 --srcfilename=Data_template.npz
python LLPSense_standalone.py standalone.exp_task=mut data.mut_file=data/processed/Data_template.npz expname=mutation_scan
```

标准预测与全替换扫描使用独立文件名／工作副本，避免同名处理结果覆盖。扫描条件的原生任务为 `standalone.exp_task=mut_screen`，配合 `standalone.screen=temp`、`conc`、`pH` 或 `nacl`；条件网格及基础环境按 README 和 `preprocess/misc.py` 核对，不能只看到参数名就假定所有其他条件固定正确。

## 结果与阈值

比较同一条件下的 `P_mut − P_wt`，并保留两者的原始预测值。正差表示模型在该条件下更支持突变体形成浓相，不能换算成饱和浓度变化。上述固定版本使用 `Predicted_Probability`；升级后重新核对导出结构，不混用发表表中的 `Probability` 列名。

发表版 Fig.2 的候选筛选要求在 10–50 °C 扫描中至少一个条件点的预测值 **>0.5**。这是该温度筛选流程的规则，不是 `ΔP` 的效应阈值。发表版标准条件为 **100 µM 蛋白、pH 7.3、160 mM NaCl、25 °C、无其他添加剂**；复用标准条件结果时逐项核对。

**突变差值多大算有效：没有核实到统一界线。** 保留连续差值。已有完整扫描和条件背景可以辅助说明相对位置，但不能用跨条件背景或蛋白组分位判断某个突变显著。

条件扫描的斜率、阈值移动和固定条件差值分别报告。温度响应斜率的正负描述升温后的响应方向，不直接表示突变总体增强／减弱；更不能把模型输出的交叉点称为实测相边界。固定条件比较始终使用实际输入的环境；作者的标准条件不是未知实验条件的默认填充值。

## 已有结果的分布参考

| 总体／输出 | 有效数 | P05 | 中位数 | P95 | P99 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 人类标准条件预测概率 | 20297 | 0.05167 | 0.19474 | 0.58253 | 0.76250 |
| α-syn 单替换 `ΔP` | 2660 | −0.06745 | −0.01643 | 0.01719 | 0.03256 |

第一行来自发表版 Source Data 的 `Supp. Fig. 15` 标准条件列；其余 22 个条件各有单独输出，不能混合为一个背景，也没有保证去除训练重叠。第二行来自 `Fig. 4-5`：140 aa α-syn 的 19×140 个单替换，排除 WT；WT 概率约 0.204078，每个差值均为 `P_mut − P_wt`。分位采用 linear 方法，仅适用于这一条蛋白、这一组条件，不能作为其他蛋白的增强／减弱界线。

如果另外复用作者结果，先辨认以下区别：

- `Fig. 4-5` 同时列出 LLPSense 和 LLPSeq，不混读两组概率；已发表表头也不保证与当前独立版导出字段一致。
- Supplementary Data 1 的 1681 个条目是筛选后候选，不是完整蛋白组背景；Data 2–3 是 SHAP 数据。
- SI 的 Table 1 是分类器比较，Table 2 才是 α-syn 设计变体。旧版 README 的表号不直接用来推断文件内容。
- UBQLN4 温度响应斜率用于描述 LCST／UCST 响应改造，与固定条件概率差分别报告。
- TDP-43 验证中使用过毒性代理，不能将毒性变化逐点当作直接 LLPS 测量。

