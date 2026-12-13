# 单预测器与共识分歧

## 何时读取

检查短无序片段、共识边界，或某个区段在不同模型间差异明显时，提取单预测器结果。MobiDB-lite 主共识只保留长区段；单预测器和未平滑多数结果可以保留更短的区间，但不因更灵敏就当成更可靠。

八个单预测器已经参与 MobiDB-lite 共识，结果一致只说明共识来源一致，不能算新增的独立验证。ESpritz 的 DisProt／NMR／X-ray 模型采用不同的无序标签依据；DisEMBL 的 Hot Loop 与缺失残基也有不同定义，分歧时保留模型名称。

## 调用

从 MobiDB 或本地 NDJSON 提取所需字段，无需为了查看结果另装八个工具：

```bash
"$PYTHON" "$SKILL_DIR/scripts/idr_parse.py" records.ndjson \
  --fields meta_acc,meta_length,consensus_mobidb_lite,consensus_majority,predictor_iupred_long,predictor_iupred_short,predictor_espritz_d
```

全部字段及原始键映射见 [field-registry.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/field-registry.md)。本地 `mobidb` 格式主要输出单预测器区间和含量，并不保证提供它们的逐残基原始分数；需要曲线时先确认实际字段存在。

## 锁定版本的阈值

下面是 MobiDB-lite commit `2b97a28` 的 `_THRESHOLDS`，转换单预测器原始分数时使用 **≥**。这些值属于该集成版本，不自动用于独立安装的新版 IUPred／ESpritz 等工具，也不用来重新切分已经输出的区间。[源码依据](https://github.com/BioComputingUP/MobiDB-lite/blob/2b97a28ca3a74fc0a9ddc8be858010821e968705/src/mobidb_lite/consensus.py)

| 预测器／模型 | 解析字段 | 锁定阈值 | 关注点 |
| --- | --- | ---: | --- |
| DisEMBL Hot Loop | `predictor_disembl_hl` | 0.086 | Hot Loop 定义 |
| DisEMBL REM465 | `predictor_disembl_rem465` | 0.5 | X-ray 缺失残基定义 |
| ESpritz DisProt | `predictor_espritz_d` | 0.5072 | DisProt 标签依据 |
| ESpritz NMR | `predictor_espritz_n` | 0.3089 | NMR 标签依据 |
| ESpritz X-ray | `predictor_espritz_x` | 0.1434 | X-ray 标签依据 |
| GlobPlot | `predictor_globplot` | 0 | 球状／无序倾向定义 |
| IUPred long | `predictor_iupred_long` | 0.5 | 长无序倾向 |
| IUPred short | `predictor_iupred_short` | 0.5 | 短无序倾向 |

SEG 的低复杂度输出单独保留，不用它增加无序投票数。IUPred short 也不直接解释成预测结合位点或 MoRF。

## 判读

比较用户关注的区段被哪些模型覆盖、边界差在哪里；结合长区段过滤和实验注释解释差异。阈值附近的残基判读较敏感，不把所有原始分数当成校准概率，也不平均不同模型尺度。

来源：锁定源码及 [本地字段注册表](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/field-registry.md)。
