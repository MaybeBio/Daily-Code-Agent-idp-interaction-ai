# 执行入口

各预测器的安装、调用与结果定义都在主 skill 工具表对应的 reference 中；只读选中的工具。外部工具和权重由实际使用者按这些入口准备，skill 不包含论文、原始评分表或模型权重。

## 已有 PhaSePred 环境

在 PhaSeAgent 中统一通过 `bash(..., env="llps-cpu")` 调用 `phasepred`（底座自动注入 `XDG_DATA_HOME` 与 `DEEPCOIL_ENV_PREFIX`，无需手写前缀路径或 `conda activate`）；`SKILL_DIR` 表示当前 skill 目录。选择 SaPS、PdPS、hSaPS 或 hPdPS 中需要的模式：

```bash
phasepred check-tools --strict
phasepred predict --fasta /absolute/path/proteins.fasta --mode SaPS --output /absolute/path/saps.csv
```

注意：PhaSePred CLI 特征表以 FASTA ID 为键，对比同一蛋白的 WT 与突变体时使用唯一 FASTA ID（如 `>P35637_WT` 与 `>P35637_P525L`）。

人类模式输入资格、依赖安装、缺失特征和模型区别见 [PhaSePred](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/phasepred.md)。不要自动展开所有模式。

## 查询已有网站结果

需要 requests。按 accession 查询网站存档，再解析所需字段：

```bash
python "$SKILL_DIR/scripts/phasepred_api.py" P04637 --output /absolute/path/P04637.raw.json
python "$SKILL_DIR/scripts/phase_parse.py" --raw /absolute/path/P04637.raw.json --format json --output /absolute/path/summary.json
```

网站结果只适用于其记录对应的序列，不是对用户新提交序列重新推理。查询失败或未覆盖时保留状态；是否改用本地模型取决于用户任务和可用环境。

字段含义见 [字段说明](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/field-registry.md)。网络客户端只负责获取记录，解析成功不等于所有预测字段都有覆盖。自定义序列按 [PhaSePred](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/phasepred.md) 运行模型，按 `UniprotEntry` 映射 CSV 全部记录，保留诊断与缺失项。
