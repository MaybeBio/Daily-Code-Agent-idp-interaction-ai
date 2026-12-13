# PhaSePred

## 原始方法与本地版本

Chen et al. (2022)，DOI：10.1073/pnas.2115369119；[原网站](http://predict.phasep.pro/)；[本地实现的公开仓库](https://github.com/NotWhiteBlank/PhaSePred)。

原方法把 PhaSepDB、LLPSDB、PhaSePro 的实验蛋白分成 PS-Self 与 PS-Part，以多种序列特征训练 XGBoost 集成模型。人类模型还使用磷酸化频率和 DeepPhase 图像预测分数。SaPS 对应自组装，PdPS 对应伙伴依赖；这些类别不能机械等同于凝聚体里所有 scaffold／client 标签。

下述本地实现提供按论文数据和流程重训的模型，实际版本由安装包内的模型 manifest 确定。原网站存档、本地重训模型，以及特征重实现须分别报告，不能默认分数完全相同。

## 安装与调用

在 PhaSeAgent 中统一通过 `bash(..., env="llps-cpu")` 直接运行 `phasepred`（官方标准池已预装 `phasepred` 及依赖，底座自动注入数据目录与 `DEEPCOIL_ENV_PREFIX`）；常规科研任务直接运行 `phasepred predict`，禁止自建临时 `uv`/Python 环境。若宿主尚未安装 `llps-cpu`，由用户确认后运行 `phaseagent env install llps-cpu`。

```bash
phasepred check-tools --strict
phasepred predict --fasta /absolute/path/proteins.fasta --mode SaPS --output /absolute/path/saps.csv
```

需要 PdPS 时另跑选定模式、使用另一输出路径。hSaPS／hPdPS 还需 PhosphoSitePlus；DeepPhase 查表随包提供。不为了“装全”而重训模型。

| 模式 | 输入资格 |
| --- | --- |
| SaPS／PdPS | 8 特征序列模式；自定义区段仍需注明外推 |
| hSaPS／hPdPS | 仅用于已核实的人类 canonical 完全相同序列；不是异构体或人工切片 |

人类模式的 FASTA 首 token 使用 accession；同序列但不同 accession 也分别查表。调用工具不会自动替 Agent 证明身份资格。

## 结果与阈值

CSV 以 `UniprotEntry` 对照输入，每行保存 `score` 及原始特征。保存模式、`missing_features`、stderr、版本、模型与查表文件指纹。未收录磷酸化记录时的 `Phos freq=0.0` 可能来自填补，不能解释成已证实无磷酸化。内部 IDR 使用 ESpritz，不能与另行报告的 MobiDB 无序区混为一项。

0–1 分数越高表示对应类别的模型支持越强，但不是已校准概率。2022 年发表版 使用指定 **5% FPR** 的分类背景；它不是原始分数 0.05。没有核实可直接用于本地重训四模式的通用数值 cutoff。因此继续保留连续值；要以 FPR 定界，需使用相应模型和已说明标签背景重新校准，不把官网存档百分位代替校准。

优先查表：`scripts/phasepred_lookup.py` 读取
`PhaSePred/data/raw/external/phasepred_web/` 的 2022-02-11 存档；未命中再查网站 API，
仍未覆盖才用本地模型。查表结果和本地推理分别标注来源，不混为同一版本。

网站存档的实际分数分布见 [score-distributions.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/score-distributions.md)。可据此说“在该存档人类背景中处于较高分位”，不能据此写成“阳性概率”或本地模型的在线百分位。

8 特征模式可按相同序列复用结果；缓存同时核对序列、参数、模型和查表版本。缺失／额外输出行保留失败或待核实状态。批量预测必须按 ID 处理 CSV 全部行，不使用只取第一行的包装器。
