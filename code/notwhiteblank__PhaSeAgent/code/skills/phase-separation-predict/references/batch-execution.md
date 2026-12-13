# PhaSePred 批量执行

先查表，再计算。网站 2022-02-11 存档已下载到
`PhaSePred/data/raw/external/phasepred_web/`；`run_batch.py` 默认建一次 accession 索引后按需读取。
序列与 accession 一致且所选模式全覆盖时，直接输出存档的四个分数和 rnk，不启动特征或模型；
未覆盖的 accession 才进入本地评分。需要单独查看覆盖或产出缺失 FASTA 时，使用
`phase-separation-predict/scripts/phasepred_lookup.py`；需要联网补充时给 `run_batch.py` 加
`--lookup-web`，或给查表脚本加 `--offline` 禁用 API。结果表用 `source` 区分
`archive-lookup`、`web-api-2022-02-11` 和 `local-model`。

宿主提供已部署的资源 JSON，`phasepred` 字段声明 Python、源码、模型目录、工具入口、
查表文件和运行版本。使用 `PHASEAGENT_CONDENSATE_RESOURCES` 或实例的
`config/condensate-tools.json`，也可显式指定其他已准备资源。

```bash
python <skill>/scripts/run_batch.py --resources /path/to/condensate-tools.json \
  --fasta proteins.fasta --modes SaPS,PdPS \
  --out results/phasepred --cache cache/phasepred
```

仅运行问题所需模式。需要 hSaPS/hPdPS 时，通过 `--human-reference human-canonical.fasta`
提供已从可信来源核实的人类 canonical 序列；首 token 为 accession，或标准 `sp|accession|name`。
输入 accession 与该参考序列完全一致才进入人类模式，不将序列相同但 accession 不同的记录混用。
参考的物种与 canonical 资格由执行者根据来源确认，脚本只完成精确匹配。

## 执行行为

特征组件按批次调用，共享结果用于所选各模式；缓存包含 accession、序列、代码、工具入口、
相关查表和部署运行版本。失败组件有时间上限并保留日志，成功特征保存，下次恢复只补缺失组件。
升级工具环境或其外部模型时更新资源中的 `runtime_id`，不沿用旧缓存。

所有所需特征完整才评分；缺失返回 `missing_features`，资格未确认返回
`ineligible_human_input`，不会自动调用模型内的插补器为这些行生成分数。
零值特征与缺失分开。缺失一个人类查表特征不妨碍已完整的 SaPS/PdPS。
保留本地模型的 `stale` 标签和模型校验值，不将本地重训结果与网站存档当成同版本。

`features.json` 保存共享特征；`scores.tsv` 覆盖每个输入与所选模式，`status.json` 保存组件状态、
缺失项和模型来源。退出码 0=完成，2=部分完成，1=资源/输入受阻；失败细节见 `failure.json`。
恢复使用原命令；输入或模式改变时换 `--out`，可以保留同一 `--cache`。

输入就绪后一次提交后台作业，使用宿主完成通知取得结果。工具维护时用真实小批次确认完整
特征与模型链路；正式研究不重复安装、逐模式重算共享特征或增加固定多轮审核。
