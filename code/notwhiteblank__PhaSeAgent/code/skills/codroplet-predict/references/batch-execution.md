# 批量执行与恢复

已部署环境提供资源 JSON，其中 `codroplet` 包含 Python、AF2 权重、checkpoint、GPU 环境、
固定运行版本 `runtime_id` 及 MSA 配置。底座在 `bash(..., env="llps-gpu")` 中会自动注入 `PHASEAGENT_CONDENSATE_RESOURCES`（`run_batch.py` 默认自动读取，无需手传 `--resources`）。

输入为完整 FASTA 和三列 TSV：`pair_id`, `id_1`, `id_2`，后两列对应 FASTA 首 token。
同一比较批次提交一次：

```bash
python <skill>/scripts/run_batch.py \
  --fasta proteins.fasta --pairs pairs.tsv --out results/codroplet --cache cache/codroplet
```

驱动器使用资源 JSON 中的 Python 运行真实模型，保留 venv 解释器的符号链接路径，要求 GPU，
不自动降级 CPU。FASTA 不静默截短；默认最大长度 1024，超长对象返回 `unsupported_length`。
调整该限制需要独立确认模型适用性与资源，不由执行者为了通过运行自行放宽。

## MSA 路线

- `msa.backend=local-hhblits`：使用部署完成的 HHsuite 数据库、`database.json` 和 HHblits。
  资源身份、迭代次数、E-value 与 MSA 校验值写入结果。数据库缺失、权限不足或恢复未完成返回具体故障。
- `msa.backend=online`：保留宿主网络与代理设置。`network_budget_seconds` 约束整个批次网络工作，
  `request_timeout_seconds` 约束单次，`attempts` 约束次数。需声明 `database_release` 和 `runtime_id`。
  不自动安装、切换其他在线服务或改用单序列。
- 只有资源中显式声明 `fallback=local-hhblits` 才使用预部署备用路线；在线失败后整个比较批次
  统一使用本地路线，并记录切换原因。HHsuite 本地 UniRef30 与公共 MMseqs2 的 UniRef/env 路线不等价，
  不将两者结果当作同配置重复或直接混排。

## 缓存与状态

MSA、表示和配对分别缓存。身份包含真实序列、MSA 方法/数据库/参数、MSA 内容、权重、代码和
部署运行版本；升级环境时更新 `runtime_id`。任务目录与缓存目录须处于当前任务允许写入的范围。
原生输出及失败日志保留，重试建立新 attempt，已完成表示可直接复用。

`status.json` 保存逐蛋白和逐对状态；`scores.tsv` 覆盖全部请求对，包括缺失和失败。
全局 score 是作者 sigmoid 后的 0–1 配对分数，profile 是未过 sigmoid 的近似逐位置输出。
配对缓存还包含作者的 padding/crop 长度；仅补算较短对象时最多重复一对最长输入，保持原 padding 上下文。

退出码 0 表示本批完成，2 表示部分完成，1 表示输入/资源受阻；`failure.json` 给出具体故障。
修复资源后用原命令恢复。缓存损坏不伪装成科学阴性，不自动重写来源或覆盖旧结果。
输入改变时使用新的 `--out`，可复用相同 `--cache`。

作业由宿主的后台执行/完成通知接口承载；本驱动不调用模型监控进度，也不新建通知服务。
