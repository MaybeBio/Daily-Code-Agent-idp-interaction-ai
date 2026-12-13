---
name: phaseagent-sdb
description: 查询本地整合的相分离相关数据库快照，按 UniProt、基因、凝聚体或关键词返回跨库记录与来源。用于 PhaSepDB、LLPSDB、DrLLPS、CD-CODE 等记录核查、成员提名和文献线索发现；区分数据库注释、实验、预测及通路背景。
metadata:
  skill_level: operation
---

# 相分离数据库聚合查询

相分离蛋白、凝聚体成员或跨库证据问题可先查询本地 SDB，无需逐个访问官网。使用 Python 3 标准库，脚本以只读模式打开 SQLite/FTS5 索引。命令在本 Skill 目录执行；从其他目录调用时使用脚本的解析后绝对路径。

## 数据与准备

数据库由 `scripts/sdb.py` 按 `$PHASEAGENT_SDB`、`$PHASEAGENT_DATALAKE_ROOT/llps/`、Skill 内 `data/` 与仓库内置 `resources/phase-separation/data/sdb/` 顺序自动解析（与当前工作目录无关）；独立分发时通过 `PHASEAGENT_SDB` 传入 SQLite 路径即可，不把数据库打进 Skill 发布包。

当前部署为 v2.0.0，快照日期 2026-07-20：17 个来源、289,822 条记录。版本、来源地址及校验值见数据目录内 `source_db_index.manifest.json`；实际覆盖先用 `list-dbs` 核对。来源包括 PhaSepDB（索引名 `phasepDB`）、LLPSDB（`llpsdb`）、DrLLPS（`drllps`）、CD-CODE（`CDCODE`）、MLOsMetaDB、RNAgranuleDB、PhaSePred、RPS、PhaSeDis（`phasedis`）、BAV-LLPS、RNAPhaSep（`rnaphasep`）、PhaSePro、PrionScan、DisPhaseDB、DisProt、CORUM、Reactome。

这是本地快照，不能写成当天在线数据库检索。缺少索引时报告本地资源未装配；空结果表示所查快照和字段未命中。需要最新覆盖或核查特定条目时访问官方来源；PhaSepDB 官方入口为 https://db.phasep.pro/，其他来源地址从 manifest 核对，不按数据库名字拼域名。

## 选择查询

```bash
python3 scripts/sdb.py list-dbs
python3 scripts/sdb.py by-uniprot O43781
python3 scripts/sdb.py by-gene DYRK3 --organism "Homo sapiens"
python3 scripts/sdb.py search DYRK3 --source phasepDB --limit 30 --per-source-limit 30
python3 scripts/sdb.py by-condensate nucleolus --limit 100
python3 scripts/sdb.py get '<返回的 record_id>'
python3 scripts/sdb.py intersect --all-of drllps,phasepDB --organism "Homo sapiens" --limit 20
```

优先用 accession 核对对象，再用基因名、别名或全文检索补查；物种、异构体和实验构建体保持原分辨率。LLPSDB 等记录可能没有 UniProt，不能以 accession 查询为空断言未收录。`--source` 使用 `list-dbs` 返回的原生名称。

默认输出 JSON；`--text` 用于简要查看。按需调整 `--limit`，保留截断信息；`search` 另受 `--per-source-limit` 限制。精查记录使用 `get` 读取完整 raw JSON，保留原生字段、来源文件、记录标识和 PMID。`by-uniprot` 的 `by_database` 可核查各库记录分布。

## 解释与交接

- PhaSepDB 的 summary、DrLLPS 的角色标签、LLPSDB 的实验条件和 PhaSePred 的预测分数分别解释，不统一改为 driver/client 结论。CORUM、Reactome 和 DisProt 命中分别提供复合物、通路和无序背景，不能直接证明相分离。
- 凝聚体查询可能使用从自由文本提取的标签，需用原始记录核验成员归属；同凝聚体不等于直接互作或招募。返回提名路径和原条件，不自动展开成已验证蛋白对。
- 跨库收录会重复同一研究；库数和记录数不等于独立实验证据数，排序也不是可信度评分。`intersect` 的角色等条件可能由同一蛋白的不同记录分别满足，需回查逐条来源。
- 数据库记录是二手整理。未读原文时写“该库标注”，沿 PMID 读取原文后再报告实验结论；文献阅读使用当前可用的检索和正文工具，不依赖旧系统的 EB CLI。

返回对象身份、各库实际记录、证据类型、条件、原始引用及快照日期；缺字段保持未知。保存本次查询和必要的原始响应，说明截断、别名歧义、未覆盖范围及需要原文确认的问题。CLI 的退出码 1 可能表示无命中，应结合 JSON 判断，不把有效空结果当作访问故障。

单个条目的核查或少量候选的溯源用带记录 ID 的表。需要解释单个 accession 的跨库收录分布时，
可用 `by-uniprot` 的 `by_database` 画各库记录数条形图，并标明快照和精确 accession 匹配范围。
该计数来自应用显示上限前的全部匹配记录。图的轴写快照记录数，实验证据另按原研究和条件核对。

比较多个蛋白的来源覆盖时，用规范蛋白 × 数据库的命中矩阵，或在覆盖已核实的集合上用 UpSet 图展示交集。
分开标记未查、截断、身份未决与在已查范围内未检出。`intersect` 的 `count` 是应用 `--limit` 后的返回量，
在该结果上作图须注明实际子集。库命中支持追查原记录，具体关系按原实验和背景解释。
