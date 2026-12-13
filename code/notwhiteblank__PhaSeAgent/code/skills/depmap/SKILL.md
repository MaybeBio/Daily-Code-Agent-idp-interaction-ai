---
name: depmap
description: 查询 DepMap 癌症细胞系依赖性数据（Chronos 基因效应、细胞系元数据）。先下载 release CSV（门户有 Cloudflare 人机验证，脚本自动下载失败时需浏览器手动下载或用 --url 直链），再调用 scripts/depmap_query.py 本地查询。
metadata:
  skill_level: operation
---

# DepMap 查询能力

## 共享缓存（先查这里）

底座自动注入只读本地缓存 `$PHASEAGENT_DATALAKE_ROOT/depmap/`：

- `23Q2/`：核心分析集（5 个文件），含 `CRISPRGeneEffect.csv`、`Model.csv`、`OmicsExpressionProteinCodingGenesTPMLogp1.csv`、`OmicsCNGene.csv`、`CRISPRInferredCommonEssentials.csv`。
- `26Q1/`：`CRISPRGeneEffect_26Q1.csv`、`Model_ChanghaoKan.csv`，附 `provenance.json`。

先查缓存，已有文件不要重复下载。一次分析只用同一个 release，不跨 release 比较 Chronos 分数。缓存说明和 SHA-256 见 `$PHASEAGENT_DATALAKE_ROOT/depmap/README.md`。

数据源是 Broad Cancer Dependency Map（https://depmap.org/portal/download/all）。
DepMap 无公开查询 API，且门户与 figshare 对脚本客户端有人机验证/反爬；
因此流程固定为**先下载 release CSV 到本地 data-dir，再用脚本离线查询**。
脚本 `scripts/depmap_query.py`（依赖 python3 + requests + pandas），
输出单行 JSON，退出码 0 成功、1 失败、2 输入错误。

```bash
# 第一步：下载（自动尝试；被验证页拦截时会给出手动指引）
"$PYTHON" "$SKILL_DIR/scripts/depmap_query.py" download --data-dir "$DATA" --file Chronos_gene_effect.csv
"$PYTHON" "$SKILL_DIR/scripts/depmap_query.py" download --data-dir "$DATA" --file Model.csv
# 有可用直链（浏览器复制 figshare ndownloader 链接）时：
"$PYTHON" "$SKILL_DIR/scripts/depmap_query.py" download --data-dir "$DATA" --file Chronos_gene_effect.csv --url "<直链>"
# 第二步：本地查询
"$PYTHON" "$SKILL_DIR/scripts/depmap_query.py" gene-effect --data-dir "$DATA" --gene SOX10 --top 10
"$PYTHON" "$SKILL_DIR/scripts/depmap_query.py" gene-effect --data-dir "$DATA" --gene MITF --cell-line A375
"$PYTHON" "$SKILL_DIR/scripts/depmap_query.py" models --data-dir "$DATA" --search SKMEL
"$PYTHON" "$SKILL_DIR/scripts/depmap_query.py" models --data-dir "$DATA" --disease melanoma
```

使用规则：

- 核心文件：`Chronos_gene_effect.csv`（CRISPR 敲除依赖性，行=细胞系
  DepMap_ID，列=带基因编号的基因）与 `Model.csv`（细胞系元数据）。
  两个文件应取自**同一 release**（如 DepMap Public 25Q2），报告中注明。
  表达/突变等其他 release 文件同样放入 data-dir，可按相同列约定处理。
- `gene-effect` 返回全库统计（min/median/frac<-0.5/-1.0）、最依赖细胞系
  top 列表和指定细胞系值。Chronos 分数越负依赖越强；常用阈值 -0.5，
  阈值是约定不是金标准，解释时说明。`Model.csv` 在场时自动把 DepMap_ID
  注释成细胞系名与疾病。
- `download` 被验证页拦截时报 `bot_verification`，这是来源受限，不是数据
  不存在；不要伪造下载成功，指引用户浏览器手动下载（或提供 --url 直链）。
  大文件（gene effect 约数百 MB）下载与 pandas 读取都需要足够磁盘/内存。
  不经过 HTTP 代理下载；用直连（`curl -q --noproxy '*'`，或 `requests`
  关闭 `trust_env`），并记录 URL、日期、字节数和 SHA-256。
- 细胞系结果是特定模型中的表型，不等于患者肿瘤中的必需性；跨 release
  数值不可直接比较。HTTP/解析错误是来源失败；空结果先核对基因符号
  及文件的基因编号后缀。引用注明 DepMap release 版本号与下载日期。

## 从功能依赖提出候选

按用户的疾病、亚型或状态定义目标模型与比较组，再分析同版矩阵中的全部
合格基因。给定基因的 `gene-effect` 查询用于核查，不等于已从全矩阵完成
开放提名；当前脚本没有自动进行所有基因亚型差异分析的子命令。

模型分组以实际元数据、临床/分子定义与缺失覆盖为依据。例如受体定义的
乳腺癌亚型与 basal-like 分子分型分别保留，不静默互换。TP53 功能状态、
复制压力等只有取得相容测量后才用于分层，不能从病种标签直接赋值。

保留连续基因效应、组内分布、有效模型数及阈值依赖比例。比较对象、统计
方法和阈值由数据与研究问题决定；依赖模型比例的分母是有有效值的模型，
未测不能当作不依赖。核对 common-essential 的定义、来源及 release，将
普遍适应度作用与目标背景富集分开，而非默认删除或优先推荐整个类别。

背景比较按问题选择疾病内其他亚型、合适的泛癌组或其他可比较模型，不必
全部执行。癌细胞间依赖差异不是肿瘤对正常细胞的治疗窗口。正常对照只有
模型、干预和终点可比时才支持选择性结论；正常组织表达不等于正常细胞
依赖。没有合格正常功能测量时，保存为未知。

依赖、患者表达/变异及机制扰动是不同证据维度。由整合领域记录来源重叠、
冲突及联合推荐的依据，依赖性分数不直接充当 LLPS 或疾病因果证据。

## 展示依赖性结果

- 单基因、单细胞系核查通常用短表。要展示 `most_dependent`，用有标签的排序点图，注明截取了最依赖的多少个细胞系和 release。完整分布需读取原矩阵中的全部合格值。
- 比较亚型、疾病或对照组时，按同一 release 的模型标识连接元数据与效应矩阵，再从实际组内有效值画逐细胞系点图。模型较多时可附箱线或分布摘要，标注每组有效与缺失数。`gene-effect` 的 `stats` 来自全文件，`--cell-line` 只限制匹配明细。使用阈值比例时按有效测量重算分母。
- 需要辨识多个基因和细胞系的依赖模式时，可画基因 × 细胞系热图，保留分组、原始分数方向和缺失状态。标准化只用于明确提出的相对模式问题，保留原始尺度供判断效应强弱。细胞系元数据检索若只回答名称与分组归属，用表并说明返回范围。
