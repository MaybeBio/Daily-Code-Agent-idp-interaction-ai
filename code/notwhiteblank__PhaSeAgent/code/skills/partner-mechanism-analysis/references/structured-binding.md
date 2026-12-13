# 结构与结合分析

## 先核对结合假设

识别 A 的结构域和 B 的 motif，或双方已知结合域。优先使用匹配序列的实验结构和已发表结合信息。低复杂度序列中的短 motif 易偶然命中；核对识别域亚型、序列上下文、修饰要求、可及性和位置，不把 motif 扫描当作结合实验。

区分“单体结构里某段可信”与“两个分子相对位置可信”。单体 AlphaFold DB 坐标可辅助定位结构域与表面可及性，不能仅凭两个单体对接图证明界面。获取单体 AlphaFold DB 坐标时先读取 `https://alphafold.ebi.ac.uk/api/prediction/<ACC>` 返回的实际文件链接（勿硬编码 `model_v4`）；若 `alphafold.ebi.ac.uk/files/*` 返回 `HTTP 403`，通过 RCSB Search API（`results_content_type: ["computational"]`）检索计算模型 ID（如 `AF_AFP35637F1`），下载 `https://models.rcsb.org/<CSM_ID>.bcif.gz`（RCSB CSM 仅提供 `.bcif`/`.bcif.gz`，请求 `.cif` 会返回 `404`），在 `bio-chem` 中用 `gemmi` 或 `biotite` 读取结构与逐残基 pLDDT。

## 复合物预测

需要新预测时，使用实际可用的 AlphaFold-Multimer、AlphaFold 3 或其他适用模型；优先复用宿主已有结构预测 Skill。缺少时只分析已有结构和证据，或记录软件、权重、MSA 与算力缺口，不假设本包安装了预测器。

按已知识别域和 motif 上下文选择构建体，同时保留可能影响可及性或竞争的区域。截短引入的界面需要在更完整背景中复核；不为了提高分数任意裁掉不利片段。不连续构建体逐段映射到原蛋白。

记录模型、权重/版本、序列、链与化学计量、MSA/模板设置、seed 和样本编号。预算允许时比较多个 seed；汇报界面一致性与分歧，不只挑最高分模型。

## 数值与空间判断

- pLDDT 是局部置信度；两条链各自高分不能证明链间位置正确。
- PAE 用于相对位置置信度，查看链间矩阵及提出的界面区域，不只看最小的单个值。
- ipTM 或链对 ipTM 用于界面位置置信度，不能解释为结合概率、Kd 或 PC。AF3 官方对 ipTM 给出的经验范围为高于 0.8 较可信、低于 0.6 不可靠、中间为灰区；短 motif、无序长尾和不同模型版本会影响解释，不作跨体系硬门槛。
- 同时检查接触区域、埋藏表面、碰撞、膜拓扑和已知修饰是否与假设相容。只报告实际计算过的指标，缺项不估填。

AF3 的 `ranking_score` 混合结构置信度、无序和碰撞项，适合挑选结构样本，不用于给不同 B 排结合强度。原生置信度 JSON 与坐标一起保存，再将界面映射回实际蛋白；高置信度仍是模型证据。

## 突变与后续问题

候选界面可指导点突变或 motif 替换，但需考虑折叠、稳定性、表达和定位。WT/Mut 结构接近不等于功能无变化；置信度下降也不是实验 ΔΔG。若目的是判定直接结合，应提出与该终点对应的验证，不以凝聚体共定位代替。

来源：[AlphaFold 3 输出说明](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md)；Abramson et al., Nature 2024, DOI [10.1038/s41586-024-07487-w](https://doi.org/10.1038/s41586-024-07487-w)。具体调用由已安装预测器及相应操作 Skill 提供，本 workflow 不另造 CLI。

实际输入、作者入口与结果文件核查见 [结构操作入口](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/partner-mechanism-analysis/references/structure-operation-entry.md)。本项目完整复合物预测和界面分析由 protein-research 或按需 molecular-design 承接；condensate-research 的 AFDB 单体读取能力不能自动替代该分支。
