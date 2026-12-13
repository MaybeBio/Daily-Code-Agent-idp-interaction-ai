# 候选报道、研究进展与验收

## 逐蛋白查询三个问题

分别核查 protein–LLPS、protein–disease 和 protein–LLPS–disease，避免把“疾病
功能研究已有”和“通过相分离影响疾病已有”写成同一个结论。第一阶段找到
的疾病文献可复用，仍要核查相分离问题是否真正涉及该候选。

1. 建立 gene/protein 现行官方符号、历史旧名（`prev_symbol`）、常用别名、UniProt accession 与物种检索集合，
   核查歧义和家族成员；必要时补充关键结构域/异构体名称。
2. 联合本地相分离全文库（`scholar-rag`）与 PubMed/Europe PMC 检索别名与 phase separation、
   LLPS、condensate/condensation 等术语，分别加入疾病及亚型/旧称；基因/蛋白检索词须同时匹配标题与摘要（`[tiab]`），不单独使用纯标题字段（`[ti]`）限定以免造成假阴性漏检。
   查看相关原始文献和引文链；未命中时补别名与术语，不能只查一个组合。
3. 查询可及的 PhaSePro、PhaSepDB、LLPSDB 等相分离资源，记录条目、版本
   和实际查询；沿原始引用阅读文献。PhaSePred 的预测分数不是已有报道，
   数据库未收录也不能单独证明从未报道。
4. 提取实验对象（全长/片段、异构体、突变体）、体外/细胞/动物/患者背景、
   区域/伙伴、浓度及关键条件、观察与对照、疾病表型和作者结论。区分作者
   推断与实测结果；报告检索时间、式子、库、命中/阅读数量及可访问范围。

蛋白进入凝聚体、形成 puncta、FRAP 恢复或对 1,6-hexanediol 敏感等单项观察
不能自动升级成已证实 LLPS 及疾病因果机制。按原文证据区分参与/定位、
驱动/伙伴依赖、体外重构、细胞证据、疾病表型及机制特异的干预/救援。
必要时引用已装配 `llps-literature` 的判断指导。

## 分开判断疾病、相分离及二者联系

需要量化既有证据时，分别保存下列维度，不把它们当作互斥类别或固定打分等级：

- 疾病证据：人类遗传因果、疾病背景功能扰动与表达/GWAS/网络关联分别说明。
- 相分离证据：说明是驱动、共同驱动、进入已有凝聚体的成员，还是仅定位/互作。
- 疾病—相分离联系：区分疾病变异改变相行为、病理模型/组织中的关联，以及
  针对相行为的干预改变疾病表型。普通 KO 改变表型不能单独证明相分离机制；
  相分离特异解释需要测得相性质，并有区分其他功能的适当对照或救援。
- 已有疾病证据和相分离证据但暂未检索到两者联系：按同一蛋白、具体病种及
  实验范围匹配，完成对应病名与别名检索后才能给此结论。未查、读取不足或
  关联证据待定者保持待定，不计为没有联系研究。

广义疾病范围与特定病种范围可分别统计，使用同一计数单位并注明分母。
某蛋白在另一疾病中有机制研究，不自动证明当前疾病中的机制；当前疾病的
未检出也不能扩大为任何疾病均无报道。跨角色病种归类不一致时先对齐原始
病种实体和证据背景，再合并数量。

## 报道情况分类（连续证据谱与两条可落地切口）

文献新颖性不宜用单一二元线切死，也不应盲目追求“既无疾病根基又无凝聚体线索的三无蛋白”：**切太松**会误杀大量有扎实疾病基础、仅在凝聚体库留有定位记录的灰区蛋白；**切太死**则会把看家核仁常驻蛋白或检索盲区漏检的熟蛋白包装成全新空白。

因此采用**五档连续证据谱**做软分层标注——除目标疾病已确立机制链的阳性基准默认单列校准外，**中间层不作自动硬剔除**，而是自然对应科研立项的两条可落地切口（切口 A：疾病基础扎实、相分离机制空白或仅停在灰区；切口 B：跨语境相分离体系现成、本疾病因果待建）。候选的相分离潜力、模型适用性及 IDR 的用途沿用 [主流程](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/disease-llps-discovery/SKILL.md#3-核验身份体系相容性与预测适用性)。

| 主类 | 条件 | 在推荐交付中的定位 |
| --- | --- | --- |
| `disease_llps_reported` | 检出原始研究连接该蛋白相分离与指定疾病，说明证据强弱 | 阳性校准参照（单列一句话，不占推荐位）：研究进展、已知区域/伙伴/调控与争议 |
| `llps_known_disease_link_not_found` | 跨语境检出直接 LLPS 实验，在已覆盖范围未检出本疾病 LLPS 联系 | **切口 B｜跨语境迁移短表**（2–3 个，不与切口 A 抢位）：原有相分离体系、研究饱和度提示、本疾病证据与待补因果链 |
| `condensate_indirect_or_member` | 仅见无膜细胞器定位/凝聚体成员库收录（`membership_only`）、复合物/同家族 LLPS 背景或间接相行为线索，本蛋白直接驱动机制未明 | 显式区分**非看家具调控潜力灰区**（可与 `llps_report_not_found` 同入**切口 A 主推荐**，尤重疾病基础扎实者）与**泛必需核心复合物常驻成员**（透明折叠说明，不霸榜） |
| `llps_report_not_found` | 在已完成并记录的检索范围未检出直接 LLPS 报道及凝聚体成员关联 | **切口 A 主推荐池**（优先兼顾疾病研究根基与实验可落地性）：疾病依据、相分离潜力、检索范围与验证路径 |
| `unresolved` | 检索或证据判定未完成，例如来源不可达、蛋白身份未解决或文献阅读受限 | 已知线索、具体缺口和可继续核查的内容 |

另列 `protein_disease_status`、`llps_evidence_level`、`disease_llps_evidence_level`、`review_coverage` 与饱和度/成员注释字段。研究作者报道了疾病联系但机制证据薄弱时，保留 `reported` 与具体等级，不将弱报道写成机制已证实。只有摘要可读时可记录明确的报道线索，全文细节写 `unknown`，并限定 `coverage`；不能因此宣称未检出报道。**对已进入短名单且完成正文深查的候选按实查结果果断归类推荐，仅在方法/局限处统一诚实声明一次检索源覆盖与召回盲区（未检出不等于全球零报道，立项前须结合领域常识复核），不因过度保守而把所有候选都写得模棱两可。**

## 有报道者的研究进展

逐候选提供：最相关原始研究及时间、主要发现、实验系统和条件、驱动区域/
伙伴/修饰、疾病作用与机制链条、支持证据、后续发展、冲突及未解决问题。
用 source_ids/PMID/DOI 和证据定位支撑每项结论。当前进展靠实际检索核查，
不能只复述数据库简介；同论文的多个数据库引用不算多项独立实验。

## 产物与最终验收

`literature_evidence.tsv` 每条证据至少含 candidate_id、question_scope、source_id、
PMID/DOI 或数据库条目、URL、查询/阅读日期、查询式、物种/构建体/背景、
observation、evidence_level、evidence_locator、coverage、limitations。

`candidates.tsv` 每个候选蛋白/有明确依据的异构体一行，至少包含：

- disease、endpoint、species、gene_id/symbol、uniprot、isoform、sequence_ref、mapping_status。
- disease_role、disease_evidence_classes、disease_evidence_ids、inclusion_reason、counterevidence。
- idr_status、idr_regions/source_ids、prediction_modes、mode_scores、prediction_status、selection_rule。
- driver_status、driver_hypothesis、driver_evidence_refs。优先提名的驱动线索须指向具体对象及实际依据。
- protein_disease_status、llps_report_status、llps_evidence_level、disease_llps_evidence_level、review_coverage、literature_source_ids。
- research_progress、research_gap、priority_reason、validation_question、limitations、next_action。

保存 `candidate_id`、来源类别、疾病评价及其方法引用、主预测模式/分数与
逐模式结果引用、`selected`、排序及选择规则版本。每个被实际排序的对象有
明确的排名；并列使用已记录的规则。无法排名者保留状态和原因，不为填满
排序而编造分数。只有入选对象才有 `selection_order`。

多个模式分数可引用逐模式预测表，多个 IDR 区域可引用筛查表；不重复计为
多个蛋白，不丢原始身份/坐标。缺失值使用 NA/unknown 并带原因，不补猜测数值。

`report.md` 按上述报道主类列出候选，解释疾病依据、预测分数、潜在驱动因素、研究进展、
新发现机会、反证与验证建议。已有报道的候选仍有研究价值，不自动从报告移除。

验收从研究计划到真实产物：每个推荐对象可追溯疾病提名、核验序列、实际
预测及逐候选报道状态；开展了 IDR 分支时再核对相应注释与限定。
记录阶段蛋白数与失败/未决/预算截断，
没有完成查新者不能归到无报道类。分批交付真实结果，最终完成标记以约定覆盖
为准；查询失败、未运行和阴性结果分开。报告候选提出与机制证明的区别。

独立评价前保存候选全集、推荐标记、完整可用排序、证据尺度和规则版本。
评价流程对这个版本追加实验状态，不回写发现分数或顺序。论文绘图另接收
这些真实产物及实验资料；此 skill 不指定面板编号、布局或应出现的阳性分布。

## 数据库依据

- [PhaSePro](https://phasepro.elte.hu/)：人工整理的实验支持 LLPS 驱动蛋白/区域，核查具体条目与原文。
- [PhaSepDB](https://db.phasep.pro/)：相分离相关蛋白、条件与功能信息，按条目证据判断作用。
- [LLPSDB 原始论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6943074/)：体外相分离系统及实验条件，不自动外推细胞内或疾病机制。

记录运行时实际可访问的版本和覆盖；来源不可达则报告缺口。
