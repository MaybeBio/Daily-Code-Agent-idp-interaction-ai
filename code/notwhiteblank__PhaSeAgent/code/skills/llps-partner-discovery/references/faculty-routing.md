# Faculty 路由与能力核查

Faculty 名称表示研究职责，实际可执行范围由当前加载的 Skill/MCP、资源和任务输入决定。以下是本项目的首选路由，可按其他宿主的等价能力映射；不要求每次开启全部角色。

## 角色与能力入口

| Faculty | 接收的任务 | 可复用或专题入口 | 交接边界 |
| --- | --- | --- | --- |
| research-coordinator | 问题、路线、依赖、科学验收、综合优先级 | llps-partner-discovery | 仅加载任务拆解和通用写作能力；方法与计算由专业角色承担 |
| protein-research | 身份/功能/定位、PPI、结构界面、蛋白组 | uniprot、hpa、bio-interaction-databases；partner-candidate-discovery、partner-mechanism-analysis；现有结构与蛋白组 Skill | 通用结构、蛋白组和背景保留本领域；IDR/共同凝聚专题交 condensate-research |
| data-query | 数据定位、下载、来源资格、身份/表格整理 | bio-interaction-databases、数据库取数；partner-candidate-discovery、condensate-membership-query | 取数不等于完成原始组学分析；回报数据及设计缺项 |
| condensate-research | 凝聚体成员、IDR/伙伴机制、共同凝聚、招募、调控解释 | partner-candidate-discovery、partner-mechanism-analysis、partner-relation-review；condensate-membership-query、idr-pair-interactions、codroplet-predict、target-partition-modeling；既有相分离 Skill | 不用自身相分离高分替代伙伴证据；不以单体结构读取能力代替完整界面分析 |
| multi-omics | 匹配设计的蛋白组/多模态分析 | 现有 proteomics workflow；partner-candidate-discovery | 与 protein-research 为同套数据指定一个计算主责；复用产物 |
| deep-research | 原文调查、逐关系报道、研究进展、反证与检索覆盖 | deep-research、partner-relation-review 及实际检索/阅读工具 | 文献结果与新计算分开；领域争议提交相应专业角色 |
| data-analysis | 测量设计、匹配统计、分配模型验证与不确定性 | 实验设计/模型验证基础；target-partition-modeling | 接收合格测量与特征；不由统计基础自动取得所有原始模态处理能力 |
| transcriptomics / single-cell | 必要的表达背景、细胞状态；按需 CLIP 等真实数据 | 实际可见的 RNA/单细胞/CLIP workflow | 按真实实验单位和对比分析，不把 RNA 信号等同蛋白可及性 |
| molecular-design | 已有机制上的构建体/界面验证问题 | 现有设计、结构和序列能力 | 用户需要时介入；发现任务不默认展开构建体设计 |

专题 Skill 名是能力入口，不能自动递归装配其他领域。专业任务只使用当前可见能力；需要其他角色时返回任务请求，由协调者登记与分派。

## 分派前检查

记录 `faculty_available`、`required_skills_loaded`、`tool_or_service_access`、`environment_and_weights`、`method_validation_scope` 和 `input_ready` 的实际结果及依据。允许未知，不将“声明有某 Skill”标为通过方法验证。

资源检查由对应专业角色完成。协调者读取方案与检查结果，不为准备专业能力而自行安装模型或改白名单。方法环境存在不表示全部依赖齐全；当前 Python 无法导入也不证明所有兼容环境或官方服务均不可用，应记录查过的范围。

白名单只证明 Skill 可选，实际读取或完整注入才能证明指导进入执行上下文。没有领域依据时先咨询主责专家，让其在同一任务中选型、做最小真实验证并继续；不为每个常规工具选择增加一次批准。现有路线回答不了问题时，由 deep-research 查原始依据、候选方法和正式入口，再由专业 Faculty 选择并执行。直接可补的数据由相应领域/数据角色处理，不必全部经过调研。

## 缺口分类与处置

| 缺口 | 含义 | 处置 |
| --- | --- | --- |
| role_unavailable | 当前实例没有该领域或等价能力 | 查实际可用实例；不能把文档草稿当部署 |
| skill_unavailable | 领域可选但专题 workflow/操作未加载 | 报缺失能力和受影响问题；使用已存在的合格能力或暂缓 |
| resource_unavailable | 方法说明可见，服务、环境、权重或许可不足 | 记录已检查入口与原因；有科学依据时走替代路线 |
| input_unready | 身份、序列、设计、测量或对照不合格 | 退回明确的上游任务，其他独立分支继续 |
| validation_missing | 代码/权重存在，但尚未核对输出或适用范围 | 先由专业角色验证最小代表输入；不能把资源就绪当数值验证 |
| modality_unavailable | 原始模态所需处理未覆盖，如成像分割/FRAP 定量 | 使用合格的既有测量或登记额外能力缺口；不由通用统计替代 |

不同缺口可能同时存在。补齐说明和加载入口只解决相应缺口，不能自动消除资源与验证缺项。缺项与任务执行状态、证据覆盖、科学结果分别记录。
