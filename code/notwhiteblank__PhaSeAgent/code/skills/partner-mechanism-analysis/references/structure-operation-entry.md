# 特定结合界面的结构分析

用于 domain–domain、domain–motif 或可形成有序界面的假设。连续、动态的 IDR 化学作用优先按相应物理模型解释；结构预测未返回稳定界面不能作为所有 partner 的排除条件。

## 输入与入口

先查与对象、构建体和状态相符的实验复合物结构，保存结构 ID、链、缺失残基及原蛋白映射。预测结构与实验结构分开。

需要新预测时，使用实际可用的 AlphaFold-Multimer / AlphaFold 3 服务或本地安装。两者输入格式、资源与输出字段不同，按所选实现的官方说明准备，不补造统一 CLI：

- [AlphaFold-Multimer 作者实现与安装](https://github.com/google-deepmind/alphafold)：FASTA 为各链设置独立记录，按实现配置 multimer 模式及数据库。保存各链实际序列、化学计量、MSA/模板和版本。
- [AlphaFold 3 作者实现与输入规范](https://github.com/google-deepmind/alphafold3/blob/main/docs/input.md)：本地 JSON 中按规范记录各分子实体、种子和支持的修饰/配体。使用 [AlphaFold Server](https://alphafoldserver.com/) 时按服务能力提交实际实体并保存任务及下载结果。

先核对环境、权重和可用服务，再选择执行入口；缺失资源返回具体缺项。软件文档入口不是已安装或已获得权重的证明。

构建体范围应有领域注释或实验依据。保存全长与截短的区别、标签、链顺序和对应的原蛋白坐标；截短导致的暴露界面需单独解释。需要 RNA/第三方的假设不能用未含该组分的二元结构直接否定。

## 输出验收

保留实际输入、结构文件、置信度原始文件、链映射、运行版本和实际执行设置。按实现提取其真实输出，不把未提供的字段填成零：

- 界面附近的链间 PAE、局部置信度和具体接触区段。
- ipTM 等界面置信度；多组分任务中优先看所问链对的指标和局部 PAE，而非只看整个复合物的汇总分。
- 几何冲突、膜拓扑、识别基序及结构域的可及性；多次运行时保存界面是否一致，不能只保留最高分结构。

结构置信度描述预测可靠性，不是结合概率或亲和力。模型来源、种子与构建体改变会影响结果；不设跨所有版本、蛋白和关系的统一 partner 阈值。低分可以是模型未解决界面，也可能与柔性区域有关，须结合背景和实验判断。

输出每个界面在实际链和原蛋白上的坐标、原生指标、支持/冲突及待验证问题。短基序偶然命中、可信单链折叠与可靠链间相互作用分别记录；预测接触不能升级成实验必需残基。

判读依据：[EMBL-EBI：AlphaFold-Multimer 置信度](https://www.ebi.ac.uk/training/online/courses/alphafold/inputs-and-outputs/evaluating-alphafolds-predicted-structures-using-confidence-scores/confidence-scores-in-alphafold-multimer/)、[AlphaFold Server 输出解释](https://www.ebi.ac.uk/training/online/courses/alphafold/alphafold-3-and-alphafold-server/alphafold-server-your-gateway-to-alphafold-3/interpreting-results-from-alphafold-server/)。执行时记录实际实现与版本。
