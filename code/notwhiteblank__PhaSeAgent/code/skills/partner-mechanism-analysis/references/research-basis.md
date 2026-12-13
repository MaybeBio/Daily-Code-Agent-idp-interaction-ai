# 研究依据与可借鉴范围

以下研究支持选源、机制分析与定量建模的取舍。操作所需的输入、输出和限制已写入相应 reference；无需读取论文全文才能决定怎么执行。具体对象仍需本轮检索和适用性判断，不把先例的结果移植成新对象的证据。

| 研究 | 实际研究内容 | 本任务如何借鉴及限制 |
| --- | --- | --- |
| Markmiller et al., Cell, 2018；DOI [10.1016/j.cell.2017.12.032](https://doi.org/10.1016/j.cell.2017.12.032) | 通过 APEX 邻近标记、质谱及成像研究应激颗粒组成与背景差异 | 支持以目标邻近数据提名并保留细胞/应激条件；邻近命中本身不能认定为直接 binder |
| Lyons et al., Cell, 2023；DOI [10.1016/j.cell.2022.12.013](https://doi.org/10.1016/j.cell.2022.12.013) | 在 MED1-IDR 体系研究选择性分配，分析并检验 IDR 的电荷块特征 | 支持从目标体系的分配数据分析序列特征，再检验机制；不是通用的“带电就会成为 partner”规则 |
| De La Cruz et al., Molecular Cell, 2024；DOI [10.1016/j.molcel.2024.08.017](https://doi.org/10.1016/j.molcel.2024.08.017) | 比较不同凝聚体的选择性分配，并以 IDR 特征交换和整体交换检验定位特异性 | 支持为“偏好 A”配置其他 scaffold 对照；一般 LLPS 倾向不能代替对 A 的选择性 |
| Wessén et al., Communications Chemistry, 2025；DOI [10.1038/s42004-025-01687-9](https://doi.org/10.1038/s42004-025-01687-9) | 结合 FH-RPA 与 MED1-IDR 分配测量，扫描候选序列并实验检验；讨论非静电作用 | 支持有校准与验证的目标体系 PC 预测；向其他 scaffold 推广仍需验证，不能直接套用 MED1 参数 |
| Ginell et al., Science, 2025；DOI [10.1126/science.adq8381](https://doi.org/10.1126/science.adq8381) | FINCHES 用力场描述 IDR 介导的化学作用，预测局部吸引/排斥 | 支持成对化学相容性与作用区段假设；不单凭该描述量认定直接结合或定量 PC |
| Zhang et al., PNAS, 2024；DOI [10.1073/pnas.2315005121](https://doi.org/10.1073/pnas.2315005121) | CoDropleT 利用 AlphaFold2 表示预测蛋白对共同凝聚倾向 | 支持候选重排与共同凝聚模型分支；标签和细胞条件限制见操作说明，不作为直接结合或共同驱动的实验事实 |
| Norrild et al., Nature Communications, 2026；DOI [10.1038/s41467-026-74825-z](https://doi.org/10.1038/s41467-026-74825-z) | 用 mRNA-display 量化肽在 DDX4-IDR 凝聚体中的分配，分析组成与序列作用 | 支持目标体系分配数据到序列规律的路线；肽、完整 IDR 与全长蛋白的适用范围分开，不能假定所有 scaffold 共享该规律 |

方法资源：[FINCHES 作者实现](https://github.com/idptools/finches)、[CoDropleT 作者实现](https://github.com/zshengyu14/CoDropleT)、[Norrild 等作者数据与分析代码](https://zenodo.org/records/22925968)。这些是可获取资源的入口，运行时仍要核对版本、许可、输入资格和实际可及性。模型权重、完整数据库和原始实验数据不随本 Skill 打包。
