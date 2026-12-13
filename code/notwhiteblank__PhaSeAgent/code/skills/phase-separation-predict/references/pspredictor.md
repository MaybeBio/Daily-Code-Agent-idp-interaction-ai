# PSPredictor

## 依据与方法

Chu et al. (2022)，DOI：10.1186/s12859-022-04599-w；[作者 GitHub](https://github.com/pkumdl/PSPredictor)，[论文网页地址](http://www.pkumdl.cn/PSPredictor)。

正例来自 LLPSDB，负例来自 PDB 单结构域折叠蛋白背景。最终模型采用 evolutionary word2vec 编码和 GBDT，不能因为使用了词嵌入就把最终分类器写成深度神经网络。暂未核实明确的单一相互作用或凝聚体偏向，倾向栏保留“—”。

## 安装与调用

论文说明通过网页提交蛋白序列并返回预测，另可检索 LLPSDB 相似序列。文献还使用 [带端口地址](http://www.pkumdl.cn:8000/PSPredictor/)。输入限制见下文，实际输出字段在任务下载文件中核对，不推测服务器 API。

2026-10-15 版页面接受 FASTA；`PSPredict` 最多 100 条序列，不接受 B、J、O、U、X、Z；BLAST 多条输入时只使用第一条。页面有示例输入、独立 BLAST／预测结果区和 `Download all`。JavaScript 显示预测和打包下载分别通过站内 POST 调用；仅说明页面如何工作，这些入口未作为公共 API 验证，不把这些内部入口作为已验证的稳定 API。

仓库 commit `64acf0116a896ac6c801ac39a0d33992f61c7c4d` 共 6 个文件：README、LICENSE、`positive_dataset`、`positive_dataset_1`、`negative_dataset` 和 `human_sequence`；没有推理代码、权重或安装入口。README 将 `human_sequence` 称为预测的 potential PSPs，实际文件为序列列表，不含连续分数，不能用来估计整体评分分布。本地 CLI 仍未有公开实现依据。

## 结果与阈值

网页预测分数与 BLAST 相似性结果分开保存；“命中已知 LLPS 蛋白”不能替代序列预测。发表版补充方法中 `PSP/Non-PSP separation threshold setting` 明确区分以下口径：

| 使用场景 | 作者采用的界线 |
| --- | --- |
| 模型训练准确度计算及 IDP 预测分析 | 原始分数 0.5；文中未明确边界相等时的处理 |
| Youn 数据集和 DrLLPS 分析 | 对应蛋白组背景分数的前 2% |
| 人类蛋白组高置信候选筛选 | 人类背景分数的前 1.8% |

它们是不同任务的规则，不互换；前 1.8% 不能换算成原始分数 0.018，也不能在只有高分候选序列的文件上重新估计总体分位。返回连续分数并说明采用哪项规则，不能把低于界线当作实验阴性。

`human_sequence` 被作者描述为预测得到的人类潜在 PSP 集合。统计前应确认是否只有筛选后的候选、是否包含连续分数；如果只是候选序列，不能代表完整人类蛋白组的分布。
