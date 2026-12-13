# ParSe v2

## 依据与倾向

Ibrahim et al. (2023)，*Intrinsically disordered regions that drive phase separation form a robustly distinct protein class*，DOI：10.1016/j.jbc.2022.102801；Wilson et al. (2023)，ParSe 2.0 服务器论文，DOI：10.1002/pro.4756；[单序列网页](https://stevewhitten.github.io/Parse_v2_web/)、[批量 FASTA 网页](https://stevewhitten.github.io/Parse_v2_FASTA/)、[作者源码目录](https://github.com/stevewhitten)。

这是基于聚合物尺度、疏水性和 α 螺旋等物理特征的窗口分类，不写成 MLP 或 XGBoost。依据相分离 IDR、其他无序区段与折叠蛋白的性质差异，将序列标成 P／D／F，侧重寻找 IDR 中可能促进相分离的区段。

## 安装与调用

网页无需安装。单序列页输入纯氨基酸序列，**不带 FASTA 标题行**；当前限制为 25–10000 aa、20 种常见残基。批量输入改用 FASTA 网页。下载 region 和 residue 两类 CSV，并映射到原蛋白坐标。[官方页面说明](https://stevewhitten.github.io/Parse_v2_web/)

本地可取得网页源码，但作者正式本地 CLI、安装步骤和版本锁定尚未核实，不补造 `parse predict` 命令。旧 ParSe 与 v2 不混用。

## 结果与阈值

| 标签／数值 | 意义 |
| --- | --- |
| P | 模型判为无序且可能促进相分离 |
| D | 模型判为无序、但不属于相分离倾向区段 |
| F | 模型判为可折叠区段；不是“绝不会相分离” |
| P 窗口的 classifier distance | 到 P／D 分类边界的相对距离；不是概率 |

2023 服务器论文说明，对 **已经标为 P 的窗口**，distance >1 比正例集合的平均边界距离更大；0–1 更接近边界，判读可能更不确定。不能脱离 P 标签套用该解释，也不能用 1 做整蛋白的 LLPS 阈值。

当前网页输出的 region 至少包含 20 个连续残基，且 ≥90% 使用同一标签。整蛋白还有窗口距离总和及加入 `Uπ`／`Uq` 的版本，分别用不同实验量拟合；不能把这些列当同一量。没有核实通用整蛋白高低界线或适用的完整背景分布，保留类别、窗口距离与连续值，不自行增加分类阈值。
