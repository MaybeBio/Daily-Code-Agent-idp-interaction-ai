# catGRANULE 1.0

## 适用范围与方法

以酵母颗粒形成蛋白和蛋白组背景优化 RNA 结合、无序、RG／FG 模式与长度的组合评分，系数用 Monte Carlo 方法确定。原始任务偏向 foci／granule 形成；训练正例不都等于已经完成水相 LLPS 验证的 driver。

## 调用

使用[作者网页](http://s.tartaglialab.com/new_submission/catGRANULES)，提交 FASTA，保存整体分数、逐残基曲线、任务地址和访问日期。独立作者 CLI 尚未确认；本 skill 不提供对某个开发项目本地重实现的依赖。

遇到名为 `catgranule` 的第三方包时，先确定模型来源。有的重实现区分公开公式重算和用网站存档训练的 XGBoost 代理；代理不等于作者原始方法，也与 catGRANULE 2.0 不同。输出应注明实现、路线、是否 raw 及归一化背景。

## 结果与阈值

局部性质由中心七肽计算，整体 granule propensity 由局部分数平均与长度对数项组成；原研究的整体分数按酵母蛋白组做 Z-normalization。

- 0 是该酵母参考背景的均值，正负表示高于／低于均值。
- 原研究中 Mip6 片段 granule strength >0 与 foci 形成相关；这是特定片段与实验体系的参考，不能当作任意蛋白的 LLPS 阳性线。
- 没有核实通用整蛋白分类阈值，保留连续值和具体背景。残基曲线的归一化规则不能直接用于整体分数。

人类网站存档整体值的中位数约 0.2484、P95 约 1.2707、P99 约 2.0823。这个中位数不是 0，不能将酵母 Z-score 的均值解释搬到该存档；它也不代表 2.0 的输出。各物种口径见 [分数分布](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/score-distributions.md)。

来源：Bolognesi et al., 2016，Cell Reports 16:222–231，正文与补充方法；[作者算法说明](https://service.tartaglialab.com/static_files/shared/documentation_catGRANULES.html)。
