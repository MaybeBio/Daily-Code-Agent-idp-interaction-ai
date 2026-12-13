# PhaSePred 字段说明

## 原始来源

网站 API 返回的是既有序列的预计算记录；独立安装的本地实现对实际输入序列推理。分别记录网站存档日期或本地模型 manifest，不假定分数相同，也不把本地结果称为网站分位。

## 分类分数

| 网站键 | 本地模式 | 目标与输入 |
| --- | --- | --- |
| `SaPS-8fea` | `SaPS` | 自组装，8 个序列相关特征 |
| `PdPS-8fea` | `PdPS` | 伙伴依赖，8 个序列相关特征 |
| `SaPS-10fea` | `hSaPS` | 人类自组装，增加磷酸化与 DeepPhase 查表特征 |
| `PdPS-10fea` | `hPdPS` | 人类伙伴依赖，同样增加查表特征 |

本地 CSV 使用 `UniprotEntry` 和 `score`，网站 JSON 使用 `phasepred` 下相应键。原始分数越高，支持越强；不同模式分别解释。

## 网站分位与特征

`phasepred` 中 `<key>_rnk` 和顶层 `rank` 给出网站物种背景下的排序信息，原存档尺度为 0–1。它们是参考总体内的分位，不是 LLPS 概率。本地重训模型没有同义的网站 rank，不自行补造。

`tools` 保存 catGRANULE、PLAAC、PScore、ESpritz、DeepCoil、SEG、电荷和疏水性等特征或曲线。特征分数与最终分类分数不同；输出的工具组成、缺失键和字段单位按记录核对。DeepPhase 是图像模型来源的查表项，与序列工具 DeePhase 区分。

## 覆盖与缺失

网站 404 表示没有该 accession 的记录；网络错误表示未取得记录。模型分数缺失、额外特征缺失和解析错误分别保留。人类查表项填补为 0 时，不当作“实验验证该特征不存在”。批量输入按 ID 核对集合，不依赖行序。

## 解析器的本地 JSON 兼容入口

`phase_parse.py --raw` 读取网站 JSON。`--local` 只接收已整理为下面结构的本地 JSON，不直接读取预测 CSV，也不负责运行模型：

```json
{
  "ok": true,
  "source": "local-model-version",
  "UniprotEntry": "query_id",
  "phasepred": {"SaPS-8fea": 0.7},
  "features": {},
  "tools": {}
}
```

其中 0.7 仅演示数据格式，不是候选标准。只填实际运行的模式和真实分数；`source` 改为实际模型版本。常规本地分析可直接读取原始 CSV，无须为了使用解析器再制造全部模式的 JSON。
