# FINCHES IDR–折叠结构表面

作者实现从 PDB 计算溶剂可及面积、识别表面残基并按空间邻域构建 patch，计算 IDR 完整滑动窗口与各 patch 的作用。方法与接口见[官方说明](https://finches.readthedocs.io/en/latest/idr_fd.html)。调用使用实际安装的 `finches.utils.folded_domain_utils.FoldedDomain.calculate_idr_surface_patch_interactions`，不是把折叠域线性序列送进 IDR–IDR 接口。

## 选择结构与区域

使用适合问题的实验结构或可信预测结构；记录来源、构建体、链、结构置信度与单体/寡聚体背景。现成合格结构优先复用。低置信度无序尾不能当折叠表面；真实折叠区域的选择依据来自注释、结构与问题，不要求伙伴自身具有长 IDR。需要新的复合物预测时交给结构执行能力。

提供的链和区域共同定义本次用于溶剂可及面积的结构单元。删除链或裁剪片段会改变可及表面，按实际组装背景选择并记录。多链结构可保留多条链，各链分别映射到相应的同一 canonical 序列；异源复合物需先用适合该组成的明确映射扩展输入，不能假装是同一蛋白。修饰残基、配体和离子的特异作用取决于受支持模型，普通残基表面模型不能代替磷酸化位点识别。

## 数值入口

复用 `scripts/finches_surface.py`。默认 Mpipi，盐0.150 M，介电常数80；窗口、表面阈值、patch半径和背景次数由比较设计决定并记录。下列 schema 中的短序列是字段示意，实际输入使用真实序列和来源：

```json
{
  "version": 1,
  "seed": 20261106,
  "window": 31,
  "n_null": 0,
  "salt_M": 0.150,
  "dielectric": 80,
  "patch_radius_A": 12,
  "surface_threshold": 0.10,
  "sasa_mode": "v1",
  "pairs": [{
    "id": "anchor_idr__partner_surface",
    "idr": {
      "full_sequence": "ACTUAL_CANONICAL_SEQUENCE",
      "start": 1,
      "end": 181,
      "region_source": "actual annotation/prediction and version"
    },
    "folded": {
      "full_sequence": "ACTUAL_PARTNER_CANONICAL_SEQUENCE",
      "pdb": "/absolute/structure.pdb",
      "source": "structure accession or prediction provenance",
      "assembly_context": "explicit structural unit",
      "chains": [{"chain": "A", "start": 1, "ranges": [[10, 230]]}]
    }
  }]
}
```

`start` 在结构链序列与 canonical 连续匹配时指定该链的 canonical 起点；有缺失/不连续映射时提供 `positions` 数组，每个原结构蛋白残基对应一个 canonical 坐标。`ranges` 是可选 canonical 闭区间列表，选择待分析结构单元；不指定则保留所选链全部蛋白残基。同一蛋白多链使用多个链项。序列不匹配会报错，不静默错位。

```bash
"$FINCHES_PYTHON" scripts/finches_surface.py --input surface_plan.json --output surface_calculation
```

首次接入先用有实际结构的小配对核对原生结果、坐标和断点复用，再运行科学批次。脚本按每个 observed/背景单元保存断点，失败配对保留错误并继续其他配对。批量启动与等待沿用[长计算与断点](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/long-computation.md)的宿主管理作业方式。

## 背景和交付

结构几何固定，背景可使用保持组成的 IDR 置乱。脚本的 `n_null` 必须明确填写，0表示本次只算 observed；需要置乱时按比较问题设置次数。每个 draw 有独立确定性种子。这里没有打乱折叠序列或重建虚构结构，不能称为 IDR–IDR 的双序列置乱背景。

输出 `observed.npz` 保存原生表面×IDR窗口矩阵、IDR原坐标、表面链与canonical坐标、SASA、表面mask、窗口平均轨迹；`patches.json` 保存每个patch的残基成员与原生描述。当前安装版将埋藏位置表示为NaN，统一以表面mask解释，不将埋藏格子计为零分或实验阴性。

`scores.tsv` 和 `summary.json` 保存每个单元的表面窗口平均 epsilon、最低值、暴露残基数和窗口数。表面窗口平均值是本入口明确声明的汇总量，不是双IDR的原始全局epsilon；最低值是扫描极值。异型/同型、不同结构面积、不同窗口或不同力场的值按各自尺度比较。数值支持表面化学作用假说，不能给出物理接触、Kd、client方向或磷酸化基序识别结论。

交付时说明所覆盖的 IDR–IDR 与 IDR–结构表面对象、各自输入与指标、实际未决项。旧 IDR 分支的结果保持其原定义，新增结构分支不混入原指标排序。
