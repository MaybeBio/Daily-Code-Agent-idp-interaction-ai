# 物理模型范围与 EPIC-IDP

Wessén 等在 MED1-IDR 体系中用 FH-RPA 描述序列依赖的分配，并对部分新预测做实验验证。该体系的构建体、观测方法和拟合条件属于模型范围，跨 scaffold 的定量迁移不能视为已验证。本文不提供作者 PC 公式的完整实现或拟合参数，不能仅据此宣称复现了作者定量模型。

## 可独立调用的计算

作者 [EPIC-IDP](https://github.com/jwessen/Epic-IDP) 根据 IDR 序列和参数计算有效 Flory-Huggins chi。它提供相互作用特征，**chi 不是 PC**。

按作者说明取得仓库，固定并记录实际 commit，将其中 `epic_idp` 包放入本次可导入路径；依赖 NumPy。作者 README 的基本 API 为 `chi_effective_calculator`、`add_IDP(name, sequence)` 和 `calc_chi_eff(name1, name2)`。

使用本次已说明依据的参数字典和实际序列，例如：

```python
import json
import sys
from pathlib import Path
from epic_idp import chi_effective_calculator

record = json.loads(Path(sys.argv[1]).read_text())
calculator = chi_effective_calculator(**record["parameters"])
calculator.add_IDP("scaffold", record["scaffold"])
calculator.add_IDP("client", record["client"])
chi = calculator.calc_chi_eff("scaffold", "client")
print(chi)
```

`parameters` 是该构造器支持且经本次核对的参数集合，不传实验字段作为未知参数。README 示例中的 `rho0` 为参考密度，`lB`、`kappa`、`a` 分别涉及 Bjerrum 长度、逆屏蔽长度及平滑长度；其示例采用残基键长 b 的约化单位。不能将实验 mM 盐浓度直接填入 `kappa`。短程作用模式与参数集也需固定，不把示例人工序列的数值作为生理默认。

输出保留原生数值结构和参数，尚未核对返回结构时不猜字段名或单位。改变有效相互作用参数后，还需要具体分配模型、体系条件和验证才能预测 PC；不能拿 chi 的大小直接替代招募强度或混用其他自由能的正负约定。

## 何时停止复现路线

缺少 PC 模型实现、已发表拟合参数或适用测量时，只交付已经实际计算的 chi/机制特征及缺口。可以另行用匹配的定量数据建立并验证统计关系，但应说明这是本次新建模型，不冒充作者模型。

来源：Wessén et al., Communications Chemistry 2025, DOI [10.1038/s42004-025-01687-9](https://doi.org/10.1038/s42004-025-01687-9)；EPIC-IDP 作者 README 的参数约定和基本接口。运行后需核对实际输出及体系内验证，示例本身不提供科学校准。
