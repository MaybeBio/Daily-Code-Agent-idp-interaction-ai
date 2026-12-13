# CoDropleT 作者实现、输入输出与调用

## 模型与源码范围

源码入口依据作者仓库 commit `b6429d33bd38c6d50be074ed9db8dc21c74727e5` 的 `run_model.py`、`pipeline_cosep.py`、`config.py` 和 Colab notebook。选择其他版本时重新核对字段、权重和入口，不把下面的版本行为推广到所有实现。

原论文使用自然人类凝聚体的 CD-CODE 记录构造成对正负集，正例含同凝聚体成员配对，负例构造包含未共同出现在记录凝聚体中的配对；这些标签不等同每对蛋白都经纯化直接结合验证。论文训练限制为单蛋白不超过 1,024 aa；该源码会按本轮最长输入调整 crop size，不表示更长序列已有独立科学验证。

本任务使用作者训练 checkpoint，不使用随机初始化模型的输出。原始代码内部保留 `solubility` 字段名，报告其实际共同凝聚预测任务。刺激、细胞、RNA、浓度不是本接口的条件输入。

## 准备资源与环境

从 [作者仓库](https://github.com/zshengyu14/CoDropleT) 取得固定版本，使用其中 `params/params.pkl`，保存 checkpoint 校验值。准备可兼容的 JAX、dm-haiku、TensorFlow、NumPy、pandas、ml-collections 及所需 AlphaFold 模块；作者 notebook 的依赖单元给出修改版 ColabFold 路线，但不能据此保证任意现有数值栈都兼容。

生成表示的作者入口是 [AlphaFold2_representations.ipynb](https://github.com/zshengyu14/ColabFold_distmats/blob/main/AlphaFold2_representations.ipynb)。提交核验序列并保留生成设置。需要三类 `.npy`，坐标文件只是可视化辅助；不能从普通 AFDB PDB 反推内部表示。

## 表示与输入 CSV

每个 protein ID 对应唯一序列与目录。源码按目录内以下前缀匹配并取首个文件，因此应提前保证每类只有一份匹配输入：

| 文件前缀 | 该实现使用的内容 |
| --- | --- |
| `<id>_single_repr*.npy` | `[L, 384]` 的 single 表示 |
| `<id>_pair_repr*.npy` | `[L, L, 128]` 的 pair 表示 |
| `<id>_structure_repr*.npy` | `[L, 384]` 的 structure 表示 |

源码按 len 切取后 padding；如果数组包含额外位置，先核对它们确为兼容生成器的 padding，而非序列不匹配。不能因取前 L 能运行就视为身份相符。长度、通道与原序列的核验结果单独保存。

## 本地生成与配对入口

环境需要作者的 ColabFold_distmats / AlphaFold 分支及兼容数值栈，不能用只输出
坐标的普通 AFDB 下载替代。作者 notebook 固定 `model_3_ptm`、model order `[3]`，
默认 3 次 recycle、无模板、无 dropout。宿主 `codroplet` 前缀提供源码与依赖时，
默认权重入口为 `<prefix>/opt/af2-data/params/params_model_3_ptm.npz`，
CoDropleT checkpoint 为 `<prefix>/opt/codroplet/params/params.pkl`。
独立部署可用脚本参数显式指定这两个资源，不依赖项目开发缓存。

对一条已核验的 monomer FASTA 生成表示：

```bash
<miniforge>/bin/mamba run -p <prefix> python <skill>/scripts/generate_representations.py \
  --fasta protein.fasta --out representations/protein \
  --af2-data /path/to/af2-data --msa-mode mmseqs2_uniref_env
```

`--msa-mode mmseqs2_uniref_env` 请求公共 MMseqs2 MSA 服务，保留宿主网络与代理设置。
已部署的批量任务优先按[批量入口](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/codroplet-predict/references/batch-execution.md)将网络请求与 GPU 计算分开并约束等待。
已有匹配 MSA 时使用 `--msa-mode custom --a3m protein.a3m`；
只做单序列推断时显式使用 `--msa-mode single_sequence`，保留其与 MSA 路线的区别。
`--platform cpu --threads 8` 可在没有 GPU 时运行，长序列可能耗时较长；脚本不静默截短。

生成器保存输入序列、设置、权重/代码校验值、库版本及三个数组的尺寸/校验值到
`representation.json`。仅当序列、设置和代码一致且数组未改动时复用结果。
失败目录保留诊断；重试使用新的输出目录。表示尺寸必须严格匹配上表的实际序列长度。

所述 ColabFold 版本的模型加载器会遍历未选中的模型。若仅安装 `model_3_ptm`，
在 `load_models_and_params` 的 `for model_number in model_build_order` 中跳过
既不在 `model_order`、也不在 `models_need_compilation` 的模型；这是加载范围修正，
不修改模型计算。宿主环境已记录此补丁；独立部署需同样处理，或提供加载器会读取的全部权重。

用上述表示填好本文件所述 pair CSV 后，运行：

```bash
<miniforge>/bin/mamba run -p <prefix> python <skill>/scripts/predict_pairs.py \
  --csv pairs.csv --out results/codroplet \
  --checkpoint /path/to/params.pkl
```

配对脚本核对 CSV 与表示 manifest 的身份、严格尺寸和校验值，固定 batch size 为 1，
执行作者 `main(args)` 并比较完整 raw_id 集合、分数范围与每条 profile 长度。
它拒绝覆盖已有结果。对于外部生成且没有该 manifest 的表示，先按上面的来源与身份要求
独立审计，再使用下述作者 API；不要补造 manifest 以跳过审计。

这些入口验证资源和数据契约，不校准模型的生物学准确率。作者示例的单序列测试只证明
表示生成与模型调用能连通，实际研究使用各蛋白自己的序列和所选 MSA 配置。

CSV 每行一对，字段为 `raw_id,id_1,len_1,dir_1,seq_1,id_2,len_2,dir_2,seq_2`。raw_id 使用唯一整数，并保存到研究 pair_id 的映射；dir 使用实际表示目录，len 等于实际输入序列长度。所有复用同一个 ID 的行必须使用同一序列和目录。

作者 notebook 从压缩包和 `.a3m` 建立上述表格，但其固定行取序列的做法不是通用 A3M 解析规则。用原始提交序列核对读入结果，不因包名或某一行文本就认可身份。

## 本地调用

以作者仓库根为工作目录，使 `CoDropleT` 包可导入。该版本文件末尾 `main()` 未传解析后的 args，直接运行文件可能在模型开始前报参数错误。可使用其已有 `main(args)` 函数，不修改科学模型：将下段保存为本次运行脚本，并传入实际 CSV、checkpoint 和独占输出目录。

```python
import argparse
import sys
from pathlib import Path
from CoDropleT.run_model import main

csv_path, checkpoint, output_dir = map(Path, sys.argv[1:4])
if not csv_path.is_file() or not checkpoint.is_file():
    raise FileNotFoundError("Input CSV and trained checkpoint must exist")
run_args = argparse.Namespace(test_csv=csv_path, model_ckpt=checkpoint,
                              results_dir=output_dir, batch_size=1)
main(run_args)
```

先检查导入和小批次；实际推断仍需要完整科学环境和权重。数据生成器按 batch size 向下截取记录，显式 batch size=1 可避免单纯由末批不足造成的漏项；缺失表示或加载错误仍可能过滤配对，需要比较输入/输出 ID 集合。

作者 Colab 路线也可使用：依次安装依赖、添加表示、生成 input.csv、运行和导出。需要仅 A–B 时可按已核对 CSV 手动准备指定对，再使用同一入口，不用生成全部 B–B 对。表示生成单元可能重建其工作目录，已完成结果另存后再操作。

## 输出与解释

`output.txt` 是无表头的 `raw_id,score`。`profiles.pkl` 是以整数 raw_id 为键的 profile 字典。只读取本次可信运行生成的文件，按 ID 与输入表关联；核对重复、缺失、额外 ID 和失败记录。

该代码从原始 profile 取第一条的前 len_1 项、第二条从 crop_size 开始取 len_2 项，再拼接保存。因此每对 profile 应长为 len_1+len_2，拆分点为 len_1。保留原数组，局部曲线的平滑、阈值和峰区另存；作者近似逐位置输出不解释成接触或必需位点。

论文展示的共同凝聚倾向为 0–1、越高支持越强；某项蛋白组分析曾用 >0.8 定义其预测伙伴集合。该用途不等于任意条件的校准概率或通用生物学界线。本次使用连续分数/候选内排序时记录实际集合，不照搬实验性能或把已知成员与预测计为独立验证。

来源：[Zhang et al., PNAS 2024](https://doi.org/10.1073/pnas.2315005121)、[固定版本源码](https://github.com/zshengyu14/CoDropleT/tree/b6429d33bd38c6d50be074ed9db8dc21c74727e5)。原始代码/数据保留在作者服务或项目维护资料中，不要求发布包附带源码缓存。

固定版本 `model_solubility.py` 的 `SolubilityHead` 将网络施于池化表示后，再经 sigmoid 得到全局分数；`sol_approx_profile` 则将同一网络直接施于未池化的逐位置表示，未经过 sigmoid。称为“作者近似逐位置输出”，不能解释为残基概率、严格可加贡献、接触或必需位点。profile 与全局分数也不在同一标度。

论文 Methods 的配对负例是未在所用凝聚体记录中共存的配对，不是每对都测试过的实验阴性。未建模的细胞条件和核酸等因素也会限制解释；低分只能表示该模型支持较弱。核对候选提名来源与训练记录的重叠，数据库成员与模型支持分列，不算两次独立验证；无法核对训练成员时保留未知。

## 分数与 profile 分析图

- **解释候选批次的分数。** 固定 A 或条件时，用成功记录画按分数排列的横向点图。问题是比较成批得分分布时，用点带、直方图或经验累积分布，保留实际组别与有效分母。输入是批量 `scores.tsv` 或按 `raw_id` 映射的原生输出。图轴标注 CoDropleT 的全局共同凝聚模型分数，0–1 尺度。保持已知对照与候选身份。缺失、不适用和失败单列。多模型配置分别呈现。
- **定位模型输出较高的区段。** 从可信运行的 `profiles.pkl` 按整数 ID 取得真实数组。批量结果可由 `status.json` 中配对结果的 `profile_file`、`profile_raw_id` 和校验值定位。按本次两条序列的长度拆开后，以真实构建体坐标作两条独立轨迹，存在核验映射时标到原蛋白坐标。纵轴写明作者近似 pre-sigmoid 输出，和全局分数分别展示。缺区段或截短范围明确标出。需要比较 WT/Mut 时只连接确有映射的对应位置。

保留实际配对、构建体、表示与模型引用，注明哪些对象已成功预测。只对计划内某个 A 与若干 B 做了计算时，按实际配对显示，未计算的 B–B 保持缺失。
