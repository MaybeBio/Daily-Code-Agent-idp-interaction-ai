# 本地 MobiDB-lite

## 方法与适用范围

MobiDB-lite 结合 DisEMBL 两个模型、ESpritz 三个模型、IUPred long／short 和 GlobPlot，再对共识进行平滑和长度过滤，侧重较可靠的长 IDR。SEG 提供低复杂度信息，不参与这八个无序预测器的投票。共识的设计依据包括 PDB X-ray 缺失残基数据，预测区间不直接等于实验验证的无序区间。来源：MobiDB-lite 4.0，Bioinformatics 2025，DOI 10.1093/bioinformatics/btaf297。

## 环境与安装

复用已有兼容环境，以该环境的解释器显式调用脚本。源码位置由 `--source-dir` 指定；已部署环境的源码通常位于 `<prefix>/opt/mobidb-lite-src`。

独立准备时使用本 skill 的安装器，先检查：

```bash
bash "$SKILL_DIR/scripts/setup_env.sh" --check
```

需要安装时，可指定缓存位置和可用解释器：

```bash
IDR_PYTHON=/absolute/path/python3.12 \
  bash "$SKILL_DIR/scripts/setup_env.sh" --cache-dir /absolute/path/idr-cache
```

根据安装器返回的 `source_dir` 和 `python` 选择实际运行路径。安装器以 [source.lock](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/env/source.lock) 校验源码；本 skill 锁定 MobiDB-lite 4.0.0，commit `2b97a28ca3a74fc0a9ddc8be858010821e968705`。校验失败时记录环境问题，不绕过校验或悄悄升级。

本 skill 使用源码模式，确保 `src/mobidb_lite/bin/` 中的 DisEMBL、ESpritz 等二进制与模型数据齐全；仅安装缺这些资源的 wheel 不能运行。依赖清单见 [requirements.txt](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/env/requirements.txt)。

安装需要 curl、sha256sum、可创建 venv 的 Python 及网络。上游声明 Python ≥3.12.3，使用 `IDR_PYTHON` 显式选择兼容解释器。默认缓存为 `~/.cache/idr-prediction/`，也可用 `--cache-dir` 指定；其中 `MobiDB-lite-src/` 保存源码和 `.source-lock.json`，`.venv/` 保存独立依赖环境。

| 问题 | 处理 |
| --- | --- |
| `source_download_failed` | 检查下载网络后重试；在线查库仍可独立使用 |
| `source_checksum_mismatch` | 下载内容与锁不符，停止本地安装；维护者需把固定源码版本、tarball URL 和 SHA-256 作为一套更新，不能绕过校验 |
| `python_too_old`／`venv_create_failed` | 指定兼容解释器，确认其支持 venv |
| `pip_install_failed` | 检查依赖安装日志与包源可达性 |
| `selftest_failed` | 检查模型／二进制是否齐全及运行平台是否兼容 |
| `env_not_ready` | 运行安装器或显式使用已有兼容环境 |

`--check` 只探测，读取 JSON 的 `ok` 与 `missing`，不能仅凭退出码 0 当作环境就绪。升级源码后重新检查预测覆盖及共识区段，不把旧版阈值与新版实现混用。

## 调用

```bash
"$IDR_PYTHON" "$SKILL_DIR/scripts/idr_local.py" proteins.fasta \
  --source-dir "$MOBIDB_SRC" --threads 4 --out /absolute/path/local.ndjson
"$PYTHON" "$SKILL_DIR/scripts/idr_parse.py" /absolute/path/local.ndjson \
  --fields meta_acc,meta_length,consensus_mobidb_lite,consensus_majority
```

脚本接受多记录 FASTA。记录 ID 为 FASTA 标题的首 token；执行前保证唯一，执行后按 ID 对照，不依赖线程输出顺序。解析器支持批量输出，查看一条时加 `--acc <ID>`。

检查返回的 `seq_count`、`error_line_count`、输出文件和输入集合。包装器允许读取某些非标准字符，不代表底层所有模型都支持；有异常残基时核对上游处理，不能无说明删除或替换。

## 共识与部分失败

锁定代码先计算可用预测器的同意比例，以 **≥0.625** 产生初始共识，八个预测器完整时对应至少 5/8 同意；之后平滑，并只输出至少 **20 aa** 的共识区段。`consensus_majority` 以 ≥0.5 产生未平滑的区段，两者分别解释。[锁定版本源码](https://github.com/BioComputingUP/MobiDB-lite/blob/2b97a28ca3a74fc0a9ddc8be858010821e968705/src/mobidb_lite/consensus.py)

默认完整模式中，某条序列的预测器不齐全时，上游可能跳过该条。`--force` 会允许基于剩余预测器生成共识，同意比例的分母随之变化，不能仍写成“八个预测器共识”。包装器不保证保留成功运行时的全部上游 stderr；需要核对失败成员时，用源码入口保存诊断信息：

```bash
PYTHONPATH="$MOBIDB_SRC/src" "$IDR_PYTHON" \
  "$MOBIDB_SRC/src/mobidb_lite/__main__.py" proteins.fasta /absolute/path/local.ndjson \
  --format mobidb --threads 4 --force 2> /absolute/path/mobidb-lite.stderr
```

源码入口只在确需不完整共识并核对其覆盖时使用。默认包装器不启用 `--extra`；锁定部署未提供该选项所需的 ANCHOR 二进制，不把 compact／extended 等额外结果承诺为常规输出。

该版本会省略没有区间的某些来源键。缺共识键时，解析结果仍是缺失状态；若要解释为“完整运行未检出 ≥20 aa 的长 IDR”，应另行确认该记录确实由完整模式成功产生及其原始输出规则，不能仅凭空列表推断。

来源：[作者仓库](https://github.com/BioComputingUP/MobiDB-lite)、[本地版本锁](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/env/source.lock)。
