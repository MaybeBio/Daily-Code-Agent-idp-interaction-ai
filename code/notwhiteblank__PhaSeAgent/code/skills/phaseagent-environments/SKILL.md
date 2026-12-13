---
name: phaseagent-environments
description: PhaSeAgent 三级计算环境规范、10 个官方标准环境池分工、本地参考数据湖（PHASEAGENT_DATALAKE_ROOT）及缺包排障指南。在运行科研代码、选择 bash(env=...)、查询本地参考表或处理缺包/版本冲突时使用；不用于创建/修改科研分析 Skill（改用 phaseagent-customizer）。
---

# PhaSeAgent 计算环境与本地数据湖使用规范

PhaSeAgent 采用**独立 Miniforge + 三级隔离环境 + 只读参考数据湖**架构，执行任何计算前必须遵守本规范。

## 1. 硬性执行规则

1. **统一通过 `bash(..., env="<pool>")` 运行**：需要特定 Python/R/生信工具时，直接向 `bash` 工具传入 `env` 参数，由底座自动在目标环境中激活执行，并自动注入所需环境数据变量（`PHASEAGENT_DATALAKE_ROOT`、`PHASEAGENT_RESOURCES_ROOT`、`PHASEPRED_DATA_ROOT` 等）。
2. **先查本地数据湖再查远程 API**：涉及基因 ID 映射、ClinVar/gnomAD/GWAS、MSigDB 通路、STRING 物理互作、HPA 亚细胞定位、GTEx 组织表达、药物机制或 DepMap/LLPS 基准数据时，优先在 `bio-core`（DuckDB/Pandas）或 `bio-bulk-r` 中直查 `$PHASEAGENT_DATALAKE_ROOT`（见第 4 节）。
3. **先查后用**：用 `faculty_env(action="status")` 查看当前角色已声明且就绪的环境池；用 `phaseagent env status` 查看全部 3 级环境状态。
4. **三条绝对红线**：
   - **禁止**在命令里手写 `conda activate`、`source activate` 或 `mamba activate`。
   - **禁止**扫描宿主个人目录（如 `~/conda`、`/mnt/data/...`、`~/.conda`）寻找旧环境或未声明路径。
   - **禁止**向官方标准环境池直接执行 `pip install`、`conda install` 或 `mamba install`（官方池在运行时被沙箱以只读方式挂载）。

## 2. 三级环境优先级（`临时 > 项目 > 全局`）

| 层级 | 存放位置 | 读写权限 | 适用场景 |
| --- | --- | --- | --- |
| **临时层（Temporary）** | 会话临时沙盒 | 可写（会话结束清理） | 单次试探新包或临时对比版本 |
| **项目层（Project）** | `<project_root>/.phaseagent/envs/` | 可写（随 `project_id` 持久保留） | 当前课题独占依赖叠加（Overlay）或冲突版本隔离 |
| **全局扩展池（User Global）** | `$PHASEAGENT_HOME/envs/`（非官方池） | 可写（跨课题复用） | 通过 `phaseagent env promote` 从临时/项目层升格的稳定环境 |
| **官方标准池（Official）** | `$PHASEAGENT_HOME/envs/`（官方 10 池） | **运行时只读锁死** | 开箱即用的 10 个标准科研环境池 |

- **零宿主污染**：严禁修改 `~/.bashrc`、`~/.condarc` 或系统 Python，也严禁直接复制/软链宿主旧 Conda 目录。

## 3. 十个官方标准环境池分工速查

| 环境池名称 | 核心技术栈 | 主要适用科研任务 |
| --- | --- | --- |
| `bio-core` | Python + DuckDB/PyArrow + 图像（skimage/tifffile/cv2）+ ML/生存（xgboost/lightgbm/sksurv/optuna）+ API（mygene/bioservices/bs4） | 公共数据库 API、本地数据湖查询、FRAP/液滴图像定量、常规统计、机器学习与绘图 |
| `llps-cpu` | Python 3.12 + LocalCIDER + MobiDB-lite + PhaSePred（9 外部工具）+ FINCHES | 相分离倾向预测、IDR 与序列理化特征分析 |
| `llps-motif` | Python 3.8 + PyTorch 2.4 | PhaSeMotif 分类与基序归因 |
| `llps-gpu` | OpenMM + CALVADOS 2/3/pCALVADOS2/C2RNA + OpenABC（HPS-Urry/KR、Mpipi、MOFF）+ JAX (CUDA 12) + CoDropleT | 残基级粗粒化相分离分子动力学模拟与 CoDropleT GPU 推理 |
| `bio-scrna` | Scanpy + AnnData + Harmony + PyDESeq2 + scirpy + CellTypist + CASSIA + decoupler + LIANA | 单细胞转录组、自动注释、TF/通路活性、细胞通讯与免疫组库 |
| `bio-bulk-r` | R 4.4 + Seurat + DESeq2 + edgeR + limma + clusterProfiler + WGCNA + fgsea + GSVA + sva + flowCore + org.Hs/Mm.eg.db + ComplexHeatmap + coloc + susieR | Bulk RNA-seq、Bioconductor 生态、共表达网络、混合效应模型、流式与统计遗传学 |
| `bio-gwas-seq` | samtools + bcftools + bedtools + STAR + salmon + plink/plink2 + regenie + gatk4 + snpEff + meme + foldseek + MAGeCK + pysam/cooler/bioframe | 测序比对/定量、CRISPR 筛选、3D 基因组、变异注释、GWAS 与峰分析 |
| `bio-chem` | RDKit + OpenBabel + AutoDock Vina + Meeko + Biotite + Gemmi + MDAnalysis + COBRApy + primer3-py + pydna + pubchempy/chembl | 小分子性质/3D 构象、分子对接、蛋白结构分析、代谢通量 FBA 与分子克隆引物设计 |
| `bio-spatial` | Squidpy + SpatialData + scVelo + CellRank + Palantir + Muon + MOFA+ | 空间转录组自相关/微环境、RNA 速率与命运轨迹、多组学因子分解 |
| `bio-phylo-micro` | scikit-bio + BIOM + sourmash + VSEARCH + IQ-TREE + FastTree + ClipKIT + snp-dists + Kraken2 + SPAdes + Infernal + tRNAscan-SE | 微生物组多样性、进化树构建、基因组组装与 ncRNA 协方差扫描 |

## 4. 本地参考数据湖（`$PHASEAGENT_DATALAKE_ROOT`）

所有环境执行时底座会自动注入 `PHASEAGENT_DATALAKE_ROOT`（指向 `$PHASEAGENT_HOME/resources/datalake`，只读挂载），包含 6 类参考表与 `manifest.json`：

- `id_mapping/`：`hgnc_complete_set.parquet`、`uniprot_human_swissprot.parquet`、`gencode_grch38_genes.parquet`
- `pathways/`：`msigdb_human_genesets.parquet` 及 `*.gmt`（Hallmark、Reactome、WikiPathways、GO BP、C8）
- `variants_genetics/`：`clinvar_grch38_summary.parquet`、`gnomad_gene_constraint.parquet`、`gwas_catalog_associations.parquet`
- `interactions_expression/`：`hpa_subcellular_location.parquet`、`hpa_rna_tissue_consensus.parquet`、`string_human_physical_ppi.parquet`、`gtex_v8_median_tpm.parquet`
- `pharmacology/`：`drug_target_mechanisms.parquet`
- `depmap/` & `llps/`：既有 DepMap `23Q2`/`26Q1` 矩阵与 PhaSeAgent 相分离 SDB/分布基准表

## 5. 缺包、缺失环境或版本冲突的标准解法

1. **优先复用其他官方池**：若当前池缺某个工具（如 `bio-core` 缺 `rdkit` 或 `DESeq2`），先检查是否已在 `bio-chem`、`bio-bulk-r` 等官方池中提供。
2. **官方池未安装（`missing`）**：提示用户确认后运行 `phaseagent env --no-proxy install <pool>` 安装。
3. **官方池确实没有或存在版本冲突**：向用户说明缺失包名、冲突原因与拟建层级（临时试探 vs 项目层 `.phaseagent/envs/`），获得用户明确确认后再建项目叠加或临时环境。
4. **权限五档模式**：支持 `Read-Only`、`Default`、`Auto`（`auto` 半自动，拿不准的跨边界/高危操作交用户确认）、`Full Auto`（`auto-full` 无人值守全自动，保留沙箱但绝不向用户弹权限或提问）与 `Full Access`。
