# 代码快照清单

- 上游仓库: https://github.com/sofimukhtar/DisProt-SpMNet
- 快照日期: 2026-12-20
- 快照 commit: [`75c5cd878d16`](https://github.com/sofimukhtar/DisProt-SpMNet/commit/75c5cd878d1644e4f6b3be5e0bbcb93b87353d0c)
- 归档策略: `repo_copy=code` — **代码摘录,不是完整仓库**。保留源码、构建/配置文件、README、文档;数据、二进制、图片、权重不保留。

## 保留 (53 个文件, 377.3 KB)

| 类别 | 文件数 | 大小 |
|---|---:|---:|
| 源码 | 41 | 339.0 KB |
| README | 5 | 23.3 KB |
| 文档 | 3 | 12.6 KB |
| 构建/配置 | 4 | 2.4 KB |

按后缀: `.ipynb` 4 (174.9 KB)、`.py` 36 (162.0 KB)、`.md` 4 (21.5 KB)、`.tex` 2 (11.6 KB)、`.sh` 1 (2.1 KB)、`.txt` 2 (2.1 KB)、`.yaml` 1 (1.4 KB)、`无后缀` 1 (1.0 KB)、`pyproject.toml` 1 (465 B)、`.yml` 1 (297 B)

> README / 文档中的相对图片与链接已改写为 GitHub 绝对地址。

## 省略 (44 个文件, 26.9 MB)

| 原因 | 文件数 | 大小 |
|---|---:|---:|
| 后缀不在白名单 | 44 | 26.9 MB |

体积最大的省略文件:

| 路径 | 大小 |
|---|---:|
| [`data/splits/all_pairs_identity.tsv.gz`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/data/splits/all_pairs_identity.tsv.gz) | 11.1 MB |
| [`homology_split/all_pairs_identity.tsv.gz`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/homology_split/all_pairs_identity.tsv.gz) | 11.1 MB |
| [`data/processed/idp_dataset_L200.npz`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/data/processed/idp_dataset_L200.npz) | 1.6 MB |
| [`data/splits/idr_seqs.fasta`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/data/splits/idr_seqs.fasta) | 698.2 KB |
| [`data/processed/region_ss_final.txt`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/data/processed/region_ss_final.txt) | 492.4 KB |
| [`homology_split/manifests/S2_region_window_manifest.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/homology_split/manifests/S2_region_window_manifest.tsv) | 274.0 KB |
| [`supplementary/manifests/S2_region_window_manifest.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/supplementary/manifests/S2_region_window_manifest.tsv) | 274.0 KB |
| [`data/processed/idp_dataset_L200_index.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/data/processed/idp_dataset_L200_index.tsv) | 213.5 KB |
| [`homology_split/manifests/S4_pdb_chain_mapping.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/homology_split/manifests/S4_pdb_chain_mapping.tsv) | 167.9 KB |
| [`supplementary/manifests/S4_pdb_chain_mapping.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/supplementary/manifests/S4_pdb_chain_mapping.tsv) | 167.9 KB |
| [`data/splits/homology_split.json`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/data/splits/homology_split.json) | 82.1 KB |
| [`homology_split/manifests/S5_region_coverage_masks.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/homology_split/manifests/S5_region_coverage_masks.tsv) | 75.3 KB |
| [`supplementary/manifests/S5_region_coverage_masks.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/supplementary/manifests/S5_region_coverage_masks.tsv) | 75.3 KB |
| [`homology_split/manifests/S1_uniprot_accession_manifest.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/homology_split/manifests/S1_uniprot_accession_manifest.tsv) | 72.3 KB |
| [`supplementary/manifests/S1_uniprot_accession_manifest.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/supplementary/manifests/S1_uniprot_accession_manifest.tsv) | 72.3 KB |
| [`data/splits/cluster_assignment_30pct.json`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/data/splits/cluster_assignment_30pct.json) | 62.1 KB |
| [`data/splits/cluster_assignment.json`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/data/splits/cluster_assignment.json) | 61.9 KB |
| [`homology_split/manifests/S3_homology_clusters_30pct.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/homology_split/manifests/S3_homology_clusters_30pct.tsv) | 40.5 KB |
| [`supplementary/manifests/S3_homology_clusters_30pct.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/supplementary/manifests/S3_homology_clusters_30pct.tsv) | 40.5 KB |
| [`homology_split/manifests/S3_homology_clusters_25pct.tsv`](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/homology_split/manifests/S3_homology_clusters_25pct.tsv) | 40.3 KB |

> 省略规则:普通源码 >2 MB、文档/构建配置 >1 MB(README 与 .ipynb 不设限),或后缀不在白名单(图片/权重/数据表/二进制/通用 .txt/.log/.csv/.json/.xml 等)、以及子模块。需要全文时按上表链接直接取回,或用 git 克隆上游仓库。

> 本清单由 `scripts/archive.py` 每次归档时自动生成并覆盖。
