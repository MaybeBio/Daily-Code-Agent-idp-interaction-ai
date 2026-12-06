# 代码快照清单

- 上游仓库: https://github.com/holehouse-lab/shephard
- 快照日期: 2026-12-06
- 快照 commit: [`1b9d0c76c42c`](https://github.com/holehouse-lab/shephard/commit/1b9d0c76c42c5f75f5d06fef30f3c2a7c033340b)
- 归档策略: `repo_copy=code` — **代码摘录,不是完整仓库**。保留源码、构建/配置文件、README、文档;数据、二进制、图片、权重不保留。

## 保留 (126 个文件, 1.4 MB)

| 类别 | 文件数 | 大小 |
|---|---:|---:|
| 源码 | 83 | 1.2 MB |
| 文档 | 19 | 153.1 KB |
| README | 16 | 28.5 KB |
| 构建/配置 | 8 | 10.0 KB |

按后缀: `.py` 75 (1.0 MB)、`.ipynb` 8 (156.6 KB)、`.rst` 14 (101.4 KB)、`.md` 20 (79.1 KB)、`pyproject.toml` 1 (5.5 KB)、`.yml` 2 (2.4 KB)、`无后缀` 1 (1.1 KB)、`.yaml` 2 (910 B)、`Makefile` 1 (605 B)、`.txt` 1 (330 B)、`setup.cfg` 1 (288 B)

> README / 文档中的相对图片与链接已改写为 GitHub 绝对地址。

## 省略 (32 个文件, 141.2 KB)

| 原因 | 文件数 | 大小 |
|---|---:|---:|
| 后缀不在白名单 | 32 | 141.2 KB |

体积最大的省略文件:

| 路径 | 大小 |
|---|---:|
| [`src/shephard/data/test_data/TS1_tracks_pscore.tsv`](https://github.com/holehouse-lab/shephard/raw/HEAD/src/shephard/data/test_data/TS1_tracks_pscore.tsv) | 31.8 KB |
| [`src/shephard/tests/output_test/out_tracks.tsv`](https://github.com/holehouse-lab/shephard/raw/HEAD/src/shephard/tests/output_test/out_tracks.tsv) | 31.8 KB |
| [`third_party_tools/domainmapper/test_data.out`](https://github.com/holehouse-lab/shephard/raw/HEAD/third_party_tools/domainmapper/test_data.out) | 25.9 KB |
| [`src/shephard/data/test_data/seqs.fasta`](https://github.com/holehouse-lab/shephard/raw/HEAD/src/shephard/data/test_data/seqs.fasta) | 6.4 KB |
| [`tutorials_and_examples/examples/add_domain_with_annotation/seqs.fasta`](https://github.com/holehouse-lab/shephard/raw/HEAD/tutorials_and_examples/examples/add_domain_with_annotation/seqs.fasta) | 6.4 KB |
| [`tutorials_and_examples/examples/fasta_header_parsing/seqs.fasta`](https://github.com/holehouse-lab/shephard/raw/HEAD/tutorials_and_examples/examples/fasta_header_parsing/seqs.fasta) | 6.4 KB |
| [`tutorials_and_examples/examples/import_export_domains/seqs.fasta`](https://github.com/holehouse-lab/shephard/raw/HEAD/tutorials_and_examples/examples/import_export_domains/seqs.fasta) | 6.4 KB |
| [`src/shephard/data/test_data/TS1_sites.tsv`](https://github.com/holehouse-lab/shephard/raw/HEAD/src/shephard/data/test_data/TS1_sites.tsv) | 6.1 KB |
| [`src/shephard/data/test_data/testset_1.fasta`](https://github.com/holehouse-lab/shephard/raw/HEAD/src/shephard/data/test_data/testset_1.fasta) | 5.9 KB |
| [`tutorials_and_examples/examples/annotating_proteins_from_user_data/seqs.fasta`](https://github.com/holehouse-lab/shephard/raw/HEAD/tutorials_and_examples/examples/annotating_proteins_from_user_data/seqs.fasta) | 5.1 KB |
| [`.gitignore`](https://github.com/holehouse-lab/shephard/raw/HEAD/.gitignore) | 1.5 KB |
| [`CITATION.cff`](https://github.com/holehouse-lab/shephard/raw/HEAD/CITATION.cff) | 1.4 KB |
| [`src/shephard/tests/output_test/track_phospho_track.tsv`](https://github.com/holehouse-lab/shephard/raw/HEAD/src/shephard/tests/output_test/track_phospho_track.tsv) | 1.0 KB |
| [`tutorials_and_examples/examples/annotating_proteins_from_user_data/shprd_sites_phosphosite.tsv`](https://github.com/holehouse-lab/shephard/raw/HEAD/tutorials_and_examples/examples/annotating_proteins_from_user_data/shprd_sites_phosphosite.tsv) | 778 B |
| [`docs/make.bat`](https://github.com/holehouse-lab/shephard/raw/HEAD/docs/make.bat) | 776 B |
| [`MANIFEST.in`](https://github.com/holehouse-lab/shephard/raw/HEAD/MANIFEST.in) | 503 B |
| [`src/shephard/data/test_data/TS1_small_proteins.tsv`](https://github.com/holehouse-lab/shephard/raw/HEAD/src/shephard/data/test_data/TS1_small_proteins.tsv) | 469 B |
| [`src/shephard/data/test_data/TS1_domains_idr_and_others.tsv`](https://github.com/holehouse-lab/shephard/raw/HEAD/src/shephard/data/test_data/TS1_domains_idr_and_others.tsv) | 405 B |
| [`src/shephard/data/test_data/TS1_domains_idr.tsv`](https://github.com/holehouse-lab/shephard/raw/HEAD/src/shephard/data/test_data/TS1_domains_idr.tsv) | 384 B |
| [`src/shephard/data/look_and_say.dat`](https://github.com/holehouse-lab/shephard/raw/HEAD/src/shephard/data/look_and_say.dat) | 333 B |

> 省略规则:普通源码 >2 MB、文档/构建配置 >1 MB(README 与 .ipynb 不设限),或后缀不在白名单(图片/权重/数据表/二进制/通用 .txt/.log/.csv/.json/.xml 等)、以及子模块。需要全文时按上表链接直接取回,或用 git 克隆上游仓库。

> 本清单由 `scripts/archive.py` 每次归档时自动生成并覆盖。
