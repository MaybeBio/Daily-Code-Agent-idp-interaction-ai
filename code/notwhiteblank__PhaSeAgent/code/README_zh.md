# PhaSeAgent

<p align="center">
  <strong>面向蛋白液-液相分离（LLPS）与生物医学发现的多智能体科研系统</strong>
</p>

<p align="center">
  <a href="#安装方式">安装方式</a> •
  <a href="#快速开始">快速开始</a> •
  <a href="#命令行参考">命令行参考</a> •
  <a href="#独立三级计算环境">三级环境</a> •
  <a href="#仓库目录结构">目录结构</a> •
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/README.md">English</a>
</p>

---

**PhaSeAgent** 是面向生物大分子凝聚体、蛋白液-液相分离（LLPS）与多组学机制发现的终端原生多智能体科研系统。底层采用纯 CLI 进程内本地内嵌引擎（`polymath/`，无常驻后台守护进程、不监听本地 TCP 端口），协同调度 **1 个主协调智能体（`research-coordinator`）** 与 **15 个专业领域子智能体（Faculty）**，内置 **590+ 项生物医学与相分离科研技能** 及 **10 个零宿主污染的官方标准计算环境池**。

## 核心特性

- **16 个声明式科研角色（Faculty）**：`research-coordinator` 统一调度 `condensate-research`、`protein-research`、`molecular-design`、`clinical-research`、`single-cell`、`transcriptomics`、`genomics`、`genetic-analysis`、`epigenomics`、`multi-omics`、`immunology`、`microbial-ecology`、`data-analysis`、`data-query` 与 `deep-research`。
- **交互式科学澄清优先**：在启动重型计算前主动识别关键生物学分歧与隐含假设（疾病亚型边界、已知靶点表征 vs. 新候选发现、证据门槛、物种范围与算力预算），向研究者追问对齐后再推进。
- **全链条相分离与生信技能库**：内置序列语法（`LocalCIDER`）、无序区预测（`MobiDB-lite` / `metapredict`）、相分离倾向（`PhaSePred` / `catGRANULE`）、驱动基序归因（`PhaSeMotif`）、IDR 互作能量矩阵（`FINCHES`）、共凝聚预测（`CoDropleT`）、粗粒化分子动力学模拟（`OpenMM` + `CALVADOS` / `OpenABC`）、高频生物医学数据库（`UniProt`、`ClinVar`、`GWAS Catalog`、`HPA`、`DepMap`、`TCGA`、`OMIM`、`CD-CODE`）及完整 `bioSkills` 生信参考字典。
- **零宿主污染的三级环境隔离（`$PHASEAGENT_HOME`）**：内置独立 Miniforge 管理，强制开启 `register_envs: false` 与独立配置文件，**绝不执行 `conda init`，零修改用户 `~/.bashrc` 与 `~/.condarc`**。
- **内置沙箱审批与全链路可审稿留痕**：按课题固定 `project_id` 隔离 SQLite 会话状态库，配合 `bubblewrap` 五档权限沙箱防止跨课题越界读写；全程记录主/子会话拓扑与推理思维链（CoT），支持 `phaseagent trace export` 一键导出自动脱敏的离线单文件审稿网页。

---

## 安装方式

### 运行前提

- **Python** `>= 3.10`
- **Linux**（`x64` / `arm64`，建议安装系统 `bubblewrap` 以启用课题级沙箱隔离）或 **macOS**（`Apple Silicon arm64` / `Intel x64`）

### 方式一：npm 全局安装（推荐）

自动按当前操作系统与芯片架构下载预编译原生终端引擎（**无需在宿主安装 Bun 或编译前端依赖**）：

```bash
npm install -g phaseagent
```

### 方式二：GitHub Release 预编译归档包

从 [GitHub Releases](https://github.com/notwhiteblank/PhaSeAgent/releases) 下载对应平台压缩包，解压后执行 `./install.sh`：

```bash
tar -xzf phaseagent-v0.1.0-linux-x64.tar.gz
cd phaseagent
./install.sh
```

### 方式三：源码开发态安装

适用于修改 `polymath/` 底层引擎或本地同步迭代 Skill（需安装 [Bun](https://bun.sh) `>= 1.3.14`）：

```bash
git clone https://github.com/notwhiteblank/PhaSeAgent.git
cd PhaSeAgent
cd polymath && bun install && cd ..
./install.sh --dev
```

---

## 快速开始

### 1. 配置模型 API 密钥

通过环境变量或 `$PHASEAGENT_HOME/.env` / 课题 `.env` 注入密钥（模板见 [`.env.example`](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/.env.example)）：

```bash
export OPENAI_API_KEY="sk-..."
# 同时支持 ANTHROPIC_API_KEY、GEMINI_API_KEY、DEEPSEEK_API_KEY、DASHSCOPE_API_KEY
```

### 2. 环境体检与按档安装科学计算池

```bash
phaseagent doctor

# 按需将官方标准环境池安装至 $PHASEAGENT_HOME（默认 ~/.local/share/phaseagent）
phaseagent env install core       # bio-core（公共数据库、统计建模、生存分析、科研绘图）
phaseagent env install llps       # llps-cpu + llps-motif（相分离核心预测与驱动基序套组）
phaseagent env status
```

### 3. 初始化课题项目并启动交互式 TUI

```bash
mkdir my-llps-study && cd my-llps-study
phaseagent init
phaseagent
```

在包含 `.phaseagent/` 的项目根目录或其任意深度的递归子目录下执行 `phaseagent`，均会自动向上寻根（遇 `$HOME` 或挂载点即停）并归属同一项目，共享课题环境、专属 Skill 与会话历史。

---

## 命令行参考

```bash
phaseagent                                 # 启动交互式科研 TUI（自动向上寻根识别 .phaseagent/ 项目）
phaseagent --faculty <name>                # 直连指定专业子智能体单步调试
phaseagent --scratch                       # 在无污染临时沙盒目录运行
phaseagent --new-round <tag>               # 基于项目只读 inputs/ 创建隔离实验轮次
phaseagent --auto | --full-auto            # 开启灰区自动审批或全自动无人值守沙箱模式
phaseagent init [path] [--name <label>]    # 将目录显式初始化为项目根（生成固定 project_id）
phaseagent doctor [--json] [--live]        # 检查运行时、API 凭据、文献库与环境就绪状态
phaseagent run "<prompt>" [options]        # 非交互式运行单次确定性自检或回归任务
phaseagent env status|install|promote|gc   # 管理全局 / 项目 / 临时三级计算环境池
phaseagent datalake status|download        # 管理本地 Parquet/DuckDB 生物医学参考数据湖
phaseagent service status|start|stop       # 管理可选本地 Qwen Embedding、MinerU 与文献检索服务
phaseagent validate                        # 校验自定义 Faculty、Skill 与项目配置合法性
phaseagent trace list|view|export|compare  # 查看历史轨迹或导出离线脱敏审稿包（workflow.html）
phaseagent forge                           # 运行 5 步双门禁技能工坊流水线扩展新领域 Skill
phaseagent --version                       # 查看当前版本号
```

---

## 独立三级计算环境

所有运行时 Miniforge、包缓存与环境实体统一收纳在 `$PHASEAGENT_HOME`（默认 `~/.local/share/phaseagent`）：

- **全局层（`$PHASEAGENT_HOME/envs/`）**：10 个官方只读标准池（`llps-cpu`、`llps-motif`、`llps-gpu`、`bio-core`、`bio-scrna`、`bio-bulk-r`、`bio-gwas-seq`、`bio-chem`、`bio-spatial`、`bio-phylo-micro`）及晋升的用户跨课题扩展池，详见 [phaseagent/environments/README.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/phaseagent/environments/README.md)。
- **项目层（`$PHASEAGENT_HOME/project-envs/<project_id>/`）**：绑定课题 `project_id` 的轻量叠加层（Python `venv --system-site-packages` + `constraints.txt` / R `R_LIBS_USER`）或课题独立 Conda 环境。
- **临时层（`$PHASEAGENT_HOME/scratch-envs/`）**：单次会话试探沙盒，验证通过可 `phaseagent env promote` 零重装晋升至项目层或全局层，废弃可 `phaseagent env gc` 一键回收。

---

## 仓库目录结构

| 目录 | 说明 |
| --- | --- |
| `bin/` | `phaseagent` 命令行入口（Bash 启动器与跨平台 Node 入口） |
| `phaseagent/` | PhaSeAgent 上层配置本体：`phaseagent.jsonc`、16 个 `faculties/*.md`、10 个官方标准池 `environments/`、文献库配置与统一 Python CLI |
| `skills/` | 科研技能库：相分离与高频数据库核心精修 Skill、MD 模拟技能套组，以及完整 `bioSkills/` 参考字典 |
| `polymath/` | 底层内嵌运行引擎源码（会话调度、TUI/CLI、内置沙箱审批、环境激活与全链路留痕） |
| `services/` | 可选配套本地服务：`services/rag-local/`（本地 Qwen Embedding 守护进程）与 `services/research-tools/`（论文全文解析与页图 MCP） |
| `docs/` | 工程设计规范与架构决策文档，唯一总导航见 [docs/INDEX.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/docs/INDEX.md) |
| `tests/` | 分层测试套件：`tests/unit/`（CLI 与配置单测）、`tests/probes/`（环境探针）、`tests/skills/`（核心科研 Skill 回归测试） |

更多架构细节见 [docs/PhaSeAgent-重构与环境设计规范.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/docs/PhaSeAgent-%E9%87%8D%E6%9E%84%E4%B8%8E%E7%8E%AF%E5%A2%83%E8%AE%BE%E8%AE%A1%E8%A7%84%E8%8C%83.md)。

## 开源许可

本项目基于 [MIT License](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/LICENSE) 开源发布。
