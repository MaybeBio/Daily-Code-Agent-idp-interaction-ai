# 环境与能力加载

Faculty 的 environments 引用已部署的官方共享环境池，不创建独占运行时，也不会因
加载而安装软件。在 PhaSeAgent 中统一通过 `bash(..., env="<pool>")` 调用，不依赖 shell 是否已激活。

当前官方相分离与通用分析环境池为：`llps-cpu`（localCIDER、MobiDB-lite、PhaSePred、FINCHES、catGRANULE）、`llps-motif`（PhaSeMotif PyTorch 3.8）、`llps-gpu`（CoDropleT、OpenMM + CALVADOS 2/3 + OpenABC HPS/Mpipi 粗粒化模拟）以及 `bio-core`（公共库查询、本地数据湖 DuckDB、统计与绘图）。
名称为统一环境池标识，各专业 Faculty 按需引用；无需安装 `ps_analysis` 包。

需要取数和解析时使用所加载 Skill 自带的 scripts；本地预测直接使用所选 env
中的科学工具。脚本路径从当前 Skill 的加载位置解析，不假定工作目录是源码目录。
只检查当前任务需要的依赖，不因无关工具缺失阻塞研究。依赖安装沿用环境的
正常管理方式，不能把 Faculty 的声明当成依赖已就绪。

MCP 服务由宿主正常配置和连接，Faculty 的 mcp 字段只决定可见范围。多个
Faculty 可引用同一个 server key，不需要为相分离复制一份 MCP 实现。
