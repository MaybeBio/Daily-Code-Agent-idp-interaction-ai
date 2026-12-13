# 本地 RAG 模型服务

本目录管理本地 Qwen Embedding 与 MinerU PDF 解析守护进程，统一由 `phaseagent service` 子命令启停与巡检。

```bash
cp -n services/rag-local/env.example services/rag-local/.env
phaseagent service status
phaseagent service start rag-local
phaseagent service status
```

核对 `.env` 中模型根目录、GPU 编号与端口。默认 embedding 使用 `Qwen/Qwen3-VL-Embedding-2B` 与原库一致的 `Qwen3VLEmbedder.process(normalize=True)`，保留默认 instruction、聊天模板、2048 维和 float16 模型加载。API 包装位于本目录 `services/rag-local/qwen_embedding_service.py`，默认使用 `RAG_QWEN_PYTHON` 指定的推理环境；MinerU 使用 `scholar-rag-mcp/spike/.pixi/envs/mineru/`。模型根目录相对于工作区默认为 `../PhaSeAgent_storage/models`。

```bash
phaseagent service start embedding
phaseagent service start parser
phaseagent service stop embedding
phaseagent service stop parser
phaseagent service stop rag-local
```

停止操作只针对 `.runtime/` 记录的 PID 及其启动时间身份，不会误停外部进程。解析服务的上传文件和中间结果保存在 `.runtime/parser-output/`，不污染仓库源码。
