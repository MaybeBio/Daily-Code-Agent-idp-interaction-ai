

The **LLM Agent** is a conversational front-end that turns natural-language requests into executed molecular-dynamics analyses. It couples a DeepSeek chat model to the analysis pipeline through **Microsoft Semantic Kernel**'s automatic function-calling: the language model reads tool descriptions, decides which analysis to run, and the kernel invokes the matching Python plugin on its behalf. This page covers the agent runtime, its plugin/tool layer, the agent-adapted calculator classes it delegates to, and the `Data` contract that every tool call must satisfy.

## Agent Architecture at a Glance

The system is layered in four tiers: a REPL entry point, a Semantic Kernel orchestrator wired to the DeepSeek endpoint, a two-plugin tool registry (`PygamdAnalysis` for domain work, `GetEnvironment` for filesystem introspection), and the underlying analysis calculators that do the heavy numeric lifting. No component other than `agent.py` talks to the LLM — the calculators are plain Python classes that happen to be invoked by the kernel rather than by a human at a terminal.

```mermaid
flowchart TB
    U[User natural language] -->|input loop| REPL["async main()<br/>agent.py"]
    REPL -->|ChatHistory| SK["Semantic Kernel<br/>Kernel + FunctionChoiceBehavior.Auto()"]
    SK <-->|chat completion| LLM["DeepSeek API<br/>deepseek-v4-flash<br/>via AsyncOpenAI client"]
    SK -->|auto tool call| P1["PygamdAnalysis plugin<br/>5 kernel functions"]
    SK -->|auto tool call| P2["GetEnvironment plugin<br/>check_environment"]
    P1 --> C1["CoordinatesProcessorAgent"]
    P1 --> C2["ContactMapCalculatorAgent<br/>PyTorch GPU + multiprocessing"]
    P1 --> C3["RgCalculatorAgent"]
    P1 --> C4["RMSDCalculator"]
    P1 --> C5["BondAnalysys / AngleAnalysys / DihedralAnalysys"]
    C1 & C2 & C3 & C4 & C5 --> D["Data singleton<br/>system-name parsing"]
    P2 --> FS["OS info + ls -la report"]
```

The kernel is created once at module import time, both plugins are registered immediately after, and the chat-completion service is retrieved through `kernel.get_service(type=ChatCompletionClientBase)` so the main loop can address it directly without a second lookup.

Sources: [agent.py](pygamd_v_me_50_meal/agent/agent.py#L24-L53), [pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L1-L139), [get_environment.py](pygamd_v_me_50_meal/agent/get_environment.py#L1-L46)

## LLM Runtime: DeepSeek Behind an OpenAI-Compatible Bridge

Although Semantic Kernel ships with an `OpenAIChatCompletion` connector, this deployment points it at **DeepSeek** rather than OpenAI. The trick is constructing an `AsyncOpenAI` client with `base_url="https://api.deepseek.com/v1"` and injecting it as the connector's `async_client`. The API key is read from the `DEEPSEEK_API_KEY` environment variable, falling back to an interactive `getpass` prompt if unset. Network resilience is handled by a shared `httpx.AsyncClient` with a 120-second timeout plus `max_retries=2` on the OpenAI client itself — analysis-grade requests can run long, so the timeout is deliberately generous.

Tool selection is delegated entirely to the model via `execution_settings.function_choice_behavior = FunctionChoiceBehavior.Auto()`. This means the agent does not parse intent itself; the kernel serializes every registered `@kernel_function` (name, description, docstring parameters) into the model's tool schema, the model emits structured calls, and the kernel executes them and returns results into the conversation automatically.

| Configuration aspect | Implementation |
|---|---|
| Provider | DeepSeek, reached through the OpenAI-compatible endpoint |
| Model ID | `deepseek-v4-flash` |
| Auth | `DEEPSEEK_API_KEY` env var → `getpass` fallback |
| HTTP layer | `httpx.AsyncClient`, 120 s timeout, `max_retries=2` |
| Function selection | `FunctionChoiceBehavior.Auto()` (model-driven tool calling) |
| Conversation state | Single persistent `ChatHistory` across the REPL loop |

Sources: [agent.py](pygamd_v_me_50_meal/agent/agent.py#L1-L53), [agent.py](pygamd_v_me_50_meal/agent/agent.py#L84-L104)

## The System Prompt: Encoded Domain Guardrails

The agent's reliability does not come from the model alone — a Chinese-language system prompt bakes the pipeline's operating constraints into the conversation. This is where domain invariants that the code cannot fully enforce up front are declared to the model:

| Rule | Constraint the LLM must honor | Why it exists |
|---|---|---|
| 1. Dependency check | Coordinates must be extracted (`process_coordinates`) before running Contact Map, Rg, RMSD, etc. | Downstream calculators read extracted `chain_xyz*` folders that only the coordinate processor produces |
| 2. PBC handling | Mass-density requests must call coordinate extraction with `remove_condensate_pbc=True` | Condensate density is meaningless under wrapped periodic boundary conditions |
| 3. Directory validation | System names must match the `数字+分子名称-分子长度` pattern (e.g. `40A-256+20B-512`); reject otherwise | `Data` parses molecule counts/lengths directly out of the directory name |
| 4. Uncertainty | Ask the user rather than guessing | Prevents silent wrong-parameter analysis runs |

The prompt also instructs the agent to report results clearly and, on tool failure, to analyze the error log and suggest fixes — the analysis layer never raises into the conversation; it returns error strings the model can reason about.

Sources: [agent.py](pygamd_v_me_50_meal/agent/agent.py#L59-L77), [data.py](pygamd_v_me_50_meal/data.py#L38-L70)

## Plugin Layer: The Exposed Tool Surface

Two plugins are registered on the kernel. `PygamdAnalysis` exposes the five analysis operations; `GetEnvironment` gives the model a filesystem probe so it can verify that trajectory XML files and system directories exist before committing to a long computation.

| Kernel function | Key parameters | Delegates to |
|---|---|---|
| `process_coordinates` | `path`, `remove_ions_zhy`, `remove_condensate_pbc`, `lang` | `CoordinatesProcessorAgent.cal_xyz()` |
| `cal_contact_map` | `path`, `gpu_choice`, `r_cut=4.0`, `cm_class_list`, `balance_cut`, `domain`, `draw_limit` | `ContactMapCalculatorAgent.calculate_contact_map_parallel()` |
| `cal_rg` | `path`, `cal_class_rg="1"`, `balance_cut`, `domain`, `calculate_mass=True` | `RgCalculatorAgent.calculate()` |
| `analysis_molecular_topology` | `path`, `bond`, `angle`, `dihedral` flags | `BondAnalysys` / `AngleAnalysys` / `DihedralAnalysys` |
| `cal_rmsd` | `path`, `ref` (required), `cal_class_rmsd="1"`, `domain`, `balance_cut` | `RMSDCalculator` |
| `check_environment` | `target_dir="."` | Direct `platform` + `subprocess ls -la` |

Every function's docstring doubles as the model-facing parameter documentation — for example, `cal_contact_map` explains that `cm_class_list` uses 1-based molecule indices like `"1-1,1-3,2-2"`, and `cal_rg` notes that only a single domain (`"159-522"`) may be passed. These docstrings are the contract the LLM reads; their precision directly determines call quality.

Sources: [pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L10-L139), [get_environment.py](pygamd_v_me_50_meal/agent/get_environment.py#L11-L46)

## Agent-Adapted Calculator Classes

The interactive CLI calculators documented on the analysis pages prompt the user with `input()` calls, with prompts and status strings loaded from the bilingual [message.json](pygamd_v_me_50_meal/pygamd_analysis/message.json#L1-L89) registry. An LLM cannot answer mid-constructor prompts, so the agent path uses dedicated **agent variants** that accept every parameter programmatically and make no interactive calls. `CoordinatesProcessorAgent`, for instance, resolves all five output directory conventions (`xml/`, `xml_unwrapping/`, `xml_remove_pbc_condensate/`, …) and locates the first start-tag `*0.xml` file automatically in its constructor, raising a localized `ValueError` if nothing valid exists.

| Aspect | Base calculator (CLI pages) | Agent variant |
|---|---|---|
| Parameter entry | Interactive `input()` prompts driven by `message.json` | Constructor / method arguments from the LLM tool call |
| Messages | Bilingual `zh`/`en` loaded per class (`msg = messages['...']`) | Same localization machinery, same keys |
| Typical consumers | `__main__.py` CLI workflows | `PygamdAnalysis` plugin functions |

| Agent variant | Consumed by |
|---|---|
| `CoordinatesProcessorAgent` | `process_coordinates` |
| `ContactMapCalculatorAgent` | `cal_contact_map` |
| `RgCalculatorAgent` | `cal_rg` |
| `RMSDCalculatorAgent` | present, but `cal_rmsd` currently calls the base `RMSDCalculator` with the equivalent positional signature |
| `RMSFCalculatorAgent` | not yet wired into a kernel function |

> [!TIP]
> Kernel functions import their calculator classes **inside** the function body, not at module top. This defers heavy imports (NumPy, PyTorch, matplotlib) until a tool is actually invoked and keeps `multiprocessing` spawn semantics safe — `cal_contact_map` even forces `mp.set_start_method('spawn', force=True)` before launching CUDA-adjacent child processes.

GPU selection inside the contact-map agent is flexible for agent-driven use: `gpu_choice` accepts `"CPU"`, an empty string (default `cuda:0`), or a CUDA index, and falls back to CPU automatically when `torch.cuda.is_available()` is false.

Sources: [coordinates_processor_agent.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor_agent.py#L20-L58), [contact_map_calculator_agent.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator_agent.py#L27-L72), [rmsd_calculator_agent.py](pygamd_v_me_50_meal/pygamd_analysis/rmsd_calculator_agent.py#L13-L50), [pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L10-L30)

## The Data Singleton: Path-as-Contract

Every tool call begins with `Data(path)` — a **singleton** (`__new__` returns the same `_instance` for the process lifetime) that parses the system directory's name itself. The naming grammar is `数字+分子名称-分子长度` joined by `+`, so `40A-256+20B-512` declares 40 chains of type A with length 256 plus 20 chains of type B with length 512. From this string the class builds `mol_class_dict` as `{类型: [数量, 长度, [起始索引, 终止索引]]}` and a 1-based `mol_class_list` used by every calculator to select molecules.

| Data artifact | Producer | Consumers |
|---|---|---|
| `mol_class_dict` / `mol_class_list` | Regex parse of directory name | Contact map pairing, Rg selection, RMSD class choice |
| `length_dict` | Built-in table (`cGAS: 522`, `MED1: 627`, `Ga/Gb: 466`, `fuslcd: 162`, …) + name suffix | Particle-count totals and index ranges |
| `particle_num` | Count × length summation | Sanity reporting |
| `ValueError("Path name is not valid.")` | Regex match failure | Hard enforcement of system-prompt rule 3 |

> [!TIP]
> One edge case matters for agent use: if a molecule type is absent from `length_dict` and has no `-length` suffix, `Data` falls back to an interactive `input()` prompt. In an agent session that would block the kernel, so well-formed system names (matching prompt rule 3) are not merely a convention — they are a runtime requirement.

Sources: [data.py](pygamd_v_me_50_meal/data.py#L1-L70), [agent.py](pygamd_v_me_50_meal/agent/agent.py#L59-L77)

## A Turn in the Conversation Loop

Each REPL iteration appends the user message to the persistent `ChatHistory`, awaits `get_chat_message_content` with the kernel attached, and prints the model's answer. During that await, the kernel may execute zero, one, or many tool calls — e.g. a well-formed request for a contact map triggers `check_environment` (verify files), `process_coordinates` (dependency rule 1), then `cal_contact_map`, all in one conversational turn. Tool results flow back into the history, so the model narrates outcomes and, when a tool returns an error message, diagnoses it per the system prompt. Typing `quit`, `exit`, `q`, or `bye` ends the session.

```mermaid
sequenceDiagram
    participant U as User
    participant A as async main() loop
    participant K as Kernel (SK)
    participant M as DeepSeek model
    participant T as Plugin tool

    U->>A: "对 40A-256+20B-512 算 contact map"
    A->>K: get_chat_message_content(history, settings, kernel)
    K->>M: chat + tool schemas
    M-->>K: tool_call: check_environment
    K->>T: check_environment(path)
    T-->>K: filesystem report
    M-->>K: tool_call: process_coordinates
    K->>T: CoordinatesProcessorAgent.cal_xyz()
    T-->>K: {"messages": ["成功处理坐标数据"]}
    M-->>K: tool_call: cal_contact_map(...)
    K->>T: ContactMapCalculatorAgent.calculate_contact_map_parallel()
    T-->>K: {"messages": [...]} or error message
    K-->>A: final assistant message (analysis narrative)
    A-->>U: printed result
```

Failure handling is two-tiered: exceptions inside a kernel function are caught locally and returned as `{"messages": ["...失败出错: ..."]}` dicts rather than propagating, so a broken tool call degrades into a model-visible error report and the REPL keeps running; only failures at the chat-completion boundary are caught in `main()` and printed directly.

Sources: [agent.py](pygamd_v_me_50_meal/agent/agent.py#L84-L104), [pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L21-L30)

## Running the Agent

The agent is a standalone entry point rather than part of the packaged CLI. Operationally, there are three steps:

| Step | Action | Notes |
|---|---|---|
| 1. Configure credentials | `export DEEPSEEK_API_KEY=sk-...` | Omit to be prompted securely at startup |
| 2. Launch | `python -m pygamd_v_me_50_meal.agent.agent` | Kernel, plugins, and chat service are built at import time |
| 3. Interact | Describe the system directory and desired analysis in natural language | Reference the system by its validated directory name |

| Symptom | Likely cause | Resolution |
|---|---|---|
| `获取环境信息失败` from `check_environment` | Target directory missing, or non-POSIX shell (`ls` unavailable) | Verify path; run on Linux/macOS |
| `Path name is not valid.` | Directory name violates the `数字+分子名称-分子长度` grammar | Rename per system-prompt rule 3, e.g. `40A-256+20B-512` |
| Blocked waiting for input mid-analysis | Unknown molecule type triggered `Data`'s `length_dict` prompt | Include the length suffix in the directory name |
| Contact-map job dies in a child process | Multiprocessing start method not `spawn` | Let the plugin set it — call `cal_contact_map` through the agent rather than reimplementing |

Sources: [agent.py](pygamd_v_me_50_meal/agent/agent.py#L7-L10), [data.py](pygamd_v_me_50_meal/data.py#L47-L51), [contact_map_calculator_agent.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator_agent.py#L53-L62)

## Where This Fits and Where to Go Next

The agent is the orchestration capstone sitting above everything the Deep Dive covers: its tools directly parameterize the workflows described in [Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handling) (`process_coordinates` mirrors the unwrapping and condensate-PBC removal rules documented there), [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics), and [Condensate Analyses: Contact Map, Density, Clustering](13-condensate-analyses-contact-map-density-clustering). The GPU path taken by `cal_contact_map` is the agent-facing surface of [GPU-Accelerated Parallel Computing with PyTorch](15-gpu-accelerated-parallel-computing-with-pytorch), and the molecule-type grammar enforced by `Data` is specified fully in [System Naming and Topology Convention](10-system-naming-and-topology-convention). To understand the simulation stage the agent can eventually drive next — and its all-atom counterpart — continue to [GROMACS All-Atom Simulation Bridge](17-gromacs-all-atom-simulation-bridge).