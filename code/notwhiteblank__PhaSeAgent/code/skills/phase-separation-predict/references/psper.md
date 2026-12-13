# PSPer

## 依据与倾向

Orlando et al. (2019)，Bioinformatics 35:4617–4623，[官方服务](https://bio2byte.be/b2btools/psp/)。

PSPer 是针对类朊病毒 RNA 结合、FUS-like 蛋白的概率模型，按 RRM、类朊病毒区段、spacer 等结构域组织规则建模，属于 HMM-like 方法。这个适用侧重有作者论文和官网支持；它不是通用所有机制的 LLPS 分类器。

## 安装与调用

官网支持输入／上传 FASTA，当前旧页面说明最多 20 条，每条 20–3000 aa，并链接新版服务。先以实际选用页面的限制为准，保存版本与任务记录。返回 PSPer、Complexity、Tyr、Arg、RRM、Disorder 等结果。[输入及输出说明](https://bio2byte.be/b2btools/psp/)

尚未确认作者独立本地发行包或 CLI；可用官网或下述已公开 HTTP 接口。不因为其他 bio2byte 工具可以 pip 安装，就假设其中包含相同 PSPer 模型。

旧页面提示迁移到新平台；最多 20 条和 20–3000 aa 是旧界面限制，不能自动套给下述新版 API。

### 新平台 HTTP 调用

[API 文档](https://bio2byte.be/online_predictors/api-docs/)页脚版本为 `v20260817.1`；单序列任务使用 `/online_predictors/api/submit/single-sequence/`，`predictor_type` 必须写 **`psper`**。旧文档混用了 `psp/api` 和 `msatools/api` 示例，不拼接两代接口。

下面的调用需要 requests。将自选 token 放入 `BIO2BYTE_TOKEN` 环境变量；提交数据与原始响应分别保存，响应中的 request ID 用于取结果：

```python
import json
import os
from pathlib import Path
import requests

base = "https://bio2byte.be/online_predictors/api"
response = requests.post(
    base + "/submit/single-sequence/",
    json={"token": os.environ["BIO2BYTE_TOKEN"], "predictor_type": "psper",
          "sequence": Path("/absolute/path/proteins.fasta").read_text()},
    timeout=60,
)
response.raise_for_status()
submitted = response.json()
Path("psper_submission.json").write_text(json.dumps(submitted, indent=2))
request_id = submitted["request_id"]
result = requests.get(base + "/results/" + request_id + "/", timeout=60)
if result.status_code == 200:
    Path("psper_result.json").write_text(json.dumps(result.json(), indent=2))
elif result.status_code == 202:
    print("Still running; retry after", result.headers.get("Retry-After", "5"), "seconds")
else:
    result.raise_for_status()
```

只提交一次；202 表示等待后查询同一个 request ID，不重新提交。422 表示任务失败，404 表示 ID 不存在；429 按 `Retry-After` 等待。文档规定每 token 每小时最多排队 100 个任务，token 是自选的不超过 100 字符的标识，不沿用旧版“固定 10 字符”要求。结果 JSON 的实际层级与分数字段在收到响应后核对，不假定仍与旧版相同。

需要 CSV 时，文档给出的下载入口为 `https://bio2byte.be/online_predictors/results/{request_id}/download/?format=csv`，将 token 放在 `X-Bio2Byte-Token` 请求头。不要将 token 写进保存的调用日志或仓库文件。

## 结果与阈值

用 PSPer 总分结合结构域标签解释“与 FUS-like 相分离蛋白相似的程度”，不把 Tyr、Arg 或 disorder 分数直接当 LLPS 分类。论文中的特定突变实验与饱和浓度相关性，不足以支持通用序列浓度换算。

发表版补充方法列出分数 **>0.5** 的候选；正文将 **0.56** 用作 22 个 FUS-like PSP 的分数中位数参考。0.56 不是适用于所有机制的最佳分类阈值；需要复现候选筛选时，说明使用 >0.5 的原文场景。

SI p.8 还将原始输出结合背景和先验换成后验概率，采用 `P(FUS)=0.01` 后讨论后验 ≥0.5。这个后验与网页／原始 PSPer 分数不是同一字段，不能把两套 0.5 混用。没有取得可直接统计的完整原始蛋白组分数表时，保留相对排序与 FUS-like 适用范围。
