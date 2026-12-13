# CD-CODE 查询与下载

## 入口与准备

使用 [CD-CODE 首页](https://cd-code.org/) 的搜索框，支持 UniProt ID、凝聚体名、基因名和蛋白名。以 accession 和物种核对同名结果，再打开相应蛋白或凝聚体记录。页面需要 JavaScript；只有静态 HTML 时，空的动态列表不能当作完整空结果。

批量查询使用首页的 **Download**：当前入口是 [官方共享下载目录](https://owncloud.mpi-cbg.de/index.php/s/OuBpmU7S8cbXuNb)。进入后选择真实可见的发布文件，保存文件名、版本/日期、链接和本地原文件；不根据目录名称拼造 CSV 文件名。

自动 API 接入可从 [API & Docs](https://cd-code.org/api-docs) 查看当前服务。未能读取实际接口定义时改走页面或下载路线，不猜 `/api/proteins` 等端点，也不把猜测请求的 404 当作无记录。本 Skill 不提供需授权的 CD-CODE REST 客户端；下述脚本只访问官方公开发布文件。

## 无浏览器时的公开下载

本 Skill 随附标准库脚本 `scripts/cd_code_download.py`。在实际 Skill 目录运行，或使用其解析后的绝对路径；输出目录选本次任务的独占目录。

```bash
python3 scripts/cd_code_download.py list
python3 scripts/cd_code_download.py download '<list 返回的真实文件名>' --output-dir /本次任务/raw/cd-code
```

`list` 通过 ownCloud 官方 public-files WebDAV API 的只读 `PROPFIND` 列出当前根目录文件，返回文件名、字节数、类型、修改时间和来源 URL，无需 CD-CODE REST token。`download` 只接受清单中真实存在的文件名，采用只读 GET，默认每文件最多 20 MiB，可用 `--max-bytes` 在 1 字节至 100 MiB 内调整；按本次研究预算选择文件，不自动下载全目录。脚本限制元数据大小、不跟随重定向、不覆盖已有文件，并检查实际字节数、HTML 错误页及 JSON 语法。官方部分 `.json` 文件采用逐行 JSON，脚本同时校验单个 JSON 文档与逐行 JSON，在来源侧车中记录 `serialization`；解析时按实际格式读取，不能仅凭扩展名调用一次 `json.load`。

每个下载文件附 `.source.json`，记录来源、访问时间、声明/实际大小和 SHA-256。已存在文件先核对来源与校验值，再复用；不要靠换文件名重复下载。文件名和发布内容可能变化，先列举，再按实际格式和字段选蛋白、凝聚体、关系映射及实验依据文件。下载成功不等于这些表已经正确关联，也不证明候选关系。

脚本只支持该官方公开共享目录的根层文件。目录迁移、登录页、权限限制、未支持的子目录、发布大小超过预算或下载期间更新时，保留具体错误并重新核对来源；不要反复调整前端脚本或猜文件名。页面路线仍可用于逐条核查。

协议依据：[ownCloud Public Files API](https://doc.owncloud.com/server/11.0/developer_manual/webdav_api/public_files.html)。公开下载链接和 CD-CODE 的需授权 REST API 是不同访问方式，不能将公开目录可用解释成已取得 REST 认证。

## 页面路线

1. 搜索蛋白或凝聚体，核对物种与规范身份，保存命中条目链接。
2. 从条目中读取关联成员、原生证据及引用。界面展示不足时保留可见信息，不补造证据等级。
3. 需要提名 A 的候选时，沿 A 的相关凝聚体记录取成员，保留每条候选经哪个凝聚体提名。
4. 按论文或实验核对原始观察。需要具体构建体/条件而原文不可读时将这些字段标为未知，不从相邻记录继承。

## 下载路线

先查看实际文件格式、表头和实体结构，识别蛋白、凝聚体及关系记录；JSON 还需识别嵌套引用。建立原字段到本次成员表的映射后再筛选。没有全量下载或关系表时，不能承诺完整成员覆盖。

按蛋白 accession/物种匹配目标，用实际关系键关联凝聚体，再取得同凝聚体成员。不同物种、条件或同名凝聚体不直接合并。保留一对多关系与原始行标识；不要把多个成员列表展开成所有蛋白对的已验证互作。

## 解释

CD-CODE 收录的是凝聚体及相关组分知识。成员观察的具体含义由原条目与实验决定；共同成员关系是候选提名线索，不自动支持直接结合或 A 对 B 的招募方向。原记录使用的证据等级原样保存，跨来源比较另写依据。

来源：CD-CODE 官方页面和下载入口；Kuznetsova et al., *CD-CODE 2.0*, DOI [10.1093/nar/gkaf1104](https://doi.org/10.1093/nar/gkaf1104)。数据库规模与发布版本会变化，本 Skill 不固定条目数量。

CD-CODE 2.0 论文 Methods“Upgraded REST Application Programming Interface accessibility and documentation”说明 REST API v2 的可用端点需要 bearer token，由团队授权提供。运行前核对当前官方要求与用户已有访问条件；没有 token 时使用可访问页面/官方发布下载，或报告访问缺口，不假设匿名 API 可用。token 不写入日志、提示词或发布包，也不自动代用户联系团队。
