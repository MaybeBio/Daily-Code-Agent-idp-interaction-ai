<p align="center">
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/releases/0.1.0.md">
    <picture>
      <source srcset="packages/console/app/src/asset/brand/polymath-logo-dark.svg" media="(prefers-color-scheme: dark)">
      <source srcset="packages/console/app/src/asset/brand/polymath-logo-light.svg" media="(prefers-color-scheme: light)">
      <img src="https://github.com/notwhiteblank/PhaSeAgent/raw/HEAD/polymath/packages/console/app/src/asset/brand/polymath-logo-light.svg" alt="PolyMath logo">
    </picture>
  </a>
</p>
<p align="center">开源的 AI Coding Agent。</p>
<p align="center"><a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/releases/0.1.0.md">PolyMath 0.1.0</a></p>

<p align="center">
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.md">English</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.zh.md">简体中文</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.zht.md">繁體中文</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.ko.md">한국어</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.de.md">Deutsch</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.es.md">Español</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.fr.md">Français</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.it.md">Italiano</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.da.md">Dansk</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.ja.md">日本語</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.pl.md">Polski</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.ru.md">Русский</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.bs.md">Bosanski</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.ar.md">العربية</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.no.md">Norsk</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.br.md">Português (Brasil)</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.th.md">ไทย</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.tr.md">Türkçe</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.uk.md">Українська</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.bn.md">বাংলা</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.gr.md">Ελληνικά</a> |
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/README.vi.md">Tiếng Việt</a>
</p>

[![Polymath Terminal UI](https://github.com/notwhiteblank/PhaSeAgent/raw/HEAD/polymath/packages/web/src/assets/lander/screenshot.png)](https://opencode.ai)

---

### PolyMath 0.1.0

当前本地版本为 **0.1.0**，适用于 Linux x64（glibc，CPU 支持 AVX2），包含终端界面与 Web UI。

在仓库根目录执行：

```sh
./packages/polymath/dist/polymath-linux-x64/bin/polymath --version
./packages/polymath/dist/polymath-linux-x64/bin/polymath /path/to/project
./packages/polymath/dist/polymath-linux-x64/bin/polymath web
```

压缩包与 SHA-256 校验文件位于 `dist/releases/0.1.0/`。构建产物保存在本机，不纳入 Git。

安装到用户目录、重新构建、验证结果和已知问题见 [0.1.0 版本说明](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/releases/0.1.0.md)。程序沿用本机 PolyMath 配置，执行任务前需配置模型接口与凭据。

### Agents

Polymath 内置两种 Agent，可用 `Tab` 键快速切换：

- **build** - 默认模式，具备完整权限，适合开发工作
- **plan** - 只读模式，适合代码分析与探索
  - 默认拒绝修改文件
  - 运行 bash 命令前会询问
  - 便于探索未知代码库或规划改动

另外还包含一个 **general** 子 Agent，用于复杂搜索和多步任务，内部使用，也可在消息中输入 `@general` 调用。

了解更多 [Agents](https://opencode.ai/docs/agents) 相关信息。

### 文档

Faculty 使用与开发见 [参考手册](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/faculty-reference.md) 和 [开发指南](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/faculty-developer-guide.md)。通用配置也可参考 [上游文档](https://opencode.ai/docs)。

### 参与贡献

如有兴趣贡献代码，请在提交 PR 前阅读 [贡献指南 (Contributing Docs)](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/CONTRIBUTING.md)。

### 基于 Polymath 进行开发

如果你在项目名中使用了 “polymath”（如 “polymath-dashboard” 或 “polymath-mobile”），请在 README 里注明该项目不是 Polymath 团队官方开发，且不存在隶属关系。

---

**加入我们的社区** [飞书](https://applink.feishu.cn/client/chat/chatter/add_by_link?link_token=52ao9352-5623-4fa0-b7dd-3407c392c1af&qr_code=true) | [X.com](https://x.com/polymath)
