<p align="center">
  <a href="https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/releases/0.1.0.md">
    <picture>
      <source srcset="packages/console/app/src/asset/brand/polymath-logo-dark.svg" media="(prefers-color-scheme: dark)">
      <source srcset="packages/console/app/src/asset/brand/polymath-logo-light.svg" media="(prefers-color-scheme: light)">
      <img src="https://github.com/notwhiteblank/PhaSeAgent/raw/HEAD/polymath/packages/console/app/src/asset/brand/polymath-logo-light.svg" alt="PolyMath logo">
    </picture>
  </a>
</p>
<p align="center">The open source AI coding agent.</p>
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

The current local release is **0.1.0**, built for Linux x64 with glibc and AVX2 support. It includes the terminal interface and Web UI.

From the repository root:

```sh
./packages/polymath/dist/polymath-linux-x64/bin/polymath --version
./packages/polymath/dist/polymath-linux-x64/bin/polymath /path/to/project
./packages/polymath/dist/polymath-linux-x64/bin/polymath web
```

The archive and SHA-256 checksum are in `dist/releases/0.1.0/`. Build artifacts are local and ignored by Git.

For installation, rebuilding, validation results, and known issues, see the [0.1.0 release notes](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/releases/0.1.0.md). The executable uses your local PolyMath configuration; configure your model endpoint and credentials before running tasks.

### Agents

Polymath includes two built-in agents you can switch between with the `Tab` key.

- **build** - Default, full-access agent for development work
- **plan** - Read-only agent for analysis and code exploration
  - Denies file edits by default
  - Asks permission before running bash commands
  - Ideal for exploring unfamiliar codebases or planning changes

Also included is a **general** subagent for complex searches and multistep tasks.
This is used internally and can be invoked using `@general` in messages.

Learn more about [agents](https://opencode.ai/docs/agents).

### Documentation

For Faculty configuration, see the [reference manual](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/faculty-reference.md). General configuration is also covered in the [upstream documentation](https://opencode.ai/docs).

To build a Faculty in a separate project, follow the [Faculty developer guide](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/faculty-developer-guide.md).

### Contributing

If you're interested in contributing to Polymath, please read our [contributing docs](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/CONTRIBUTING.md) before submitting a pull request.

### Building on Polymath

If you are working on a project that's related to Polymath and is using "polymath" as part of its name, for example "polymath-dashboard" or "polymath-mobile", please add a note to your README to clarify that it is not built by the Polymath team and is not affiliated with us in any way.

---

**Join our community** [Discord](https://discord.gg/polymath) | [X.com](https://x.com/polymath)
