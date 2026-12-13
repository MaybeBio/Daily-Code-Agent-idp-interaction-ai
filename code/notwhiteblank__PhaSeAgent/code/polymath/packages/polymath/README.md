# PolyMath CLI

当前本地版本：**0.1.0**。运行与构建记录见 [版本说明](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/releases/0.1.0.md)。

## 运行编译产物

在本包目录执行：

```sh
./dist/polymath-linux-x64/bin/polymath --version
./dist/polymath-linux-x64/bin/polymath /path/to/project
./dist/polymath-linux-x64/bin/polymath web
```

当前产物适用于 Linux x64（glibc，CPU 支持 AVX2），包含终端界面与 Web UI。模型接口和凭据沿用本机 PolyMath 配置。

压缩包位于仓库根目录的 `dist/releases/0.1.0/`，不纳入 Git。

## 从源码构建

使用 Bun 1.3.14，先在仓库根目录安装依赖：

```sh
bun install
cd packages/polymath
POLYMATH_VERSION=0.1.0 POLYMATH_CHANNEL=latest bun run build --single --skip-install
```

构建时需要模型目录快照；网络不可用时可指定本地文件：

```sh
MODELS_DEV_API_JSON=/path/to/models.json POLYMATH_VERSION=0.1.0 POLYMATH_CHANNEL=latest bun run build --single --skip-install
```

## 开发与检查

在本包目录执行：

```sh
bun dev
bun typecheck
bun test test/tool/peer.test.ts
bun test test/faculty/handoff-integration.test.ts
```

`bun dev` 会启动交互式 TUI。自动化检查时按 [AGENTS.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/packages/polymath/AGENTS.md) 使用 tmux 管理交互会话。

Faculty 使用与开发见 [参考手册](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/faculty-reference.md) 和 [开发指南](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/docs/polymath/faculty-developer-guide.md)。
