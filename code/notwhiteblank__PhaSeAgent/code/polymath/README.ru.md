<p align="center">
  <a href="https://opencode.ai">
    <picture>
      <source srcset="packages/console/app/src/asset/logo-ornate-dark.svg" media="(prefers-color-scheme: dark)">
      <source srcset="packages/console/app/src/asset/logo-ornate-light.svg" media="(prefers-color-scheme: light)">
      <img src="https://github.com/notwhiteblank/PhaSeAgent/raw/HEAD/polymath/packages/console/app/src/asset/logo-ornate-light.svg" alt="Polymath logo">
    </picture>
  </a>
</p>
<p align="center">Открытый AI-агент для программирования.</p>
<p align="center">
  <a href="https://opencode.ai/discord"><img alt="Discord" src="https://img.shields.io/discord/1391832426048651334?style=flat-square&label=discord" /></a>
  <a href="https://www.npmjs.com/package/polymath-ai"><img alt="npm" src="https://img.shields.io/npm/v/polymath-ai?style=flat-square" /></a>
  <a href="https://github.com/anomalyco/polymath/actions/workflows/publish.yml"><img alt="Build status" src="https://img.shields.io/github/actions/workflow/status/anomalyco/polymath/publish.yml?style=flat-square&branch=dev" /></a>
</p>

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

### Установка

```bash
# YOLO
curl -fsSL https://opencode.ai/install | bash

# Менеджеры пакетов
npm i -g polymath-ai@latest        # или bun/pnpm/yarn
scoop install polymath             # Windows
choco install polymath             # Windows
brew install anomalyco/tap/polymath # macOS и Linux (рекомендуем, всегда актуально)
brew install polymath              # macOS и Linux (официальная формула brew, обновляется реже)
sudo pacman -S polymath            # Arch Linux (Stable)
paru -S polymath-bin               # Arch Linux (Latest from AUR)
mise use -g polymath               # любая ОС
nix run nixpkgs#polymath           # или github:anomalyco/polymath для самой свежей ветки dev
```

> [!TIP]
> Перед установкой удалите версии старше 0.1.x.

### Десктопное приложение (BETA)

Polymath также доступен как десктопное приложение. Скачайте его со [страницы релизов](https://github.com/anomalyco/polymath/releases) или с [opencode.ai/download](https://opencode.ai/download).

| Платформа             | Загрузка                           |
| --------------------- | ---------------------------------- |
| macOS (Apple Silicon) | `polymath-desktop-mac-arm64.dmg`   |
| macOS (Intel)         | `polymath-desktop-mac-x64.dmg`     |
| Windows               | `polymath-desktop-windows-x64.exe` |
| Linux                 | `.deb`, `.rpm` или AppImage        |

```bash
# macOS (Homebrew)
brew install --cask polymath-desktop
# Windows (Scoop)
scoop bucket add extras; scoop install extras/polymath-desktop
```

#### Каталог установки

Скрипт установки выбирает путь установки в следующем порядке приоритета:

1. `$POLYMATH_INSTALL_DIR` - Пользовательский каталог установки
2. `$XDG_BIN_DIR` - Путь, совместимый со спецификацией XDG Base Directory
3. `$HOME/bin` - Стандартный каталог пользовательских бинарников (если существует или можно создать)
4. `$HOME/.polymath/bin` - Fallback по умолчанию

```bash
# Примеры
POLYMATH_INSTALL_DIR=/usr/local/bin curl -fsSL https://opencode.ai/install | bash
XDG_BIN_DIR=$HOME/.local/bin curl -fsSL https://opencode.ai/install | bash
```

### Agents

В Polymath есть два встроенных агента, между которыми можно переключаться клавишей `Tab`.

- **build** - По умолчанию, агент с полным доступом для разработки
- **plan** - Агент только для чтения для анализа и изучения кода
  - По умолчанию запрещает редактирование файлов
  - Запрашивает разрешение перед выполнением bash-команд
  - Идеален для изучения незнакомых кодовых баз или планирования изменений

Также включен сабагент **general** для сложных поисков и многошаговых задач.
Он используется внутренне и может быть вызван в сообщениях через `@general`.

Подробнее об [agents](https://opencode.ai/docs/agents).

### Документация

Больше информации о том, как настроить Polymath: [**наши docs**](https://opencode.ai/docs).

### Вклад

Если вы хотите внести вклад в Polymath, прочитайте [contributing docs](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/CONTRIBUTING.md) перед тем, как отправлять pull request.

### Разработка на базе Polymath

Если вы делаете проект, связанный с Polymath, и используете "polymath" как часть имени (например, "polymath-dashboard" или "polymath-mobile"), добавьте примечание в README, чтобы уточнить, что проект не создан командой Polymath и не аффилирован с нами.

---

**Присоединяйтесь к нашему сообществу** [Discord](https://discord.gg/polymath) | [X.com](https://x.com/polymath)
