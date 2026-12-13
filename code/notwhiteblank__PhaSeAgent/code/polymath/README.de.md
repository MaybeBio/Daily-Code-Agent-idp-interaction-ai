<p align="center">
  <a href="https://opencode.ai">
    <picture>
      <source srcset="packages/console/app/src/asset/logo-ornate-dark.svg" media="(prefers-color-scheme: dark)">
      <source srcset="packages/console/app/src/asset/logo-ornate-light.svg" media="(prefers-color-scheme: light)">
      <img src="https://github.com/notwhiteblank/PhaSeAgent/raw/HEAD/polymath/packages/console/app/src/asset/logo-ornate-light.svg" alt="Polymath logo">
    </picture>
  </a>
</p>
<p align="center">Der Open-Source KI-Coding-Agent.</p>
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

### Installation

```bash
# YOLO
curl -fsSL https://opencode.ai/install | bash

# Paketmanager
npm i -g polymath-ai@latest        # oder bun/pnpm/yarn
scoop install polymath             # Windows
choco install polymath             # Windows
brew install anomalyco/tap/polymath # macOS und Linux (empfohlen, immer aktuell)
brew install polymath              # macOS und Linux (offizielle Brew-Formula, seltener aktualisiert)
sudo pacman -S polymath            # Arch Linux (Stable)
paru -S polymath-bin               # Arch Linux (Latest from AUR)
mise use -g polymath               # jedes Betriebssystem
nix run nixpkgs#polymath           # oder github:anomalyco/polymath für den neuesten dev-Branch
```

> [!TIP]
> Entferne Versionen älter als 0.1.x vor der Installation.

### Desktop-App (BETA)

Polymath ist auch als Desktop-Anwendung verfügbar. Lade sie direkt von der [Releases-Seite](https://github.com/anomalyco/polymath/releases) oder [opencode.ai/download](https://opencode.ai/download) herunter.

| Plattform             | Download                           |
| --------------------- | ---------------------------------- |
| macOS (Apple Silicon) | `polymath-desktop-mac-arm64.dmg`   |
| macOS (Intel)         | `polymath-desktop-mac-x64.dmg`     |
| Windows               | `polymath-desktop-windows-x64.exe` |
| Linux                 | `.deb`, `.rpm` oder AppImage       |

```bash
# macOS (Homebrew)
brew install --cask polymath-desktop
# Windows (Scoop)
scoop bucket add extras; scoop install extras/polymath-desktop
```

#### Installationsverzeichnis

Das Installationsskript beachtet die folgende Prioritätsreihenfolge für den Installationspfad:

1. `$POLYMATH_INSTALL_DIR` - Benutzerdefiniertes Installationsverzeichnis
2. `$XDG_BIN_DIR` - XDG Base Directory Specification-konformer Pfad
3. `$HOME/bin` - Standard-Binärverzeichnis des Users (falls vorhanden oder erstellbar)
4. `$HOME/.polymath/bin` - Standard-Fallback

```bash
# Beispiele
POLYMATH_INSTALL_DIR=/usr/local/bin curl -fsSL https://opencode.ai/install | bash
XDG_BIN_DIR=$HOME/.local/bin curl -fsSL https://opencode.ai/install | bash
```

### Agents

Polymath enthält zwei eingebaute Agents, zwischen denen du mit der `Tab`-Taste wechseln kannst.

- **build** - Standard-Agent mit vollem Zugriff für Entwicklungsarbeit
- **plan** - Nur-Lese-Agent für Analyse und Code-Exploration
  - Verweigert Datei-Edits standardmäßig
  - Fragt vor dem Ausführen von bash-Befehlen nach
  - Ideal zum Erkunden unbekannter Codebases oder zum Planen von Änderungen

Außerdem ist ein **general**-Subagent für komplexe Suchen und mehrstufige Aufgaben enthalten.
Dieser wird intern genutzt und kann in Nachrichten mit `@general` aufgerufen werden.

Mehr dazu unter [Agents](https://opencode.ai/docs/agents).

### Dokumentation

Mehr Infos zur Konfiguration von Polymath findest du in unseren [**Docs**](https://opencode.ai/docs).

### Beitragen

Wenn du zu Polymath beitragen möchtest, lies bitte unsere [Contributing Docs](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/CONTRIBUTING.md), bevor du einen Pull Request einreichst.

### Auf Polymath aufbauen

Wenn du an einem Projekt arbeitest, das mit Polymath zusammenhängt und "polymath" als Teil seines Namens verwendet (z.B. "polymath-dashboard" oder "polymath-mobile"), füge bitte einen Hinweis in deine README ein, dass es nicht vom Polymath-Team gebaut wird und nicht in irgendeiner Weise mit uns verbunden ist.

---

**Tritt unserer Community bei** [Discord](https://discord.gg/polymath) | [X.com](https://x.com/polymath)
