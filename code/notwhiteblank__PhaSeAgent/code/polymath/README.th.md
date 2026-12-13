<p align="center">
  <a href="https://opencode.ai">
    <picture>
      <source srcset="packages/console/app/src/asset/logo-ornate-dark.svg" media="(prefers-color-scheme: dark)">
      <source srcset="packages/console/app/src/asset/logo-ornate-light.svg" media="(prefers-color-scheme: light)">
      <img src="https://github.com/notwhiteblank/PhaSeAgent/raw/HEAD/polymath/packages/console/app/src/asset/logo-ornate-light.svg" alt="Polymath logo">
    </picture>
  </a>
</p>
<p align="center">เอเจนต์การเขียนโค้ดด้วย AI แบบโอเพนซอร์ส</p>
<p align="center">
  <a href="https://opencode.ai/discord"><img alt="Discord" src="https://img.shields.io/discord/1391832426048651334?style=flat-square&label=discord" /></a>
  <a href="https://www.npmjs.com/package/polymath-ai"><img alt="npm" src="https://img.shields.io/npm/v/polymath-ai?style=flat-square" /></a>
  <a href="https://github.com/anomalyco/polymath/actions/workflows/publish.yml"><img alt="สถานะการสร้าง" src="https://img.shields.io/github/actions/workflow/status/anomalyco/polymath/publish.yml?style=flat-square&branch=dev" /></a>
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

### การติดตั้ง

```bash
# YOLO
curl -fsSL https://opencode.ai/install | bash

# ตัวจัดการแพ็กเกจ
npm i -g polymath-ai@latest        # หรือ bun/pnpm/yarn
scoop install polymath             # Windows
choco install polymath             # Windows
brew install anomalyco/tap/polymath # macOS และ Linux (แนะนำ อัปเดตเสมอ)
brew install polymath              # macOS และ Linux (brew formula อย่างเป็นทางการ อัปเดตน้อยกว่า)
sudo pacman -S polymath            # Arch Linux (Stable)
paru -S polymath-bin               # Arch Linux (Latest from AUR)
mise use -g polymath               # ระบบปฏิบัติการใดก็ได้
nix run nixpkgs#polymath           # หรือ github:anomalyco/polymath สำหรับสาขาพัฒนาล่าสุด
```

> [!TIP]
> ลบเวอร์ชันที่เก่ากว่า 0.1.x ก่อนติดตั้ง

### แอปพลิเคชันเดสก์ท็อป (เบต้า)

Polymath มีให้ใช้งานเป็นแอปพลิเคชันเดสก์ท็อป ดาวน์โหลดโดยตรงจาก [หน้ารุ่น](https://github.com/anomalyco/polymath/releases) หรือ [opencode.ai/download](https://opencode.ai/download)

| แพลตฟอร์ม             | ดาวน์โหลด                          |
| --------------------- | ---------------------------------- |
| macOS (Apple Silicon) | `polymath-desktop-mac-arm64.dmg`   |
| macOS (Intel)         | `polymath-desktop-mac-x64.dmg`     |
| Windows               | `polymath-desktop-windows-x64.exe` |
| Linux                 | `.deb`, `.rpm`, หรือ AppImage      |

```bash
# macOS (Homebrew)
brew install --cask polymath-desktop
# Windows (Scoop)
scoop bucket add extras; scoop install extras/polymath-desktop
```

#### ไดเรกทอรีการติดตั้ง

สคริปต์การติดตั้งจะใช้ลำดับความสำคัญตามเส้นทางการติดตั้ง:

1. `$POLYMATH_INSTALL_DIR` - ไดเรกทอรีการติดตั้งที่กำหนดเอง
2. `$XDG_BIN_DIR` - เส้นทางที่สอดคล้องกับ XDG Base Directory Specification
3. `$HOME/bin` - ไดเรกทอรีไบนารีผู้ใช้มาตรฐาน (หากมีอยู่หรือสามารถสร้างได้)
4. `$HOME/.polymath/bin` - ค่าสำรองเริ่มต้น

```bash
# ตัวอย่าง
POLYMATH_INSTALL_DIR=/usr/local/bin curl -fsSL https://opencode.ai/install | bash
XDG_BIN_DIR=$HOME/.local/bin curl -fsSL https://opencode.ai/install | bash
```

### เอเจนต์

Polymath รวมเอเจนต์ในตัวสองตัวที่คุณสามารถสลับได้ด้วยปุ่ม `Tab`

- **build** - เอเจนต์เริ่มต้น มีสิทธิ์เข้าถึงแบบเต็มสำหรับงานพัฒนา
- **plan** - เอเจนต์อ่านอย่างเดียวสำหรับการวิเคราะห์และการสำรวจโค้ด
  - ปฏิเสธการแก้ไขไฟล์โดยค่าเริ่มต้น
  - ขอสิทธิ์ก่อนเรียกใช้คำสั่ง bash
  - เหมาะสำหรับสำรวจโค้ดเบสที่ไม่คุ้นเคยหรือวางแผนการเปลี่ยนแปลง

นอกจากนี้ยังมีเอเจนต์ย่อย **general** สำหรับการค้นหาที่ซับซ้อนและงานหลายขั้นตอน
ใช้ภายในและสามารถเรียกใช้ได้โดยใช้ `@general` ในข้อความ

เรียนรู้เพิ่มเติมเกี่ยวกับ [เอเจนต์](https://opencode.ai/docs/agents)

### เอกสารประกอบ

สำหรับข้อมูลเพิ่มเติมเกี่ยวกับวิธีกำหนดค่า Polymath [**ไปที่เอกสารของเรา**](https://opencode.ai/docs)

### การมีส่วนร่วม

หากคุณสนใจที่จะมีส่วนร่วมใน Polymath โปรดอ่าน [เอกสารการมีส่วนร่วม](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/polymath/CONTRIBUTING.md) ก่อนส่ง Pull Request

### การสร้างบน Polymath

หากคุณทำงานในโปรเจกต์ที่เกี่ยวข้องกับ Polymath และใช้ "polymath" เป็นส่วนหนึ่งของชื่อ เช่น "polymath-dashboard" หรือ "polymath-mobile" โปรดเพิ่มหมายเหตุใน README ของคุณเพื่อชี้แจงว่าไม่ได้สร้างโดยทีม Polymath และไม่ได้เกี่ยวข้องกับเราในทางใด

---

**ร่วมชุมชนของเรา** [Discord](https://discord.gg/polymath) | [X.com](https://x.com/polymath)
