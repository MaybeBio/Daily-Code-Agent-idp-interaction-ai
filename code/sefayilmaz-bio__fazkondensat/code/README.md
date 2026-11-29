# FazKondensat

**IDP Sıvı–Sıvı Faz Ayrımı (LLPS) & Sticker–Spacer Kondensat Stüdyosu**  
*Interactive Bioinformatics & Polymer Biophysics Studio for Intrinsically Disordered Protein (IDP) Liquid–Liquid Phase Separation & Sticker-and-Spacer Condensates*

- **Canlı Uygulama / Live App:** [https://sefayilmaz-bio.github.io/fazkondensat/](https://sefayilmaz-bio.github.io/fazkondensat/)
- **GitHub Deposu / Repository:** [https://github.com/sefayilmaz-bio/fazkondensat](https://github.com/sefayilmaz-bio/fazkondensat)

---

## Türkçe Özet

**FazKondensat**, yapısal olarak düzensiz proteinlerin (IDP) ve düşük karmaşıklıklı domainlerin (LCD) **sıvı–sıvı faz ayrımı (LLPS)**, **Das–Pappu yük dağılımı ($\kappa$)**, **Sawle–Ghosh Dizi Yük Dekorasyonu (SCD)** ve **sticker–spacer moleküler gramerini** doğrudan tarayıcıda gerçek zamanlı hesaplayan ve görselleştiren sıfır bağımlılıklı bir hesaplamalı biyofizik aracıdır.

### Temel Bilimsel Özellikler
- **Kesin Poliamfolit & Yük Deseni Metrikleri (`js/biophysics.js`)**:
  - `f+` (`K, R`), `f-` (`D, E`), `FCR = f+ + f-`, `NCPR = f+ - f-`
  - **Das–Pappu $\kappa \in [0, 1]$** (*PNAS* 2013): `g = 5` ve `g = 6` kayan bloklar üzerinde yerel yük asimetrisi ($\sigma_i$) varyansı ve aynı bileşimdeki maksimum ayrışmış referansa normalizasyon.
  - **Sawle–Ghosh SCD** (*J. Chem. Phys.* 2015): $\text{SCD} = \frac{1}{N}\sum_{m=2}^{N}\sum_{n=1}^{m-1} q_m q_n \sqrt{m - n}$.
  - **Aromatik & Katyon–$\pi$ Sticker Analizi**: `Y/F/W` ve `R` valansı, ortalama sticker aralığı ve $\Omega_{\text{aro}}$ kümelenme indeksi (Wang et al. *Cell* 2018; Martin et al. *Science* 2020).
  - **Termodinamik $c_{\text{sat}}$ (µM) & Malzeme Durumu Tahmini**: Protein derişimi (`1–100 µM`), Debye–Hückel tuz taraması (`[NaCl] 25–500 mM`) ve sıcaklık (`10–55 °C`) fonksiyonu olarak `Tek Faz / Çözünür`, `Sıvı Kondensat / LLPS` ve `Jel / Amiloid Riski` rejim tahmini.
- **5 Biyolojik Olarak Doğrulanmış IDP Ön Ayarı (`js/presets.js`)**:
  1. **İnsan FUS LCD (1–120)** — Klasik `SYGQ` aromatik sticker sürücüsü (fosfomimetik `S/T → E` ile çözünür)
  2. **İnsan DDX4 N-IDR (61–180)** — Nuage yük bloğu & `R–F` katyon–$\pi$ kondensatı (`[NaCl]` ve `R → K` duyarlı)
  3. **İnsan hnRNPA1 LCD (195–314)** — ALS sterik fermuar & jel/amiloid olgunlaşma modeli
  4. **İnsan Tau K18 (244–363)** — Net pozitif mikrotübül bağlanma tekrarları (`S/T → E` yük nötralizasyonu ile LLPS tetiklenir!)
  5. **Sentetik Yük Bloğu ($\kappa \approx 0.92$)** — Saf elektrostatik koaservasyon gösteren R3 güçlü poliamfolit
- **Canlı Floresans Mikroskopi Simülasyonu (`js/canvas_droplets.js`)**: ~144 Brownian IDP zinciri, sticker çekimi, yüzey gerilimi ile damlacık birleşmesi (Ostwald olgunlaşması), mikro-pipet etkileşimi ve jel/amiloid fazında sert fibriler ağ oluşumu.
- **Senkronize 2 Panelli Analitik Tuval (`js/canvas_diagram.js`)**: Kesin `R1–R5` sınırları ve mutasyon yörüngeli **Das–Pappu Faz Diyagramı** + tıklanabilir kayan pencere (`w=9`) **NCPR & Aromatik Sticker Profili**.
- **Tek Tıkla Biyokimyasal Mühendislik & Nokta Mutatör**: `Fosfomimetik (S/T → E)`, `R → K Değişimi`, `Sticker Azalt (Y/F → S)`, tekil kalıntı mutasyonları, özel FASTA girişi ve `.fasta` / `.csv` / `.json` dışa aktarımı.
- **Tam İki Dilli Arayüz (`TR / EN`)**: Tek tıkla tüm başlık, KPI, grafik, ipucu ve metodoloji metinleri çevrilir.

---

## English Overview

**FazKondensat** is a zero-dependency, client-side computational biophysics web studio for analyzing and simulating **Intrinsically Disordered Protein (IDP) Liquid–Liquid Phase Separation (LLPS)**, **Das–Pappu charge patterning ($\kappa$)**, **Sawle–Ghosh Sequence Charge Decoration (SCD)**, and **sticker-and-spacer condensate grammar**.

### Key Features
- **Exact Polymer Biophysics Engine (`js/biophysics.js`)**: Computes `f+`, `f-`, `FCR`, `NCPR`, exact Das–Pappu $\kappa \in [0, 1]$ (`g = 5, 6`), exact Sawle–Ghosh `SCD`, aromatic (`Y/F/W`) and cation–$\pi$ (`R` vs `K`) sticker valency, spacing, and clustering ($\Omega_{\text{aro}}$), Das–Pappu region (`R1`–`R5`), Debye–Hückel salt screening ($\lambda_D$), saturation concentration ($c_{\text{sat}}$, µM), and material state (`Soluble`, `Liquid Condensate / LLPS`, `Gel / Amyloid Arrest Risk`).
- **Live 60 FPS Microscopy Chamber (`js/canvas_droplets.js`)**: Interactive Brownian multi-particle condensate simulation with spontaneous nucleation, droplet coalescence, micro-pipette shear testing, live droplet/enrichment/FRAP telemetry, and viscoelastic fibrous gelation in high-risk regimes.
- **Synchronized 2-Panel Analytical Canvas (`js/canvas_diagram.js`)**: Exact **Das–Pappu Phase Diagram** (`f-` vs `f+` with `R1`–`R5` boundaries and WT→mutant trajectory) paired with a clickable sliding-window (`w=9`) **NCPR & Aromatic Density Profile**.
- **Interactive Sequence Engineering**: Click-to-mutate residue strip, one-click **Phosphomimetic (`S/T → E`)**, **Arg → Lys (`R → K`)**, and **Sticker Ablation (`Y/F → S`)** buttons, custom FASTA modal, and `.fasta`/`.csv`/`.json` export.

---

## Architecture & Local Usage

Pure static HTML5, CSS3, and ES6 Modules — zero npm packages, zero build step:

```text
fazkondensat/
├── index.html             # Instrument UI layout & semantic structure
├── styles.css             # Violet-indigo scientific instrument design system
├── js/
│   ├── main.js            # Application state, event wiring & export utilities
│   ├── biophysics.js      # Exact Das–Pappu κ, SCD, sticker grammar & c_sat model
│   ├── presets.js         # 5 curated authentic IDP sequences
│   ├── canvas_droplets.js # 60 FPS Brownian microscopy condensate chamber
│   ├── canvas_diagram.js  # Synchronized Das–Pappu diagram & NCPR/sticker profile
│   └── i18n.js            # Complete TR (default) / EN dictionary
├── README.md
└── .gitignore
```

To run locally with ES6 modules enabled, serve the directory with any static server:

```bash
python -m http.server 8000
# Open http://localhost:8000
```

## Key Literature References
1. Das, R. K., & Pappu, R. V. (2013). *PNAS*, 110(33), 13392–13397.
2. Sawle, L., & Ghosh, K. (2015). *J. Chem. Phys.*, 143(8), 085101.
3. Nott, T. J., et al. (2015). *Molecular Cell*, 57(5), 936–947.
4. Monahan, Z., et al. (2017). *EMBO J.*, 36(20), 2951–2967.
5. Wang, J., et al. (2018). *Cell*, 174(3), 688–699.
6. Wegmann, S., et al. (2018). *EMBO J.*, 37(7), e98049.
7. Martin, E. W., et al. (2020). *Science*, 367(6478), 694–699.
