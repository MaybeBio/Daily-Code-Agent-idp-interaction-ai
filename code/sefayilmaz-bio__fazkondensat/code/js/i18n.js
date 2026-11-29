// js/i18n.js — Bilingual (TR default / EN) dictionary & translation helper for FazKondensat

export const DICT = {
  tr: {
    appTitle: "FazKondensat",
    appSubtitle: "IDP Sıvı–Sıvı Faz Ayrımı & Sticker–Spacer Kondensat Stüdyosu",
    presetLabel: "Protein Seçimi",
    customSeqBtn: "Özel Dizi (FASTA)",
    exportBtn: "Dışa Aktar",
    exportFasta: "FASTA Dizisi (.fasta)",
    exportCsv: "Kalıntı Profili (.csv)",
    exportJson: "Biyofizik Raporu (.json)",
    langToggle: "EN",
    langAria: "Dili İngilizce yap",

    // Banner / Status
    wildType: "Yabanıl Tip (Orijinal)",
    mutatedCount: (n) => `${n} nokta mutasyonu`,
    customSequenceTitle: "Özel IDP Dizisi",
    customOriginBadge: "Kullanıcı Dizisi",
    lengthUnit: "aa",

    // Material states
    state_soluble: "Tek Faz / Çözünür",
    state_llps: "Sıvı Kondensat / LLPS",
    state_gel_amyloid: "Jel / Amiloid Riski",
    stateDesc_soluble: "Derişim c_sat altında — zincirler tek fazda serbestçe dağılır.",
    stateDesc_llps: "Derişim c_sat üzerinde — dinamik, birleşebilen sıvı damlacıklar oluşur.",
    stateDesc_gel_amyloid: "Yüksek sticker kümelenmesi / fermuar motifi — sert jel veya fibril olgunlaşma riski!",

    // KPI Cards
    kpiCsatTitle: "Doygunluk Derişimi (c_sat)",
    kpiCsatSub: (ratio) => `Aşırı doygunluk c / c_sat = ${ratio.toFixed(2)}×`,
    kpiChargeTitle: "Yük Ayrışması (κ & SCD)",
    kpiChargeSub: (fcr, ncpr) => `FCR ${fcr.toFixed(3)} · NCPR ${ncpr >= 0 ? "+" : ""}${ncpr.toFixed(3)}`,
    kpiKappaUnipolar: "Tek kutuplu / düşük yük",
    kpiStickerTitle: "Sticker Valansı (Y/F/W & R)",
    kpiStickerSub: (spacing, omega) =>
      spacing > 0
        ? `Ort. aralık ${spacing.toFixed(1)} aa · Ω_aro ${omega.toFixed(2)}`
        : `Aromatik sticker yok · Ω_aro 0.00`,
    kpiRegionTitle: "Das–Pappu Bölgesi & Olgunlaşma",
    kpiRegionSub: (risk) => `Jel / Amiloid Riski: ${Math.round(risk)} / 100`,

    // Das-Pappu Regions
    region_R1_short: "R1 · Zayıf Poliamfolit",
    region_R1_desc: "Zayıf poliamfolit / globül ve kurbağa yavrusu (tadpole) konformasyonları",
    region_R2_short: "R2 · Janus / Sınır",
    region_R2_desc: "Bağlam-duyarlı Janus dizileri (globül ile yumak arası sınır bölge)",
    region_R3_short: "R3 · Güçlü Poliamfolit",
    region_R3_desc: "Güçlü poliamfolitler — saç tokası (hairpin), yumak ve elektrostatik koaservasyon",
    region_R4_short: "R4 · Anyonik Polielektrolit",
    region_R4_desc: "Net negatif yüklü şişmiş yumak (güçlü elektrostatik itme)",
    region_R5_short: "R5 · Katyonik Polielektrolit",
    region_R5_desc: "Net pozitif yüklü şişmiş yumak (güçlü elektrostatik itme)",

    // Microscopy Stage
    stageTitle: "Canlı Floresans Mikroskopi Kondensat Odası",
    stageSubtitle: "Sticker–spacer etkileşimli Brownian çok-parçacık faz ayrımı simülasyonu (~140 IDP zinciri)",
    btnPlay: "Oynat",
    btnPause: "Duraklat",
    btnRenucleate: "Yeniden Dağıt",
    stageHint: "İpucu: Damlacıkları mikro-pipetle karıştırmak için odaya tıklayın veya sürükleyin",
    hudDroplets: "Damlacık",
    hudEnrichment: "Yoğun Faz",
    hudRadius: "Ort. Yarıçap",
    hudFrap: "FRAP Geri Kazanım",
    hudHoverSoluble: "Seyreltik faz · serbest Brownian difüzyon",
    hudHoverDroplet: "Sıvı kondensat damlacığı · yüzey gerilimi ile birleşebilir",
    hudHoverGel: "Viskoelastik jel / amiloid kümesi · düşük hareketlilik",

    // Controls Panel
    envTitle: "Çözelti Ortamı & Termodinamik",
    sliderConc: "Protein Derişimi (c)",
    sliderSalt: "Tuz Derişimi [NaCl]",
    sliderTemp: "Sıcaklık (T)",
    debyeNote: (nm) => `Debye tarama uzunluğu λ_D = ${nm.toFixed(2)} nm`,
    engTitle: "Tek Tıkla Biyokimyasal Mühendislik",
    btnPhospho: "Fosfomimetik (S/T → E)",
    btnPhosphoTip: "Hücresel fosforilasyonu taklit eder: seçili S/T bölgelerine negatif E yükü ekler",
    btnRtoK: "R → K Değişimi",
    btnRtoKTip: "Wang et al. (Cell 2018) moleküler gramer testi: Arginin → Lizin katyon–π gücünü zayıflatır",
    btnAblate: "Sticker Azalt (Y/F → S)",
    btnAblateTip: "Aromatik π–π sticker kalıntılarını (Y/F/W) esnek Serin spacer'a dönüştürür",
    btnReset: "Orijinale Dön",
    btnResetTip: "Tüm mutasyonları geri alarak yabanıl tip diziye döner",
    forcesTitle: "Faz Ayrımı İtici Kuvvet Ayrışımı",
    forcePiPi: "Aromatik π–π",
    forceCatPi: "Katyon–π (R/K)",
    forceCoac: "Yük Bloğu (κ/SCD)",
    forceSpacer: "Polar/Hidrofobik",
    forceRep: "Net Yük İtmesi",

    // Analytical 2-Panel Canvas
    diagTitle: "Das–Pappu Faz Diyagramı & Dizi Yük/Sticker Profili",
    diagSubtitle: "Sol: f₊ – f₋ faz uzayı ve mutasyon yörüngesi · Sağ: Kayan pencere NCPR ve aromatik sticker yoğunluğu (tıklayarak kalıntı seçin)",
    dpAxisX: "Negatif Yük Kesri (f₋ = D+E)",
    dpAxisY: "Pozitif Yük Kesri (f₊ = K+R)",
    dpCurrent: "Mevcut Dizi",
    dpBaseline: "Orijinal (WT)",
    profTitle: "Kayan Pencere (w=9) NCPR & Aromatik Yoğunluk",
    profNcpr: "NCPR (+/−)",
    profAro: "Aromatik (Y/F/W)",
    profArg: "Arginin (R)",
    profClickHint: "Kalıntı seçmek için grafiğe tıklayın",
    profTooltip: (pos, aa, ncpr, aro) => `Konum ${pos} (${aa}) · Pencere NCPR: ${ncpr >= 0 ? "+" : ""}${ncpr.toFixed(2)} · Aromatik: ${(aro * 100).toFixed(0)}%`,

    // Sequence Strip & Mutator
    seqTitle: "Etkileşimli Kalıntı Şeridi & Nokta Mutatör",
    seqSubtitle: "Herhangi bir amino aside tıklayıp mutasyon uygulayarak Δc_sat, Δκ ve damlacık davranışını anında gözlemleyin",
    mutSelected: (pos, cur, orig) =>
      cur === orig ? `Seçili Kalıntı: ${orig}${pos}` : `Seçili Kalıntı: ${orig}${pos}${cur} (mutasyonlu)`,
    mutRolePrompt: "Hedef amino aside tıkla:",
    mutRevertPos: "Bu konumu geri al",
    mutClickHint: "Mutasyon uygulamak için aşağıdan bir amino asit seçin.",
    legendAro: "Aromatik Sticker (Y/F/W)",
    legendPos: "Bazik / Katyon–π (R/K)",
    legendNeg: "Asidik (D/E)",
    legendPolar: "Prion / Polar (Q/N)",
    legendPhospho: "Fosforilasyon (S/T)",
    legendSpacer: "Esnek / Diğer",
    roleAro: "Aromatik π–π sticker",
    roleArg: "Güçlü katyon–π & pozitif yük (R)",
    roleLys: "Pozitif yük / zayıf katyon–π (K)",
    roleNeg: "Negatif yük (D/E)",
    rolePhospho: "Fosforilasyon hedefi / sıvı spacer (S/T)",
    rolePrion: "Polar H-bağı / fermuar eğilimli (Q/N)",
    roleFlex: "Esnek / nötr spacer",

    // Custom Modal
    modalTitle: "Özel IDP Amino Asit Dizisi Girin",
    modalDesc: "Tek harfli 20 standart amino asit alfabesini kullanın (FASTA başlığı desteklenir, 20–600 aa).",
    modalNameLabel: "Dizi Adı (isteğe bağlı)",
    modalNamePlaceholder: "Örn. TDP-43 C-Terminal LCD",
    modalSeqLabel: "Amino Asit Dizisi veya FASTA",
    modalSeqPlaceholder: ">Ornek_IDP\nMASNDYTQQATQSYGAYPTQ...",
    modalCancel: "İptal",
    modalApply: "Diziyi Analiz Et",
    errTooShort: "Dizi en az 20 geçerli amino asit içermelidir.",
    errTooLong: "Dizi en fazla 600 amino asit olabilir.",
    errInvalidChars: (chars) => `Geçersiz karakterler bulundu: ${chars}. Yalnızca 20 standart amino asit (ACDEFGHIKLMNPQRSTVWY) kullanın.`,
    modalValidCount: (n) => `${n} geçerli amino asit`,

    // Methodology & References
    methodTitle: "Bilimsel Metodoloji & Literatür Referansları",
    method1Title: "1. Das–Pappu Poliamfolit Kuramı (κ, FCR, NCPR) & SCD",
    method1Body:
      "Düzensiz proteinlerin (IDP) zincir boyutları ve faz davranışı, pozitif (K, R) ve negatif (D, E) yük kesirlerinin toplamı (FCR = f₊ + f₋), net yük yoğunluğu (NCPR = f₊ − f₋) ve yük dağılım desenine bağlıdır. Das & Pappu (PNAS 2013) tarafından tanımlanan κ ∈ [0, 1] parametresi, g = 5 ve g = 6 kayan bloklar üzerinde yerel yük asimetrisinin (σᵢ) varyansını aynı bileşimdeki tam ayrışmış bloğa normalize eder. Sawle & Ghosh (J. Chem. Phys. 2015) Dizi Yük Dekorasyonu (SCD) metriği uzun menzilli elektrostatik çekimi (negatif SCD) veya itmeyi (pozitif SCD) niceler.",
    method2Title: "2. Sticker-ve-Spacer Polimer Modeli & Moleküler Gramer",
    method2Body:
      "Sıvı–sıvı faz ayrımı (LLPS), bağlayıcı 'sticker' kalıntıları (aromatik Y, F, W ile düzlemsel guanidinyum gruplu Arginin R) arasındaki çok değerlikli π–π ve katyon–π etkileşimleri ile yönetilir. Wang et al. (Cell 2018) Arginin'in Lizin'e (R → K) dönüştürülmesinin doygunluk derişimini (c_sat) keskin biçimde yükselttiğini göstermiştir. Martin et al. (Science 2020) ise düzenli aralıklı aromatik sticker'ların (düşük Ω_aro) dinamik sıvı kondensatları koruduğunu, aşırı kümelenmiş aromatik ve Q/N sterik fermuar motiflerinin ise amiloid/jel olgunlaşmasına yol açtığını ortaya koymuştur.",
    method3Title: "3. Debye–Hückel Tuz Taraması & Fosforilasyon Anahtarı",
    method3Body:
      "Çözelti iyonik şiddeti [NaCl], Debye tarama uzunluğu λ_D üzerinden elektrostatik koaservasyonu (DDX4 ve yüksek-κ yük blokları) maskelerken, yüksüz aromatik π–π sürücülerini (FUS LCD) büyük ölçüde korur. Çoklu S/T → E fosfomimetik dönüşümü FUS LCD'de net negatif itme yaratarak kondensatları hızla çözer (Monahan et al., EMBO J 2017); buna karşılık net pozitif yüklü Tau K18'de yük nötralizasyonu yoluyla faz ayrımını tetikleyebilir (Wegmann et al., EMBO J 2018).",
    refsHeading: "Temel Referanslar",
    footerNote: "FazKondensat · Sıfır bağımlılıklı hesaplamalı biyofizik aracı · Tüm hesaplamalar tarayıcı içinde gerçek zamanlı yürütülür.",

    // Toast messages
    toastExported: (fmt) => `${fmt} dosyası indirildi.`,
    toastMutated: (msg) => msg,
    toastReset: "Orijinal yabanıl tip dizi geri yüklendi.",
    toastPhospho: (n) => n > 0 ? `Fosfomimetik dönüşüm: ${n} S/T kalıntısı → E yapıldı.` : "Dönüştürülecek S/T kalıntısı bulunamadı.",
    toastRtoK: (n) => n > 0 ? `Katyon–π testi: ${n} Arginin (R) → Lizin (K) dönüştürüldü.` : "Bu dizide Arginin (R) bulunmuyor.",
    toastAblate: (n) => n > 0 ? `Sticker azaltma: ${n} aromatik (Y/F/W) → Serin (S) dönüştürüldü.` : "Bu dizide aromatik sticker (Y/F/W) bulunmuyor.",
  },

  en: {
    appTitle: "FazKondensat",
    appSubtitle: "IDP Liquid–Liquid Phase Separation & Sticker–Spacer Condensate Studio",
    presetLabel: "Protein Preset",
    customSeqBtn: "Custom Sequence (FASTA)",
    exportBtn: "Export",
    exportFasta: "FASTA Sequence (.fasta)",
    exportCsv: "Residue Profile (.csv)",
    exportJson: "Biophysics Report (.json)",
    langToggle: "TR",
    langAria: "Switch language to Turkish",

    // Banner / Status
    wildType: "Wild-Type (Baseline)",
    mutatedCount: (n) => `${n} point mutation${n === 1 ? "" : "s"}`,
    customSequenceTitle: "Custom IDP Sequence",
    customOriginBadge: "User Input",
    lengthUnit: "aa",

    // Material states
    state_soluble: "Single Phase / Soluble",
    state_llps: "Liquid Condensate / LLPS",
    state_gel_amyloid: "Gel / Amyloid Risk",
    stateDesc_soluble: "Concentration below c_sat — chains diffuse freely in a homogeneous single phase.",
    stateDesc_llps: "Concentration above c_sat — dynamic liquid-like droplets nucleate and coalesce.",
    stateDesc_gel_amyloid: "Elevated sticker clustering / steric-zipper motifs — viscoelastic gelation or fibril arrest risk!",

    // KPI Cards
    kpiCsatTitle: "Saturation Conc. (c_sat)",
    kpiCsatSub: (ratio) => `Supersaturation c / c_sat = ${ratio.toFixed(2)}×`,
    kpiChargeTitle: "Charge Patterning (κ & SCD)",
    kpiChargeSub: (fcr, ncpr) => `FCR ${fcr.toFixed(3)} · NCPR ${ncpr >= 0 ? "+" : ""}${ncpr.toFixed(3)}`,
    kpiKappaUnipolar: "Unipolar / low FCR",
    kpiStickerTitle: "Sticker Valency (Y/F/W & R)",
    kpiStickerSub: (spacing, omega) =>
      spacing > 0
        ? `Mean spacing ${spacing.toFixed(1)} aa · Ω_aro ${omega.toFixed(2)}`
        : `No aromatic stickers · Ω_aro 0.00`,
    kpiRegionTitle: "Das–Pappu Region & Material",
    kpiRegionSub: (risk) => `Gel / Amyloid Risk: ${Math.round(risk)} / 100`,

    // Das-Pappu Regions
    region_R1_short: "R1 · Weak Polyampholyte",
    region_R1_desc: "Weak polyampholytes & polyelectrolytes — globules and tadpoles",
    region_R2_short: "R2 · Janus / Boundary",
    region_R2_desc: "Context-dependent Janus sequences bridging globules and coils",
    region_R3_short: "R3 · Strong Polyampholyte",
    region_R3_desc: "Strong polyampholytes — hairpins, coils, and electrostatic coacervation",
    region_R4_short: "R4 · Anionic Polyelectrolyte",
    region_R4_desc: "Negatively charged swollen coils dominated by self-repulsion",
    region_R5_short: "R5 · Cationic Polyelectrolyte",
    region_R5_desc: "Positively charged swollen coils dominated by self-repulsion",

    // Microscopy Stage
    stageTitle: "Live Fluorescence Microscopy Condensate Chamber",
    stageSubtitle: "Real-time Brownian polymer simulation with sticker-driven attraction & surface tension (~140 IDP chains)",
    btnPlay: "Play",
    btnPause: "Pause",
    btnRenucleate: "Re-disperse",
    stageHint: "Tip: Click or drag inside the chamber to apply micro-pipette shear and test droplet fluidity",
    hudDroplets: "Droplets",
    hudEnrichment: "Dense Phase",
    hudRadius: "Mean Radius",
    hudFrap: "Est. FRAP Recovery",
    hudHoverSoluble: "Dilute phase · unhindered Brownian diffusion",
    hudHoverDroplet: "Liquid condensate droplet · relaxes & coalesces via surface tension",
    hudHoverGel: "Arrested gel / amyloid cluster · suppressed mobility",

    // Controls Panel
    envTitle: "Solution Environment & Thermodynamics",
    sliderConc: "Protein Concentration (c)",
    sliderSalt: "Salt Concentration [NaCl]",
    sliderTemp: "Temperature (T)",
    debyeNote: (nm) => `Debye screening length λ_D = ${nm.toFixed(2)} nm`,
    engTitle: "One-Click Biochemical Engineering",
    btnPhospho: "Phosphomimetic (S/T → E)",
    btnPhosphoTip: "Mimics multisite phosphorylation by introducing negative E charges at S/T sites",
    btnRtoK: "R → K Substitution",
    btnRtoKTip: "Tests Wang et al. (Cell 2018) grammar: Arg → Lys sharply weakens cation–π valency",
    btnAblate: "Ablate Stickers (Y/F → S)",
    btnAblateTip: "Converts aromatic π–π stickers (Y/F/W) into flexible Serine spacers to dissolve droplets",
    btnReset: "Reset Wild-Type",
    btnResetTip: "Reverts all mutations back to the original baseline sequence",
    forcesTitle: "Thermodynamic Driving Force Breakdown",
    forcePiPi: "Aromatic π–π",
    forceCatPi: "Cation–π (R/K)",
    forceCoac: "Charge Block (κ/SCD)",
    forceSpacer: "Polar/Hydrophobic",
    forceRep: "Net-Charge Repulsion",

    // Analytical 2-Panel Canvas
    diagTitle: "Das–Pappu Phase Diagram & Sequence Charge/Sticker Profile",
    diagSubtitle: "Left: f₊ vs f₋ phase space with mutation trajectory · Right: Sliding-window NCPR & aromatic sticker profile (click to select residue)",
    dpAxisX: "Fraction Negative (f₋ = D+E)",
    dpAxisY: "Fraction Positive (f₊ = K+R)",
    dpCurrent: "Current",
    dpBaseline: "Wild-Type",
    profTitle: "Sliding-Window (w=9) NCPR & Aromatic Density",
    profNcpr: "NCPR (+/−)",
    profAro: "Aromatic (Y/F/W)",
    profArg: "Arginine (R)",
    profClickHint: "Click profile to jump to residue",
    profTooltip: (pos, aa, ncpr, aro) => `Pos ${pos} (${aa}) · Window NCPR: ${ncpr >= 0 ? "+" : ""}${ncpr.toFixed(2)} · Aromatic: ${(aro * 100).toFixed(0)}%`,

    // Sequence Strip & Mutator
    seqTitle: "Interactive Residue Strip & Point Mutator",
    seqSubtitle: "Click any residue to introduce a point mutation and immediately observe Δc_sat, Δκ, phase shift, and droplet response",
    mutSelected: (pos, cur, orig) =>
      cur === orig ? `Selected Residue: ${orig}${pos}` : `Selected Residue: ${orig}${pos}${cur} (mutated)`,
    mutRolePrompt: "Mutate to residue:",
    mutRevertPos: "Revert site",
    mutClickHint: "Select any amino acid tile below to inspect or mutate it.",
    legendAro: "Aromatic Sticker (Y/F/W)",
    legendPos: "Basic / Cation–π (R/K)",
    legendNeg: "Acidic (D/E)",
    legendPolar: "Prion / Polar (Q/N)",
    legendPhospho: "Phosphosite (S/T)",
    legendSpacer: "Spacer / Other",
    roleAro: "Aromatic π–π sticker",
    roleArg: "Strong cation–π & positive charge (R)",
    roleLys: "Positive charge / weak cation–π (K)",
    roleNeg: "Negative charge (D/E)",
    rolePhospho: "Phosphorylation site / liquid spacer (S/T)",
    rolePrion: "Polar H-bond / zipper-prone (Q/N)",
    roleFlex: "Flexible / neutral spacer",

    // Custom Modal
    modalTitle: "Enter Custom IDP Amino Acid Sequence",
    modalDesc: "Use the standard 20-letter amino acid alphabet (FASTA headers supported, 20–600 aa).",
    modalNameLabel: "Sequence Name (optional)",
    modalNamePlaceholder: "e.g. TDP-43 C-Terminal LCD",
    modalSeqLabel: "Amino Acid Sequence or FASTA",
    modalSeqPlaceholder: ">Custom_IDP\nMASNDYTQQATQSYGAYPTQ...",
    modalCancel: "Cancel",
    modalApply: "Analyze Sequence",
    errTooShort: "Sequence must contain at least 20 valid amino acids.",
    errTooLong: "Sequence cannot exceed 600 amino acids.",
    errInvalidChars: (chars) => `Invalid characters detected: ${chars}. Please use only standard 20 amino acids (ACDEFGHIKLMNPQRSTVWY).`,
    modalValidCount: (n) => `${n} valid amino acids`,

    // Methodology & References
    methodTitle: "Scientific Methodology & Literature References",
    method1Title: "1. Das–Pappu Polyampholyte Theory (κ, FCR, NCPR) & SCD",
    method1Body:
      "Conformational ensembles and phase behavior of intrinsically disordered proteins (IDPs) depend on Fraction of Charged Residues (FCR = f₊ + f₋), Net Charge Per Residue (NCPR = f₊ − f₋), and linear charge patterning. The Das & Pappu (PNAS 2013) parameter κ ∈ [0, 1] quantifies local charge asymmetry variance (σᵢ) across sliding blobs of size g = 5 and g = 6, normalized to a fully segregated block sequence of identical composition. The Sawle & Ghosh (J. Chem. Phys. 2015) Sequence Charge Decoration (SCD) metric captures long-range electrostatic attraction (negative SCD) vs. net-charge repulsion (positive SCD).",
    method2Title: "2. Sticker-and-Spacer Polymer Physics & Molecular Grammar",
    method2Body:
      "Liquid–liquid phase separation (LLPS) is driven by multivalent associative 'stickers'—principally aromatic residues (Y, F, W) engaging in π–π stacking and planar Arginine (R) guanidinium groups forming strong cation–π bonds. Wang et al. (Cell 2018) established that replacing Arg with Lys (R → K) dramatically increases c_sat. Martin et al. (Science 2020) demonstrated that uniformly patterned aromatic stickers (low Ω_aro) preserve dynamic liquid condensates, whereas clustered aromatics and Q/N steric-zipper motifs accelerate gelation and amyloid maturation.",
    method3Title: "3. Debye–Hückel Salt Screening & Phosphorylation Switching",
    method3Body:
      "Ionic strength [NaCl] modulates the Debye screening length λ_D, selectively screening electrostatic coacervation in charge-block IDPs (DDX4, high-κ polyampholytes) while leaving aromatic π–π drivers (FUS LCD) largely salt-tolerant. Multisite S/T → E phosphomimetic substitution introduces net-negative repulsion that dissolves FUS LCD condensates (Monahan et al., EMBO J 2017), whereas in net-positive Tau K18 it neutralizes excess charge and promotes phase separation (Wegmann et al., EMBO J 2018).",
    refsHeading: "Key References",
    footerNote: "FazKondensat · Zero-dependency computational biophysics studio · All calculations execute client-side in real time.",

    // Toast messages
    toastExported: (fmt) => `Downloaded ${fmt} file.`,
    toastMutated: (msg) => msg,
    toastReset: "Restored original wild-type sequence.",
    toastPhospho: (n) => n > 0 ? `Phosphomimetic switch: mutated ${n} S/T sites → E.` : "No S/T sites available to mutate.",
    toastRtoK: (n) => n > 0 ? `Cation–π test: substituted ${n} Arg (R) → Lys (K).` : "No Arginine (R) residues present in this sequence.",
    toastAblate: (n) => n > 0 ? `Sticker ablation: replaced ${n} aromatic (Y/F/W) → Ser (S).` : "No aromatic stickers (Y/F/W) present in this sequence.",
  },
};

export function createI18n(defaultLang = "tr") {
  let currentLang = defaultLang;
  return {
    getLang: () => currentLang,
    setLang: (lang) => {
      if (DICT[lang]) currentLang = lang;
    },
    toggleLang: () => {
      currentLang = currentLang === "tr" ? "en" : "tr";
      return currentLang;
    },
    t: (key, ...args) => {
      const entry = DICT[currentLang]?.[key] ?? DICT.tr[key] ?? key;
      return typeof entry === "function" ? entry(...args) : entry;
    },
  };
}
