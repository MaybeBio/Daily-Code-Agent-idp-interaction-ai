// js/presets.js — Five curated, biologically authentic IDP presets for FazKondensat

export const PRESETS = [
  {
    id: "fus_lcd",
    uniprot: "UniProt P35637 (1–120)",
    category: "Aromatik Sticker (SYGQ)",
    title: {
      tr: "İnsan FUS LCD (1–120) — Klasik SYGQ Kondensatı",
      en: "Human FUS LCD (1–120) — Classic SYGQ Condensate",
    },
    shortName: {
      tr: "FUS LCD (1–120)",
      en: "FUS LCD (1–120)",
    },
    description: {
      tr: "Düzenli aralıklı Tirozin (Y) sticker'ları ve esnek S/G/Q spacer'ları ile klasik aromatik π–π sürücülü sıvı faz ayrımı modeli. Tuza karşı dirençlidir; S/T → E fosfomimetik mutasyonla hızla çözünür.",
      en: "Canonical aromatic π–π phase-separation driver enriched in evenly spaced Tyrosine (Y) stickers and S/G/Q spacers. Salt-tolerant, yet dissolves rapidly upon S/T → E phosphomimetic substitution.",
    },
    sequence:
      "MASNDYTQQATQSYGAYPTQPGQGYSQQSSQPYGQQSYSGYSQSTDTSGYGQSSYSSYGQSQNTGYGTQSTPQGYGSTGGYGSSQSSQSSYGQQSSYPGYGQQPAPSSTSGSYGSSSQSS",
  },
  {
    id: "ddx4_idr",
    uniprot: "UniProt Q9NQI0 (61–180)",
    category: "Katyon–π & Yük Bloğu",
    title: {
      tr: "İnsan DDX4 N-IDR (61–180) — Nuage Katyon–π Kondensatı",
      en: "Human DDX4 N-IDR (61–180) — Nuage Cation–π Condensate",
    },
    shortName: {
      tr: "DDX4 N-IDR (61–180)",
      en: "DDX4 N-IDR (61–180)",
    },
    description: {
      tr: "Alternatif asidik/bazik yük blokları ve Arginin–Fenilalanin (RG/FG) katyon–π motifleri taşıyan germ-hücre nuage proteini. Yüksek [NaCl] tuz derişimine ve R → K dönüşümüne son derece duyarlıdır.",
      en: "Germ-granule nuage IDR combining alternating acidic/basic charge blocks with Arg–Phe (RG/FG) cation–π stickers. Strongly dissolved by high [NaCl] screening or Arg → Lys substitution.",
    },
    sequence:
      "SGRNFGNRDAGECNKRDNTSTMGGFGVGKSFGNRGFSNSRFEDGDSSGFWRESSNDCEDNPTRNRGFSKRGGYRDGNNSEASGPYRRGGRGSFRGCRGGFGLGSPNNDLDPDECMQRTGG",
  },
  {
    id: "hnrnpa1_lcd",
    uniprot: "UniProt P09651 (195–314)",
    category: "ALS Sterik Fermuar / Jel",
    title: {
      tr: "İnsan hnRNPA1 LCD (195–314) — ALS Olgunlaşma Modeli",
      en: "Human hnRNPA1 LCD (195–314) — ALS Maturation Model",
    },
    shortName: {
      tr: "hnRNPA1 LCD (ALS)",
      en: "hnRNPA1 LCD (ALS)",
    },
    description: {
      tr: "Yoğun Fenilalanin/Tirozin (F/Y) sticker'ları, RGG motifleri ve ALS ile ilişkili sterik-fermuar (GSYNDFGNYNNQSSNFG) çekirdeği içeren LCD. Yüksek aşırı doygunlukta sıvıdan jele/amiloide sertleşme riski taşır.",
      en: "Aromatic F/Y-rich low-complexity domain containing RGG repeats and the ALS-linked steric-zipper core (GSYNDFGNYNNQSSNFG). High supersaturation drives viscoelastic gelation and fibril maturation risk.",
    },
    sequence:
      "MASASSSQRGRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGRSSGPYGGGGQYFAKPRNQGGY",
  },
  {
    id: "tau_k18",
    uniprot: "UniProt P10636 (244–363)",
    category: "Fosforilasyon Anahtarı",
    title: {
      tr: "İnsan Tau K18 (244–363) — Mikrotübül Bağlanma Bölgesi",
      en: "Human Tau K18 (244–363) — Microtubule-Binding Repeats",
    },
    shortName: {
      tr: "Tau K18 (R1–R4)",
      en: "Tau K18 (R1–R4)",
    },
    description: {
      tr: "Net pozitif yüklü (NCPR ≈ +0.075) 4-tekrarlı Tau K18 bölgesi; fizyolojik koşullarda elektrostatik itmeyle çözünür kalır. Fosfomimetik (S/T → E) dönüşüm net yükü nötralize ederek LLPS'yi tetikler!",
      en: "Net-positive (NCPR ≈ +0.075) 4-repeat Tau K18 fragment that stays soluble at 150 mM NaCl due to self-repulsion. Phosphomimetic (S/T → E) charge neutralization triggers condensation!",
    },
    sequence:
      "QTAPVPMPDLKNVKSKIGSTENLKHQPGGGKVQIINKKLDLSNVQSKCGSKDNIKHVPGGGSVQIVYKPVDLSKVTSKCGSLGNIHHKPGGGQVEVKSEKLDFKDRVQSKIGSLDNITHV",
  },
  {
    id: "polyamp_block",
    uniprot: "Sentetik Tasarım (κ = 0.92)",
    category: "Yüksek-κ Poliamfolit",
    title: {
      tr: "Sentetik Yük Bloğu (κ ≈ 0.92) — Elektrostatik Koaservat",
      en: "Synthetic Charge Block (κ ≈ 0.92) — Electrostatic Coacervate",
    },
    shortName: {
      tr: "Sentetik Yük Bloğu (κ=0.92)",
      en: "Synthetic Charge Block (κ=0.92)",
    },
    description: {
      tr: "Sıfır aromatik sticker içeren, yalnızca keskin ayrışmış E⁻ ve K⁺ bloklarından oluşan elektriksel olarak nötr (NCPR = 0) R3 güçlü poliamfolit. Saf Das–Pappu κ/SCD koaservasyonunu ve tuz taramasını gösterir.",
      en: "Aromatic-free, electroneutral (NCPR = 0) R3 strong polyampholyte built from segregated E⁻ and K⁺ blocks (κ = 0.92). Demonstrates pure Das–Pappu electrostatic coacervation and Debye salt dissolution.",
    },
    sequence:
      "GSEEEEEEEEEEEEEEEEEEEEEEEGSGSEEEEEGSGSEEGSGSGSGSGSGSGSGSGSGSKKGSGSKKKKKGSGSKKKKKKKKKKKKKKKKKKKKKKKGS",
  },
];

export function getPresetById(id) {
  return PRESETS.find((p) => p.id === id) || PRESETS[0];
}
