"""Minimal offline probe for the bio-gwas-seq official environment pool."""

import shutil
import subprocess

required = [
    "samtools",
    "bcftools",
    "tabix",
    "bedtools",
    "plink",
    "plink2",
    "regenie",
    "seqkit",
    "minimap2",
    "gatk",
    "snpEff",
    "meme",
    "foldseek",
    "mageck",
    "multiqc",
]
missing = [cmd for cmd in required if shutil.which(cmd) is None]
assert not missing, f"Missing CLI tools: {', '.join(missing)}"

import pysam  # noqa: F401
import pybedtools  # noqa: F401
import pyBigWig  # noqa: F401
import cyvcf2  # noqa: F401
import pyranges  # noqa: F401
import bioframe  # noqa: F401
import cooler  # noqa: F401
import allel  # noqa: F401

subprocess.run(["samtools", "--version"], check=True, capture_output=True)
subprocess.run(["gatk", "--version"], check=True, capture_output=True)
subprocess.run(["snpEff", "-version"], check=True, capture_output=True)
print("bio-gwas-seq probe OK")
