"""Minimal offline probe for the bio-bulk-r official environment pool."""

import shutil
import subprocess

rscript = shutil.which("Rscript")
assert rscript, "Rscript not found in PATH"
code = (
    "pkgs <- c('jsonlite','ggplot2','dplyr','tidyr','readr','stringr','broom',"
    "'survival','survminer','data.table','Cairo','Seurat','harmony','lme4','lmerTest',"
    "'WGCNA','DESeq2','edgeR','limma','clusterProfiler','GEOquery','metafor',"
    "'AnnotationDbi','org.Hs.eg.db','org.Mm.eg.db','fgsea','GSVA','enrichplot',"
    "'sva','ComplexHeatmap','EnhancedVolcano','flowCore'); "
    "for (p in pkgs) { if (!requireNamespace(p, quietly=TRUE)) stop(paste('Missing R package:', p)); }; "
    "cat('bio-bulk-r probe OK\\n')"
)
subprocess.run([rscript, "-e", code], check=True)
