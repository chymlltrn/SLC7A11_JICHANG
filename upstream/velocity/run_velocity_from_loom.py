"""Run a provenance-preserving historical velocyto.R script on isolated outputs.

The source archive retains absolute server paths. This adapter changes input/output
paths and core count, and audits barcode matches. The default requires the source sample to agree.
"""
import argparse
import os
from pathlib import Path
import re
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--historical-script", type=Path, required=True)
    parser.add_argument("--loom-dir", type=Path, required=True)
    parser.add_argument("--seurat", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cores", type=int, default=4)
    parser.add_argument("--matching", choices=("strict", "historical"), default="strict")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    if not args.seurat.is_file() or not args.loom_dir.is_dir() or args.cores < 1:
        parser.error("Check input paths and number of cores.")
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        parser.error("A new or empty output directory is required.")
    code = args.historical_script.read_text()
    for name, key in (("loom_dir", "SLC_LOOM_DIR"), ("seurat_rds", "SLC_SEURAT"), ("outdir", "SLC_OUT")):
        code, count = re.subn(r'(?m)^' + name + r'\s*<-\s*"[^"]+"', name + ' <- Sys.getenv("' + key + '")', code)
        if count != 1:
            parser.error("Unexpected historical path assignment: " + name)
    code = re.sub(r'n\.cores\s*(<-|=)\s*16\b', r'n.cores \1 as.integer(Sys.getenv("SLC_CORES"))', code)
    audit_after = "keep <- which(!is.na(m))"
    if code.count(audit_after) != 1:
        parser.error("Unexpected historical barcode matching block.")
    if args.matching == "strict":
        match_line = "m  <- match(s1, s2)"
        check_sample = """
  stopifnot(!anyDuplicated(s2), !anyDuplicated(s1), all(key_loom$sample == sid),
            all(!is.na(key_loom$sample)), all(!is.na(key_cand$sample)))
"""
        if code.count(match_line) != 1:
            parser.error("Unexpected exact barcode matching block.")
        code = code.replace(match_line, match_line + check_sample)
        code = code.replace("if (length(need_fallback) > 0) {", "if (FALSE) {")
    prefix = "cells_common <- intersect(Cells(seu), colnames(emat_all))"
    if code.count(prefix) != 1:
        parser.error("Unexpected historical count merge.")
    code = code.replace(prefix, prefix + """
  all_samples <- rep(names(emat_list), vapply(emat_list, ncol, integer(1)))
  selected_samples <- all_samples[match(cells_common, colnames(emat_all))]
  sample_check <- data.frame(expected = extract_sample(cells_common), selected = selected_samples)
  print(with(sample_check, table(expected, selected)))
  write.table(as.data.frame(with(sample_check, table(expected, selected))),
              file.path(outdir, "sample_matching_counts.tsv"), sep="\\t", row.names=FALSE, quote=FALSE)
  """)
    code = code.replace(audit_after, audit_after + '''
  matched_fallback <- intersect(keep, need_fallback)
  cat(sprintf("BARCODE_AUDIT %s mapped=%d fallback=%d cross_sample=%d\\n", sid,
              length(keep), length(matched_fallback),
              sum(key_loom$sample[keep] != key_cand$sample[m[keep]], na.rm=TRUE)))
''')
    work_script = args.out / "executed.R"
    work_script.write_text(code)
    env = dict(os.environ, SLC_LOOM_DIR=str(args.loom_dir.resolve()),
               SLC_SEURAT=str(args.seurat.resolve()), SLC_OUT=str(args.out.resolve()),
               SLC_CORES=str(args.cores), OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with (args.out / "run.log").open("w") as log:
        subprocess.run([args.rscript, "--vanilla", str(work_script.resolve())],
                       cwd=args.out, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)


if __name__ == "__main__":
    main()
