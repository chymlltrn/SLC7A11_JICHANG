"""Run the published count-to-enrichment workflow and export one panel's outputs.

执行仓库既有的计数、差异分析、富集及绘图流程，导出所选子图与重算表。
"""
import argparse
import os
import subprocess
import tempfile
from pathlib import Path


def file_in_panel(repo, panel, filename):
    hits = sorted(repo.glob(f"Figure_{panel}*/Code/{filename}"))
    if len(hits) != 1:
        raise ValueError(f"Expected one copy of {filename} for Figure {panel} under {repo}")
    return hits[0].resolve()


def main(panel):
    parser = argparse.ArgumentParser(
        description=f"Figure {panel}: count-to-enrichment reanalysis / 从计数重算富集和绘图")
    parser.add_argument("mode", choices=["geo", "featurecounts"],
                        help="GEO transcript counts or independent gene counts / GEO 转录本计数或独立基因计数")
    parser.add_argument("--geo-data", type=Path, required=True,
                        help="Directory containing both GSE316624 GEO .gz files / 两个 GEO 压缩文件所在目录")
    parser.add_argument("--output", type=Path, required=True,
                        help="New output directory for this panel / 此子图的新输出目录")
    parser.add_argument("--run-manifest", type=Path,
                        help="GEO_ENA_runs.tsv for featurecounts mode / 独立计数所需的文库编号映射表")
    parser.add_argument("--counts-root", type=Path,
                        help="Contains <SRR>/gene_counts.tsv for each of 12 libraries / 12 个文库的计数目录")
    parser.add_argument("--repository", type=Path, default=Path(__file__).resolve().parents[2],
                        help="Root of this code repository / 本代码仓库的根目录")
    args = parser.parse_args()
    if args.mode == "featurecounts" and (args.counts_root is None or args.run_manifest is None):
        parser.error("featurecounts requires --counts-root and --run-manifest")
    if args.mode == "geo" and (args.counts_root is not None or args.run_manifest is not None):
        parser.error("--counts-root and --run-manifest apply only to featurecounts")
    repo = args.repository.resolve()
    engine = file_in_panel(repo, "5G", "reproduce_figure5_GH.R")
    geo = args.geo_data.resolve(strict=True)
    for name in ("GSE316624_series_matrix.txt.gz", "GSE316624_transcripts_fpkm.txt.gz"):
        if not (geo / name).is_file():
            parser.error(f"Missing required GEO file: {geo / name}")
    dest = args.output.absolute()
    if dest.exists() or dest.is_symlink():
        parser.error(f"Output path already exists: {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)

    # The original joint workflow is identical for both panels. Only the export differs.
    # 两图共用同一套统计与绘图代码，运行完成后导出此子图涉及的文件。
    keep = ["samples.tsv", "sessionInfo.txt", "DESeq2_CD4.tsv"]
    if panel == "5G":
        stem = "Figure5G_GO_from_counts"
        keep += ["DESeq2_CD8.tsv", "GO_CD4.tsv", "GO_CD8.tsv", "G_GO_plotted.tsv"]
    elif panel == "5H":
        stem = "Figure5H_KEGG_from_counts"
        keep += ["KEGG_CD4.tsv", "H_KEGG_plotted.tsv"]
    else:
        raise ValueError(f"Unknown panel {panel}")
    keep += [stem + ".pdf", stem + ".png"]

    with tempfile.TemporaryDirectory(prefix=".bulk-panel-", dir=dest.parent) as temp:
        work = Path(temp)
        result = work / "joint-run"
        if args.mode == "geo":
            # The existing R entry reads ../data relative to its Code directory.
            # 将 GEO 数据目录映射到原 R 脚本预期的相对路径，复用同一入口和计数汇总。
            code = work / "Code"
            code.mkdir()
            (code / engine.name).symlink_to(engine)
            (work / "data").symlink_to(geo, target_is_directory=True)
            cmd = ["Rscript", "--vanilla", str(code / engine.name), str(result)]
        else:
            upstream = repo / "upstream" / "bulk_alignment" / "figure5_from_gene_counts.R"
            cmd = ["Rscript", "--vanilla", str(upstream.resolve(strict=True)), str(engine),
                   str(geo), str(args.run_manifest.resolve(strict=True)),
                   str(args.counts_root.resolve(strict=True)), str(result)]
            keep += ["counted_libraries.tsv", "catalog_overlap.tsv"]
        subprocess.run(cmd, check=True)
        single = work / "single-panel"
        single.mkdir()
        for name in keep:
            src = result / name
            if not src.is_file() or src.stat().st_size == 0:
                raise RuntimeError(f"Missing or empty expected output: {name}")
            src.rename(single / name)
        os.rename(single, dest)
    print(f"Figure {panel} ({args.mode}): {dest}")
