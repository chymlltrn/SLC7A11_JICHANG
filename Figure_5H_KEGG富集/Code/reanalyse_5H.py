"""Figure 5H, CD4 KEGG enrichment from counts / 从计数重算 CD4 的 KEGG 富集。"""
from pathlib import Path
import sys


if __name__ == "__main__":
    # The two panels share a single copy of the count-to-enrichment runner.
    # 在同一仓库中定位 5G 与 5H 共用的调度脚本。
    root = Path(__file__).resolve().parents[2]
    common = sorted(root.glob("Figure_5G*/Code/run_bulk_panel.py"))
    if len(common) != 1:
        sys.exit(f"Expected one Figure_5G*/Code/run_bulk_panel.py under {root}")
    sys.path.insert(0, str(common[0].parent))
    from run_bulk_panel import main
    main("5H")
