"""Clustree figures for a tree-signature run (tree_signature.R).

Usage: python plot_tree_clustree.py <run_dir> <cancer> <out_png_prefix>
Reads <run_dir>/<cancer>/{tree_edges_<L>.csv,node_table_<L>.csv,final_cut.csv,
tree_search.rds start in start.txt}; draws one figure per lineage with depth1
pies, a dashed line at the starting resolution and the chosen nodes ringed.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pie_clustree import (build_tree_from_edge_table, composition_from_counts,  # noqa: E402
                          count_columns_by_prefix, make_pie_node_visuals, plot_clustree)


def main(run_dir, cancer, out_prefix):
    d = Path(run_dir) / cancer
    start = (d / "start.txt").read_text().strip()
    final = pd.read_csv(d / "final_cut.csv")
    chosen = set(final["node"].unique())
    for lineage in ("CD4", "CD8"):
        edges = pd.read_csv(d / f"tree_edges_{lineage}.csv")
        nodes = pd.read_csv(d / f"node_table_{lineage}.csv")
        # node ids as compute_tree_edges writes them ("0.4_5"; root "0_CD4")
        for c in ("parent_node", "child_node"):
            edges[c] = edges[c].astype(str)
        nodes["node_id"] = nodes["node_id"].astype(str)
        tree = build_tree_from_edge_table(edges, node_df=nodes)
        cols, labels = count_columns_by_prefix(nodes, "depth1_label_")
        labels = [lab.replace(f"{lineage}_", "") for lab in labels]
        comp, groups = composition_from_counts(nodes, cols, node_id_col="node_id", group_labels=labels)
        vis, _, leg = make_pie_node_visuals(tree, comp, groups, min_wedge_frac=0.03, legend_title="TCM depth1 type")
        ring = {n.split(":", 1)[1] for n in chosen if n.startswith(lineage + ":")}

        def label_fn(nid, info):
            return lineage if info.get("node_type") == "annotation" else str(info["cluster"])

        fig, ax = plot_clustree(tree, vis, legend_specs=[leg], label_fn=label_fn, orientation="horizontal",
                                figsize=(13, 9), y_gap=1.6, x_gap=2.2, label_fontsize=7,
                                start_resolution=float(start), highlight_nodes=ring,
                                start_line_kw={"color": "#333333"})
        n_chosen = len(ring)
        ax.set_title(f"{cancer} {lineage}: clusters across resolutions; dashed line = starting resolution {start}; "
                     f"ringed = {n_chosen} chosen nodes", fontsize=10, loc="left")
        out = f"{out_prefix}_{cancer}_{lineage}.png"
        fig.savefig(out, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print("saved", out, "chosen", n_chosen)


if __name__ == "__main__":
    main(*sys.argv[1:4])
