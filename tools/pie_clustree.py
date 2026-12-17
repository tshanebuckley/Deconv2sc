"""
pie_clustree.py

A from-scratch clustree-style visualization where each node can be drawn
with a *custom* visualization (a pie chart of some secondary variable, a
mini distribution histogram, a value-shaded circle, an image -- anything
you can draw into a matplotlib Axes).

The library is split into independent stages so you can swap out any one
of them without touching the others:

  1. TREE STRUCTURE  (nodes, edges, sizes)
     build_tree_from_edge_table(edge_df)
         -- builds a ClusterTree straight from a precomputed clustree edge
            table. No tree computation happens here, only reshaping the
            table you already built with your own pipeline.
     build_tree_from_observations(df, cluster_cols)
         -- convenience alternative: builds the same ClusterTree from raw
            per-observation data.

  2. PER-NODE DATA  (fully separate from the tree)
     compute_node_composition(df, resolution_to_column, group_col)
         -- per node, fraction of observations in each category of
            group_col. Feeds the pie visual.
     compute_node_values(df, resolution_to_column, value_col, agg="mean")
         -- per node, a single aggregated scalar. Feeds the shading visual.
     compute_node_distributions(df, resolution_to_column, value_col, bins=15)
         -- per node, a (normalized) histogram of value_col. Feeds the
            distribution visual.

  3. NODE VISUALS  (what actually gets drawn inside each node)
     A node visual is a NodeVisual(draw, row, column, data, scale_to_size):
         draw          -- callable draw(ax, center, radius, data)
         row, column   -- which tree node this belongs to (matched against
                           that node's resolution/cluster)
         data          -- whatever payload `draw` needs
         scale_to_size -- True/False to force size-by-cluster-count for just
                           this node, or None (default) to defer to the
                           plot's global `scale_node_size` setting
     Three ready-made draw-fn + builder pairs are provided:
         pie_draw_fn / make_pie_node_visuals                (categorical)
         shading_draw_fn / make_shading_node_visuals         (single value)
         distribution_draw_fn / make_distribution_node_visuals (a histogram)
     A single node_visuals list can freely mix NodeVisuals built by any
     combination of these (or your own draw callables) -- plot_clustree
     does not care what kind of node any given entry is.

  4. LEGENDS
     Each `make_*_node_visuals` builder also returns a LegendSpec describing
     the key it needs (a handles-based legend for categorical/handle-style
     visuals, or a colorbar for continuous ones). Pass a list of these to
     plot_clustree(legend_specs=[...]) and they are stacked together in the
     final figure so every visualization type's key is represented.

  5. DRAWING
     plot_clustree(tree, node_visuals, ...)
         -- pure rendering: layout, edges, per-node dispatch, legends. Does
            no tree computation and knows nothing about pies/shading/etc
            specifically. Node radii (whether uniform or size-scaled, and
            per-node overrides via NodeVisual.scale_to_size) are resolved
            BEFORE layout, and within-row spacing is computed from the
            actual resolved radii so that nodes never overlap, even when a
            row mixes differently-sized nodes.

Author: generated for exploratory/publication use -- tweak freely.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from collections import defaultdict
from typing import Callable, Any

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.legend import Legend
from matplotlib.path import Path


# ==========================================================================
# Node id convention
# ==========================================================================

def _fmt_res(resolution) -> str:
    """Format a resolution the way R's paste() would: 0.1 -> "0.1", 1.2 -> "1.2",
    and whole numbers WITHOUT a trailing ".0" (0.0 -> "0", 1.0 -> "1"). pandas
    parses a column like [0, 0.1, 0.2, ...] as float, so without this the root
    resolution would be formatted "0.0" and no longer match ids like "0_label"."""
    try:
        f = float(resolution)
        if f.is_integer():
            return str(int(f))
    except (TypeError, ValueError):
        pass
    return str(resolution)


def make_node_id(resolution, cluster) -> str:
    """Canonical node id, e.g. "0.1_0" or "0_CD4_c0_Tcm". Tree-building and
    per-node-data functions use this convention; NodeVisuals made by the
    make_*_node_visuals builders carry the tree's own node id directly."""
    return f"{_fmt_res(resolution)}_{cluster}"


# ==========================================================================
# 1. Tree structure
# ==========================================================================

@dataclass
class ClusterTree:
    """Plain container: resolution order, per-node info, per-edge info.
    Build with build_tree_from_edge_table() or build_tree_from_observations()."""
    resolutions: list                    # ordered low -> high resolution values
    nodes: dict                          # node_id -> {"resolution", "cluster", "size"}
    edges: list                          # [{"from", "to", "n", "prop_from_parent",
                                          #   "prop_into_child", "core_edge"}, ...]


def build_tree_from_edge_table(
    edge_df: pd.DataFrame,
    *,
    parent_res_col: str = "parent_resolution",
    child_res_col: str = "child_resolution",
    parent_cluster_col: str = "parent_cluster",
    child_cluster_col: str = "child_cluster",
    parent_node_col: str = "parent_node",
    child_node_col: str = "child_node",
    n_cells_col: str = "n_cells",
    prop_from_parent_col: str = "prop_from_parent",
    prop_into_child_col: str = "prop_into_child",
    core_edge_col: str | None = "core_edge",
    node_df: pd.DataFrame | None = None,
    node_id_col: str = "node_id",
    node_res_col: str = "resolution",
    node_cluster_col: str = "cluster",
    node_size_col: str = "n_cells",
    node_type_col: str = "node_type",
) -> ClusterTree:
    """
    Build a ClusterTree straight from a precomputed clustree edge table --
    i.e. exactly the output of your own tree-building method. This function
    does NO tree computation: it only reshapes and aggregates the table you
    give it.

    Expected columns (override the col-name args if yours differ):
        parent_resolution, child_resolution   resolution values
        parent_cluster,    child_cluster      cluster labels at each resolution
        parent_node,       child_node         "{resolution}_{cluster}" ids
        n_cells                               cells flowing along that edge
        prop_from_parent                      n_cells / parent cluster total
        prop_into_child                       n_cells / child cluster total
        core_edge (optional)                  stored on the edge for your own
                                               use; plot_clustree does not
                                               filter on it

    node_df (optional) : a one-row-per-node table (e.g. your node_table.csv).
        When given, it is the authority for which nodes exist and how big
        they are (node_size_col), and it also contributes each node's
        node_type (e.g. "annotation" vs "cluster"), exposed to label_fn as
        info["node_type"]. Nodes that appear only in the node table are still
        drawn. Its ids must equal the edge table's parent_node/child_node ids;
        a warning lists any mismatches or nodes with no edges (typically a root
        layer whose edges are missing from the edge table).

    Without node_df, node size is derived as total inbound cells (every cell in a cluster
    arrives via exactly one edge from the previous resolution). For nodes
    that never appear as a child -- the root/lowest resolution -- size
    falls back to total outbound cells.
    """
    df = edge_df.copy()
    resolutions = sorted(set(df[parent_res_col]) | set(df[child_res_col]))

    child_sizes = df.groupby(child_node_col)[n_cells_col].sum()
    parent_sizes = df.groupby(parent_node_col)[n_cells_col].sum()

    parent_info = df[[parent_node_col, parent_res_col, parent_cluster_col]].rename(
        columns={parent_node_col: "node_id", parent_res_col: "resolution", parent_cluster_col: "cluster"})
    child_info = df[[child_node_col, child_res_col, child_cluster_col]].rename(
        columns={child_node_col: "node_id", child_res_col: "resolution", child_cluster_col: "cluster"})
    node_info = pd.concat([parent_info, child_info], ignore_index=True).drop_duplicates(subset="node_id")

    nodes = {}
    for node_id, resolution, cluster in node_info[["node_id", "resolution", "cluster"]].itertuples(index=False):
        size = child_sizes.get(node_id, parent_sizes.get(node_id, 0))
        nodes[node_id] = {"resolution": resolution, "cluster": cluster, "size": int(size),
                          "node_type": None}

    edge_ids = set(df[parent_node_col]) | set(df[child_node_col])
    if node_df is not None:
        types = node_df[node_type_col] if node_type_col in node_df.columns else [None] * len(node_df)
        for nid, res, cl, sz, nt in zip(node_df[node_id_col].astype(str), node_df[node_res_col],
                                        node_df[node_cluster_col], node_df[node_size_col], types):
            prev = nodes.get(nid, {})
            nodes[nid] = {"resolution": res, "cluster": cl,
                          "size": int(sz) if pd.notna(sz) else prev.get("size", 0),
                          "node_type": nt if pd.notna(nt) else None}
        resolutions = sorted(set(resolutions) | set(node_df[node_res_col]))
        table_ids = set(node_df[node_id_col].astype(str))
        not_in_table = sorted(edge_ids - table_ids)
        no_edges = sorted(table_ids - edge_ids)
        if not_in_table:
            warnings.warn(f"{len(not_in_table)} node id(s) in the edge table are missing from node_df "
                          f"(e.g. {not_in_table[:3]}); check that the id formats match.", stacklevel=2)
        if no_edges:
            warnings.warn(f"{len(no_edges)} node(s) in node_df have no edges in the edge table "
                          f"(e.g. {no_edges[:3]}). If these are a root layer, the edge table needs the "
                          f"matching root -> first-resolution rows.", stacklevel=2)

    has_core_col = core_edge_col is not None and core_edge_col in df.columns
    edges = []
    for row in df.itertuples(index=False):
        r = row._asdict() if hasattr(row, "_asdict") else dict(zip(df.columns, row))
        edges.append({
            "from": r[parent_node_col],
            "to": r[child_node_col],
            "n": r[n_cells_col],
            "prop_from_parent": r.get(prop_from_parent_col, np.nan),
            "prop_into_child": r.get(prop_into_child_col, np.nan),
            "core_edge": bool(r[core_edge_col]) if has_core_col else None,
        })

    return ClusterTree(resolutions=resolutions, nodes=nodes, edges=edges)


def build_tree_from_observations(
    df: pd.DataFrame,
    cluster_cols: list[str],
    res_values: list | None = None,
) -> ClusterTree:
    """
    Convenience alternative to build_tree_from_edge_table: builds the same
    ClusterTree directly from raw per-observation data (one row per cell,
    one column per resolution) when you don't already have a precomputed
    edge table.

    cluster_cols : ordered list of columns, one per resolution (low -> high).
    res_values : the resolution value each column represents. Defaults to
        0..N-1 if not given.
    """
    res_values = list(res_values) if res_values is not None else list(range(len(cluster_cols)))
    nodes = {}
    for col, res in zip(cluster_cols, res_values):
        for cluster_label, sub in df.groupby(col, observed=True):
            nodes[make_node_id(res, cluster_label)] = {
                "resolution": res, "cluster": cluster_label, "size": len(sub)
            }

    edges = []
    for i in range(len(cluster_cols) - 1):
        c0, c1, r0, r1 = cluster_cols[i], cluster_cols[i + 1], res_values[i], res_values[i + 1]
        flow = df.groupby([c0, c1], observed=True).size()
        for (a, b), n in flow.items():
            from_id, to_id = make_node_id(r0, a), make_node_id(r1, b)
            src_size, dst_size = nodes[from_id]["size"], nodes[to_id]["size"]
            edges.append({
                "from": from_id, "to": to_id, "n": n,
                "prop_from_parent": n / src_size if src_size else 0.0,
                "prop_into_child": n / dst_size if dst_size else 0.0,
                "core_edge": None,
            })

    return ClusterTree(resolutions=res_values, nodes=nodes, edges=edges)


# ==========================================================================
# 2. Per-node data -- fully separate from the tree
# ==========================================================================

def compute_node_composition(
    df: pd.DataFrame,
    resolution_to_column: dict,
    group_col: str,
):
    """
    Per node, what fraction of its observations fall into each category of
    group_col. Feeds the pie visual (make_pie_node_visuals).

    resolution_to_column : {resolution_value: column_name in df}. Keys must
        match the resolution values used in your tree.

    Returns
    -------
    composition : dict {node_id: np.ndarray of fractions, ordered as `groups`}
    groups : sorted list of unique group_col values (slice order & palette)
    """
    groups = sorted(df[group_col].dropna().unique().tolist())
    composition = {}
    for resolution, col in resolution_to_column.items():
        for cluster_label, sub in df.groupby(col, observed=True):
            counts = sub[group_col].value_counts()
            fracs = np.array([counts.get(g, 0) for g in groups], dtype=float)
            total = fracs.sum()
            fracs = fracs / total if total > 0 else fracs
            composition[make_node_id(resolution, cluster_label)] = fracs
    return composition, groups


def composition_from_counts(
    counts_df: pd.DataFrame,
    count_cols: list[str],
    *,
    node_id_col: str | None = None,
    resolution_col: str | None = None,
    cluster_col: str | None = None,
    group_labels: list[str] | None = None,
):
    """
    Build pie-slice fractions from counts you ALREADY have, instead of
    computing them from per-cell rows. Drop-in alternative to
    compute_node_composition: returns the same (composition, groups) pair,
    so it feeds make_pie_node_visuals unchanged.

    counts_df : one row per node, one column per pie slice (a count of
        observations -- or any non-negative weight -- for that slice).
    count_cols : the slice columns, in the order the slices should be
        drawn/colored.
    node_id_col : column already holding node ids like "0.1_0"; OR give
    resolution_col + cluster_col and ids are built for you with the same
        make_node_id() convention the tree uses.
    group_labels : optional display names for the slices (same length as
        count_cols). Defaults to the column names.

    Rows are normalized to fractions here, so raw counts and pre-computed
    proportions both work. Nodes with an all-zero/NaN row are omitted
    (plot_clustree then draws its default fallback circle for them).
    """
    if node_id_col is not None:
        ids = counts_df[node_id_col].astype(str).tolist()
    elif resolution_col is not None and cluster_col is not None:
        ids = [make_node_id(r, c) for r, c in zip(counts_df[resolution_col], counts_df[cluster_col])]
    else:
        raise ValueError("Provide node_id_col, or both resolution_col and cluster_col.")

    if len(set(ids)) != len(ids):
        dupes = sorted({i for i in ids if ids.count(i) > 1})[:5]
        raise ValueError(f"counts_df must have one row per node; duplicated ids include: {dupes}")

    groups = list(group_labels) if group_labels is not None else list(count_cols)
    if len(groups) != len(count_cols):
        raise ValueError("group_labels must be the same length as count_cols.")

    counts = np.nan_to_num(counts_df[list(count_cols)].to_numpy(dtype=float))
    if (counts < 0).any():
        raise ValueError("Slice counts must be non-negative.")

    composition = {}
    for nid, row in zip(ids, counts):
        total = row.sum()
        if total > 0:
            composition[nid] = row / total
    return composition, groups


def compute_node_values(
    df: pd.DataFrame,
    resolution_to_column: dict,
    value_col: str,
    agg: str = "mean",
):
    """
    Per node, a single aggregated scalar of value_col (e.g. mean expression,
    median QC score). Feeds the shading visual (make_shading_node_visuals).

    agg : any pandas groupby-aggregation name ("mean", "median", "sum", ...).

    Returns
    -------
    values : dict {node_id: float}
    """
    values = {}
    for resolution, col in resolution_to_column.items():
        agg_series = getattr(df.groupby(col, observed=True)[value_col], agg)()
        for cluster_label, v in agg_series.items():
            values[make_node_id(resolution, cluster_label)] = float(v)
    return values


def values_from_table(node_df: pd.DataFrame, value_col: str, *, node_id_col: str = "node_id") -> dict:
    """
    Per-node scalars straight from a one-row-per-node table (the counterpart of
    compute_node_values when you already have the aggregate). Returns
    {node_id: float} and silently omits missing/NA/non-numeric rows, so those
    nodes are drawn with the default fallback circle by plot_clustree.
    """
    vals = pd.to_numeric(node_df[value_col], errors="coerce")
    return {str(n): float(v) for n, v in zip(node_df[node_id_col], vals) if np.isfinite(v)}


def count_columns_by_prefix(df: pd.DataFrame, prefix: str, *,
                            exclude_suffixes: tuple = ("n_missing",), strip_prefix: bool = True):
    """
    Pick the slice columns for composition_from_counts by name prefix, e.g.
    count_columns_by_prefix(node_df, "depth1_label_") for every depth1_label_*
    count except depth1_label_n_missing. Returns (cols, labels), where labels
    are the column names with the prefix removed (pass as group_labels).
    """
    cols = [c for c in df.columns if c.startswith(prefix)
            and not any(c.endswith(suf) for suf in exclude_suffixes)]
    labels = [c[len(prefix):] if strip_prefix else c for c in cols]
    return cols, labels


def compute_node_distributions(
    df: pd.DataFrame,
    resolution_to_column: dict,
    value_col: str,
    bins: int = 15,
    value_range: tuple | None = None,
    normalize: str = "node",
):
    """
    Per node, a histogram of value_col across a shared set of bin edges (so
    every node's histogram is directly comparable). Feeds the distribution
    visual (make_distribution_node_visuals).

    value_range : (min, max) bin range shared across all nodes. Defaults to
        the observed min/max of value_col across the whole dataframe.
    normalize : "node" (default) scales each node's histogram so its own
        tallest bin = 1 (emphasizes shape); "global" scales every node by
        the tallest bin seen anywhere (emphasizes relative density); "none"
        leaves raw counts.

    Returns
    -------
    distributions : dict {node_id: np.ndarray of length `bins`}
    bin_edges : np.ndarray of length bins+1
    """
    all_vals = df[value_col].dropna()
    vmin, vmax = value_range if value_range is not None else (float(all_vals.min()), float(all_vals.max()))
    bin_edges = np.linspace(vmin, vmax, bins + 1)

    distributions = {}
    for resolution, col in resolution_to_column.items():
        for cluster_label, sub in df.groupby(col, observed=True):
            vals = sub[value_col].dropna().to_numpy()
            counts, _ = np.histogram(vals, bins=bin_edges)
            distributions[make_node_id(resolution, cluster_label)] = counts.astype(float)

    if normalize == "node":
        for nid, counts in distributions.items():
            m = counts.max()
            distributions[nid] = counts / m if m > 0 else counts
    elif normalize == "global":
        m = max((c.max() for c in distributions.values()), default=1.0) or 1.0
        for nid, counts in distributions.items():
            distributions[nid] = counts / m

    return distributions, bin_edges


# ==========================================================================
# 3. Node visuals -- pluggable per-node draw callables + their data
# ==========================================================================

@dataclass
class NodeVisual:
    """One node's custom visualization.

    draw          : callable draw(ax, center, radius, data) -> None.
    row           : the resolution/depth this node belongs to -- must match
                     a value in tree.resolutions.
    column        : the cluster identifier for this node -- must match the
                     "cluster" of the corresponding tree.nodes entry.
    data          : whatever payload `draw` needs.
    scale_to_size : True/False to force size-by-cluster-count for just this
                     node, overriding the plot's global `scale_node_size`.
                     None (default) defers to that global setting.
    node_id       : optional explicit tree node id. If omitted it is derived
                     from (row, column); the make_*_node_visuals builders set
                     it from the tree so matching never depends on formatting.
    """
    draw: Callable[[Any, tuple, float, Any], None]
    row: Any
    column: Any
    data: Any = None
    scale_to_size: bool | None = None
    node_id: str | None = None

    def __post_init__(self):
        # builders pass the tree's own node id; hand-built visuals fall back to
        # the (row, column) convention
        if self.node_id is None:
            self.node_id = make_node_id(self.row, self.column)


@dataclass
class LegendSpec:
    """One key/legend block to render alongside the diagram.

    kind    : "handles" (a normal matplotlib legend) or "colorbar".
    handles : list of legend handles, for kind="handles".
    cmap, norm : for kind="colorbar".
    title   : block title (legend title, or colorbar axis label).
    """
    kind: str
    handles: list | None = None
    cmap: Any = None
    norm: Any = None
    title: str = ""


# --- pie ---------------------------------------------------------------

def pie_draw_fn(colors, min_wedge_frac: float = 0.0, edgecolor="white", lw=1.2):
    """Factory: draw(ax, center, radius, data) that renders `data` (a
    fractions array, same order as `colors`) as a pie."""
    def draw(ax, center, radius, data):
        _draw_pie_node(ax, center, radius, data, colors, min_wedge_frac=min_wedge_frac,
                        edgecolor=edgecolor, lw=lw, zorder=3)
    return draw


def make_pie_node_visuals(
    tree: ClusterTree,
    composition: dict,
    groups: list,
    *,
    palette: dict | None = None,
    min_wedge_frac: float = 0.0,
    legend_title: str = "",
):
    """
    Turn a composition dict (from compute_node_composition) into a
    list[NodeVisual] of pie charts, plus a LegendSpec for the categories.
    Nodes present in `tree` but missing from `composition` are skipped
    (plot_clustree draws its default fallback circle for them).
    """
    if palette is None:
        cmap = plt.get_cmap("tab20" if len(groups) > 10 else "tab10")
        palette = {g: cmap(i % cmap.N) for i, g in enumerate(groups)}
    colors = [palette[g] for g in groups]
    draw = pie_draw_fn(colors, min_wedge_frac=min_wedge_frac)

    visuals = []
    for nid, info in tree.nodes.items():
        fracs = composition.get(nid)
        if fracs is None:
            continue
        visuals.append(NodeVisual(draw=draw, row=info["resolution"], column=info["cluster"], data=fracs, node_id=nid))

    legend_handles = [Line2D([0], [0], marker="o", color="none",
                              markerfacecolor=palette[g], markeredgecolor="white",
                              markersize=10, label=str(g)) for g in groups]
    legend_spec = LegendSpec(kind="handles", handles=legend_handles, title=legend_title)
    return visuals, palette, legend_spec


# --- shading (a single value -> solid fill color) -----------------------

def shading_draw_fn(cmap, norm, edgecolor="white", lw=1.2, show_value=False, value_fmt="{:.2f}"):
    """Factory: draw(ax, center, radius, data) that fills the node with a
    single solid color from `cmap`/`norm` applied to the scalar `data`."""
    def draw(ax, center, radius, data):
        color = cmap(norm(data))
        ax.add_patch(mpatches.Circle(center, radius, facecolor=color,
                                      edgecolor=edgecolor, linewidth=lw, zorder=3))
        if show_value:
            ax.text(center[0], center[1] + radius * 1.25, value_fmt.format(data),
                    ha="center", va="bottom", fontsize=7, zorder=6)
    return draw


def make_shading_node_visuals(
    tree: ClusterTree,
    values: dict,
    *,
    cmap=None,
    vmin: float | None = None,
    vmax: float | None = None,
    show_value: bool = False,
    legend_title: str = "",
):
    """
    Turn a values dict (from compute_node_values) into a list[NodeVisual] of
    solid-shaded circles, plus a colorbar LegendSpec.
    """
    cmap = cmap if cmap is not None else plt.get_cmap("viridis")
    # drop missing / non-finite values: those nodes fall back to the default circle
    # instead of being drawn in matplotlib's transparent "bad" color, and they
    # cannot poison the color-scale limits
    values = {k: v for k, v in values.items() if v is not None and np.isfinite(v)}
    vals = list(values.values())
    vmin = vmin if vmin is not None else (min(vals) if vals else 0.0)
    vmax = vmax if vmax is not None else (max(vals) if vals else 1.0)
    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    draw = shading_draw_fn(cmap, norm, show_value=show_value)

    visuals = []
    for nid, info in tree.nodes.items():
        v = values.get(nid)
        if v is None:
            continue
        visuals.append(NodeVisual(draw=draw, row=info["resolution"], column=info["cluster"], data=v, node_id=nid))

    legend_spec = LegendSpec(kind="colorbar", cmap=cmap, norm=norm, title=legend_title)
    return visuals, legend_spec


# --- distribution (a mini histogram) ------------------------------------

def distribution_draw_fn(color="#3366cc", edgecolor="#333333", lw=0.8):
    """Factory: draw(ax, center, radius, data) that renders `data` (a
    normalized histogram array, values in [0, 1]) as a mini bar histogram
    inscribed in the node's circle."""
    def draw(ax, center, radius, data):
        data = np.asarray(data, dtype=float)
        x, y = center
        n_bins = len(data)
        base_y = y - radius
        w = (2 * radius) / n_bins
        for i, v in enumerate(data):
            bx = x - radius + i * w
            bh = v * 2 * radius
            ax.add_patch(mpatches.Rectangle((bx, base_y), w * 0.85, bh,
                                             facecolor=color, edgecolor="none", zorder=3))
        ax.add_patch(mpatches.Circle((x, y), radius, fill=False,
                                      edgecolor=edgecolor, linewidth=lw, zorder=4))
    return draw


def make_distribution_node_visuals(
    tree: ClusterTree,
    distributions: dict,
    *,
    color: str = "#3366cc",
    legend_title: str = "",
):
    """
    Turn a distributions dict (from compute_node_distributions) into a
    list[NodeVisual] of mini histograms, plus a simple handles LegendSpec
    naming what the glyph represents.
    """
    draw = distribution_draw_fn(color=color)
    visuals = []
    for nid, info in tree.nodes.items():
        d = distributions.get(nid)
        if d is None:
            continue
        visuals.append(NodeVisual(draw=draw, row=info["resolution"], column=info["cluster"], data=d, node_id=nid))

    legend_handles = [mpatches.Patch(facecolor=color, edgecolor="none",
                                      label=legend_title or "distribution")]
    legend_spec = LegendSpec(kind="handles", handles=legend_handles, title="")
    return visuals, legend_spec


# ==========================================================================
# Layout (crossing-minimizing barycenter ordering; radius-aware, no overlap)
# ==========================================================================

def _nodes_by_resolution(tree: ClusterTree):
    by_res = {r: [] for r in tree.resolutions}
    for nid, info in tree.nodes.items():
        by_res.setdefault(info["resolution"], []).append(nid)
    return by_res


def _order_layer(nodes, labels, incoming_by_to, prev_order):
    if prev_order is None:
        return sorted(labels, key=lambda nid: -nodes[nid]["size"])
    prev_pos = {nid: i for i, nid in enumerate(prev_order)}

    def barycenter(nid):
        pairs = [(prev_pos[f], n) for f, n in incoming_by_to.get(nid, []) if f in prev_pos]
        if not pairs:
            return 1e9
        num = sum(p * n for p, n in pairs)
        den = sum(n for _, n in pairs)
        return num / den if den > 0 else 1e9

    return sorted(labels, key=lambda nid: (barycenter(nid), str(nid)))


def _node_radius(size, max_size, node_scale, scale_node_size):
    """Uniform radius (== node_scale) by default; sqrt(size)-scaled if
    scale_node_size is True. node_scale is an absolute radius in data units."""
    if scale_node_size:
        return node_scale * np.sqrt(size / max_size) if max_size else node_scale
    return node_scale


def _resolve_node_radii(nodes, visuals_by_node, node_scale, default_scale_node_size):
    """Resolve every node's actual on-screen radius, honoring per-visual
    scale_to_size overrides, BEFORE layout -- so layout can space nodes far
    enough apart to never overlap, even when a row mixes sizing modes."""
    max_size = max((v["size"] for v in nodes.values()), default=1) or 1
    radii = {}
    for nid, info in nodes.items():
        visual = visuals_by_node.get(nid)
        scale_flag = visual.scale_to_size if (visual is not None and visual.scale_to_size is not None) \
            else default_scale_node_size
        radii[nid] = _node_radius(info["size"], max_size, node_scale, scale_flag)
    return radii, max_size


def _compute_layout(tree: ClusterTree, radii: dict, *, x_gap=1.0, y_gap=1.0,
                     node_gap=0.16, orientation="vertical"):
    """Returns dict node_id -> (x, y). Within a row, nodes are packed
    edge-to-edge using their *actual* resolved radii plus `node_gap`
    padding, so mixed node sizes in the same row never overlap. Across
    rows, spacing is the fixed x_gap/y_gap (the "depth axis")."""
    by_res = _nodes_by_resolution(tree)
    incoming_by_to = defaultdict(list)
    for e in tree.edges:
        incoming_by_to[e["to"]].append((e["from"], e["n"]))

    positions = {}
    order = None
    for res_idx, res in enumerate(tree.resolutions):
        labels = by_res.get(res, [])
        order = _order_layer(tree.nodes, labels, incoming_by_to, order)

        # pack nodes edge-to-edge along the within-row axis using real radii
        cursor = 0.0
        centers = []
        for nid in order:
            r = radii[nid]
            cursor += r
            centers.append(cursor)
            cursor += r + node_gap
        total_width = cursor - node_gap if centers else 0.0
        shift = total_width / 2
        within = [c - shift for c in centers]

        for nid, w in zip(order, within):
            if orientation == "horizontal":
                positions[nid] = (res_idx * x_gap, w)
            else:  # vertical: first resolution at top, growing downward
                positions[nid] = (w, -res_idx * y_gap)
    return positions


# ==========================================================================
# Drawing primitives
# ==========================================================================

def _draw_pie_node(ax, center, radius, fracs, colors, min_wedge_frac=0.0,
                    edgecolor="white", lw=1.2, zorder=3):
    x, y = center
    fracs = np.asarray(fracs, dtype=float)

    if min_wedge_frac > 0:
        keep = fracs >= min_wedge_frac
        if keep.any():
            fracs = np.where(keep, fracs, 0.0)
            fracs = fracs / fracs.sum()
        # if *everything* falls below cutoff, skip the cutoff for this node
        # rather than draw a blank circle

    theta_start = 90.0
    for frac, color in zip(fracs, colors):
        if frac <= 0:
            continue
        theta_end = theta_start - 360.0 * frac
        wedge = mpatches.Wedge(
            (x, y), radius, theta_end, theta_start,
            facecolor=color, edgecolor=edgecolor, linewidth=lw, zorder=zorder,
        )
        ax.add_patch(wedge)
        theta_start = theta_end
    ax.add_patch(mpatches.Circle((x, y), radius, fill=False,
                                  edgecolor=edgecolor, linewidth=lw, zorder=zorder + 1))


def _default_draw_fn(color):
    """Fallback visual for a tree node with no matching NodeVisual: a flat circle."""
    def draw(ax, center, radius, data):
        ax.add_patch(mpatches.Circle(center, radius, facecolor=color,
                                      edgecolor="white", linewidth=1.2, zorder=3))
    return draw


def _draw_edge(ax, p0, r0, p1, r1, lw, color, alpha, orientation="vertical", zorder=1):
    x0, y0 = p0
    x1, y1 = p1
    if orientation == "horizontal":
        x0b, y0b = x0 + r0, y0
        x1b, y1b = x1 - r1, y1
        mx = (x0b + x1b) / 2
        verts = [(x0b, y0b), (mx, y0b), (mx, y1b), (x1b, y1b)]
    else:
        x0b, y0b = x0, y0 - r0
        x1b, y1b = x1, y1 + r1
        my = (y0b + y1b) / 2
        verts = [(x0b, y0b), (x0b, my), (x1b, my), (x1b, y1b)]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]
    path = Path(verts, codes)
    patch = mpatches.PathPatch(
        path, facecolor="none", edgecolor=color, lw=lw, alpha=alpha, zorder=zorder,
        capstyle="round",
    )
    ax.add_patch(patch)


def _render_legends(ax, specs: list):
    """Stack any number of LegendSpec blocks (handles-legends and/or
    colorbars) down the right margin without overlapping."""
    specs = [s for s in specs if s is not None]
    if not specs:
        return
    fig = ax.figure
    margin = 0.06   # keep the topmost/bottommost legend titles from clipping at the axes edge
    usable = 1.0 - 2 * margin
    # weight each block by its rough vertical footprint (a colorbar is compact; a handles
    # legend needs roughly one row per entry plus its title) so a long categorical legend
    # doesn't get squeezed into the same slot height as a two-line colorbar
    weights = [2.2 if s.kind == "colorbar" else 1.2 + len(s.handles or []) for s in specs]
    total_w = sum(weights) or 1.0
    slots = [usable * w / total_w for w in weights]

    handle_legends = []
    y_cursor = 1.0 - margin
    for spec, slot in zip(specs, slots):
        y_top = y_cursor
        y_center = y_top - slot / 2
        y_cursor -= slot
        if spec.kind == "handles":
            leg = ax.legend(handles=spec.handles, title=spec.title or None, loc="center left",
                             bbox_to_anchor=(1.05, y_center), frameon=False)
            handle_legends.append(leg)
        elif spec.kind == "colorbar":
            cax = ax.inset_axes([1.05, y_center - slot * 0.32, 0.035, slot * 0.64],
                                 transform=ax.transAxes)
            sm = plt.cm.ScalarMappable(cmap=spec.cmap, norm=spec.norm)
            sm.set_array([])
            cb = fig.colorbar(sm, cax=cax)
            cb.ax.set_ylabel(spec.title, fontsize=9)
    # ax.legend() only keeps the most recently created legend as "the"
    # active one; re-attach the earlier ones as separate artists so all
    # handles-based legends stay visible simultaneously.
    for leg in handle_legends[:-1]:
        ax.add_artist(leg)


# ==========================================================================
# 4. Drawing entry point -- generic, knows nothing about pies/shading/etc
# ==========================================================================

def plot_clustree(
    tree: ClusterTree,
    node_visuals: list[NodeVisual],
    *,
    min_edge_frac: float = 0.05,
    min_node_size: int | None = 1,
    scale_node_size: bool = False,
    max_edge_lw: float = 8.0,
    min_edge_lw: float = 0.8,
    node_scale: float = 0.42,
    node_gap: float = 0.16,
    x_gap: float = 1.0,
    y_gap: float = 1.0,
    figsize: tuple = (10, 8),
    orientation: str = "vertical",
    res_labels: list[str] | None = None,
    show_cluster_labels: bool = True,
    label_fn: Callable[[str, dict], str | None] | None = None,
    label_fontsize: float = 8,
    show_axes: bool = True,
    xlabel: str | None = None,
    ylabel: str | None = None,
    edge_color: str = "#888888",
    default_node_color: str = "#cccccc",
    legend_specs: list[LegendSpec] | None = None,
    ax=None,
    start_resolution=None,
    start_line_kw: dict | None = None,
    highlight_nodes=None,
    highlight_color: str = "#D55E00",
    highlight_lw: float = 2.5,
):
    """
    Draw a clustree-style diagram. This function performs NO tree
    computation and knows nothing about how any individual node is
    rendered -- both are supplied already built:

        tree          <- build_tree_from_edge_table(edge_df)
                          or build_tree_from_observations(df, cluster_cols)
        node_visuals  <- a list[NodeVisual]; can freely mix visuals built by
                          make_pie_node_visuals, make_shading_node_visuals,
                          make_distribution_node_visuals, and/or your own
                          custom draw callables in the same list.

    Each tree node is matched to a NodeVisual by (row, column) == (that
    node's resolution, cluster); a node with no matching visual is drawn
    with a flat `default_node_color` circle instead of raising.

    Parameters
    ----------
    min_edge_frac : hide edges below this parent-relative flow fraction.
        Uses the edge's own `prop_from_parent` field when present; falls
        back to n / source_size if that field is missing/NaN.
    min_node_size : if set, drop clusters with fewer than this many
        observations entirely (node + its edges). Defaults to 1, which
        only drops truly empty (0-cell) nodes; pass None to disable.
    scale_node_size : global default for whether node radius scales with
        sqrt(cluster size). Default False (uniform radius everywhere).
        Overridden per-node by that NodeVisual's `scale_to_size`.
    max_edge_lw : linewidth of the single largest edge.
    min_edge_lw : linewidth floor applied to every visible edge, so edges
        carrying very few cells stay visible rather than vanishing.
    node_scale : the (uniform-case) node radius, in data units.
    node_gap : minimum gap left between adjacent node edges within a row,
        in the same data units as node_scale. Layout packs nodes using
        their *actual* resolved radii (honoring per-node scale_to_size
        overrides), so mixed-size rows never overlap.
    orientation : "vertical" (default, top->bottom) or "horizontal" (left->right).
    res_labels : optional display labels for each resolution (defaults to
        the resolution values in `tree.resolutions`).
    show_cluster_labels : annotate each node with its cluster id.
    label_fn : optional callable(node_id, info) -> str | None giving each
        node's label text (info has resolution, cluster, size, node_type).
        Return None/"" to leave a node unlabeled. Defaults to str(cluster);
        useful when cluster is a long annotation name, e.g.
        lambda nid, info: info["cluster"].split("_")[1] if info["node_type"] == "annotation" else info["cluster"]
    label_fontsize : font size of those labels.
    show_axes : draw a real resolution axis (ticks + labels).
    xlabel, ylabel : optional axis titles (defaults based on orientation).
    start_resolution : draw a dashed line across the resolution axis at
        this resolution (e.g. the chosen starting resolution).
    highlight_nodes : node ids to ring with `highlight_color` (e.g. the
        nodes chosen as the final annotations).
    legend_specs : list of LegendSpec (e.g. one per visualization type used)
        stacked down the right margin. Each `make_*_node_visuals` builder
        returns a ready-made LegendSpec for this.
    """
    nodes = tree.nodes
    edges = tree.edges

    if min_node_size is not None:
        nodes = {nid: v for nid, v in nodes.items() if v["size"] >= min_node_size}
        edges = [e for e in edges if e["from"] in nodes and e["to"] in nodes]

    filtered_tree = ClusterTree(resolutions=tree.resolutions, nodes=nodes, edges=edges)
    visuals_by_node = {v.node_id: v for v in node_visuals}

    radii, max_size = _resolve_node_radii(nodes, visuals_by_node, node_scale, scale_node_size)
    positions = _compute_layout(filtered_tree, radii, x_gap=x_gap, y_gap=y_gap,
                                 node_gap=node_gap, orientation=orientation)

    default_draw = _default_draw_fn(default_node_color)
    max_n = max((e["n"] for e in edges), default=1) or 1

    created_fig = ax is None
    if created_fig:
        fig, ax = plt.subplots(figsize=figsize)

    # --- edges first (so nodes draw on top) ---
    for e in edges:
        frac = e.get("prop_from_parent")
        if frac is None or (isinstance(frac, float) and np.isnan(frac)):
            src_size = nodes[e["from"]]["size"]
            frac = e["n"] / src_size if src_size else 0.0
        if frac < min_edge_frac:
            continue
        p0, p1 = positions[e["from"]], positions[e["to"]]
        r0, r1 = radii[e["from"]], radii[e["to"]]
        lw = max(min_edge_lw, max_edge_lw * np.sqrt(e["n"] / max_n))
        _draw_edge(ax, p0, r0, p1, r1, lw=lw, color=edge_color, alpha=0.55,
                   orientation=orientation)

    # --- nodes ---
    for nid, info in nodes.items():
        center = positions[nid]
        radius = radii[nid]
        visual = visuals_by_node.get(nid)
        if visual is not None:
            visual.draw(ax, center, radius, visual.data)
        else:
            default_draw(ax, center, radius, None)
        if show_cluster_labels:
            text = label_fn(nid, info) if label_fn is not None else str(info["cluster"])
            if text:
                ax.text(center[0], center[1], text, ha="center", va="center",
                        fontsize=label_fontsize, zorder=5, color="black")

    # --- chosen nodes: an outline ring around each ---
    for nid in (highlight_nodes or []):
        if nid in positions:
            ax.add_patch(plt.Circle(positions[nid], radii[nid] * 1.18, fill=False,
                                    ec=highlight_color, lw=highlight_lw, zorder=6))

    # --- starting resolution: a line across the resolution axis ---
    if start_resolution is not None:
        res_idx = [_fmt_res(r) for r in tree.resolutions].index(_fmt_res(start_resolution))
        kw = {"color": "#444444", "ls": "--", "lw": 1.2, "zorder": 0}
        kw.update(start_line_kw or {})
        if orientation == "horizontal":
            ax.axvline(res_idx * x_gap, **kw)
        else:
            ax.axhline(-res_idx * y_gap, **kw)

    # --- resolution axis: real ticks/labels ---
    labels = res_labels if res_labels is not None else [_fmt_res(r) for r in tree.resolutions]
    res_coord = {"horizontal": "x", "vertical": "y"}[orientation]
    if res_coord == "x":
        tick_positions = [i * x_gap for i in range(len(tree.resolutions))]
    else:
        tick_positions = [-i * y_gap for i in range(len(tree.resolutions))]

    pad = node_scale * 2.5
    xs_all = [p[0] for p in positions.values()] or [0]
    ys_all = [p[1] for p in positions.values()] or [0]

    if show_axes:
        if res_coord == "x":
            ax.set_xticks(tick_positions)
            ax.set_xticklabels(labels, fontsize=11, fontweight="bold")
            ax.set_yticks([])
            ax.set_xlabel(xlabel if xlabel is not None else "Resolution", fontsize=11)
            if ylabel:
                ax.set_ylabel(ylabel, fontsize=11)
            ax.spines[["left", "right", "top"]].set_visible(False)
            ax.tick_params(axis="x", length=0, pad=10)
            ax.tick_params(axis="y", left=False, labelleft=False)
        else:
            ax.set_yticks(tick_positions)
            ax.set_yticklabels(labels, fontsize=11, fontweight="bold")
            ax.set_xticks([])
            ax.set_ylabel(ylabel if ylabel is not None else "Resolution", fontsize=11)
            if xlabel:
                ax.set_xlabel(xlabel, fontsize=11)
            ax.spines[["top", "bottom", "right"]].set_visible(False)
            ax.tick_params(axis="y", length=0, pad=10)
            ax.tick_params(axis="x", bottom=False, labelbottom=False)
    else:
        ax.axis("off")

    _render_legends(ax, legend_specs or [])

    ax.set_xlim(min(xs_all) - pad, max(xs_all) + pad)
    ax.set_ylim(min(ys_all) - pad, max(ys_all) + pad)
    ax.set_aspect("equal")

    if created_fig:
        fig.tight_layout()
        return fig, ax
    return ax