#!/usr/bin/env python3
"""Interactive 3D sender->receiver plot (Plotly) for 3DComFlow BRCA_5 results.
Same data, top-% filter and z expansion as plot_spatial_direction_3D.ipynb,
but arrowheads are solid 3D cones at the receiver so direction is readable from any angle."""
import argparse, os
import numpy as np, pandas as pd, anndata
from scipy import sparse
import plotly.graph_objects as go
import matplotlib.pyplot as plt
import numpy as np
import colorsys
import matplotlib.colors as mcolors
import matplotlib as mpl
import os.path as osp
import sys
import matplotlib

# for loading DLPFC12 data
def load_DLPFC(root_dir='../benchmarking_data/DLPFC12', section_id='151507'):
    # 151507, ..., 151676 
    # 12 in total, 7 layers
    # 151507: n_obs × n_vars = 4221 × 33538
    ad = sc.read_visium(path=os.path.join(root_dir, section_id), count_file=section_id+'_filtered_feature_bc_matrix.h5')
    ad.var_names_make_unique()

    gt_dir = os.path.join(root_dir, section_id, 'gt')
    gt_df = pd.read_csv(os.path.join(gt_dir, 'tissue_positions_list_GTs.txt'), sep=',', header=None, index_col=0)
    ad.obs['original_clusters'] = gt_df.loc[:, 6]
    keep_bcs = ad.obs.dropna().index
    ad = ad[keep_bcs].copy()
    ad.obs['original_clusters'] = ad.obs['original_clusters'].astype(int).astype(str)
    print("spot num", ad)
    return ad

p = argparse.ArgumentParser()

# # # BRCA_5
# dataname = "BRCA_5"
# datanamefile = "BRCA_5_3D"
# datanamefile = "BRCA_5_3D_GT"
# p.add_argument("--lr", default="APOE-TREM2")
# p.add_argument("--head_color", default="black")
# spotsize = 2
# # p.add_argument("--out", default="/maiziezhou_lab3/jiting/viz3d")
# p.add_argument("--out", default="/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/analysis/output/spaitalDirection_3D")
# p.add_argument("--top", type=float, default=0.05, help="fraction of strongest edges to keep")
# p.add_argument("--zgap", type=float, default=40, help="z expansion factor (notebook uses 40)")
# # H5AD = ("/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/LOT_CCC_0903_25/"
# #         "result/BRCA_5_3D/0_3_adata.h5ad")
# H5AD = ("/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/LOT_CCC_0903_25/"
#         "result/BRCA_5_3D_GT/0_3_adata.h5ad")
# opacityRate=1
# color_key = "Celltype"
# slice_key = "slice"
# COLORS = {
#     "Tumor_cell": "#D73027", "Epithelial_cell": "#C51B8A", "B_cell": "#377EB8",
#     "T_cell": "#4DAF4A", "Macrophage": "#FF7F00", "Fibroblast": "#984EA3",
#     "Endothelial_cell": "#17BECF",
# }
# ad = anndata.read_h5ad(H5AD)

# # # SpatialZ SNI imputed 3D
# # dataname = "SpatialZ Interpolated Sham"
# # datanamefile = "SpatialZ_Sham_imputed3D"
# # H5AD = ("/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/LOT_CCC_0903_25/result/spatialZ_painControl/"
# #         "spatialZ_Sham_Tangram_impute_adata.h5ad")
# # opacityRate=0.7
# dataname = "SpatialZ Interpolated SNI"
# datanamefile = "SpatialZ_SNI_imputed3D"
# H5AD = ("/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/LOT_CCC_0903_25/result/spatialZ_painControl/"
#         "spatialZ_SNI_Tangram_impute_adata.h5ad")
# opacityRate=0.75
# p.add_argument("--lr", default="Jag2-Notch2")
# spotsize = 3
# p.add_argument("--out", default="/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/analysis/output/spaitalDirection_3D")
# p.add_argument("--head_color", default="grey")
# p.add_argument("--top", type=float, default=0.01, help="fraction of strongest edges to keep")
# # p.add_argument("--top", type=float, default=0.05, help="fraction of strongest edges to keep")
# p.add_argument("--zgap", type=float, default=7, help="z expansion factor (notebook uses 40)")
# p.add_argument("--sender", nargs="+", default=["DH-ex-Cpne4"],
#                help="sender cell type(s) (values of color_key) to keep; omit to use all senders")
# p.add_argument("--receiver", nargs="+", default=["DH-ex-Sox5/Tac1"],
#                help="receiver cell type(s) (values of color_key) to keep; omit to use all receivers") #Turning a filter off: default=None, default="None" or default="All" all mean no filter on that side. 
# color_key = 'slice_id' 
# slice_key = 'slice_id' 
# ad = anndata.read_h5ad(H5AD)
# slicenames = ad.obs[slice_key]
# # Sort numerically when possible; otherwise sort as text.
# slice_ids = slicenames.dropna().unique()
# cmap = plt.get_cmap("viridis")  # Try "plasma", "coolwarm", or "turbo"
# positions = np.linspace(0, 1, len(slice_ids)) if len(slice_ids) > 1 else [0.5]
# ## very different color mapping for slices
# # golden_angle = 0.61803398875
# # COLORS = {
# #     slice_id: mcolors.to_hex(
# #         colorsys.hsv_to_rgb((i * golden_angle) % 1, 0.85, 0.90)
# #     )
# #     for i, slice_id in enumerate(slice_ids)
# # }
# color_key = 'cell_type'
# ## get the color list for CTs
# celltype_key = "voting"
# slice_names = ["0722_SNI_B41_M3_L_L", "0722_Sham_BL6_M3_L_L"]
# all_celltypes = []
# all_counts = []
# for slice_name in slice_names:
#     input_dir = "/maiziezhou_lab/Datasets/ST_datasets/SNI_merged_0917"
#     adata = anndata.read_h5ad(osp.join(input_dir, slice_name+"_Tangram_impute.h5ad"))
#     adata.obsm["spatial"] = adata.obs[["center_x", "center_y"]].to_numpy()
#     counts = adata.obs[celltype_key].value_counts()
#     counts.name = slice_name
#     all_counts.append(counts)

#     all_celltypes.extend(adata.obs[celltype_key].unique())
# all_celltypes = sorted(set(all_celltypes))
# # put Unknown last
# if "Unknown" in all_celltypes:
#     all_celltypes = [ct for ct in all_celltypes if ct != "Unknown"] + ["Unknown"]
# # Color by cell family: each family gets its own hue range, members get shades
# # within it (in alphabetical order), so the families read as blocks in the legend.
# import re
# FAMILIES = [  # (regex, colormap, (lightest, darkest) position within the colormap)
#     (r"^DH-ex",                          "YlOrRd",  (0.45, 1.00)),
#     (r"^DH-in",                          "Blues",   (0.50, 1.00)),
#     (r"^(MV|M|DM)-ex",                   "YlGn",    (0.50, 1.00)),
#     (r"^(MV|M)-in",                      "BuGn",    (0.50, 1.00)),
#     (r"motoneuron|cholinergic",          "Purples", (0.60, 1.00)),
#     (r"astrocyte|oligodendro|microglia", "Greys",   (0.35, 0.85)),
#     (r"endothelial|pericyte|meninges",   "PuRd",    (0.55, 0.95)),
# ]
# # include every cell type actually plotted, not just those in the slice files above
# all_celltypes = sorted(set(all_celltypes) | set(ad.obs[color_key].astype(str).unique()))
# celltype_colors = {}
# for pat, cm, (lo_, hi_) in FAMILIES:
#     members = [ct for ct in all_celltypes if re.search(pat, ct) and ct not in celltype_colors]
#     for t, ct in zip(np.linspace(lo_, hi_, max(len(members), 1)), members):
#         celltype_colors[ct] = mpl.colors.to_hex(plt.get_cmap(cm)(t))
# unmatched = [ct for ct in all_celltypes if ct not in celltype_colors and ct != "Unknown"]
# if unmatched:
#     print("cell types not in any family (drawn grey):", unmatched)
# for ct in all_celltypes:  # anything unmatched, incl. Unknown
#     celltype_colors.setdefault(ct, "#BDBDBD")
# COLORS = celltype_colors
    
# # FEAST 3D
# dataname = "E15.5"
# datanamefile = "FEAST_E15.5"
# p.add_argument("--lr", default="Wnt7b-Fzd1") #E15.5
# spotsize = 2
# H5AD = ("/maiziezhou_lab3/manfeifei/0Projects/FEAST/ComFlow/result/FEAST_3D/E15.5_adata.h5ad")
# p.add_argument("--head_color", default="black")
# # dataname = "E18.5"
# # datanamefile = "FEAST_E18.5"
# # p.add_argument("--lr", default="Wnt7a-Lrp6") #E18.5
# # H5AD = ("/maiziezhou_lab3/manfeifei/0Projects/FEAST/ComFlow/result/FEAST_3D/E18.5_adata.h5ad")
# opacityRate=1
# p.add_argument("--out", default="/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/analysis/output/spaitalDirection_3D")
# p.add_argument("--top", type=float, default=0.07, help="fraction of strongest edges to keep")
# # p.add_argument("--top", type=float, default=0.05, help="fraction of strongest edges to keep")
# p.add_argument("--zgap", type=float, default=1.5, help="z expansion factor (notebook uses 40)")
# color_key = 'slice_id' 
# slice_key = 'slice_id' 

# ad = anndata.read_h5ad(H5AD)
# slicenames = ad.obs[slice_key]
# # Sort numerically when possible; otherwise sort as text.
# slice_ids = slicenames.dropna().unique()
# cmap = plt.get_cmap("viridis")  # Try "plasma", "coolwarm", or "turbo"
# positions = np.linspace(0, 1, len(slice_ids)) if len(slice_ids) > 1 else [0.5]
# ## gradient color mapping for slices
# # COLORS = {
# #     slice_id: plt.matplotlib.colors.to_hex(cmap(position))
# #     for slice_id, position in zip(slice_ids, positions)
# # }

# ## very different color mapping for slices
# golden_angle = 0.61803398875
# COLORS = {
#     slice_id: mcolors.to_hex(
#         colorsys.hsv_to_rgb((i * golden_angle) % 1, 0.85, 0.90)
#     )
#     for i, slice_id in enumerate(slice_ids)
# }

# # DLPFC 3D
dataname = "DLPFC"
datanamefile = "DLPFC_3D"
p.add_argument("--lr", default="NFASC-CNTN1")
p.add_argument("--head_color", default="black")
spotsize = 6
p.add_argument("--out", default="/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/analysis/output/spaitalDirection_3D")
p.add_argument("--top", type=float, default=0.01, help="fraction of strongest edges to keep")
p.add_argument("--zgap", type=float, default=2000, help="z expansion factor (notebook uses 40)")

H5AD = ("/maiziezhou_lab/manfeifei/0Projects/localOT/ComFlow/LOT_CCC_0903_25/"
        "result/DLPFC_3D/73_76_adata.h5ad")
opacityRate=1
color_key = 'Ground Truth'
slice_key = "slice"
tem = '151673'
in_= '/home/xiem6/0Data/DLPFC12'
slice1 = load_DLPFC(root_dir=in_, section_id=tem)
cmap = []
for e in plt.get_cmap('tab10').colors:
    cmap.append(matplotlib.colors.rgb2hex(e))
COLORS = dict(zip(sorted(np.unique(slice1.obs['original_clusters'])), cmap))
ad = anndata.read_h5ad(H5AD)
coords = np.asarray(ad.obsm["spatial"], dtype=float).copy()
layer_map = {0: 0, 10: 1, 310: 2, 320: 3} # change here just for better visualization
coords[:, 2] = [layer_map[z] for z in coords[:, 2]]
ad.obsm["spatial"] = coords
p.add_argument("--sender", nargs="+", default=["0"],
               help="sender cell type(s) (values of color_key) to keep; omit to use all senders")
p.add_argument("--receiver", nargs="+", default=["0"], 
               help="receiver cell type(s) (values of color_key) to keep; omit to use all receivers") #"None"



p.add_argument("--head", type=float, default=0.015, help="arrowhead length as fraction of largest axis range")
p.add_argument("--max_edges", type=int, default=20000)
a = p.parse_args()

def _ct_list(v):
    """Normalize --sender/--receiver: a string default -> [string];
    None / [] / "None" / "All" -> None (no filter)."""
    if v is None:
        return None
    if isinstance(v, str):
        v = [v]
    v = [str(x) for x in v if str(x).lower() not in ("none", "all", "")]
    return v or None


a.sender, a.receiver = _ct_list(a.sender), _ct_list(a.receiver)

KEY = f"comflow-User_db-{a.lr}"
if KEY not in ad.obsp:
    raise SystemExit(f"{KEY} not in obsp. Available: {[k for k in ad.obsp.keys() if k.startswith('comflow')][:30]}")
coords = np.asarray(ad.obsm["spatial"], dtype=float).copy()
coords[:, 2] *= a.zgap
celltype = ad.obs[color_key].astype(str).to_numpy().astype(object)
slices = (ad.obs[slice_key].astype(str).to_numpy() if slice_key in ad.obs
          else ad.obs_names.str.split("-").str[-1].to_numpy()).astype(object)
names = ad.obs_names.to_numpy().astype(object)

# rows = senders, cols = receivers (same convention as the notebook)
M = sparse.coo_matrix(ad.obsp[KEY])
pos = M.data > 0
s, r, w = M.row[pos], M.col[pos], M.data[pos]

# Optional sender / receiver cell-type filter (applied before the top-% threshold,
# so "top X%" is relative to the selected sender->receiver pairs)
_all_ct = set(pd.unique(celltype))
for _opt, _vals in (("--sender", a.sender), ("--receiver", a.receiver)):
    if _vals:
        _bad = [v for v in _vals if v not in _all_ct]
        if _bad:
            raise SystemExit(f"{_opt} {_bad} not found in obs['{color_key}']. "
                             f"Available: {sorted(_all_ct)}")
if a.sender:
    k = np.isin(celltype[s], a.sender)
    s, r, w = s[k], r[k], w[k]
if a.receiver:
    k = np.isin(celltype[r], a.receiver)
    s, r, w = s[k], r[k], w[k]
if len(w) == 0:
    raise SystemExit(f"No positive edges for sender={a.sender} -> receiver={a.receiver}")
sender_lbl = "+".join(a.sender) if a.sender else "All"
receiver_lbl = "+".join(a.receiver) if a.receiver else "All"
print(f"sender: {sender_lbl} -> receiver: {receiver_lbl}: {len(w)} positive edges")

# Totals across all positive edges (after cell-type filter), before top-percent filtering
same_all = slices[s] == slices[r]
total_within = int(np.count_nonzero(same_all))
total_across = int(np.count_nonzero(~same_all))

thr = np.quantile(w, 1 - a.top)
k = w >= thr
s, r, w = s[k], r[k], w[k]
self_loop = s == r
print(f"{len(w)} edges in top {a.top*100:g}% (threshold {thr:.4g}); "
      f"dropping {self_loop.sum()} self-loops (zero length, not drawable)")
s, r, w = s[~self_loop], r[~self_loop], w[~self_loop]
if len(w) > a.max_edges:
    k = np.argsort(w)[-a.max_edges:]
    s, r, w = s[k], r[k], w[k]
    print(f"capped to the {a.max_edges} strongest edges")
cmin, cmax = float(w.min()), float(w.max())
span = np.ptp(coords, axis=0).max()


def arrowheads(idx, group):
    """Solid hexagonal cone per edge, tip exactly on the receiver cell."""
    P0, P1 = coords[s[idx]], coords[r[idx]]
    d = P1 - P0
    length = np.linalg.norm(d, axis=1, keepdims=True)
    d = d / length
    L = np.minimum(a.head * span, 0.4 * length)
    R = 0.35 * L
    ref = np.where(np.abs(d[:, [2]]) > 0.9, [[1.0, 0, 0]], [[0, 0, 1.0]])
    e1 = np.cross(d, ref)
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(d, e1)
    nseg = 6
    th = np.linspace(0, 2 * np.pi, nseg, endpoint=False)
    ring = (P1 - L * d)[:, None, :] + R[:, :, None] * (
        np.cos(th)[None, :, None] * e1[:, None, :] + np.sin(th)[None, :, None] * e2[:, None, :])
    V = np.concatenate([P1[:, None, :], ring], axis=1).reshape(-1, 3)
    tri = np.array([(0, 1 + j, 1 + (j + 1) % nseg) for j in range(nseg)]
                   + [(1, 1 + j, 2 + j) for j in range(1, nseg - 1)])
    F = (tri[None] + (np.arange(len(idx)) * (nseg + 1))[:, None, None]).reshape(-1, 3)
    return go.Mesh3d(x=V[:, 0], y=V[:, 1], z=V[:, 2], i=F[:, 0], j=F[:, 1], k=F[:, 2],
                     color=a.head_color, flatshading=True, hoverinfo="skip",
                     legendgroup=group, showlegend=False)


def edge_lines(idx, name, group, showscale):
    S, Rc = s[idx], r[idx]
    n = len(idx)
    xyz = np.full((n * 3, 3), np.nan)
    xyz[0::3], xyz[1::3] = coords[S], coords[Rc]
    info = (pd.Series(celltype[S]) + " (" + pd.Series(slices[S]) + ") → "
            + pd.Series(celltype[Rc]) + " (" + pd.Series(slices[Rc]) + ")<br>"
            + pd.Series(names[S]) + " → " + pd.Series(names[Rc])
            + "<br>strength = " + pd.Series(w[idx]).map("{:.4g}".format)).to_numpy().astype(object)
    text = np.full(n * 3, "", dtype=object)
    text[0::3] = "SENDER end<br>" + info
    text[1::3] = "RECEIVER end<br>" + info
    # return go.Scatter3d(
    #     x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2], mode="lines", name=f"{name} (n={n})",
    #     legendgroup=group, text=text, hoverinfo="text",
    #     line=dict(color=np.repeat(w[idx], 3), colorscale="Viridis", cmin=cmin, cmax=cmax,
    #               width=3, showscale=showscale,
    #               colorbar=dict(title="Communication<br>Strength", x=1.02, len=0.6)))
    
    ## opacity=0.5: opacity of edges
    return go.Scatter3d(
        x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2], mode="lines", opacity=opacityRate,name=f"{name}",
        legendgroup=group, text=text, hoverinfo="text",
        line=dict(color=np.repeat(w[idx], 3), colorscale="Viridis", cmin=cmin, cmax=cmax,
                  width=3, showscale=showscale,
                  colorbar=dict(title="Communication<br>Strength", x=1.02, len=0.6)))


fig = go.Figure()
for ctp in sorted(pd.unique(celltype)):
    m = celltype == ctp
    fig.add_trace(go.Scatter3d(
        x=coords[m, 0], y=coords[m, 1], z=coords[m, 2], mode="markers", name=ctp,
        marker=dict(size=spotsize, color=COLORS.get(ctp, "#999999"), opacity=0.35), #size here controls the spot/cell size
        text=names[m] + "<br>" + ctp + " | " + slices[m], hoverinfo="text"))

# same = slices[s] == slices[r]
# first = True
# for mask, name, group in [(same, "Within-slice edges", "within"),
#                           (~same, "Cross-slice edges", "across")]:
#     idx = np.nonzero(mask)[0]
#     if len(idx) == 0:
#         continue
#     fig.add_trace(edge_lines(idx, name, group, showscale=first))
#     fig.add_trace(arrowheads(idx, group))
#     first = False

same = slices[s] == slices[r]
first = True
edge_groups = [
    # (same, "Within-slice Edges", "within", total_within),
    # (~same, "Cross-slice Edges", "across", total_across),
    (same, "Within-slice", "within", total_within),
    (~same, "Cross-slice", "across", total_across),
]
for mask, name, group, total in edge_groups:
    idx = np.nonzero(mask)[0]
    if len(idx) == 0:
        continue

    # label = f"{name} ({len(idx)} Shown, {total} Total)"
    # label = f"{name}\n({len(idx)} Shown, {total} Total)"
    label = f"{name}\n({len(idx)}/{total})"
    fig.add_trace(edge_lines(idx, label, group, showscale=first))
    fig.add_trace(arrowheads(idx, group))
    first = False
    
cams = {
    "Default": dict(eye=dict(x=-1.4, y=-1.4, z=0.9), up=dict(x=0, y=0, z=1)),
    "Side X–Z": dict(eye=dict(x=0, y=-2.3, z=0.1), up=dict(x=0, y=0, z=1)),
    "Side Y–Z": dict(eye=dict(x=2.3, y=0, z=0.1), up=dict(x=0, y=0, z=1)),
    "Top": dict(eye=dict(x=0, y=0, z=2.5), up=dict(x=0, y=1, z=0)),
}
fig.update_layout(
    title=(
        f"3DComFlow: {dataname}"
        f"<br>{a.lr} — Top {a.top * 100:g}% Signals (Arrowhead = Receiver)"
        + (f"<br>Sender: {sender_lbl} → Receiver: {receiver_lbl}"
           if (a.sender or a.receiver) else "")
    ),
    # title=f"3DComFlow: {dataname} {a.lr} — Top {a.top*100:g}% Signals "
    #       f"(Arrowhead = Receiver)",
    # title=f"3DComFlow: {dataname} {a.lr} — top {a.top*100:g}% Signals "
    #       f"(Arrowhead = Receiver; drag to rotate, click legend to toggle)",
    template="plotly_white", height=900,
    font=dict(family="Arial"), hoverlabel=dict(font_family="Arial"),
    legend=dict(itemsizing="constant", x=0, y=0.95),
    # scene=dict(aspectmode="data", xaxis_title="X", yaxis_title="Y",
    #            zaxis_title=f"Z (×{a.zgap:g})", camera=cams["Default"]),
    #keep the axes titles but hide only the box/frame
    scene=dict(
        aspectmode="data",
        xaxis=dict(visible=False),
        yaxis=dict(visible=False),
        zaxis=dict(visible=False),
        camera=cams["Default"],
    ),
    updatemenus=[dict(type="buttons", direction="right", x=0.5, xanchor="center", y=1.02,
                      buttons=[dict(label=k, method="relayout", args=[{"scene.camera": v}])
                               for k, v in cams.items()])],
)
os.makedirs(a.out, exist_ok=True)
_ct_tag = ""
if a.sender or a.receiver:
    _ct_tag = "_" + "".join(c if c.isalnum() or c in "+-" else "_"
                            for c in f"{sender_lbl}-to-{receiver_lbl}")
out = os.path.join(a.out, f"{datanamefile}_{a.lr}{_ct_tag}_top{a.top*100:g}pct_3D.html")
base_name = os.path.splitext(os.path.basename(out))[0]
pdf_out = os.path.join(a.out, f"{base_name}_editable.pdf")
svg_out = os.path.join(a.out, f"{base_name}_editable.svg")

# ---------------------------------------------------------------------------
# Illustrator-editable export.
# Plotly ALWAYS rasterizes 3D (WebGL) scenes in PDF/SVG exports, so the cells and
# arrows would be a single non-editable bitmap. Instead, we project the 3D view
# through the camera into a 2D figure made of real vector paths (points, lines,
# arrowhead polygons, text), which Illustrator can edit object by object.
# The same projection is done in the HTML (JS below) for the *current* view.
# ---------------------------------------------------------------------------
N_COLOR_BINS = 16           # 2D lines can't have per-segment color -> bin by strength
LEGEND_ROW_PX = 22          # vertical space per legend entry in the static export


def _viridis(t):
    return mpl.colors.to_hex(plt.get_cmap("viridis")(float(np.clip(t, 0, 1))))


def project(P, camera, aspect, lo, rng):
    """Perspective projection matching Plotly's scene camera (eye/center/up are in
    normalized scene units, where the data box spans aspectratio and is centered at 0)."""
    Q = ((P - lo) / rng - 0.5) * aspect
    eye = np.array([camera["eye"][k] for k in "xyz"], float)
    ctr = np.array([camera.get("center", {}).get(k, 0.0) for k in "xyz"], float)
    up = np.array([camera["up"][k] for k in "xyz"], float)
    f = ctr - eye; f /= np.linalg.norm(f)
    rt = np.cross(f, up); rt /= np.linalg.norm(rt)
    tu = np.cross(rt, f)
    v = Q - eye
    depth = v @ f
    return np.c_[(v @ rt) / depth, (v @ tu) / depth], depth


def build_vector_figure(camera, aspect, hidden=()):
    lo = coords.min(axis=0)
    rng = np.where(np.ptp(coords, axis=0) > 0, np.ptp(coords, axis=0), 1.0)
    P2, depth = project(coords, camera, aspect, lo, rng)
    f2 = go.Figure()

    # cells, one trace per cell type (each becomes its own legend entry / layer)
    ct_names = sorted(pd.unique(celltype))
    for ctp in ct_names:
        if ctp in hidden:
            continue
        m = np.nonzero(celltype == ctp)[0]
        m = m[np.argsort(-depth[m])]  # far first
        f2.add_trace(go.Scatter(
            x=P2[m, 0], y=P2[m, 1], mode="markers", name=ctp,
            marker=dict(size=spotsize * 2, color=COLORS.get(ctp, "#999999"),
                        opacity=0.35, line=dict(width=0))))

    # edges binned by strength + arrowhead triangles
    bins = np.linspace(cmin, cmax, N_COLOR_BINS + 1)
    for mask, name, group, total in edge_groups:
        idx = np.nonzero(mask)[0]
        if len(idx) == 0 or group in hidden:
            continue
        b = np.clip(np.digitize(w[idx], bins) - 1, 0, N_COLOR_BINS - 1)
        mid_col = _viridis(0.5)
        f2.add_trace(go.Scatter(x=[None], y=[None], mode="lines", name=f"{name} ({len(idx)}/{total})",
                                legendgroup=group, line=dict(color=mid_col, width=2)))
        for bi in range(N_COLOR_BINS):
            sel = idx[b == bi]
            if len(sel) == 0:
                continue
            col = _viridis((bi + 0.5) / N_COLOR_BINS)
            xy = np.full((len(sel) * 3, 2), np.nan)
            xy[0::3], xy[1::3] = P2[s[sel]], P2[r[sel]]
            f2.add_trace(go.Scatter(x=xy[:, 0], y=xy[:, 1], mode="lines", legendgroup=group,
                                    showlegend=False, opacity=opacityRate, hoverinfo="skip",
                                    line=dict(color=col, width=1.5)))
        # arrowheads: projected cone -> filled triangle with tip on the receiver
        P0, P1 = coords[s[idx]], coords[r[idx]]
        d = P1 - P0
        ln = np.linalg.norm(d, axis=1, keepdims=True)
        d = d / ln
        L = np.minimum(a.head * span, 0.4 * ln)
        tip, _ = project(P1, camera, aspect, lo, rng)
        base, _ = project(P1 - L * d, camera, aspect, lo, rng)
        u = tip - base
        ul = np.linalg.norm(u, axis=1, keepdims=True)
        ok = ul[:, 0] > 0
        hl = np.maximum(ul, np.median(ul[ok]) * 0.3 if ok.any() else 0)  # keep end-on heads visible
        u = np.where(ul > 0, u / np.where(ul > 0, ul, 1), 0)
        nrm = np.c_[-u[:, 1], u[:, 0]]
        halfw = 0.35 * hl
        bpt = tip - u * hl
        tri = np.full((len(idx) * 5, 2), np.nan)
        tri[0::5], tri[1::5], tri[2::5], tri[3::5] = tip, bpt + nrm * halfw, bpt - nrm * halfw, tip
        f2.add_trace(go.Scatter(x=tri[:, 0], y=tri[:, 1], mode="lines", fill="toself",
                                fillcolor=a.head_color, line=dict(width=0, color=a.head_color),
                                legendgroup=group, showlegend=False, hoverinfo="skip"))

    # colorbar for communication strength
    f2.add_trace(go.Scatter(x=[None], y=[None], mode="markers", showlegend=False, hoverinfo="skip",
                            marker=dict(color=[cmin, cmax], cmin=cmin, cmax=cmax, colorscale="Viridis",
                                        showscale=True, size=0.1,
                                        colorbar=dict(title="Communication<br>Strength",
                                                      x=1.0, len=0.5, y=0.5))))

    n_leg = sum(1 for t in f2.data if t.showlegend is not False)
    height = max(900, 160 + LEGEND_ROW_PX * n_leg)   # tall enough that NO legend entry is clipped
    f2.update_layout(
        title=fig.layout.title.text, template="plotly_white", width=1300, height=height,
        font=dict(family="Arial", size=12),
        showlegend=True,
        legend=dict(itemsizing="constant", x=1.12, xanchor="left", y=1, yanchor="top",
                    tracegroupgap=4, font=dict(size=12, color="black")), ## the legend of CTs
        margin=dict(l=20, r=20, t=90, b=20),
        xaxis=dict(visible=False),
        yaxis=dict(visible=False, scaleanchor="x", scaleratio=1),
        plot_bgcolor="white", paper_bgcolor="white",
    )
    return f2


# aspect ratio Plotly uses for aspectmode="data" (ask Plotly; fall back to our own estimate)
try:
    _ar = fig.full_figure_for_development(warn=False).layout.scene.aspectratio
    ASPECT = np.array([_ar.x, _ar.y, _ar.z], float)
except Exception:
    _r = np.ptp(coords, axis=0)
    ASPECT = _r / np.cbrt(np.prod(np.where(_r > 0, _r, 1)))

# the HTML gets a button that builds a vector figure from the CURRENT view
# (current rotation + whatever legend items are toggled off), then downloads a PDF
# (the SVG download button is commented out)
PDF_JS = r"""
var gd = document.getElementById('{plot_id}');
var CFG = __CFG__;
function mkBtn(label, bottom) {
  var b = document.createElement('button');
  b.textContent = label;
  b.style.cssText = 'position:fixed;left:12px;bottom:' + bottom + 'px;z-index:1000;padding:8px 14px;font-family:Arial;font-size:14px;cursor:pointer;';
  document.body.appendChild(b); return b;
}
var btnPdf = mkBtn('Save current view as editable PDF (Illustrator)', 12);
// var btnSvg = mkBtn('Save current view as editable SVG (Illustrator)', 52);
function loadScript(src) {
  return new Promise(function (res, rej) {
    var s = document.createElement('script'); s.src = src; s.onload = res;
    s.onerror = function () { rej(new Error('failed to load ' + src)); };
    document.head.appendChild(s);
  });
}
function viridis(t) {
  var c = CFG.viridis; t = Math.max(0, Math.min(1, t));
  return c[Math.min(c.length - 1, Math.round(t * (c.length - 1)))];
}
function projector() {
  var sl = gd._fullLayout.scene, cam = sl.camera, ar = sl.aspectratio;
  var A = [ar.x, ar.y, ar.z], lo = CFG.lo, rng = CFG.rng;
  var eye = [cam.eye.x, cam.eye.y, cam.eye.z];
  var ctr = cam.center ? [cam.center.x, cam.center.y, cam.center.z] : [0, 0, 0];
  var up = [cam.up.x, cam.up.y, cam.up.z];
  function sub(a, b) { return [a[0]-b[0], a[1]-b[1], a[2]-b[2]]; }
  function dot(a, b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
  function cross(a, b) { return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]; }
  function nz(a) { var n = Math.sqrt(dot(a, a)); return [a[0]/n, a[1]/n, a[2]/n]; }
  var f = nz(sub(ctr, eye)), rt = nz(cross(f, up)), tu = cross(rt, f);
  return function (p) {
    var q = [0, 1, 2].map(function (i) { return ((p[i] - lo[i]) / rng[i] - 0.5) * A[i]; });
    var v = sub(q, eye), dep = dot(v, f);
    return [dot(v, rt) / dep, dot(v, tu) / dep, dep];
  };
}
function isOn(t) { return t.visible === undefined || t.visible === true; }
function buildFigure() {
  var proj = projector(), traces = [], nLeg = 0, hidden = {};
  gd._fullData.forEach(function (t) { if (!isOn(t) && t.legendgroup) hidden[t.legendgroup] = true; });
  // cell markers
  gd._fullData.forEach(function (t) {
    if (t.type !== 'scatter3d' || t.mode !== 'markers' || !isOn(t)) return;
    var pts = [];
    for (var i = 0; i < t.x.length; i++) pts.push(proj([t.x[i], t.y[i], t.z[i]]));
    pts.sort(function (a, b) { return b[2] - a[2]; });
    traces.push({type: 'scatter', mode: 'markers', name: t.name,
      x: pts.map(function (p) { return p[0]; }), y: pts.map(function (p) { return p[1]; }),
      marker: {size: CFG.spotsize * 2, color: t.marker.color, opacity: t.marker.opacity, line: {width: 0}}});
    nLeg++;
  });
  // edges + arrowheads
  gd._fullData.forEach(function (t) {
    if (t.type !== 'scatter3d' || t.mode !== 'lines' || !isOn(t) || hidden[t.legendgroup]) return;
    var nb = CFG.nbins, bx = [], by = [], tx = [], ty = [], ul = [], heads = [];
    for (var k = 0; k < nb; k++) { bx.push([]); by.push([]); }
    var cmin = CFG.cmin, cmax = CFG.cmax, cols = t.line.color;
    for (var i = 0; i + 1 < t.x.length; i += 3) {
      var p0 = [t.x[i], t.y[i], t.z[i]], p1 = [t.x[i+1], t.y[i+1], t.z[i+1]];
      var a0 = proj(p0), a1 = proj(p1), wv = cols[i];
      var bi = cmax > cmin ? Math.min(nb - 1, Math.floor((wv - cmin) / (cmax - cmin) * nb)) : 0;
      bx[bi].push(a0[0], a1[0], null); by[bi].push(a0[1], a1[1], null);
      var d = [p1[0]-p0[0], p1[1]-p0[1], p1[2]-p0[2]], ln = Math.hypot(d[0], d[1], d[2]);
      var L = Math.min(CFG.headLen, 0.4 * ln);
      var b3 = [p1[0]-L*d[0]/ln, p1[1]-L*d[1]/ln, p1[2]-L*d[2]/ln], b2 = proj(b3);
      var ux = a1[0]-b2[0], uy = a1[1]-b2[1], l2 = Math.hypot(ux, uy);
      heads.push([a1, ux, uy, l2]); if (l2 > 0) ul.push(l2);
    }
    traces.push({type: 'scatter', mode: 'lines', name: t.name, legendgroup: t.legendgroup,
      x: [null], y: [null], line: {color: viridis(0.5), width: 2}});
    nLeg++;
    for (var k = 0; k < nb; k++) {
      if (!bx[k].length) continue;
      traces.push({type: 'scatter', mode: 'lines', showlegend: false, legendgroup: t.legendgroup,
        hoverinfo: 'skip', opacity: t.opacity, x: bx[k], y: by[k],
        line: {color: viridis((k + 0.5) / nb), width: 1.5}});
    }
    ul.sort(function (a, b) { return a - b; });
    var minL = ul.length ? 0.3 * ul[Math.floor(ul.length / 2)] : 0;
    heads.forEach(function (h) {
      var tip = h[0], l2 = h[3], ux = l2 > 0 ? h[1]/l2 : 0, uy = l2 > 0 ? h[2]/l2 : 0;
      var hl = Math.max(l2, minL), hw = 0.35 * hl, bxp = tip[0]-ux*hl, byp = tip[1]-uy*hl;
      tx.push(tip[0], bxp - uy*hw, bxp + uy*hw, tip[0], null);
      ty.push(tip[1], byp + ux*hw, byp - ux*hw, tip[1], null);
    });
    traces.push({type: 'scatter', mode: 'lines', fill: 'toself', fillcolor: CFG.headColor,
      line: {width: 0, color: CFG.headColor}, showlegend: false, legendgroup: t.legendgroup,
      hoverinfo: 'skip', x: tx, y: ty});
  });
  traces.push({type: 'scatter', mode: 'markers', x: [null], y: [null], showlegend: false, hoverinfo: 'skip',
    marker: {color: [CFG.cmin, CFG.cmax], cmin: CFG.cmin, cmax: CFG.cmax, colorscale: 'Viridis',
             showscale: true, size: 0.1,
             colorbar: {title: {text: 'Communication<br>Strength'}, x: 1.0, len: 0.5, y: 0.5}}});
  var height = Math.max(900, 160 + CFG.rowPx * nLeg);
  var layout = {title: {text: gd._fullLayout.title.text}, template: gd.layout.template,
    width: 1300, height: height, font: {family: 'Arial', size: 12}, showlegend: true,
    legend: {itemsizing: 'constant', x: 1.12, xanchor: 'left', y: 1, yanchor: 'top', tracegroupgap: 4},
    margin: {l: 20, r: 20, t: 90, b: 20}, xaxis: {visible: false},
    yaxis: {visible: false, scaleanchor: 'x', scaleratio: 1},
    plot_bgcolor: 'white', paper_bgcolor: 'white'};
  return {traces: traces, layout: layout};
}
function makeSvg() {
  var fg = buildFigure(), div = document.createElement('div');
  div.style.cssText = 'position:absolute;left:-99999px;top:0;';
  document.body.appendChild(div);
  return Plotly.newPlot(div, fg.traces, fg.layout, {staticPlot: true}).then(function () {
    return Plotly.toImage(div, {format: 'svg', width: fg.layout.width, height: fg.layout.height});
  }).then(function (url) {
    Plotly.purge(div); div.remove();
    var svg = decodeURIComponent(url.replace(/^data:image\/svg\+xml,/, ''));
    return {svg: svg, w: fg.layout.width, h: fg.layout.height};
  });
}
function download(blob, name) {
  var a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name;
  document.body.appendChild(a); a.click(); a.remove();
}
function run(btn, label, job) {
  btn.disabled = true; btn.textContent = 'Saving...';
  job().catch(function (e) { alert('Export failed: ' + e.message); })
       .then(function () { btn.disabled = false; btn.textContent = label; });
}
// SVG button disabled (PDF button still uses makeSvg internally)
// btnSvg.onclick = function () {
//   run(btnSvg, btnSvg.textContent, function () {
//     return makeSvg().then(function (r) {
//       download(new Blob([r.svg], {type: 'image/svg+xml'}), CFG.fname + '_view_editable.svg');
//     });
//   });
// };
btnPdf.onclick = function () {
  run(btnPdf, btnPdf.textContent, function () {
    var libs = window.jspdf ? Promise.resolve() :
      loadScript('https://cdnjs.cloudflare.com/ajax/libs/jspdf/2.5.1/jspdf.umd.min.js');
    return libs.then(function () {
      return window.jspdf.jsPDF.API.svg ? null :
        loadScript('https://cdn.jsdelivr.net/npm/svg2pdf.js@2.2.3/dist/svg2pdf.umd.min.js');
    }).then(makeSvg).then(function (r) {
      var el = new DOMParser().parseFromString(r.svg, 'image/svg+xml').documentElement;
      var holder = document.createElement('div');
      holder.style.cssText = 'position:absolute;left:-99999px;top:0;';
      holder.appendChild(el); document.body.appendChild(holder);
      var pdf = new window.jspdf.jsPDF({orientation: r.w > r.h ? 'landscape' : 'portrait',
                                        unit: 'pt', format: [r.w, r.h]});
      return pdf.svg(el, {x: 0, y: 0, width: r.w, height: r.h}).then(function () {
        holder.remove(); pdf.save(CFG.fname + '_view_editable.pdf');
      });
    }).catch(function (e) {
      throw new Error(e.message + ' (PDF needs internet for the PDF library)');
    });
  });
};
"""
_lo = coords.min(axis=0)
_rng = np.where(np.ptp(coords, axis=0) > 0, np.ptp(coords, axis=0), 1.0)
import json
_cfg = dict(fname=base_name, lo=_lo.tolist(), rng=_rng.tolist(), spotsize=spotsize,
            cmin=cmin, cmax=cmax, nbins=N_COLOR_BINS, headLen=float(a.head * span),
            headColor=a.head_color, rowPx=LEGEND_ROW_PX,
            viridis=[_viridis(t) for t in np.linspace(0, 1, 64)])
PDF_JS = PDF_JS.replace("__CFG__", json.dumps(_cfg))

fig.write_html(out, include_plotlyjs=True, post_script=PDF_JS,
               config={"toImageButtonOptions": {"format": "png", "scale": 3, "filename": base_name}})
print("wrote", out)

# automatic Illustrator-editable export of the default view (all legend entries shown)
try:
    vfig = build_vector_figure(cams["Default"], ASPECT)
    vfig.write_image(pdf_out, format="pdf")
    vfig.write_image(svg_out, format="svg")
    print("Illustrator-editable files:")
    print(pdf_out)
    print(svg_out)
except Exception as exc:
    print("Vector export requires kaleido (pip install -U kaleido).")
    print(f"Error: {exc}")
