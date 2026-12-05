#!/usr/bin/env python3

# ToyTree v3.0.1 and Toyplot v2.0.0.
# Run from 1.4 Nuclear phylogenomics and molecular evolution/.
from pathlib import Path
import toytree
import toyplot
import toyplot.pdf
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

outdir = Path("TopologicalStructure")

# 1. Retain the exact reference species tree used in the original cloud plot.
stree_raw = (
    "((Platifolius:0.252132,(((((((Hgussoneanum:0.00122382,"
    "HnothoanatolicumXag:0.00103056)1:0.00746668,Hmarinum:0.00740034)"
    "0.967165:0.000440549,HnothoanatolicumXam:0.00727099)1:0.0140955,"
    "Hvulgare:0.00140237)1:0.142884,Olatifolia:0.102658)0.901039:0.00866091,"
    "Osativa:0.124959)1:0.00797084,(Zmay:0.109544,Othomaeum:0.122826)"
    "1:0.0462065)1:0.0583186):0.288793,Acomosus:0.288793);"
)
stree = toytree.tree(stree_raw).root("Acomosus").mod.ladderize()
tip_order = stree.get_tip_labels()
if tip_order.index("Acomosus") != 0:
    tip_order = tip_order[::-1]

# 2. Root all gene trees, collapse weak branches and calculate RF distances.
mtrees = toytree.mtree(str(outdir / "all_trees_ufboot.tre"))
trees = []
rf_distances = []
for gt in mtrees:
    if set(gt.get_tip_labels()) != set(tip_order):
        raise ValueError("Gene tree and reference tree have different taxon labels.")
    gt = gt.root("Acomosus").mod.collapse_nodes(min_support=50)
    rf_distances.append(toytree.distance.get_treedist_rf(stree, gt))
    trees.append(gt)

if len(trees) != 491:
    raise ValueError(f"Expected 491 gene trees; found {len(trees)}.")

# 3. Color gene trees by their absolute Robinson-Foulds distance.
cmap = mcolors.LinearSegmentedColormap.from_list(
    "SapphireCrimson", ["#08519c", "#e0e0e0", "#a50f15"]
)
norm = mcolors.Normalize(vmin=min(rf_distances), vmax=max(rf_distances))

canvas = toyplot.Canvas(width=800, height=800)
axes = canvas.cartesian(
    label=f"Topological Cloud Tree ({len(trees)} Genes, Colored by RF)"
)

# Draw every gene tree using the reference tip order and equal edge spacing.
for gt, distance in zip(trees, rf_distances):
    gt.draw(
        axes=axes,
        fixed_order=tip_order,
        edge_type="c",
        use_edge_lengths=False,
        edge_style={
            "stroke": mcolors.to_hex(cmap(norm(distance))),
            "stroke-opacity": 0.08,
            "stroke-width": 1.2,
        },
        tip_labels=False,
    )

# Overlay the reference species tree.
stree.draw(
    axes=axes,
    fixed_order=tip_order,
    edge_type="c",
    use_edge_lengths=False,
    edge_style={"stroke": "#111111", "stroke-width": 3.5, "stroke-opacity": 1.0},
    tip_labels=True,
    tip_labels_style={"font-size": "15px", "font-weight": "bold", "fill": "#000"},
)
toyplot.pdf.render(canvas, str(outdir / "Species_Gene_DensiTree_Compact.pdf"))

# 4. Save the color scale separately.
fig, ax = plt.subplots(figsize=(1.2, 5))
cbar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=ax)
cbar.set_label("Absolute Robinson-Foulds Distance", fontsize=12, fontweight="bold")
ax.tick_params(labelsize=11)
fig.savefig(outdir / "Colorbar_RedBlue_Legend.pdf", format="pdf", bbox_inches="tight")
plt.close(fig)
