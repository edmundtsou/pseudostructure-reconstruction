"""Alternative full Figure 5: pathway landscape, amino acid programmes and genes.

The Reactome branch screen uses current cached hierarchy IDs with 2022 member
annotations. Missing direct-child membership is represented by the union of
the nearest cached descendants. Class membership is restricted to the same
exclusive, measured ortholog sets as the existing transport/metabolism audit.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import json
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from fig5_pathway_profile_panel import programme_profiles, draw_programmes, COLORS
from fig5_profile_correlation_panel import classes, gene_correlations
from fig5_transport_metabolism_row import assemble_figure, _resolve_results_root

PARENTS = [
    ("SLC transport", "R-HSA-425407"),
    ("AA metabolism", "R-HSA-71291"),
    ("Carbohydrate metabolism", "R-HSA-71387"),
    ("Lipid metabolism", "R-HSA-556833"),
    ("Biological oxidations", "R-HSA-211859"),
]
GENES = [
    ("Slc7a7", "AA efflux", "Slc3a1", "AA uptake subunit"),
    ("Oat", "Ornithine metabolism", "Hpd", "Tyrosine metabolism"),
]
GENE_ORDER = [gene for row in GENES for gene in row[::2]]


def pathway_landscape(data, results, theme):
    """Summarize every available direct child branch with >=5 eligible genes."""
    annotations = json.loads((data / "mouse_vs_human/pathway_gene_sets/Reactome_2022.json").read_text())
    orth = pd.read_csv(results / "package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv")
    h2m = dict(zip(orth.human_symbol.str.upper(), orth.mouse_symbol))
    sets = {key.rsplit(" ", 1)[-1]: {h2m[s.upper()] for s in v if s.upper() in h2m}
            for key, v in annotations.items()}
    hierarchy = data / "external/pathway_hierarchies"
    names = pd.read_csv(hierarchy / "ReactomePathways.txt", sep="\t",
                        names=["id", "name", "species"]).set_index("id").name
    children = defaultdict(list)
    for parent, child in pd.read_csv(hierarchy / "ReactomePathwaysRelation.txt",
                                     sep="\t", header=None).itertuples(index=False, name=None):
        children[parent].append(child)

    def nearest_cached(path):
        if path in sets:
            return [path]
        return [p for child in children[path] for p in nearest_cached(child)]

    member = pd.read_csv(theme / "membership.csv").groupby("group").gene.agg(set)
    rows, coverage = [], []
    for assay, folder in [("Tubules", theme), ("PT cells", theme / "pt_cells")]:
        eligible = gene_correlations(folder)
        for label, parent in PARENTS:
            allowed = member["Reactome SLC transport" if label == "SLC transport" else "Reactome metabolism"]
            included = set()
            for child in children[parent]:
                descendants = nearest_cached(child)
                genes = set().union(*(sets[p] for p in descendants)) & allowed
                values = eligible.loc[eligible.index.isin(genes), "pearson_r"]
                rows.append(dict(assay=assay, family=label, pathway_id=child, pathway=names[child],
                                 cached_memberships=";".join(descendants), n=len(values),
                                 median_r=values.median(), q25=values.quantile(.25),
                                 q75=values.quantile(.75)))
                if len(values) >= 5:
                    included.update(values.index)
            coverage.append(dict(assay=assay, family=label, represented=len(included),
                                 eligible=len(set(eligible.index) & sets[parent] & allowed)))
    return pd.DataFrame(rows), pd.DataFrame(coverage)


def plot_landscape(ax, summary):
    """One dot per eligible subpathway, grouped by its parent Reactome class."""
    main = summary.query("assay == 'Tubules' and n >= 5")
    sizes = main.groupby("family").size()
    for i, (family, _) in enumerate(PARENTS):
        sub = main.loc[main.family.eq(family)].sort_values("median_r")
        # Jitter close values vertically to reveal all pathways. Preserve their
        # observed correlation exactly on the horizontal axis.
        lanes = [0, -.16, .16, -.30, .30]
        previous = []
        for row in sub.itertuples():
            for jitter in lanes:
                if all(abs(row.median_r-x) > .13 or abs(jitter-y) > .13 for x, y in previous):
                    break
            previous.append((row.median_r, jitter))
            color = COLORS[0] if family == "SLC transport" else "#949494"
            ax.scatter(row.median_r, i+jitter, s=16, facecolor=color,
                       edgecolor="white", lw=.4, zorder=3)
    ax.axvline(0, color="#A0A0A0", ls=":", lw=.65)
    ax.set(xlim=(-1, 1), xticks=[-1, -.5, 0, .5, 1],
           ylim=(len(PARENTS)-.5, -.5),
           yticks=range(len(PARENTS)),
           yticklabels=[f"{name} ({sizes.get(name, 0)})" for name, _ in PARENTS])
    ax.tick_params(labelsize=5.7, length=2)
    ax.set_xlabel("Pathway median profile correlation (r)", fontsize=6)
    ax.set_title(f"Across {len(main)} Reactome pathways", fontsize=6.6, fontweight="bold", pad=5)


def render_named_landscape(summary, out):
    """Readable companion with the names and gene counts for all plotted paths."""
    shown = summary.query("assay == 'Tubules' and n >= 5").copy()
    shown["order"] = shown.family.map({label:i for i,(label,_) in enumerate(PARENTS)})
    shown = shown.sort_values(["order","median_r"], ascending=[True,False])
    fig, ax = plt.subplots(figsize=(7.7,8.2))
    for i, row in enumerate(shown.itertuples()):
        color = COLORS[0] if row.family == "SLC transport" else "#949494"
        ax.plot([row.q25,row.q75],[i,i],color=color,lw=1.2,alpha=.7)
        ax.scatter(row.median_r,i,color=color,s=23,zorder=3)
        ax.text(1.05,i,str(row.n),va="center",fontsize=7,transform=ax.get_yaxis_transform())
    positions = np.arange(len(shown))
    ax.set(yticks=positions,yticklabels=shown.pathway,
           xlim=(-1,1),xticks=[-1,-.5,0,.5,1],ylim=(len(shown)-.5,-.5))
    for y in np.cumsum(shown.groupby("order",sort=False).size().values)[:-1]:
        ax.axhline(y-.5,color="#E0E0E0",lw=.65)
    ax.axvline(0,ls=":",color="#AAAAAA",lw=.7)
    ax.set_xlabel("Mouse–human Pearson r (median and IQR)",fontsize=8)
    ax.set_title("Transport and metabolic subpathways",fontsize=10,fontweight="bold",pad=10)
    ax.text(1.05,1.015,"Genes",transform=ax.transAxes,fontsize=7)
    ax.tick_params(labelsize=7,length=2)
    fig.legend(handles=[Line2D([],[],marker="o",ls="",color=COLORS[0],label="Transport"),
                        Line2D([],[],marker="o",ls="",color="#949494",label="Metabolism")],
               loc="upper center",bbox_to_anchor=(.72,.99),ncol=2,frameon=False,fontsize=8)
    fig.subplots_adjust(left=.51,right=.92,top=.91,bottom=.08)
    for ext in ["png","pdf"]:
        fig.savefig(out / f"fig5_reactome_pathway_landscape.{ext}",dpi=400)
    plt.close(fig)


def plot_zoom(fig, grid, profiles, metrics):
    genes = pd.Index(profiles["genes"])
    position = profiles["grid"]
    for i, row in enumerate(GENES):
        for j in range(2):
            gene, description = row[2*j:2*j+2]
            ax = fig.add_subplot(grid[i, j])
            x = np.log2(profiles["profiles"][:, genes.get_loc(gene)]+2)
            x -= x.mean(axis=1, keepdims=True)
            for k, color in [(0, COLORS[0]), (2, COLORS[1])]:
                ax.plot(position, x[k:k+2].T, color=color, lw=.65, alpha=.4)
                ax.plot(position, x[k:k+2].mean(0), color=color, lw=1.15)
            if gene == "Slc7a7":
                ref = metrics.loc[gene]
                hm = ref[["half_Ctrl1A2", "half_Ctrl1A4"]].mean()
                hh = ref[["half_HUK1_COR1", "half_HUK1_MED1"]].mean()
                ax.axvline(hm, ls=":", color=COLORS[0], lw=.7)
                ax.axvline(hh, ls=":", color=COLORS[1], lw=.7)
                ax.annotate("", xy=(hh, 1.6), xytext=(hm, 1.6),
                            arrowprops={"arrowstyle":"->", "color":"#555555", "lw":.65})
            ax.axhline(0, color="#C8C8C8", lw=.45)
            ax.set(xlim=(.1,.9), xticks=[.2,.5,.8])
            ax.set_title(f"{gene.upper()}\n{description}", fontsize=6.4, fontweight="bold", pad=3)
            ax.tick_params(labelsize=5.7, length=2, pad=1.5)
            if i == 0:
                ax.tick_params(labelbottom=False)



def plot_gains(fig, grid, fig5):
    for j, (label, file) in enumerate([
        ("Tubule cross-sections", fig5 / "aa_zoom/target_position_summary.csv"),
        ("PT-assigned cells", fig5 / "aa_zoom_cells/pt_cells_target_position_summary.csv"),
    ]):
        ax = fig.add_subplot(grid[0, j])
        summary = pd.read_csv(file).query("scope == 'full'").copy()
        summary["species"] = np.where(summary["sample"].str.startswith("Ctrl"), "mouse", "human")
        means = summary.groupby(["target", "species"]).median_gain.mean().unstack()
        means = means.loc[GENE_ORDER]
        positions = np.arange(len(means))
        for k, (species, color) in enumerate(zip(["mouse", "human"], COLORS)):
            ax.barh(positions + (k-.5)*.30, means[species], height=.27, color=color)
        ax.set(xlim=(-.5, 8), xticks=[0,2,4,6,8], ylim=(len(means)-.5,-.5),
               yticks=positions, yticklabels=[g.upper() for g in means.index])
        ax.axvline(0, color="#999999", lw=.65)
        ax.tick_params(labelsize=5.7, length=2)
        ax.set_title(label, fontsize=6.6, fontweight="bold", pad=5)
        ax.set_xlabel("Prediction gain (%)", fontsize=6, labelpad=1)


def render_new_row(data, results, out):
    fig5 = results / "paper_figures/fig5"
    theme = fig5 / "theme_audit"
    eligible = gene_correlations(theme)
    profiles = np.load(results / "paper_figures/spatial_compare_exploration/stcompare/hvm_whole_profiles.npz")
    comparison = classes(theme)
    curves, programme_stats = programme_profiles(profiles["profiles"], pd.Index(profiles["genes"]),
                                                  eligible, comparison)
    landscape, coverage = pathway_landscape(data, results, theme)
    landscape.to_csv(out / "fig5_reactome_pathway_landscape.csv", index=False)
    coverage.to_csv(out / "fig5_reactome_pathway_coverage.csv", index=False)
    selected = eligible.loc[GENE_ORDER, ["pearson_r", "end_mouse", "n_eligible"]]
    selected.to_csv(out / "fig5_aa_zoom_gene_metrics.csv")
    borders = pd.read_csv(fig5 / "screen/genes.csv", usecols=["b12","b23"], nrows=1).iloc[0]
    metrics = pd.read_csv(theme / "axis_metrics.csv.gz").query("axis == 'reference'").set_index("gene")

    plt.rcParams.update({"font.family":"sans-serif", "font.sans-serif":["Arial","DejaVu Sans"],
                        "font.size":6, "pdf.fonttype":42, "svg.fonttype":"none",
                        "axes.spines.top":False, "axes.spines.right":False, "axes.linewidth":.65})
    width,height = 183,96
    fig = plt.figure(figsize=(width/25.4,height/25.4))
    prog_grid = fig.add_gridspec(2,2,left=22/width,right=76/width,top=81/height,
                                bottom=47/height,hspace=.55,wspace=.84)
    prog_axes = np.array([[fig.add_subplot(prog_grid[i,j]) for j in range(2)] for i in range(2)])
    draw_programmes(prog_axes, curves, programme_stats, profiles["grid"], borders.tolist(),
                    compact=True, amino_only=True)
    fig.text(.015,.90,"Scaled to\nmouse range",fontsize=5.8,color="#555555",va="top")
    fig.text(49/width,42/height,"PT position",ha="center",fontsize=6)
    global_ax = fig.add_axes([37/width,8/height,48/width,28/height])
    plot_landscape(global_ax,landscape)
    zoom_grid = fig.add_gridspec(2,2,left=108/width,right=181/width,top=78/height,
                                 bottom=51/height,wspace=.38,hspace=.90)
    plot_zoom(fig,zoom_grid,profiles,metrics)
    for x, label in [(123/width,"Early in mouse"), (163/width,"Late in mouse")]:
        fig.text(x,88.2/height,label,ha="center",fontsize=6.4,fontweight="bold")
    fig.text(101/width,64/height,"Centered log₂(CPM+2)",rotation=90,fontsize=5.7,ha="center",va="center")
    fig.text(.79,45/height,"PT position",fontsize=6,ha="center")
    gain_grid = fig.add_gridspec(1,2,left=104/width,right=181/width,top=33.5/height,
                                 bottom=13/height,wspace=.45)
    plot_gains(fig,gain_grid,fig5)
    for letter,title,x,y in [
        ("e","Transport versus metabolism",.008,.97),
        ("f","Amino acid handling",.51,.97),
        ("g","Position beyond segment labels",.51,.43),
    ]:
        fig.text(x,y,letter,fontsize=9,fontweight="bold",va="top")
        fig.text(x+.025,y,title,fontsize=8.4,fontweight="bold",va="top")
    fig.legend(handles=[Line2D([],[],color=c,lw=1.2,label=name)
                         for c,name in zip(COLORS,["Mouse","Human"])],
               loc="upper right",bbox_to_anchor=(.99,.995),ncol=2,frameon=False,fontsize=6.5)
    for ext in ["png","pdf"]:
        fig.savefig(out / f"fig5_aa_zoom_row.{ext}",dpi=400)
    plt.close(fig)
    render_named_landscape(landscape,out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root",type=Path,default=Path(os.environ.get("PSEUDOSPACE_DATA_ROOT", str(Path(__file__).resolve().parents[2] / "data"))))
    parser.add_argument("--results-root",default=None)
    parser.add_argument("--draft-figures",type=Path,required=True)
    args = parser.parse_args()
    results = _resolve_results_root(args.results_root)
    out = results / "paper_figures/fig5/transport_metabolism_story"
    out.mkdir(parents=True,exist_ok=True)
    render_new_row(args.data_root,results,out)
    assemble_figure(args.draft_figures,out,row_stem="fig5_aa_zoom_row",full_stem="fig5_aa_zoom_complete")


if __name__ == "__main__":
    main()
