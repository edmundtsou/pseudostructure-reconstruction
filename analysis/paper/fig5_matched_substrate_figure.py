"""Matched nutrient-pathway comparison and a two-step zoom for Figure 5.

Use Reactome's directly matched amino acid and hexose/glucose pathways.
For other available substrate pairs use symmetric GO process annotations,
intersecting them with the symmetric transporter and catalytic gene classes
from the existing theme audit. Plot differences of mean gene-level Pearson r.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, Rectangle

from fig5_pathway_profile_panel import programme_profiles, SEGMENTS, COLORS
from fig5_profile_correlation_panel import gene_correlations
from fig5_transport_metabolism_row import _resolve_results_root, assemble_figure
from hvm_transport_compartments import quickgo


GO_PAIRS = [
    ("Amino acids", "0006865", "0006520"),
    ("Hexoses", "0008645", "0019318"),
    ("Fatty acids", "0015908", "0006631"),
    ("Dicarboxylic acids", "0006835", "0043648"),
    ("Monocarboxylic acids", "0015718", "0032787"),
]
ZOOM_GENES = [
    [("Slc7a7", "AA efflux"), ("Slc3a1", "AA uptake subunit")],
    [("Oat", "Ornithine metabolism"), ("Hpd", "Tyrosine breakdown")],
]


def matched_sets(data, results, theme, annotation_dir):
    """Build reciprocal-role, corresponding substrate gene sets."""
    orthologs = pd.read_csv(results / "package_pseudospace/runs/hvm/00_ortholog_space/shared_orthologs.csv")
    h2m = dict(zip(orthologs.human_symbol, orthologs.mouse_symbol))
    ortho = set(orthologs.mouse_symbol)
    membership = pd.read_csv(theme / "membership.csv").groupby("group").gene.agg(set)
    reactome = json.loads((data / "mouse_vs_human/pathway_gene_sets/Reactome_2022.json").read_text())
    h2m_upper = {name.upper(): mouse for name, mouse in h2m.items()}
    react = {key.rsplit(" ", 1)[-1]: {h2m_upper[g.upper()] for g in v if g.upper() in h2m_upper}
             for key, v in reactome.items()}
    reactome_pairs = {
        "Amino acids": ("R-HSA-352230", "R-HSA-71291"),
        "Hexoses": ("R-HSA-189200", "R-HSA-70326"),
    }
    out = []
    for label, (transport, metabolism) in reactome_pairs.items():
        a, b = react[transport], react[metabolism]
        out.append((label, "Reactome", a-b, b-a))
    annotation_dir.mkdir(parents=True, exist_ok=True)
    provenance = []
    for label, transport, metabolism in GO_PAIRS:
        groups = {}
        for role, go in [("transport", transport), ("metabolism", metabolism)]:
            mouse, m_meta = quickgo(data, annotation_dir, "10090", go)
            human, h_meta = quickgo(data, annotation_dir, "9606", go)
            mapped = {h2m[g] for g in human if g in h2m}
            groups[role] = (mouse & mapped & ortho, (mouse | mapped) & ortho)
            provenance.extend([m_meta, h_meta])
        (ta, tu), (ma, mu) = groups["transport"], groups["metabolism"]
        a = (ta & membership["Transport activity"]) - mu
        b = (ma & membership["Catalytic activity"]) - tu
        out.append((label, "GO", a-b, b-a))
    (annotation_dir / "quickgo_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    return out


def summarize_pairs(tables, pairs):
    rows = []
    for assay, genes in tables.items():
        for label, ontology, transport, metabolism in pairs:
            a = genes.loc[genes.index.isin(transport), "pearson_r"]
            b = genes.loc[genes.index.isin(metabolism), "pearson_r"]
            rows.append({
                "assay": assay, "substrate": label, "ontology": ontology,
                "n_transport": len(a), "n_metabolism": len(b),
                "mean_transport_r": a.mean(), "mean_metabolism_r": b.mean(),
                "mean_difference": a.mean()-b.mean(),
            })
    return pd.DataFrame(rows)


def plot_overview(fig, summary, selected, width, height):
    ax = fig.add_axes([24/width, 15/height, 29/width, 46/height])
    rows = []
    for label, ontology in selected:
        rows.append(summary.loc[(summary.substrate == label) &
                                (summary.ontology == ontology) &
                                (summary.assay == "Tubules")].iloc[0])
    positions = np.arange(len(rows))
    values = np.array([r.mean_difference for r in rows])
    ax.barh(positions, values, height=.55, color=COLORS[0], alpha=.85)
    ax.set(yticks=positions, yticklabels=[r.substrate.replace(" acids","\nacids").replace("Amino\nacids","Amino acids")
                                       for r in rows], ylim=(len(rows)-.5,-.5),
           xlim=(-.05, .60), xticks=[0,.2,.4,.6])
    ax.tick_params(labelsize=6.2,length=2, pad=1.8)
    ax.axvline(0,color="#777777",lw=.6)
    for y, value in zip(positions,values):
        ax.text(value+.012,y,f"{value:+.2f}",va="center",ha="left",fontsize=6.1)
    ax.set_xlabel("Transport − metabolism (mean r)",fontsize=5.7,labelpad=2)
    # A selection rectangle encloses the precise overview row that is enlarged.
    fig.canvas.draw()
    y_samples = ax.transData.transform([[0,-.49],[0,.49]])[:,1]
    bottom, top = sorted(fig.transFigure.inverted().transform(
        [[0,y_samples[0]],[0,y_samples[1]]])[:,1])
    return (1.4/width,bottom,54.5/width,top)


def draw_program_zoom(fig, curves, stats, grid, borders, width, height):
    spec=fig.add_gridspec(2,2,left=69/width,right=119/width,top=54/height,
                          bottom=13/height,hspace=.72,wspace=.32)
    st=stats.set_index(["pathway","role","direction"])
    for i,role in enumerate(["Transport","Metabolism"]):
        for j,direction in enumerate(["Early","Late"]):
            ax=fig.add_subplot(spec[i,j]); key=("Amino acid handling",role,direction)
            q=curves[key]; row=st.loc[key]
            for lo,hi,color in zip([.1,*borders],[*borders,.9],SEGMENTS):
                ax.axvspan(lo,hi,color=color,lw=0,zorder=0)
            for k,profile in enumerate(q):
                ax.plot(grid,profile,color=COLORS[k//2],ls="-" if k%2==0 else "--",lw=.85)
            peak=int(q[:2].mean(0).argmax())
            ax.plot(grid[peak],q[:2].mean(0)[peak],"o",mfc="white",mec="#333333",mew=.55,ms=2.5)
            ax.set(xlim=(.1,.9),ylim=(min(-.12,q.min()-.05),max(1.12,q.max()+.05)),
                   yticks=[0,1],xticks=[.2,.5,.8])
            ax.tick_params(labelsize=5.3,length=1.8,pad=1)
            ax.set_title(f"{row.human_size_pct:.0f}%   r={row.r:.2f}",fontsize=6,pad=2)
            if i==0:
                ax.tick_params(labelbottom=False)
            if j==0:
                ax.set_ylabel(role,fontsize=5.8,labelpad=2)
    for x,label in [(80/width,"Early in mouse"),(108/width,"Late in mouse")]:
        fig.text(x,63/height,label,ha="center",fontsize=6,fontweight="bold")
    fig.text(94/width,5/height,"PT position",ha="center",fontsize=6)
    fig.text(94/width,67/height,"Scaled to mouse range",ha="center",fontsize=5.5,color="#555555")


def draw_gene_zoom(fig, profiles, metrics, width, height):
    grid=fig.add_gridspec(2,2,left=132/width,right=181/width,top=54/height,
                          bottom=13/height,hspace=.72,wspace=.47)
    index=pd.Index(profiles["genes"])
    for i,row in enumerate(ZOOM_GENES):
        for j,(gene,description) in enumerate(row):
            ax=fig.add_subplot(grid[i,j])
            x=np.log2(profiles["profiles"][:,index.get_loc(gene)]+2)
            x-=x.mean(1,keepdims=True)
            for k,color in [(0,COLORS[0]),(2,COLORS[1])]:
                ax.plot(profiles["grid"],x[k:k+2].T,color=color,alpha=.35,lw=.52)
                ax.plot(profiles["grid"],x[k:k+2].mean(0),color=color,lw=.9)
            ax.axhline(0,color="#C5C5C5",lw=.45)
            if gene=="Slc7a7":
                m=metrics.loc[gene]
                hm=m[["half_Ctrl1A2","half_Ctrl1A4"]].mean()
                hh=m[["half_HUK1_COR1","half_HUK1_MED1"]].mean()
                ax.axvline(hm,ls=":",color=COLORS[0],lw=.65)
                ax.axvline(hh,ls=":",color=COLORS[1],lw=.65)
                ax.annotate("",xy=(hh,1.6),xytext=(hm,1.6),
                            arrowprops={"arrowstyle":"->","lw":.55,"color":"#555555"})
            ax.set(xlim=(.1,.9),xticks=[.2,.5,.8])
            ax.tick_params(labelsize=5.3,length=1.8,pad=1)
            ax.set_title(f"{gene.upper()}\n{description}",fontsize=5.4,fontweight="bold",pad=2)
            if i==0:
                ax.tick_params(labelbottom=False)
    for x,label in [(143/width,"Early in mouse"),(170/width,"Late in mouse")]:
        fig.text(x,63/height,label,ha="center",fontsize=6,fontweight="bold")
    fig.text(156/width,5/height,"PT position",ha="center",fontsize=6)
    fig.text(156/width,67/height,"Centered log₂(CPM+2)",ha="center",fontsize=5.5,color="#555555")


def zoom_box(fig, bounds, color="#6D6D6D", style="--"):
    x0,y0,x1,y1=bounds
    fig.add_artist(Rectangle((x0,y0),x1-x0,y1-y0, transform=fig.transFigure,
                             fill=False, edgecolor=color, linewidth=.65, linestyle=style,
                             clip_on=False))


def zoom_connect(fig, source, target):
    for k in [1,3]:
        fig.add_artist(ConnectionPatch((source[2],source[k]),(target[0],target[k]),
                                       coordsA=fig.transFigure,coordsB=fig.transFigure,
                                       color="#A0A0A0",lw=.60,linestyle="--",clip_on=False))


def render(data, results, out):
    fig5=results/"paper_figures/fig5"
    theme=fig5/"theme_audit"
    tables={"Tubules":gene_correlations(theme),"PT cells":gene_correlations(theme/"pt_cells")}
    pairs=matched_sets(data,results,theme,fig5/"matched_substrates/annotations")
    summary=summarize_pairs(tables,pairs)
    summary.to_csv(out/"fig5_matched_substrate_summary.csv",index=False)
    selected=[("Amino acids","Reactome"),("Hexoses","Reactome"),
              ("Fatty acids","GO"),("Dicarboxylic acids","GO"),("Monocarboxylic acids","GO")]
    print(summary.round(3).to_string(index=False))

    aa=next((a,b) for label,ontology,a,b in pairs if label=="Amino acids" and ontology=="Reactome")
    profiles=np.load(results/"paper_figures/spatial_compare_exploration/stcompare/hvm_whole_profiles.npz")
    curves,stats=programme_profiles(profiles["profiles"],pd.Index(profiles["genes"]),tables["Tubules"],
                                    [("Amino acid handling",*aa)])
    borders=pd.read_csv(fig5/"screen/genes.csv",usecols=["b12","b23"],nrows=1).iloc[0]
    metrics=pd.read_csv(theme/"axis_metrics.csv.gz").query("axis == 'reference'").set_index("gene")
    plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","DejaVu Sans"],
                         "font.size":6,"pdf.fonttype":42,"svg.fonttype":"none",
                         "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.6})
    width,height=183,77
    fig=plt.figure(figsize=(width/25.4,height/25.4))
    sample_box=plot_overview(fig,summary,selected,width,height)
    draw_program_zoom(fig,curves,stats,profiles["grid"],borders.tolist(),width,height)
    draw_gene_zoom(fig,profiles,metrics,width,height)
    programme_box=(59.5/width,8/height,121/width,65.5/height)
    gene_box=(124/width,7/height,182.5/width,66.5/height)
    zoom_box(fig,sample_box,color=COLORS[0])
    zoom_box(fig,programme_box)
    zoom_box(fig,gene_box)
    zoom_connect(fig,sample_box,programme_box)
    zoom_connect(fig,programme_box,gene_box)
    for letter,title,x in [("e","Transport versus metabolism",.008),
                           ("f","Amino acid pathways",.325),
                           ("g","Individual genes",.678)]:
        fig.text(x,.97,letter,fontsize=8.7,fontweight="bold",va="top")
        fig.text(x+.022,.97,title,fontsize=7.9,fontweight="bold",va="top")
    fig.text(28/width,67/height,"Matched substrate pathways",ha="center",fontsize=6,color="#555555")
    fig.legend(handles=[Line2D([],[],color=c,lw=1,label=name)
                         for c,name in zip(COLORS,["Mouse","Human"])],
               loc="upper center",bbox_to_anchor=(.60,.995),ncol=2,frameon=False,fontsize=5.4,
               handlelength=1.2,columnspacing=.8)
    for ext in ["png","pdf"]:
        fig.savefig(out/f"fig5_matched_substrate_row.{ext}",dpi=400)
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,default=Path(os.environ.get("PSEUDOSPACE_DATA_ROOT",str(Path(__file__).resolve().parents[2]/"data"))))
    p.add_argument("--results-root",default=None)
    p.add_argument("--draft-figures",type=Path,required=True)
    args=p.parse_args()
    results=_resolve_results_root(args.results_root)
    out=results/"paper_figures/fig5/transport_metabolism_story"
    out.mkdir(parents=True,exist_ok=True)
    render(args.data_root,results,out)
    assemble_figure(args.draft_figures,out,row_stem="fig5_matched_substrate_row",
                    full_stem="fig5_matched_substrate_complete")


if __name__ == "__main__":
    main()
