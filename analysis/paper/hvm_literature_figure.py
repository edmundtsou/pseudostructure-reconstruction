"""Diagnostic human–mouse glycine-transporter transcript deployment figure.

Each curve shows one section, and each cross-validation marker is one axis fit,
not a biological replicate. PAT2/B0AT3 count fractions describe RNA composition.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from hvm_literature_hypotheses import REPO, SAMPLES

COLORS = ["#2C6FAC", "#2C6FAC", "#C0392B", "#C0392B"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-root",type=Path,default=Path(os.environ.get("PSEUDOSPACE_RESULTS_ROOT",REPO/"results")))
    p.add_argument("--audit-layout",action="store_true")
    args=p.parse_args()
    out=args.results_root/"paper_figures/fig5/literature_hypotheses"
    profile=pd.read_csv(out/"profiles.csv").query("axis == 'joint_full' and fit == 'joint_full'")
    d=profile.pivot(index=["sample","position"],columns="target",values="reads")
    quality=pd.read_csv(out/"axis_quality.csv")
    valid=quality[quality.pt_ordered & quality.axis.str.startswith("joint")].axis.tolist()
    with mpl.rc_context({"font.family":"sans-serif","font.sans-serif":["Liberation Sans","DejaVu Sans"],
        "font.size":7,"axes.titlesize":8,"axes.labelsize":7,"axes.spines.top":False,
        "axes.spines.right":False,"axes.linewidth":.6,"xtick.major.size":2.5,
        "ytick.major.size":2.5,"pdf.fonttype":42,"svg.fonttype":"none","legend.frameon":False}):
        fig,axs=plt.subplots(2,2,figsize=(7.2,4.6))
        fig.subplots_adjust(left=.11,right=.97,bottom=.12,top=.85,wspace=.34,hspace=.60)
        ax=axs.ravel()
        for a,gene,title in [(ax[0],"Slc36a2","PAT2 (SLC36A2)"),(ax[1],"Slc6a18","B0AT3 (SLC6A18)")]:
            for i,s in enumerate(SAMPLES):
                q=profile[(profile["sample"]==s)&(profile.target==gene)].sort_values("position")
                assert (q.cpm >= 0).all()
                a.plot(q.position,np.log10(q.cpm + 1),color=COLORS[i],ls=["-","--"][i%2],lw=1.5)
            a.set(title=title,ylabel="log₁₀(CPM + 1)",xlabel="COAST PT position",xlim=(.15,.90),ylim=(-.08,3.55),yticks=[0,1,2,3])
        for i,s in enumerate(SAMPLES):
            v=d.loc[s].sort_index()
            fraction=v.Slc36a2/(v.Slc36a2+v.Slc6a18)
            ax[2].plot(fraction.index,100*fraction,color=COLORS[i],ls=["-","--"][i%2],lw=1.6,marker="o",ms=2.5)
        ax[2].set(title="Relative PAT2 RNA",xlabel="COAST PT position",ylabel="PAT2 / (PAT2 + B0AT3), %",ylim=(-4,104),xlim=(.15,.90))
        for i,a in enumerate(ax[:3]):
            a.set_xticks([.15,.4,.65,.9])
        a=ax[3]
        for j,(pre,source) in enumerate([("","Tubule"),("pt_cells_","PT cells")]):
            cv=pd.read_csv(out/f"{pre}pair_prediction.csv")
            cv=cv[(cv.axis==cv.fit)&cv.axis.isin(valid)&cv.pair.eq("PAT2_B0AT3")&cv.subset.eq("full")]
            for k,s in enumerate(SAMPLES[2:]):
                q=cv[cv["sample"]==s].set_index("axis")
                center=2*j+k
                for z,name in enumerate(valid):
                    if name not in q.index:
                        continue
                    full=name=="joint_full"
                    a.scatter(center+(z-(len(valid)-1)/2)*.053,q.loc[name,"cv_gain"],
                              marker="D" if full else "o",s=24 if full else 18,
                              facecolor=COLORS[2] if full else "white",edgecolor=COLORS[2],linewidth=.8,zorder=3)
        a.axhline(0,color=".6",lw=.7)
        a.set(title="Increment beyond segment labels",ylabel="Held-out deviance reduction (%)",
              xticks=[0,1,2,3],xticklabels=["H1","H2","H1","H2"],xlim=(-.55,3.55),ylim=(-1,26))
        a.text(.5,-.20,"Tubule",transform=a.get_xaxis_transform(),ha="center",va="top")
        a.text(2.5,-.20,"PT cells",transform=a.get_xaxis_transform(),ha="center",va="top")
        for i,a in enumerate(ax):
            a.text(-.20,1.13,chr(ord("a")+i),transform=a.transAxes,fontsize=9,fontweight="bold")
        fig.legend(handles=[Line2D([],[],color=COLORS[0],label="Mouse (2 kidneys)"),
                            Line2D([],[],color=COLORS[2],label="Human (2 cortical sections, 1 donor)"),
                            Line2D([],[],marker="D",ls="",color=COLORS[2],label="All offered genes except targets"),
                            Line2D([],[],marker="o",ls="",mfc="white",color=COLORS[2],label="Target-withheld half pools")],
                   loc="upper center",ncol=2,bbox_to_anchor=(.53,.99),fontsize=7)
        if args.audit_layout:
            from audit_panel_alignment import require_matplotlib_panel_alignment
            require_matplotlib_panel_alignment(fig,json_out=out/"glycine_deployment.alignment.json",strict=True)
        fig.savefig(out/"glycine_deployment.pdf")
        fig.savefig(out/"glycine_deployment.svg")
        fig.savefig(out/"glycine_deployment.png",dpi=600)
        plt.close(fig)


if __name__=="__main__":
    main()
