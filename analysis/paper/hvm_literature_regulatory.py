"""Exploratory proximity to conserved PT consensus methylation bins (Table S3).

The public workbook does not give a comparable gene-linked set of divergent
PT DMRs. This tests the narrower relationship to PT-specific conserved bins
relative to conserved bins of other kidney cell types. No causal assignments.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import statsmodels.api as sm

from hvm_literature_hypotheses import REPO

SOURCE = "human_mouse_kidney_methylome_2026/43587_2026_1221_MOESM3_ESM.xlsx"


def table_s3(path):
    ns={"s":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as book:
        strings=["".join(e.itertext()) for e in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheets=ET.fromstring(book.read("xl/workbook.xml")).findall(".//s:sheet",ns)
        i=next(i for i,s in enumerate(sheets,1) if s.attrib["name"]=="Table S3")
        tree=ET.fromstring(book.read(f"xl/worksheets/sheet{i}.xml"))
        rows=[]
        for row in tree.findall(".//s:row",ns)[1:]:
            vals=[]
            for c in row.findall("s:c",ns)[:5]:
                v=c.find("s:v",ns)
                vals.append(strings[int(v.text)] if c.attrib.get("t")=="s" else v.text)
            rows.append(vals)
    d=pd.DataFrame(rows[1:],columns=rows[0])
    d["hg38_recip_start"]=d.hg38_recip_start.astype(int)
    d["hg38_recip_end"]=d.hg38_recip_end.astype(int)
    return d


def distance(chrom, tss, bins):
    d=bins[bins.hg38_recip_chrom.eq("chr"+chrom)]
    if d.empty:
        return np.inf
    return np.maximum(0,np.maximum(d.hg38_recip_start-tss,tss-d.hg38_recip_end)).min()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-root",type=Path,default=Path(os.environ.get("PSEUDOSPACE_RESULTS_ROOT",REPO/"results")))
    p.add_argument("--data-root",type=Path,default=Path(os.environ.get("PSEUDOSPACE_DATA_ROOT",REPO/"data")))
    a=p.parse_args()
    base=a.results_root/"paper_figures/fig5/parallel_explore/round8_compara_constraint"
    out=a.results_root/"paper_figures/fig5/literature_hypotheses"
    d=pd.read_csv(base/"gnomad_loeuf_3912_genes.csv")
    coords=json.loads((base/"cache/ensembl_maps.json").read_text())["human_coords"]
    b=table_s3(a.data_root/"external"/SOURCE)
    pt=b[b.GroupID.eq("PT")]
    other=b[~b.GroupID.eq("PT")]
    distances=[]
    for g in d.human_gene:
        if g not in coords:
            distances.append((np.nan,np.nan))
            continue
        chrom,start,end,strand=coords[g]
        tss=start if strand==1 else end
        distances.append((distance(chrom,tss,pt),distance(chrom,tss,other)))
    d[["distance_PT","distance_other"]]=distances
    for threshold in (10000,50000):
        near_pt=d.distance_PT.le(threshold)
        near_other=d.distance_other.le(threshold)
        d[f"membership_{threshold}"]=np.select([near_pt & ~near_other, near_other & ~near_pt,
                                               near_pt & near_other],["PT","other","both"],default="neither")
    d.to_csv(out/"regulatory_consensus_genes.csv",index=False)
    rows=[]
    for threshold in (10000,50000):
        for outcome in ("gh_r_mh","gh_log2_flat"):
            t=d[d[f"membership_{threshold}"].isin(["PT","other"])].copy()
            # Same meaningful-gradient ceiling for shape similarity as prior audits.
            if outcome=="gh_r_mh":
                t=t[(t.gh_amp_m>=.5)&(t.gh_amp_h>=.5)]
            t["pt_bin"]=t[f"membership_{threshold}"].eq("PT").astype(float)
            t["log_amp_m"]=np.log2(t.gh_amp_m.clip(lower=.05))
            t["log_amp_h"]=np.log2(t.gh_amp_h.clip(lower=.05))
            cov=["pt_bin","gh_expr_h","gh_expr_m","det_h","det_m","log2_loeuf","log2_cds","log_amp_m"]
            if outcome=="gh_r_mh":
                cov.append("log_amp_h")
            t=t.replace([np.inf,-np.inf],np.nan).dropna(subset=[outcome,*cov])
            npt=int(t.pt_bin.sum()); no=len(t)-npt
            beta=lo=hi=np.nan
            if min(npt,no)>=10 and len(t)>len(cov)+10:
                model=sm.OLS(t[outcome],sm.add_constant(t[cov],has_constant="add")).fit(cov_type="HC3")
                beta=float(model.params["pt_bin"])
                lo,hi=model.conf_int().loc["pt_bin"].to_numpy()
            rows.append(dict(window_bp=threshold,outcome=outcome,n_PT=npt,n_other=no,
                             median_PT=t.loc[t.pt_bin.eq(1),outcome].median(),
                             median_other=t.loc[t.pt_bin.eq(0),outcome].median(),adjusted_beta=beta, descriptive_ci_lo=lo, descriptive_ci_hi=hi))
    summary=pd.DataFrame(rows)
    summary.to_csv(out/"regulatory_consensus_summary.csv",index=False)
    print(f"Table S3: {len(pt)} PT and {len(other)} other conserved bins")
    print(summary.to_string(index=False))


if __name__=="__main__":
    main()
