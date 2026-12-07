#!/usr/bin/env python3
"""
Project 2, stage 09b - the size and DIRECTION of the calibration effect.

Isolates one thing: on the SAME genes and the SAME lines, what does the external
Hart calibration do to the two-point contrast? Gate X-double-prime reported a
median calibrated contrast of +0.465 where Gate X-prime reported a median raw
contrast of -0.244, but those were different gene sets over different lines, so
the comparison was not apples to apples. This stage makes it so.

Diagnostic, run after Gate X-double-prime. It changes no verdict.
"""
from __future__ import annotations
import csv, json, os, sys, datetime
import numpy as np
from scipy import stats

def norm_gene(g): return g.strip().strip('"').split(" (")[0]

def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    D2 = os.path.join(root, "results", "02_acquire", "demeter2_rnai")
    RG = os.path.join(root, "results", "02_acquire", "reference_genesets")
    out = os.path.join(root, "results", "09_gate_x_double_prime")
    def rs(p):
        s=set()
        with open(p) as fh:
            next(fh)
            for ln in fh:
                g=ln.split("\t")[0].strip()
                if g: s.add(g)
        return s
    CEG, NEG = rs(os.path.join(RG,"CEGv2.txt")), rs(os.path.join(RG,"NEGv1.txt"))
    models=list(csv.DictReader(open(os.path.join(DM,"Model.csv"),encoding="utf-8")))
    c2m={m["CCLEName"]:m["ModelID"] for m in models if m.get("CCLEName")}
    with open(os.path.join(D2,"D2_combined_gene_dep_scores.csv"),encoding="utf-8") as fh:
        d2c=[c.strip().strip('"') for c in fh.readline().rstrip("\n").split(",")][1:]
    with open(os.path.join(DM,"CRISPRGeneEffect.csv"),encoding="utf-8") as fh:
        hdr=fh.readline().rstrip("\n").split(","); crm=[l.split(",",1)[0] for l in fh]
    pos={m:i for i,m in enumerate(crm)}
    shared={c:c2m[c] for c in d2c if c in c2m and c2m[c] in pos}
    sc=sorted(shared); mo=[shared[c] for c in sc]; nL=len(sc)
    gi={norm_gene(g):j for j,g in enumerate(hdr) if j>0}
    want={m:i for i,m in enumerate(mo)}
    CR=np.full((nL,len(hdr)),np.nan)
    with open(os.path.join(DM,"CRISPRGeneEffect.csv"),encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            mid,_,rest=ln.partition(",")
            i=want.get(mid)
            if i is None: continue
            v=rest.rstrip("\n").split(",")
            CR[i,1:1+len(v)]=[np.nan if x in ("","NA") else float(x) for x in v]
    med=lambda cols: np.nanmedian(CR[:,[gi[g] for g in cols if g in gi]],axis=1)
    cr_neg,cr_ceg=med(NEG),med(CEG)
    cp={c:i+1 for i,c in enumerate(d2c)}; keep=np.array([cp[c] for c in sc])
    na,ca=[],[]
    with open(os.path.join(D2,"D2_combined_gene_dep_scores.csv"),encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f=ln.rstrip("\n").split(","); g=norm_gene(f[0])
            if g not in NEG and g not in CEG: continue
            v=np.array([float(f[p]) if f[p] not in ("","NA") else np.nan for p in keep])
            (na if g in NEG else ca).append(v)
    d2_neg,d2_ceg=np.nanmedian(np.vstack(na),axis=0),np.nanmedian(np.vstack(ca),axis=0)
    scr,sd2=cr_neg-cr_ceg,d2_neg-d2_ceg
    want_genes={r["gene"] for r in csv.DictReader(
        open(os.path.join(out,"gene_contrast_calibrated.tsv")),delimiter="\t")}
    raw,cal,names=[],[],[]
    with open(os.path.join(D2,"D2_combined_gene_dep_scores.csv"),encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f=ln.rstrip("\n").split(","); g=norm_gene(f[0])
            if g not in want_genes: continue
            j=gi.get(g)
            if j is None: continue
            rv=np.array([float(f[p]) if f[p] not in ("","NA") else np.nan for p in keep])
            cv=CR[:,j]
            rc=(rv-d2_neg)/sd2; cc=(cv-cr_neg)/scr
            u=~np.isnan(rc)&~np.isnan(cc)
            dep=u&((rc<=-0.5)|(cc<=-0.5))
            if dep.sum()<3: continue
            raw.append(float(np.mean(cv[dep]-rv[dep]))); cal.append(float(np.mean(cc[dep]-rc[dep])))
            names.append(g)
    raw,cal=np.array(raw),np.array(cal)
    rep={"generated":datetime.datetime.now().isoformat(timespec="seconds"),
     "what_this_isolates":"the same genes, the same lines: raw contrast against "
       "Hart-calibrated contrast. Nothing else differs.",
     "n_genes":len(raw),
     "anchor_separation":{"crispr_median":round(float(np.nanmedian(scr)),4),
        "demeter2_median":round(float(np.nanmedian(sd2)),4),
        "ratio":round(float(np.nanmedian(scr)/np.nanmedian(sd2)),4),
        "meaning":"DEMETER2's dynamic range between the two external anchors is this many "
                  "times SMALLER than CRISPR's, so calibration expands RNAi scores by that "
                  "factor. This is the platform offset, measured against an external ruler."},
     "raw_contrast":{"median":round(float(np.median(raw)),4),"mean":round(float(raw.mean()),4),
        "share_negative":round(float((raw<0).mean()),4)},
     "calibrated_contrast":{"median":round(float(np.median(cal)),4),
        "mean":round(float(cal.mean()),4),"share_negative":round(float((cal<0).mean()),4)},
     "sign_agreement":{"same_sign_share":round(float((np.sign(raw)==np.sign(cal)).mean()),4),
        "spearman":round(float(stats.spearmanr(raw,cal).statistic),4),
        "n_flipped_negative_to_positive":int(((raw<0)&(cal>0)).sum()),
        "n_flipped_positive_to_negative":int(((raw>0)&(cal<0)).sum())},
     "reading":"stated plainly: the rank order is largely preserved but the SIGN of the "
       "two-point contrast is not robust to an externally anchored rescaling, and the sign is "
       "exactly what the threshold-requiring / dosage-sensitive reading depends on."}
    json.dump(rep,open(os.path.join(out,"CALIBRATION_EFFECT.json"),"w"),indent=2)
    # per-gene table, added 2026-11-22: Gate X-R needs the RAW contrast per gene to
    # test whether class membership survives the calibration perturbation.
    with open(os.path.join(out,"contrast_raw_vs_calibrated.tsv"),"w",newline="") as fh:
        w=csv.writer(fh,delimiter="\t"); w.writerow(["gene","contrast_raw","contrast_calibrated"])
        for g,x,y in zip(names,raw,cal): w.writerow([g,round(float(x),6),round(float(y),6)])
    print("per-gene table written: contrast_raw_vs_calibrated.tsv")
    print(json.dumps(rep,indent=1))
    return 0

if __name__=="__main__":
    sys.exit(main())
