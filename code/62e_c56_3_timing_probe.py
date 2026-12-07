#!/usr/bin/env python3
"""
Stage 62e - a TIMING PROBE for control C56-3, not a result.

C56-3 (pre-registration record 32 route M2) needs K pre-registered random allocations of a
500-feature budget scored over the same partitions stage 56 used. K cannot be
chosen honestly without knowing what one allocation costs, and K must be fixed
in the pre-registration before the control runs, so the cost is measured here
first and this file writes a timing artifact and nothing else.

It reports NO accuracy for any allocation. The scores it computes are discarded;
only wall-clock per allocation and the cached-F speedup are written out.
"""
from __future__ import annotations
import os, sys
THREADS = "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = THREADS
import csv, gzip, hashlib, importlib.util, json, time, datetime, warnings
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import f_classif
from sklearn.metrics import accuracy_score
from sklearn.exceptions import ConvergenceWarning
warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); sys.exit(2)
OUT = os.path.join(ROOT, "results", "62e_c56_3_timing_probe")
if os.path.exists(os.path.join(OUT, "TIMING_PROBE.json")):
    print("refusing: artifact exists; a correction is a new run", file=sys.stderr); sys.exit(3)
os.makedirs(OUT, exist_ok=True)
H = os.path.join(ROOT, "results", "01_harmonise")
P1 = os.path.abspath(os.path.join(ROOT, "..", "results", "03_matrices"))
spec = importlib.util.spec_from_file_location("gc18", os.path.join(ROOT, "code", "18_gate_c.py"))
gc18 = importlib.util.module_from_spec(spec); spec.loader.exec_module(gc18)
K_PRE = gc18.GATES["variance_prefilter_per_modality"]
LAYERS = ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]

t0 = time.time()
imap = json.load(open(os.path.join(H, "project1_index_map.json")))
cohort = imap["cohort_order"]; n = len(cohort)
fprim = {r["patient"]: int(r["fold"]) for r in
         csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
site = np.array([fprim[p] for p in cohort])
PCA = os.path.join(ROOT, "results", "02_acquire", "pancan_subtype", "TCGASubtype.20170308.tsv.gz")
md5 = hashlib.md5(open(PCA, "rb").read()).hexdigest()
assert md5 == "b1d07433e6009878ef2d3a14526535cb", f"label md5 {md5}"
call = {}
with gzip.open(PCA, "rt", errors="replace") as fh:
    hd = [c.strip().lower() for c in fh.readline().rstrip("\n").split("\t")]
    si = hd.index("sampleid") if "sampleid" in hd else 0
    ti = hd.index("subtype_selected")
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        if len(f) <= max(si, ti): continue
        sid, sub = f[si], f[ti].strip()
        if not sub.startswith("BRCA.") or len(sid) < 15 or sid[13:15] != "01": continue
        call[sid[:12]] = sub.replace("BRCA.", "BRCA_")
pam = np.array([call.get(p, "NO_CALL") for p in cohort])
assert not (pam == "NO_CALL").any()
classes = sorted(set(pam)); y = np.array([classes.index(v) for v in pam])
MOD = {}
for name, fn, key in [("expression", "expression_tumor.npy", "expression_tumor"),
                      ("methylation", "methylation_tumor.npy", "methylation_tumor"),
                      ("cnv", "cnv_tumor_ploidy_log2.npy", "cnv_tumor_ploidy_log2"),
                      ("mutation", "mutation_tumor.npy", "mutation_tumor")]:
    ci = np.array(imap["maps"][key]["cohort_column_indices"])
    X, _ = gc18.chunked_top_variance(os.path.join(P1, fn), ci, K_PRE)
    MOD[name] = X; print(f"  {name:12s} {X.shape}", flush=True)
for name, fn in [("mirna", "mirna_tumor.npy"), ("rppa", "protein_rppa_tumor.npy")]:
    a = np.load(os.path.join(H, fn))
    v = np.nanvar(a, axis=1); v[~np.isfinite(v)] = -1
    keep = np.argsort(-v)[:min(K_PRE, a.shape[0])]; keep.sort()
    MOD[name] = np.asarray(a[keep, :], dtype=np.float32).T
    print(f"  {name:12s} {MOD[name].shape}", flush=True)
t_load = time.time() - t0
print(f"load {t_load:.1f}s", flush=True)

def prep(a, b):
    med = np.nanmedian(a, axis=0); med = np.where(np.isfinite(med), med, 0.0)
    A = np.where(np.isfinite(a), a, med); B = np.where(np.isfinite(b), b, med)
    sc = StandardScaler().fit(A)
    return sc.transform(A), sc.transform(B)

def fstat(X, yy):
    Xf = np.where(np.isfinite(X), X, 0.0)
    with np.errstate(all="ignore"):
        F, _ = f_classif(Xf, yy)
    F[~np.isfinite(F)] = -1
    return F

# ---- cache, per fold per layer: the prepared train/test blocks and the F order
t1 = time.time()
CACHE = {}
folds = sorted(set(site))
for f in folds:
    tr, te = site != f, site == f
    per_layer = {}
    for nm in LAYERS:
        a, c = prep(MOD[nm][tr], MOD[nm][te])
        order = np.argsort(-fstat(a, y[tr]))
        per_layer[nm] = (a, c, order)
    CACHE[f] = (tr, te, per_layer)
t_cache = time.time() - t1
print(f"cache {t_cache:.1f}s", flush=True)

def run_alloc(alloc):
    pred = np.full(n, -1)
    for f in folds:
        tr, te, PL = CACHE[f]
        Atr, Ate = [], []
        for nm in LAYERS:
            k = int(alloc[nm])
            if k <= 0: continue
            a, c, order = PL[nm]
            sel = order[:min(k, a.shape[1])]
            Atr.append(a[:, sel]); Ate.append(c[:, sel])
        m = LogisticRegression(penalty="l2", C=0.1, solver="lbfgs", max_iter=20000,
                               tol=1e-6, random_state=0)
        m.fit(np.hstack(Atr), y[tr]); pred[te] = m.predict(np.hstack(Ate))
    ok = pred >= 0
    return float(accuracy_score(y[ok], pred[ok]))

rng = np.random.default_rng(20261130)
times = []
for i in range(5):
    w = rng.dirichlet(np.ones(6))
    cnt = np.floor(w * 500).astype(int); cnt[0] += 500 - cnt.sum()
    alloc = dict(zip(LAYERS, cnt))
    t = time.time(); acc = run_alloc(alloc); dt = time.time() - t
    times.append(dt)
    print(f"  alloc {i+1}: {dt:.2f}s  (accuracy computed and DISCARDED)", flush=True)

rep = {"stage": "62e", "kind": "TIMING PROBE - NOT A RESULT",
 "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
 "purpose": ("to fix K in C56-3's pre-registration from measured cost rather than guesswork; "
             "pre-registration record 32 route M2"),
 "cohort_n": int(n), "classes": classes, "folds_site_grouped": [int(f) for f in folds],
 "seconds_to_load_matrices": round(t_load, 1),
 "seconds_to_build_per_fold_cache": round(t_cache, 1),
 "seconds_per_allocation": [round(t, 2) for t in times],
 "seconds_per_allocation_median": round(float(np.median(times)), 2),
 "projection": {f"K={k}": round(float(np.median(times)) * k / 60.0, 1)
                for k in (100, 200, 500, 1000)},
 "projection_units": "minutes for one partition, excluding load and cache",
 "what_this_does_not_do": [
   "It reports no accuracy for any allocation. Every score computed here was discarded.",
   "It fixes no K. K is fixed in C56-3's pre-registration, which cites this file.",
   "The cache holds the per-fold ANOVA-F order per layer, which is allocation-independent; "
   "any design that re-ranks per allocation costs more than this projects.",
 ]}
json.dump(rep, open(os.path.join(OUT, "TIMING_PROBE.json"), "w"), indent=2)
print(json.dumps(rep["projection"], indent=2))
print("wrote", os.path.join(OUT, "TIMING_PROBE.json"))
