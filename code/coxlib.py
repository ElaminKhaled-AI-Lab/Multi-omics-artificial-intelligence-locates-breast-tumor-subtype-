#!/usr/bin/env python3
"""
Project 2 - shared survival estimators for Gate C-S and its nulls.

ONE copy, imported by stages 22, 22b and 23, so the null and the gate cannot
drift apart. Nothing here reads a label or a verdict.

Tie handling is EFRON. With zero tied event times - which is this cohort's case,
66 events at 66 distinct times - Efron and Breslow coincide exactly, and
`breslow_agrees_here` checks that rather than asserting it.

VALIDATION. `validate()` is the pre-flight every stage runs before using these
functions. It requires BOTH:
  (a) our coefficient vector to satisfy its own first-order condition, gradient
      norm < 1e-8. This is the primary evidence; it does not depend on anyone
      else's software.
  (b) agreement with lifelines to < 1e-6, with lifelines fitted at precision
      1e-12.
Point (b) was originally run against lifelines' DEFAULT precision (1e-7), whose
own gradient norm is 1.8e-05 - a reference converged more loosely than the
agreement being demanded. That comparison reported DISAGREES at 1.76e-04 and was
a defect in the TEST, not in the estimator. A reference's convergence setting is
not a property of our estimator.
"""
from __future__ import annotations
import numpy as np

def _risk_sums(X, w):
    """reverse cumulative sums over time-sorted rows: S0, S1, S2 of the risk set
    starting at each index."""
    S0 = np.cumsum(w[::-1])[::-1]
    S1 = np.cumsum((w[:, None] * X)[::-1], axis=0)[::-1]
    S2 = np.cumsum((w[:, None, None] * (X[:, :, None] * X[:, None, :]))[::-1], axis=0)[::-1]
    return S0, S1, S2

def _efron_terms(X, t, e, b):
    """log-likelihood gradient and Hessian under Efron's tie handling.
    Rows must already be sorted by t ascending."""
    eta = X @ b; eta = eta - eta.max(); w = np.exp(eta)
    S0, S1, S2 = _risk_sums(X, w)
    p = X.shape[1]
    grad = np.zeros(p); H = np.zeros((p, p))
    ev_times = np.unique(t[e == 1])
    for tt in ev_times:
        at = np.flatnonzero(t == tt)
        D = at[e[at] == 1]
        d = len(D)
        start = at[0]                       # risk set = rows from here on
        R0, R1, R2 = S0[start], S1[start], S2[start]
        D0 = w[D].sum()
        D1 = (w[D, None] * X[D]).sum(axis=0)
        D2 = (w[D, None, None] * (X[D][:, :, None] * X[D][:, None, :])).sum(axis=0)
        grad += X[D].sum(axis=0)
        for l in range(d):
            f = l / d
            a0 = R0 - f * D0
            a1 = R1 - f * D1
            a2 = R2 - f * D2
            m = a1 / a0
            grad -= m
            H += a2 / a0 - np.outer(m, m)
    return grad, H

def _efron_loglik(X, t, e, b, lam=0.0):
    """Penalised Efron partial log-likelihood. Rows sorted by t ascending."""
    eta = X @ b
    sh = eta.max()
    w = np.exp(eta - sh)
    S0 = np.cumsum(w[::-1])[::-1]
    ll = 0.0
    for tt in np.unique(t[e == 1]):
        at = np.flatnonzero(t == tt)
        D = at[e[at] == 1]
        d = len(D)
        R0 = S0[at[0]]
        D0 = w[D].sum()
        ll += (eta[D] - sh).sum()
        for l in range(d):
            a0 = R0 - (l / d) * D0
            if not np.isfinite(a0) or a0 <= 0:
                return -np.inf
            ll -= np.log(a0)
    return float(ll - lam * float(b @ b))

def cox_ridge_fit(X, t, e, lam=0.0, iters=100, tol=1e-10, return_info=False):
    """Ridge-penalised Cox partial likelihood, Efron ties, DAMPED Newton with
    step-halving on the penalised log-likelihood.

    Plain Newton diverges when events are few relative to covariates and the
    likelihood is near-separating: measured on this cohort's concatenated
    baseline at 60 covariates and 66 events, |coefficient| reached 97.6 with a
    gradient norm of 759 before overflowing to non-finite. The line search makes
    each step a non-decrease of the objective, and the fit NEVER returns
    non-finite coefficients: it returns the last finite iterate together with
    `converged=False`, so a caller can refuse the number instead of reporting a
    nan as a result."""
    o = np.argsort(t, kind="mergesort")
    Xs, ts, es = X[o], t[o], e[o]
    p = Xs.shape[1]
    b = np.zeros(p)
    info = {"converged": False, "iterations": 0, "gradient_norm": np.inf,
            "max_abs_coef": 0.0, "halvings": 0, "reason": ""}
    if (es == 1).sum() == 0:
        info["reason"] = "no events in this fit"
        return (b, info) if return_info else b
    ll = _efron_loglik(Xs, ts, es, b, lam)
    for it in range(iters):
        g, H = _efron_terms(Xs, ts, es, b)
        g = g - 2.0 * lam * b
        gn = float(np.linalg.norm(g))
        info.update(iterations=it + 1, gradient_norm=gn,
                    max_abs_coef=float(np.max(np.abs(b))))
        if not np.isfinite(gn):
            info["reason"] = "non-finite gradient"
            break
        if gn < 1e-8:
            info.update(converged=True, reason="gradient below 1e-8")
            break
        Hp = H + 2.0 * lam * np.eye(p)
        try:
            step = np.linalg.solve(Hp, g)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(Hp + 1e-10 * np.eye(p), g, rcond=None)[0]
        if not np.isfinite(step).all():
            info["reason"] = "non-finite Newton step"
            break
        s = 1.0
        accepted = False
        for _h in range(40):
            cand = b + s * step
            llc = _efron_loglik(Xs, ts, es, cand, lam)
            if np.isfinite(llc) and llc >= ll - 1e-12:
                b, ll = cand, llc
                accepted = True
                if _h: info["halvings"] += _h
                break
            s *= 0.5
        if not accepted:
            info.update(converged=(gn < 1e-6),
                        reason="no step improved the objective")
            break
        if np.max(np.abs(s * step)) < tol:
            info.update(converged=True, reason="step below tolerance")
            break
    else:
        info["reason"] = "iteration limit"
    if not np.isfinite(b).all():
        b = np.zeros(p)
        info.update(converged=False, reason="non-finite coefficients; zeroed")
    info["max_abs_coef"] = float(np.max(np.abs(b)))
    return (b, info) if return_info else b

def cox_gradient_norm(X, t, e, b, lam=0.0):
    o = np.argsort(t, kind="mergesort")
    g, _ = _efron_terms(X[o], t[o], e[o], b)
    return float(np.linalg.norm(g - 2.0 * lam * b))

def cox_score_univariate(X, t, e):
    """Vectorised univariate score statistic |U|/sqrt(V), used ONLY to RANK
    candidate features inside a training fold. A screen, not an estimator."""
    o = np.argsort(t, kind="mergesort")
    Xs, es = X[o], e[o]
    n = Xs.shape[0]
    cs1 = np.cumsum(Xs[::-1], axis=0)[::-1]
    cs2 = np.cumsum((Xs**2)[::-1], axis=0)[::-1]
    cnt = np.arange(n, 0, -1).astype(np.float64)[:, None]
    mu = cs1 / cnt
    var = cs2 / cnt - mu**2
    ev = es == 1
    U = (Xs[ev] - mu[ev]).sum(axis=0)
    V = var[ev].sum(axis=0)
    V = np.where(V > 1e-12, V, np.inf)
    return np.abs(U) / np.sqrt(V)

def harrell_c(risk, t, e):
    """Harrell's C over comparable pairs; ties in risk score 0.5, ties in time
    excluded. Higher risk should pair with shorter survival."""
    num = 0.0; den = 0.0
    for i in range(len(t)):
        if e[i] != 1:
            continue
        comp = t > t[i]
        if not comp.any():
            continue
        rj = risk[comp]
        den += comp.sum()
        num += (rj < risk[i]).sum() + 0.5 * (rj == risk[i]).sum()
    return float(num / den) if den > 0 else float("nan")

def validate(seed=20261122, n=400, p=5, grad_tol=1e-8, agree_tol=1e-6):
    """Pre-flight. Returns a dict with a verdict; callers REFUSE TO RUN unless
    verdict == 'AGREES'."""
    from sklearn.preprocessing import StandardScaler
    rg = np.random.default_rng(seed)
    t = rg.exponential(1000.0, size=n)
    e = (rg.random(n) < 0.3).astype(float)
    X = StandardScaler().fit_transform(rg.normal(size=(n, p)))
    b = cox_ridge_fit(X, t, e, 0.0)
    gn = cox_gradient_norm(X, t, e, b, 0.0)
    out = {"our_gradient_norm": gn, "gradient_tolerance": grad_tol,
           "agreement_tolerance": agree_tol,
           "tie_handling": "Efron",
           "reference": "lifelines CoxPHFitter, penalizer 0, precision 1e-12"}
    try:
        import pandas as pd
        from lifelines import CoxPHFitter
        from lifelines.utils import concordance_index
        df = pd.DataFrame(X, columns=[f"x{i}" for i in range(p)])
        df["T"] = t; df["E"] = e
        cph = CoxPHFitter(penalizer=0.0).fit(df, "T", "E",
                                             fit_options={"precision": 1e-12})
        br = cph.params_.values
        out["max_abs_coef_difference"] = float(np.max(np.abs(b - br)))
        out["reference_gradient_norm"] = cox_gradient_norm(X, t, e, br, 0.0)
        r = rg.normal(size=n) + 0.5 * (-t / 1000.0)
        ours_c = harrell_c(r, t, e)
        ref_c = float(concordance_index(t, -r, e))
        out["concordance_ours"] = round(ours_c, 8)
        out["concordance_lifelines"] = round(ref_c, 8)
        out["max_abs_concordance_difference"] = abs(ours_c - ref_c)
        ok = (gn < grad_tol and out["max_abs_coef_difference"] < agree_tol
              and out["max_abs_concordance_difference"] < 1e-9)
        out["verdict"] = "AGREES" if ok else "DISAGREES - the estimators are not usable"
    except Exception as ex:
        out["error"] = str(ex)
        out["verdict"] = "NOT VALIDATED"
    return out

def breslow_agrees_here(X, t, e, lam=0.0):
    """With no tied event times Efron coincides with Breslow. This measures it on
    the given outcome rather than asserting it."""
    o = np.argsort(t, kind="mergesort")
    Xs, ts, es = X[o], t[o], e[o]
    p = Xs.shape[1]
    b = np.zeros(p)
    for _ in range(60):
        eta = Xs @ b; eta -= eta.max(); w = np.exp(eta)
        S0, S1, S2 = _risk_sums(Xs, w)
        ev = np.where(es == 1)[0]
        m = S1[ev] / S0[ev][:, None]
        g = (Xs[ev] - m).sum(axis=0) - 2.0 * lam * b
        H = np.zeros((p, p))
        for i, k in enumerate(ev):
            H += S2[k] / S0[k] - np.outer(m[i], m[i])
        H += 2.0 * lam * np.eye(p)
        try: step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError: break
        b = b + step
        if np.max(np.abs(step)) < 1e-12: break
    be = cox_ridge_fit(X, t, e, lam)
    ties = int((np.unique(t[e == 1], return_counts=True)[1] > 1).sum())
    return {"tied_event_times": ties,
            "max_abs_difference_efron_vs_breslow": float(np.max(np.abs(be - b)))}
