"""
The Recursive Universe — uncertainty propagation for the effective
reproduction coefficient.

Method: Sandberg, Drexler & Ord (2018), "Dissolving the Fermi Paradox"
(arXiv:1806.02404). Instead of a single "best estimate", every factor is given
a range, and the distributions of x and of the observer share are obtained by
Monte Carlo.

    x = N · p · κ · f^α ,   p = P(T) P(B|T) P(E|T,B) P(K|T,B,E)

κ  : observer efficiency ratio = (observers per unit resource in the child) /
     (observers per unit resource in the parent). κ = 1 is the plain model.
f  : the child's computational resources as a fraction of the parent's.

Scenarios
  budget      (MAIN): closed budget. A universe divides a share η of its
                lifetime computational budget among N children: f = η/N, η ≤ 1.
  independent : all factors independent; N·f ≫ 1 is possible, i.e. resource
                conservation is violated. Reported only as a physically
                inconsistent, optimistic upper bound.

How κ is applied to layers (one-off): the gain from skipping physics and
computing only minds can be had only once; if the parent already computes only
minds, the child cannot be more efficient than it. κ is therefore applied only
to the transition from the base layer to the first lower layer; at deeper
transitions κ = 1. The option "κ at every layer" is also computed for
comparison.

P_lower (single pool, one consistent model): layer simplification g is applied
to all samples, independently of the value of x:
    x_0 = κ m w,  x_d = m w g^d (d ≥ 1),  m = N p,  w = f^α
    W_d = κ (m w)^d g^{d(d-1)/2} (d ≥ 1),  W_0 = 1,  P_lower = 1 - 1/Σ W_d
This keeps P_lower continuous in x (no jump at x = 1).

Measures
  single pool (SSA): every parameter sample weighted equally; within it every
                     observer weighted equally.
  per chain   (SSA): every root universe weighted equally; the within-chain
                     share is averaged.
  SIA              : parameter samples are reweighted by the total observer
                     weight S = Σ_d W_d (the base-layer observer count O_0 is
                     taken to be the same in all samples).

P(B|T) is two-valued: if substrate independence (AB) holds, logU[0.1, 1];
otherwise 0 (x = 0). Credence in AB c = 0.5 (a choice).

Run:  python3 uncertainty.py        (full computation -> uncertainty-results.json)
      python3 figures.py            (figures 1–4)
Requires: numpy (and matplotlib for the figures).
"""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LN10 = np.log(10.0)

# ---------------------------------------------------------------------------
# Ranges (log10 lower, log10 upper) — log-uniform; alpha and g uniform
# ---------------------------------------------------------------------------
RANGES = {
    "N":     (0.0, 20.0),   # 1 .. 1e20 attempts
    "PT":    (-3.0, 0.0),
    "PB":    (-1.0, 0.0),   # if AB holds
    "PE":    (-6.0, 0.0),
    "PK":    (-3.0, 0.0),
    "f":     (-12.0, 0.0),  # independent scenario only
    "eta":   (-12.0, 0.0),  # budget scenario, f = eta/N
    "kappa": (0.0, 84.0),   # 1 .. 1e84 (justification: Chapter 9 of the book)
}
ALPHA = (0.0, 1.5)
G = (0.1, 0.9)
C_AB = 0.5
D_CHAIN = 60              # depth cap for the per-chain measure


def sample(n, scenario="budget", seed=0, c_ab=C_AB, kappa_hi=None, ranges=None):
    R = dict(RANGES) if ranges is None else ranges
    if kappa_hi is not None:
        R = dict(R); R["kappa"] = (0.0, float(kappa_hi))
    rng = np.random.default_rng(seed)
    s = {}
    for k in ["N", "PT", "PB", "PE", "PK"]:
        lo, hi = R[k]
        s["l" + k] = rng.uniform(lo, hi, n)
    s["alpha"] = rng.uniform(*ALPHA, n)
    s["g"] = rng.uniform(*G, n)
    s["AB"] = rng.random(n) < c_ab
    lo, hi = R["kappa"]
    s["lk"] = rng.uniform(lo, hi, n) if hi > lo else np.full(n, lo)
    if scenario == "independent":
        s["lf"] = rng.uniform(*R["f"], n)
    elif scenario == "budget":
        s["leta"] = rng.uniform(*R["eta"], n)
        s["lf"] = s["leta"] - s["lN"]
    else:
        raise ValueError(scenario)
    s["lm"] = s["lN"] + s["lPT"] + s["lPB"] + s["lPE"] + s["lPK"]   # m = N p
    s["lw"] = s["alpha"] * s["lf"]                                    # w = f^α
    s["lx_AB"] = s["lm"] + s["lk"] + s["lw"]                          # log10 x0
    s["lx"] = np.where(s["AB"], s["lx_AB"], -np.inf)
    return s


# ---------------------------------------------------------------------------
# Single pool: ln S and P_lower (g applied to all samples)
# ---------------------------------------------------------------------------
def ln_S(lmw, lk, g, per_layer=False, chunk=20000):
    """ln Σ_d W_d.  lmw = log10(m w), lk = log10 κ.
    per_layer=False: W_d = κ (mw)^d g^{d(d-1)/2} (d≥1);  True: W_d = (κ mw)^d g^{...}.
    Since ln W_d is a concave quadratic function of d, the sum is taken exactly
    over a window around the peak d* (down to ln W_max − 60)."""
    lmw = np.asarray(lmw, float); lk = np.asarray(lk, float); g = np.asarray(g, float)
    out = np.zeros(lmw.size)
    a_all = (lmw + (lk if per_layer else 0.0)) * LN10      # ln coefficient (d≥1)
    c_all = np.zeros(lmw.size) if per_layer else lk * LN10
    b_all = np.log(g)
    for i in range(0, lmw.size, chunk):
        sl = slice(i, i + chunk)
        a = a_all[sl]; b = b_all[sl]; c = c_all[sl]
        W = int(np.ceil(np.sqrt(120.0 / np.min(-b)))) + 2
        dstar = np.where(a > 0, a / (-b) + 0.5, 1.0)
        d0 = np.maximum(1, np.round(dstar) - W)
        d = d0[:, None] + np.arange(2 * W + 1)[None, :]
        lnW = c[:, None] + d * a[:, None] + 0.5 * d * (d - 1) * b[:, None]
        mx = np.maximum(lnW.max(axis=1), 0.0)
        tot = np.exp(-mx) + np.exp(lnW - mx[:, None]).sum(axis=1)
        out[sl] = mx + np.log(tot)
    return out


def p_lower_from_lnS(lnS):
    return -np.expm1(-lnS)      # 1 - 1/S


def pool_for_sample(s, per_layer=False):
    """ln S and P_lower for all samples (if AB is false, S = 1, P_lower = 0)."""
    lnS = np.zeros(s["lN"].size)
    ab = s["AB"]
    lnS[ab] = ln_S(s["lm"][ab] + s["lw"][ab], s["lk"][ab], s["g"][ab], per_layer)
    return lnS, p_lower_from_lnS(lnS)


# ---------------------------------------------------------------------------
# Per-chain mean measure (Laplace recursion), one-off κ
# ---------------------------------------------------------------------------
# Total weight of the root S = 1 + κ Σ_{d≥1} Z_d w^d.  E[1/S] = ∫ L(t) dt,
#   a_D = exp(-c_D t),  a_k = exp(-c_k t) exp(m_k (a_{k+1} - 1)),  L = a_0,
#   c_0 = 1, c_k = κ w^k (k ≥ 1), m_k = m g^k.
T_GRID = np.logspace(-9, 2.2, 160)
LNT = np.log(T_GRID)


def p_lower_chain(lm, lw, g, lk=None, D=D_CHAIN):
    lm = np.asarray(lm, float); lw = np.asarray(lw, float); g = np.asarray(g, float)
    lk = np.zeros_like(lm) if lk is None else np.asarray(lk, float)
    m = 10.0 ** lm
    t = T_GRID[None, :]
    lnw = lw * LN10; lnk = lk * LN10; lng = np.log(g)
    with np.errstate(over="ignore"):
        a = np.exp(-np.exp(lnk + D * lnw)[:, None] * t)
        for k in range(D - 1, -1, -1):
            mk = m * np.exp(k * lng)
            ck = np.ones_like(lm) if k == 0 else np.exp(lnk + k * lnw)
            a = np.exp(-ck[:, None] * t + mk[:, None] * (a - 1.0))
    I = np.trapezoid(a * t, LNT, axis=1) + T_GRID[0]
    return np.clip(1.0 - I, 0.0, 1.0)


def chain_direct_mc(m, w, D, trees=20000, seed=3, g=1.0, kappa=1.0):
    """Validation: generate the trees directly."""
    rng = np.random.default_rng(seed)
    fr = np.empty(trees)
    for i in range(trees):
        z = 1; s = 0.0
        for d in range(1, D + 1):
            lam = m * g ** (d - 1) * z
            z = rng.poisson(lam) if lam < 1e6 else int(lam)
            if z == 0:
                break
            s += z * w ** d
        s *= kappa
        fr[i] = s / (1 + s)
    return fr.mean()


def validate():
    rows = []
    for m, f, a, D, g, kap in [(1.0, 0.5, 1.0, 20, 1.0, 1.0), (0.8, 0.5, 1.0, 20, 1.0, 1.0),
                               (3.0, 0.2, 1.0, 20, 1.0, 1.0), (2.0, 0.5, 1.0, 30, 0.5, 1.0),
                               (50.0, 0.01, 1.0, 20, 1.0, 1.0), (0.5, 0.1, 1.0, 20, 0.5, 30.0)]:
        lw = a * np.log10(f)
        lap = float(p_lower_chain(np.array([np.log10(m)]), np.array([lw]), np.array([g]),
                                  np.array([np.log10(kap)]), D=D)[0])
        mc = chain_direct_mc(m, f ** a, D, trees=20000, g=g, kappa=kap)
        rows.append({"m": m, "f": f, "alpha": a, "D": D, "g": g, "kappa": kap,
                     "Laplace": round(lap, 4), "direct MC": round(mc, 4)})
    return rows


# ---------------------------------------------------------------------------
# SIA reweighting
# ---------------------------------------------------------------------------
def _lse(v):
    mx = np.max(v); return mx + np.log(np.sum(np.exp(v - mx)))


def sia_summary(s, lnS):
    """Weight S_i. P_SIA(x>1), P_SIA(x>1|AB), P_lower_SIA = 1 - n/ΣS, ESS."""
    L = _lse(lnS)
    pos = s["lx"] > 0
    ab = s["AB"]
    p_x = float(np.exp(_lse(lnS[pos]) - L)) if pos.any() else 0.0
    L_ab = _lse(lnS[ab])
    p_x_ab = float(np.exp(_lse(lnS[pos & ab]) - L_ab)) if (pos & ab).any() else 0.0
    p_lower = float(-np.expm1(np.log(lnS.size) - L))            # 1 - n/ΣS
    ess = float(np.exp(2 * L - _lse(2 * lnS)))
    top = float(np.exp(lnS.max() - L))
    return {"P_SIA(x>1)": p_x, "P_SIA(x>1 | AB)": p_x_ab, "P_lower SIA": p_lower,
            "effective sample size (ESS)": ess, "share of the heaviest single sample": top,
            "log10 max S": float(lnS.max() / LN10)}


# ---------------------------------------------------------------------------
# Summaries
# ---------------------------------------------------------------------------
def summarize(s, P_lower):
    lxa = s["lx_AB"]; ab = s["AB"]
    q = lambda arr, p: float(np.quantile(arr, p))
    mid = (P_lower[ab] > 0.01) & (P_lower[ab] < 0.9)
    return {
        "n": int(lxa.size),
        "P(x>1)": float(np.mean(s["lx"] > 0)),
        "P(x>1 | AB)": float(np.mean(lxa > 0)),
        "median log10 x | AB": q(lxa, 0.5),
        "5% log10 x | AB": q(lxa, 0.05),
        "95% log10 x | AB": q(lxa, 0.95),
        "std log10 x | AB": float(lxa.std()),
        "P_lower mean": float(P_lower.mean()),
        "P_lower mean | AB": float(P_lower[ab].mean()),
        "P(P_lower>0.5 | AB)": float(np.mean(P_lower[ab] > 0.5)),
        "P(P_lower>0.9 | AB)": float(np.mean(P_lower[ab] > 0.9)),
        "P(P_lower<0.01 | AB)": float(np.mean(P_lower[ab] < 0.01)),
        "P(0.01<P_lower<0.9 | AB)": float(np.mean(mid)),
    }


def sobol_first_order(s, bins=100, scenario="budget"):
    """First-order Sobol indices of log10 x0 (quantile binning), conditional on AB."""
    y = s["lx_AB"]; V = y.var()
    cols = {"N": s["lN"], "P(T)": s["lPT"], "P(B|T)": s["lPB"], "P(E|T,B)": s["lPE"],
            "P(K|T,B,E)": s["lPK"], "κ": s["lk"], "α": s["alpha"]}
    cols["η" if scenario == "budget" else "f"] = s["leta"] if scenario == "budget" else s["lf"]
    out = {}
    for k, v in cols.items():
        if np.ptp(v) == 0:
            out[k] = 0.0; continue
        edges = np.quantile(v, np.linspace(0, 1, bins + 1))
        idx = np.clip(np.searchsorted(edges, v, side="right") - 1, 0, bins - 1)
        cm = np.bincount(idx, weights=y, minlength=bins) / np.bincount(idx, minlength=bins)
        out[k] = float(cm.var() / V)
    out["_sum (excluding interactions)"] = float(sum(out.values()))
    out["_Var(log10 x)"] = float(V)
    return out


def measure_compare(s, nsub=60000, seed=11, chunk=2000):
    """Single pool vs per chain (both SSA-type), on the same samples, AB true."""
    rng = np.random.default_rng(seed)
    idx = rng.choice(s["lN"].size, nsub, replace=False)
    idx = idx[s["AB"][idx]]
    lm = s["lm"][idx]; lw = s["lw"][idx]; lk = s["lk"][idx]; g = s["g"][idx]
    lx = s["lx_AB"][idx]
    pool = p_lower_from_lnS(ln_S(lm + lw, lk, g))
    ch = np.empty_like(pool)
    for i in range(0, lx.size, chunk):
        sl = slice(i, i + chunk)
        ch[sl] = p_lower_chain(lm[sl], lw[sl], g[sl], lk[sl])
    diff = pool - ch
    near = np.abs(lx) < 1.0
    return {
        "samples (AB true)": int(lx.size),
        "single pool: mean P_lower": float(pool.mean()),
        "per chain: mean P_lower": float(ch.mean()),
        "single pool: P(P_lower>0.5)": float(np.mean(pool > 0.5)),
        "per chain: P(P_lower>0.5)": float(np.mean(ch > 0.5)),
        "same majority verdict": float(np.mean((pool > 0.5) == (ch > 0.5))),
        "|difference| 95%": float(np.quantile(np.abs(diff), 0.95)),
        "|difference| max": float(np.abs(diff).max()),
        "P(|difference|>0.1)": float(np.mean(np.abs(diff) > 0.1)),
        "|log10 x|<1 share of samples": float(near.mean()),
        "|log10 x|<1: mean |difference|": float(np.abs(diff[near]).mean()) if near.any() else None,
        "|log10 x|<1: P(|difference|>0.1)": float(np.mean(np.abs(diff[near]) > 0.1)) if near.any() else None,
        "|log10 x|<1: same majority verdict": float(np.mean((pool[near] > 0.5) == (ch[near] > 0.5))) if near.any() else None,
    }


def narrow_ranges(factor=0.2):
    """Narrow every log-range around its midpoint by the ratio 'factor'."""
    R = {}
    for k, (lo, hi) in RANGES.items():
        mid = 0.5 * (lo + hi); half = 0.5 * (hi - lo) * factor
        R[k] = (mid - half, mid + half)
    return R


def scenario_block(s, label, sia=True, chain=True, per_layer=True):
    lnS, P = pool_for_sample(s)
    r = {"summary": summarize(s, P)}
    if per_layer:
        _, P2 = pool_for_sample(s, per_layer=True)
        r["κ at every layer: P_lower mean | AB"] = float(P2[s["AB"]].mean())
    if sia:
        r["SIA"] = sia_summary(s, lnS)
    if chain:
        r["measure_SSA"] = measure_compare(s)
    return r, lnS, P


def run(n=1_000_000, out_json=os.path.join(HERE, "uncertainty-results.json")):
    """Full computation. Returns (results, samples); the samples are reused by
    figures.py for Figure 4."""
    res = {"validation": validate()}
    S = {}
    # MAIN: closed budget, κ ~ logU[1, 1e84]
    s = sample(n, "budget", seed=2026); S["budget"] = s
    r, lnS, P = scenario_block(s, "budget")
    r["sobol_log10x"] = sobol_first_order(s, scenario="budget")
    r["alpha_conditional P(x>1|AB)"] = {
        f"α∈[{lo},{hi})": float(np.mean(s["lx_AB"][(s["alpha"] >= lo) & (s["alpha"] < hi)] > 0))
        for lo, hi in [(0, 0.5), (0.5, 1.0), (1.0, 1.5)]}
    res["budget_kappa_open"] = r
    S["budget_P"] = P
    # closed budget, κ = 1
    s1 = sample(n, "budget", seed=2026, kappa_hi=0.0); S["budget_k1"] = s1
    r1, lnS1, P1 = scenario_block(s1, "budget_k1", per_layer=False)
    r1["sobol_log10x"] = sobol_first_order(s1, scenario="budget")
    r1["alpha_conditional P(x>1|AB)"] = {
        f"α∈[{lo},{hi})": float(np.mean(s1["lx_AB"][(s1["alpha"] >= lo) & (s1["alpha"] < hi)] > 0))
        for lo, hi in [(0, 0.5), (0.5, 1.0), (1.0, 1.5)]}
    r1["max x / p for α≥1 (algebraically ≤ η ≤ 1)"] = float(
        np.max(10 ** (s1["lx_AB"] - (s1["lm"] - s1["lN"]))[s1["alpha"] >= 1]))
    res["budget_kappa1"] = r1
    S["budget_k1_P"] = P1
    # independent (inconsistent upper bound), κ=1 and κ open
    for lab, kh in [("independent_kappa1", 0.0), ("independent_kappa_open", None)]:
        sb = sample(n // 2, "independent", seed=2027, kappa_hi=kh)
        rb, _, _ = scenario_block(sb, lab, chain=False, per_layer=False)
        res[lab] = rb
        S[lab] = sb
    # sensitivity to the upper end of κ (main scenario)
    kd = {}
    for k in [0, 6, 12, 24, 48, 84]:
        sk = sample(300_000, "budget", seed=31, kappa_hi=float(k))
        lnSk, Pk = pool_for_sample(sk)
        sia = sia_summary(sk, lnSk)
        kd[f"κ ≤ 1e{k}"] = {"P(x>1|AB)": float(np.mean(sk["lx_AB"] > 0)),
                            "P(x>1)": float(np.mean(sk["lx"] > 0)),
                            "P_lower mean (SSA)": float(Pk.mean()),
                            "P_lower mean | AB (SSA)": float(Pk[sk["AB"]].mean()),
                            "P_SIA(x>1)": sia["P_SIA(x>1)"], "P_lower SIA": sia["P_lower SIA"]}
        mc = measure_compare(sk, nsub=40000, seed=12)
        kd[f"κ ≤ 1e{k}"]["P_lower mean | AB, per chain (SSA)"] = mc["per chain: mean P_lower"]
        kd[f"κ ≤ 1e{k}"]["P_lower mean | AB, single pool, same subset"] = mc["single pool: mean P_lower"]
        kd[f"κ ≤ 1e{k}"]["same majority verdict"] = mc["same majority verdict"]
    res["kappa_upper_end"] = kd
    # upper end of N and lower end of η (main scenario, κ open and κ=1)
    for key, var, vals in [("N_upper_end", "N", [6, 10, 15, 20]),
                           ("eta_lower_end", "eta", [-3, -6, -12, -20])]:
        d = {}
        for v in vals:
            R = dict(RANGES); R[var] = (0.0, float(v)) if var == "N" else (float(v), 0.0)
            row = {}
            for kl, kh in [("κ open", None), ("κ=1", 0.0)]:
                sx = sample(300_000, "budget", seed=41, ranges=R, kappa_hi=kh)
                row[kl] = float(np.mean(sx["lx_AB"] > 0))
            d[f"{var} {'≤' if var == 'N' else '≥'} 1e{v}"] = row
        res[key] = d
    # bimodality: with narrow ranges (every log-range narrowed to 20%)
    bm = {}
    for kl, kh in [("κ open", None), ("κ=1", 0.0)]:
        for lab, R in [("wide (main)", RANGES), ("narrow (×0.2)", narrow_ranges(0.2))]:
            Rr = dict(R)
            if kh is not None:
                Rr["kappa"] = (0.0, 0.0)
            sx = sample(300_000, "budget", seed=51, ranges=Rr)
            _, Px = pool_for_sample(sx)
            bm[f"{kl}, {lab}"] = {
                "P(0.01<P_lower<0.9 | AB)": float(np.mean((Px[sx["AB"]] > 0.01) & (Px[sx["AB"]] < 0.9))),
                "std log10 x": float(sx["lx_AB"].std())}
    res["bimodality"] = bm
    # bimodality in the independent scenario, whose median is close to one (κ=1)
    for lab, R in [("independent κ=1, wide", RANGES), ("independent κ=1, narrow (×0.2)", narrow_ranges(0.2))]:
        Rr = dict(R); Rr["kappa"] = (0.0, 0.0)
        sx = sample(300_000, "independent", seed=52, ranges=Rr)
        _, Px = pool_for_sample(sx)
        bm[lab] = {"P(0.01<P_lower<0.9 | AB)": float(np.mean((Px[sx["AB"]] > 0.01) & (Px[sx["AB"]] < 0.9))),
                   "std log10 x": float(sx["lx_AB"].std()),
                   "median log10 x": float(np.median(sx["lx_AB"]))}
    # physical ceiling: the child's observer weight cannot exceed what the most
    # efficient use of its resources (computing only minds) allows:
    # κ f^α ≤ K_PHYS · f,  K_PHYS = 1e84 (main scenario, first transition)
    s = S["budget"]
    lk_cap = np.minimum(s["lk"], RANGES["kappa"][1] + s["lf"] - s["lw"])
    sc = dict(s); sc["lk"] = lk_cap
    sc["lx_AB"] = s["lm"] + lk_cap + s["lw"]; sc["lx"] = np.where(s["AB"], sc["lx_AB"], -np.inf)
    _, Pc = pool_for_sample(sc)
    res["physical_ceiling_main"] = {
        "share of samples bound by the ceiling": float(np.mean(lk_cap < s["lk"])),
        "P(x>1 | AB)": float(np.mean(sc["lx_AB"] > 0)),
        "P(x>1)": float(np.mean(sc["lx"] > 0)),
        "P_lower mean": float(Pc.mean())}
    # is the conditional budget result independent of the measure? κ=1, α≥1 subset
    s1 = S["budget_k1"]; sub = s1["alpha"] >= 1
    ss = {k: (v[sub] if isinstance(v, np.ndarray) else v) for k, v in s1.items()}
    lnSs, Ps = pool_for_sample(ss)
    res["conditional_result_kappa1_alpha_ge1"] = {
        "n": int(sub.sum()),
        "max x": float(10 ** ss["lx_AB"].max()),
        "max P_lower / p": float(np.max(Ps[ss["AB"]] / 10 ** (ss["lm"] - ss["lN"])[ss["AB"]])),
        "P_lower mean (SSA)": float(Ps.mean()),
        "SIA": sia_summary(ss, lnSs)}
    # sensitivity to c (credence in AB), main scenario
    pa = res["budget_kappa_open"]["summary"]["P(x>1 | AB)"]
    pa1 = res["budget_kappa1"]["summary"]["P(x>1 | AB)"]
    res["c_sensitivity"] = {f"c={c}": {"κ open": c * pa, "κ=1": c * pa1}
                            for c in [0.27, 0.39, 0.5, 0.67]}
    if out_json:
        with open(out_json, "w", encoding="utf-8") as fh:
            json.dump(res, fh, ensure_ascii=False, indent=1)
    return res, S


if __name__ == "__main__":
    import sys
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
    r, _ = run(n)
    print(json.dumps(r, ensure_ascii=False, indent=1))
