# -*- coding: utf-8 -*-
"""Test of C5: generalization of the god concept — information block or political block?
Preregistration: preregistration.md. Data: data/ folder (see data-sources.md;
download with ./fetch_data.sh).
Run: python3 analysis.py  -> results.json, ../figures/fig5-data.png
"""
import json, os, warnings
import numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.miscmodels.ordinal_model import OrderedModel
from scipy import stats

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data") + "/"
OUT = {}

def lr(full, red, kfull=None, kred=None):
    stat = 2 * (full.llf - red.llf)
    df = (kfull if kfull is not None else full.df_model) - (kred if kred is not None else red.df_model)
    return dict(LR=round(stat, 2), df=int(df), p=float(stats.chi2.sf(stat, df)),
                dAIC=round(red.aic - full.aic, 2))

def wald_block(model_cluster, names):
    """Block Wald test with cluster-robust covariance (H0: all coefficients are 0)."""
    p = model_cluster.params; V = model_cluster.cov_params()
    b = p[names].values; Vb = V.loc[names, names].values
    W = float(b @ np.linalg.pinv(Vb) @ b)
    return dict(W=round(W, 2), df=len(names), p=float(stats.chi2.sf(W, len(names))))

def zs(s):
    return (s - s.mean()) / s.std()

# ------------------------------------------------------------------ SCCS
d = pd.read_csv(D + "sccs_data.csv", low_memory=False)
soc = pd.read_csv(D + "sccs_societies.csv")
gl = pd.read_csv(D + "glottolog_languages.csv", low_memory=False)
vars_ = {"SCCS238": "god", "SCCS237": "hierarchy", "SCCS1122": "population",
         "SCCS149": "writing", "SCCS155": "money"}
w = (d[d.Var_ID.isin(vars_)].drop_duplicates(["Soc_ID", "Var_ID"])
     .assign(code=lambda x: x.Code_ID.str.split("-").str[-1])
     .pivot(index="Soc_ID", columns="Var_ID", values="code").rename(columns=vars_))
w = w.apply(pd.to_numeric, errors="coerce")
w = w.join(soc.set_index("ID")[["Name", "Glottocode", "region"]])
g = gl.set_index("Glottocode")
fam_name = gl.set_index("ID")["Name"]
w["family"] = w.Glottocode.map(g["Family_ID"]).fillna(w.Glottocode)  # isolates form their own family
w["family_name"] = w.family.map(fam_name).fillna(w.family)
w["macro"] = w.Glottocode.map(g["Macroarea"]).fillna("unknown")
s = w.dropna(subset=list(vars_.values())).copy()
s["god"] = s.god.astype(int)
s["moralizing"] = (s.god == 4).astype(int)
POL, INF = ["hierarchy", "population"], ["writing", "money"]
for c in POL + INF:
    s[c + "_z"] = zs(s[c])
POLz, INFz = [c + "_z" for c in POL], [c + "_z" for c in INF]
mac = pd.get_dummies(s.macro, prefix="m", drop_first=True).astype(float)
OUT["sccs_n"] = len(s)
OUT["sccs_n_families"] = int(s.family.nunique())
OUT["sccs_god_distribution"] = s.god.value_counts().sort_index().to_dict()
OUT["sccs_correlation"] = s[POL + INF + ["god"]].corr(method="spearman").round(2).to_dict()

def ordfit(cols):
    X = pd.concat([mac, s[cols]], axis=1) if cols else mac
    return OrderedModel(s.god, X, distr="logit").fit(method="bfgs", maxiter=5000, disp=False)
o = {k: ordfit(c) for k, c in {"M0": [], "MS": POLz, "MB": INFz, "MSB": POLz + INFz}.items()}
k = {kk: len(v.params) for kk, v in o.items()}
OUT["sccs_ordinal"] = {
    "information_remaining": lr(o["MSB"], o["MS"], k["MSB"], k["MS"]),
    "political_remaining": lr(o["MSB"], o["MB"], k["MSB"], k["MB"]),
    "AIC": {kk: round(v.aic, 1) for kk, v in o.items()},
    "coef_MSB": {c: [round(o["MSB"].params[c], 3), round(o["MSB"].bse[c], 3), float(o["MSB"].pvalues[c])] for c in POLz + INFz},
}

# binary logistic + Wald clustered by language family
def logit(y, X, groups=None):
    X = sm.add_constant(X)
    m = sm.Logit(y, X).fit(disp=False, maxiter=500)
    mc = None
    if groups is not None:
        mc = sm.Logit(y, X).fit(disp=False, maxiter=500, cov_type="cluster",
                               cov_kwds={"groups": pd.factorize(groups)[0]})
    return m, mc
b = {kk: logit(s.moralizing, pd.concat([mac, s[c]], axis=1) if c else mac, s.family)
     for kk, c in {"M0": [], "MS": POLz, "MB": INFz, "MSB": POLz + INFz}.items()}
OUT["sccs_binary"] = {
    "information_remaining": lr(b["MSB"][0], b["MS"][0]),
    "political_remaining": lr(b["MSB"][0], b["MB"][0]),
    "coef_MSB": {c: [round(b["MSB"][0].params[c], 3), round(b["MSB"][0].bse[c], 3), float(b["MSB"][0].pvalues[c])] for c in POLz + INFz},
    "wald_family_information": wald_block(b["MSB"][1], INFz),
    "wald_family_political": wald_block(b["MSB"][1], POLz),
}
# Family-clustered Wald for the ordinal model: done with the binary model above;
# for the ordinal model, a cluster bootstrap over language families
rng = np.random.default_rng(42)
fams = s.family.unique(); bb = []
for _ in range(300):
    pick = rng.choice(fams, len(fams), replace=True)
    ss = pd.concat([s[s.family == f] for f in pick])
    mk = pd.get_dummies(ss.macro, prefix="m", drop_first=True).astype(float)
    try:
        r = OrderedModel(ss.god, pd.concat([mk, ss[POLz + INFz]], axis=1), distr="logit").fit(method="bfgs", maxiter=3000, disp=False)
        bb.append(r.params[POLz + INFz].values)
    except Exception:
        pass
bb = np.array(bb); est = o["MSB"].params[POLz + INFz].values
def bwald(idx):
    V = np.cov(bb[:, idx].T); e = est[idx]
    W = float(e @ np.linalg.pinv(V) @ e); return dict(W=round(W, 2), df=len(idx), p=float(stats.chi2.sf(W, len(idx))), B=len(bb))
OUT["sccs_ordinal_family_bootstrap"] = {"political": bwald([0, 1]), "information": bwald([2, 3]),
    "coef_CI95": {c: [round(np.percentile(bb[:, i], 2.5), 3), round(np.percentile(bb[:, i], 97.5), 3)] for i, c in enumerate(POLz + INFz)}}
# VIF
from statsmodels.stats.outliers_influence import variance_inflation_factor as vif
Xv = sm.add_constant(s[POLz + INFz])
OUT["sccs_VIF"] = {c: round(vif(Xv.values, i), 2) for i, c in enumerate(Xv.columns) if c != "const"}
# for the figure / description: share with a moralizing god by hierarchy level and by writing level
OUT["sccs_rate_by_hierarchy"] = s.groupby("hierarchy").moralizing.agg(["mean", "size"]).round(3).reset_index().values.tolist()
OUT["sccs_rate_by_writing"] = s.groupby("writing").moralizing.agg(["mean", "size"]).round(3).reset_index().values.tolist()

# ------------------------------------------------------------------ SESHAT
F = D + "seshat_equinox_2022.xlsx"
ag = pd.read_excel(F, "AggrSCWarAgriRelig")
imp = pd.read_excel(F, "ImpSCDat")
pol = pd.read_excel(F, "Polities").drop_duplicates("PolID")
nga = pd.read_excel(F, "NGAs")
ag = ag[(ag.uniq == "y") & (ag.Dupl == "n")]
imp = imp[(imp.uniq == "y") & (imp.Dupl == "n")]
z = ag[["NGA", "PolID", "Time", "MSP", "Infra"]].merge(
    imp[["NGA", "PolID", "Time", "Pop", "Terr", "Cap", "Hier", "Gov", "Info", "Money"]],
    on=["NGA", "PolID", "Time"])
z = z.merge(pol[["PolID", "World Region", "Family"]], on="PolID", how="left")
SP, SI = ["Pop", "Terr", "Cap", "Hier", "Gov"], ["Info", "Money"]
z = z.dropna(subset=["MSP"] + SP + SI).copy()
z["msp_bin"] = (z.MSP >= 0.5).astype(int)
z["time"] = z.Time / 1000.0
for c in SP + SI + ["Infra"]:
    z[c + "_z"] = zs(z[c])
SPz, SIz = [c + "_z" for c in SP], [c + "_z" for c in SI]
reg = pd.get_dummies(z["World Region"], prefix="r", drop_first=True).astype(float)
ctrl = pd.concat([reg, z[["time"]]], axis=1)
OUT["seshat_n"] = len(z); OUT["seshat_n_nga"] = int(z.NGA.nunique()); OUT["seshat_n_polities"] = int(z.PolID.nunique())
OUT["seshat_n_families"] = int(z.Family.nunique()); OUT["seshat_msp_bin_rate"] = round(z.msp_bin.mean(), 3)
OUT["seshat_correlation"] = z[SP + SI + ["MSP"]].corr(method="spearman").round(2).to_dict()
mods = {kk: logit(z.msp_bin, pd.concat([ctrl, z[c]], axis=1) if c else ctrl, z.NGA)
        for kk, c in {"M0": [], "MS": SPz, "MB": SIz, "MSB": SPz + SIz}.items()}
famc = logit(z.msp_bin, pd.concat([ctrl, z[SPz + SIz]], axis=1), z.Family.fillna("?"))[1]
OUT["seshat_binary"] = {
    "information_remaining": lr(mods["MSB"][0], mods["MS"][0]),
    "political_remaining": lr(mods["MSB"][0], mods["MB"][0]),
    "AIC": {kk: round(v[0].aic, 1) for kk, v in mods.items()},
    "coef_MSB": {c: [round(mods["MSB"][0].params[c], 3), round(mods["MSB"][0].bse[c], 3), float(mods["MSB"][0].pvalues[c])] for c in SPz + SIz},
    "wald_NGA_information": wald_block(mods["MSB"][1], SIz), "wald_NGA_political": wald_block(mods["MSB"][1], SPz),
    "wald_family_information": wald_block(famc, SIz), "wald_family_political": wald_block(famc, SPz),
}
Xv = sm.add_constant(z[SPz + SIz])
OUT["seshat_VIF"] = {c: round(vif(Xv.values, i), 2) for i, c in enumerate(Xv.columns) if c != "const"}
# robustness 2: continuous MSP, OLS, clustered by NGA
def ols(cols, fe=False):
    X = pd.concat([ctrl, z[cols]], axis=1)
    if fe:
        X = pd.concat([z[["time"]], z[cols], pd.get_dummies(z.NGA, prefix="n", drop_first=True).astype(float)], axis=1)
    X = sm.add_constant(X)
    return sm.OLS(z.MSP, X).fit(), sm.OLS(z.MSP, X).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(z.NGA)[0]})
o2 = {kk: ols(c) for kk, c in {"MS": SPz, "MB": SIz, "MSB": SPz + SIz}.items()}
OUT["seshat_ols_continuous"] = {"information_remaining": lr(o2["MSB"][0], o2["MS"][0]), "political_remaining": lr(o2["MSB"][0], o2["MB"][0]),
    "wald_NGA_information": wald_block(o2["MSB"][1], SIz), "wald_NGA_political": wald_block(o2["MSB"][1], SPz),
    "coef": {c: [round(o2["MSB"][1].params[c], 3), round(o2["MSB"][1].bse[c], 3)] for c in SPz + SIz}}
# robustness 3: NGA fixed effects (change over time within a region)
o3 = {kk: ols(c, fe=True) for kk, c in {"MS": SPz, "MB": SIz, "MSB": SPz + SIz}.items()}
OUT["seshat_NGA_fixed_effects"] = {"information_remaining": lr(o3["MSB"][0], o3["MS"][0]), "political_remaining": lr(o3["MSB"][0], o3["MB"][0]),
    "wald_NGA_information": wald_block(o3["MSB"][1], SIz), "wald_NGA_political": wald_block(o3["MSB"][1], SPz),
    "coef": {c: [round(o3["MSB"][1].params[c], 3), round(o3["MSB"][1].bse[c], 3)] for c in SPz + SIz}}

# ------------------------------------------------------------------ ROBUSTNESS NOT IN THE PREREGISTRATION (added afterwards)
# E1 SCCS: effect of world religions (Islam, Christianity, Buddhism, Hinduism) — Rosenblatt et al. 2011, SCCS2002
dr = d[d.Var_ID == "SCCS2002"].drop_duplicates("Soc_ID").set_index("Soc_ID").Code_ID.str.split("-").str[-1]
s["world_religion"] = (pd.to_numeric(s.index.map(dr), errors="coerce") > 0).astype(float)
s["wr_unknown"] = s.index.map(dr).isna()
OUT["sccs_world_religion"] = {"n_world_religion": int(s.world_religion.sum()),
    "moralizing_rate_world_religion": round(s[s.world_religion == 1].moralizing.mean(), 3),
    "moralizing_rate_local": round(s[s.world_religion == 0].moralizing.mean(), 3)}
def ord_on(df, cols, extra=None):
    mk = pd.get_dummies(df.macro, prefix="m", drop_first=True).astype(float)
    parts = [mk] + ([df[extra]] if extra else []) + ([df[cols]] if cols else [])
    return OrderedModel(df.god, pd.concat(parts, axis=1), distr="logit").fit(method="bfgs", maxiter=5000, disp=False)
r = {kk: ord_on(s, c, ["world_religion"]) for kk, c in {"MS": POLz, "MB": INFz, "MSB": POLz + INFz}.items()}
kk_ = {a: len(v.params) for a, v in r.items()}
OUT["E1_sccs_world_religion_controlled"] = {"information_remaining": lr(r["MSB"], r["MS"], kk_["MSB"], kk_["MS"]),
    "political_remaining": lr(r["MSB"], r["MB"], kk_["MSB"], kk_["MB"]),
    "coef": {c: [round(r["MSB"].params[c], 3), round(r["MSB"].bse[c], 3)] for c in POLz + INFz + ["world_religion"]}}
lo_ = s[s.world_religion == 0].copy()
r = {kk: ord_on(lo_, c) for kk, c in {"MS": POLz, "MB": INFz, "MSB": POLz + INFz}.items()}
kk_ = {a: len(v.params) for a, v in r.items()}
OUT["E1_sccs_local_religions_only"] = {"n": len(lo_), "n_moralizing_god": int(lo_.moralizing.sum()),
    "n_writing_4plus": int((lo_.writing >= 4).sum()),
    "information_remaining": lr(r["MSB"], r["MS"], kk_["MSB"], kk_["MS"]),
    "political_remaining": lr(r["MSB"], r["MB"], kk_["MSB"], kk_["MB"]),
    "coef": {c: [round(r["MSB"].params[c], 3), round(r["MSB"].bse[c], 3)] for c in POLz + INFz}}
# E2 Seshat: remove sacred texts and religious literature from the information score (circularity check)
ts = pd.read_excel(F, "TSDat123").replace(-999, np.nan)
ts = ts[(ts.uniq == "y") & (ts.Dupl == "n")]
iv = ["Mnemonic", "NonWRecord", "WRecord", "Script", "NonPhWrit", "PhAlph", "Lists", "Calendar",
      "PractLit", "History", "Philosophy", "SciLit", "Fiction"]
ts["Info13"] = ts[iv].mean(axis=1)
z2 = z.merge(ts[["NGA", "PolID", "Time", "Info13"]], on=["NGA", "PolID", "Time"], how="left").dropna(subset=["Info13"])
z2["Info13_z"] = zs(z2.Info13)
reg2 = pd.get_dummies(z2["World Region"], prefix="r", drop_first=True).astype(float)
c2 = pd.concat([reg2, z2[["time"]]], axis=1)
I2 = ["Info13_z", "Money_z"]
m2 = {kk: logit(z2.msp_bin, pd.concat([c2, z2[c]], axis=1), z2.NGA) for kk, c in {"MS": SPz, "MB": I2, "MSB": SPz + I2}.items()}
OUT["E2_seshat_info_without_religion"] = {"n": len(z2), "information_remaining": lr(m2["MSB"][0], m2["MS"][0]),
    "political_remaining": lr(m2["MSB"][0], m2["MB"][0]),
    "wald_NGA_information": wald_block(m2["MSB"][1], I2), "wald_NGA_political": wald_block(m2["MSB"][1], SPz),
    "coef": {c: [round(m2["MSB"][0].params[c], 3), round(m2["MSB"][0].bse[c], 3)] for c in SPz + I2}}
# E3 Seshat: Infra control (in the preregistration; rows with missing values dropped)
z3 = z.dropna(subset=["Infra"]).copy()
c3 = pd.concat([pd.get_dummies(z3["World Region"], prefix="r", drop_first=True).astype(float), z3[["time", "Infra_z"]]], axis=1)
m3 = {kk: logit(z3.msp_bin, pd.concat([c3, z3[c]], axis=1))[0] for kk, c in {"MS": SPz, "MB": SIz, "MSB": SPz + SIz}.items()}
OUT["seshat_infra_control"] = {"n": len(z3), "information_remaining": lr(m3["MSB"], m3["MS"]), "political_remaining": lr(m3["MSB"], m3["MB"])}

# ================================================================== EXPLORATORY (not preregistered; added after the review round)
# None of the models in this section is in the preregistration. They do not enter the decision rule;
# they only show how sensitive the main result is to model specification and to the Abrahamic bias
# of the measure. Deviations: results.md, "Deviations".
EXP = {"note": "EXPLORATORY: not preregistered; does not enter the decision rule."}

def conv(m):
    try:
        return bool(m.mle_retvals.get("converged", True))
    except Exception:
        return None

def blocks_ord(df, pol, inf, ctrl_cols=None):
    """Ordinal logit: M_S, M_B, M_SB; macro-area fixed effects; optional extra control columns."""
    mk = pd.get_dummies(df.macro, prefix="m", drop_first=True).astype(float)
    base = [mk] + ([df[ctrl_cols]] if ctrl_cols else [])
    f = lambda cols: OrderedModel(df.god, pd.concat(base + [df[cols]], axis=1), distr="logit").fit(method="bfgs", maxiter=8000, disp=False)
    m = {"MS": f(pol), "MB": f(inf), "MSB": f(pol + inf)}
    kk = {a: len(v.params) for a, v in m.items()}
    return {"n": len(df), "information_remaining": lr(m["MSB"], m["MS"], kk["MSB"], kk["MS"]),
            "political_remaining": lr(m["MSB"], m["MB"], kk["MSB"], kk["MB"]),
            "converged": all(conv(v) for v in m.values())}

def blocks_bin(df, pol, inf, ctrl_cols=None, groups=None):
    mk = pd.get_dummies(df.macro, prefix="m", drop_first=True).astype(float)
    base = [mk] + ([df[ctrl_cols]] if ctrl_cols else [])
    f = lambda cols: sm.Logit(df.moralizing, sm.add_constant(pd.concat(base + [df[cols]], axis=1))).fit(disp=False, maxiter=1000)
    m = {"MS": f(pol), "MB": f(inf), "MSB": f(pol + inf)}
    out = {"n": len(df), "information_remaining": lr(m["MSB"], m["MS"], len(m["MSB"].params), len(m["MS"].params)),
           "political_remaining": lr(m["MSB"], m["MB"], len(m["MSB"].params), len(m["MB"].params)),
           "converged": all(conv(v) for v in m.values())}
    return out

# K1 — hierarchy as categorical (code 1 reference; indicators for 2..5) + population
H = pd.get_dummies(s.hierarchy.astype(int), prefix="hk", drop_first=True).astype(float)
for c in H.columns:
    s[c] = H[c]
HK = list(H.columns)
EXP["K1_sccs_hierarchy_categorical"] = {"ordinal": blocks_ord(s, HK + ["population_z"], INFz),
                                        "binary": blocks_bin(s, HK + ["population_z"], INFz)}
# K1b — same model + world-religion control
EXP["K1b_sccs_categorical_world_religion"] = {"ordinal": blocks_ord(s, HK + ["population_z"], INFz, ["world_religion"])}
# K2 — hierarchy quadratic
s["hierarchy_z2"] = s.hierarchy_z ** 2
EXP["K2_sccs_hierarchy_quadratic"] = {"ordinal": blocks_ord(s, ["hierarchy_z", "hierarchy_z2", "population_z"], INFz),
                                      "binary": blocks_bin(s, ["hierarchy_z", "hierarchy_z2", "population_z"], INFz)}
# K3 — excluding the 12 societies with hierarchy code 5 (linear, preregistered specification)
t5 = s[s.hierarchy < 5].copy()
for c in POL + INF:
    t5[c + "_z"] = zs(t5[c])
EXP["K3_sccs_code5_excluded"] = {"excluded": s[s.hierarchy == 5][["Name", "god"]].values.tolist(),
                                 "ordinal": blocks_ord(t5, POLz, INFz), "binary": blocks_bin(t5, POLz, INFz)}
# K4 — East/Southeast Asia indicator (D-PLACE regions: China, Eastern Asia, Indo-China, Malesia)
ESA = ["China", "Eastern Asia", "Indo-China", "Malesia"]
s["east_se_asia"] = s.region.isin(ESA).astype(float)
EXP["K4_sccs_east_se_asia"] = {
    "regions": ESA, "n_east_se_asia": int(s.east_se_asia.sum()),
    "moralizing_rate_east_se_asia": round(s[s.east_se_asia == 1].moralizing.mean(), 3),
    "moralizing_rate_other": round(s[s.east_se_asia == 0].moralizing.mean(), 3),
    "linear_ordinal": blocks_ord(s, POLz, INFz, ["east_se_asia"]),
    "linear_binary": blocks_bin(s, POLz, INFz, ["east_se_asia"]),
    "categorical_ordinal": blocks_ord(s, HK + ["population_z"], INFz, ["east_se_asia"])}
# Rates by hierarchy level (descriptive)
EXP["sccs_rate_by_hierarchy"] = s.groupby("hierarchy").moralizing.agg(["mean", "size"]).round(3).reset_index().values.tolist()
EXP["sccs_coding_notes"] = {n: int(s.loc[s.Name == n, "god"].iloc[0]) for n in ["Babylonians", "Javanese", "Hebrews"] if (s.Name == n).any()}
EXP["sccs_coding_notes_world_religion"] = {n: float(s.loc[s.Name == n, "world_religion"].iloc[0]) for n in ["Babylonians", "Javanese", "Hebrews"] if (s.Name == n).any()}

# Seshat exploratory
# S1 — Hier quadratic
z["Hier_z2"] = z.Hier_z ** 2
SPq = SPz + ["Hier_z2"]
mq = {kk: logit(z.msp_bin, pd.concat([ctrl, z[c]], axis=1), z.NGA) for kk, c in {"MS": SPq, "MB": SIz, "MSB": SPq + SIz}.items()}
EXP["S1_seshat_hier_quadratic"] = {"information_remaining": lr(mq["MSB"][0], mq["MS"][0]), "political_remaining": lr(mq["MSB"][0], mq["MB"][0])}
# S2 — excluding East and Southeast Asia records (exclusion rather than an indicator, because the
#       region fixed effect already contains these categories)
zx = z[~z["World Region"].isin(["EastAsia", "SoutheastAsia"])].copy()
rx = pd.get_dummies(zx["World Region"], prefix="r", drop_first=True).astype(float)
cx = pd.concat([rx, zx[["time"]]], axis=1)
mx = {kk: logit(zx.msp_bin, pd.concat([cx, zx[c]], axis=1))[0] for kk, c in {"MS": SPz, "MB": SIz, "MSB": SPz + SIz}.items()}
EXP["S2_seshat_east_se_asia_excluded"] = {"n": len(zx), "n_excluded": int(len(z) - len(zx)),
    "information_remaining": lr(mx["MSB"], mx["MS"]), "political_remaining": lr(mx["MSB"], mx["MB"])}
# S3 — clustering by language family (main model already computed; also for the score without sacred texts)
fam2 = logit(z2.msp_bin, pd.concat([c2, z2[SPz + I2]], axis=1), z2.Family.fillna("?"))[1]
EXP["S3_seshat_language_family_clustered"] = {"main_model_information": OUT["seshat_binary"]["wald_family_information"],
    "main_model_political": OUT["seshat_binary"]["wald_family_political"],
    "no_sacred_texts_information": wald_block(fam2, I2), "no_sacred_texts_political": wald_block(fam2, SPz)}
# Rough indicators for model comparison (NOT Bayes factors): exp(ΔAIC/2) and exp(ΔBIC/2)
def rough(full, red):
    return {"exp_dAIC_2": round(float(np.exp((red.aic - full.aic) / 2)), 1),
            "exp_dBIC_2": round(float(np.exp((red.bic - full.bic) / 2)), 2)}
EXP["rough_indicators_information_remaining"] = {"sccs_ordinal": rough(o["MSB"], o["MS"]), "seshat_binary": rough(mods["MSB"][0], mods["MS"][0])}
OUT["EXPLORATORY"] = EXP

with open(os.path.join(HERE, "results.json"), "w") as f:
    json.dump(OUT, f, ensure_ascii=False, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x))

# ------------------------------------------------------------------ FIGURE 5
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["axes.formatter.use_locale"] = False
def fmt(x, n=1):
    return f"{x:.{n}f}"
def pstr(p):
    return "p < 0.001" if p < 0.001 else "p = " + fmt(p, 3)
def stat_of(res):
    return res.get("LR", res.get("W"))
fig, ax = plt.subplots(2, 1, figsize=(9, 10.5))
def panel(a, sets, title):
    w_ = 0.36; cols = {"information_remaining": "#7a9cc6", "political_remaining": "#c27c5b"}
    top = 0
    for gi, (lab, res) in enumerate(sets):
        for bi, key in enumerate(["information_remaining", "political_remaining"]):
            x = gi + (bi - 0.5) * w_; v = stat_of(res[key]); top = max(top, v)
            a.bar(x, v, w_ * 0.95, color=cols[key], label=("Information block (political held fixed)" if key == "information_remaining" else "Political block (information held fixed)") if gi == 0 else None)
            a.hlines(stats.chi2.ppf(0.95, res[key]["df"]), x - w_ / 2, x + w_ / 2, linestyles=":", colors="black", lw=1.4)
            thr = stats.chi2.ppf(0.95, res[key]["df"])
            ylab = thr + 0.3 if (v < thr and thr - v < 3) else v + 0.4
            a.text(x, ylab, f"{fmt(v)}\n{pstr(res[key]['p'])}", ha="center", va="bottom", fontsize=11.5, bbox=dict(fc="white", ec="none", pad=0.6), zorder=5)
    a.set_xticks(range(len(sets))); a.set_xticklabels([s_[0] for s_ in sets], fontsize=12)
    a.set_ylim(0, top * 1.35 + 1); a.set_ylabel("χ² test statistic\n(LR or Wald)", fontsize=12)
    a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: fmt(v, 0)))
    a.tick_params(axis="y", labelsize=12)
    a.set_title(title, fontsize=12.5); a.spines[["top", "right"]].set_visible(False)
K = OUT["EXPLORATORY"]
panel(ax[0], [("Main model\n(preregistered)", OUT["sccs_ordinal"]),
              ("Hierarchy as\ncategorical\n(exploratory)", K["K1_sccs_hierarchy_categorical"]["ordinal"]),
              ("Controlling for\nworld religion\n(exploratory)", OUT["E1_sccs_world_religion_controlled"])],
      f"SCCS: active, morally concerned high god (EA034, 4-level ordinal model)\n{OUT['sccs_n']} of the 186 societies in the sample")
panel(ax[1], [("Main model\n(preregistered)", OUT["seshat_binary"]),
              ("Wald clustered\nby language family\n(preregistered)", {"information_remaining": OUT["seshat_binary"]["wald_family_information"], "political_remaining": OUT["seshat_binary"]["wald_family_political"]}),
              ("Sacred texts removed\nfrom the information\nscore (exploratory)", OUT["E2_seshat_info_without_religion"])],
      f"Seshat: moralizing supernatural punishment, MSP ≥ 0.5 (incl. impersonal punishment)\n{OUT['seshat_n']} records from {OUT['seshat_n_polities']} polities, {OUT['seshat_n_nga']} regions")
ax[0].legend(fontsize=11.5, frameon=False, loc="upper left")
fig.suptitle("Remaining contribution of each block to the moralizing-god\nmeasure when the other block is held fixed", fontsize=14, y=0.995)
fig.text(0.5, 0.008, "Dotted line: 5% significance threshold for that test.\nThe dependent variables measure moralism, not the unification or generality of the god concept.", ha="center", fontsize=11.5, color="#222222")
plt.tight_layout(rect=[0, 0.05, 1, 0.965]); fig.subplots_adjust(top=0.875)
os.makedirs(os.path.join(HERE, "..", "figures"), exist_ok=True)
plt.savefig(os.path.join(HERE, "..", "figures", "fig5-data.png"), dpi=200)
print(json.dumps({k: v for k, v in OUT.items() if "correlation" not in k}, ensure_ascii=False, indent=1, default=str))
