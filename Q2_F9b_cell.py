# ===== F9b. Robustness of F3/F9: z in log S, and equal weight per planet/host =====
# (a) log S: z_ln = (ln S_hi - ln S_lo) / sqrt((em_hi/S_hi)^2 + (ep_lo/S_lo)^2)  (relative errors, side-matched)
# (b) equal weight: each pair weighted 1 / (number of pairs in its planet or host), so a planet with
#     many papers counts as much as a planet with two. Weighted fractions and weighted median.
def logS_pairs(pr):
    p = pr.dropna(subset=["z"]).copy()
    p = p[(p["x_hi"] > 0) & (p["x_lo"] > 0)]
    return p

def add_lnz(pr, df, gcol):
    """recompute z on ln S using the relative errors of the two solutions in each pair"""
    e = df[[gcol, "pl_refname", "S_F", "S_F_ep", "S_F_em"]].dropna(subset=["S_F"]).drop_duplicates([gcol, "pl_refname"])
    hi = pr.merge(e.rename(columns={"pl_refname": "ref_hi", "S_F_em": "em_hi", "S_F": "S_hi"})[[gcol, "ref_hi", "em_hi", "S_hi"]],
                  on=[gcol, "ref_hi"], how="left")
    hi = hi.merge(e.rename(columns={"pl_refname": "ref_lo", "S_F_ep": "ep_lo", "S_F": "S_lo"})[[gcol, "ref_lo", "ep_lo", "S_lo"]],
                  on=[gcol, "ref_lo"], how="left")
    s = np.sqrt((hi["em_hi"] / hi["S_hi"])**2 + (hi["ep_lo"] / hi["S_lo"])**2)
    hi["z"] = np.where(s > 0, np.log(hi["S_hi"] / hi["S_lo"]) / s, np.nan)
    return hi

def wstats(z, w):
    """weighted fractions |z|<1,2,3, >5 and weighted median |z| / 0.6745"""
    z = np.abs(np.asarray(z, float)); w = np.asarray(w, float); ok = np.isfinite(z) & np.isfinite(w)
    z, w = z[ok], w[ok]
    if len(z) == 0:
        return [np.nan] * 5
    w = w / w.sum(); o = np.argsort(z); cw = np.cumsum(w[o])
    med = np.interp(0.5, cw - w[o] / 2, z[o])     # weighted median; equals the ordinary median for equal weights
    return [w[z < 1].sum(), w[z < 2].sum(), w[z < 3].sum(), w[z > 5].sum(), med / 0.6745]

rows = []
SETS9b = [("HZ43 (F3)", PAIRS, sol, "pl_name"), ("all planets (F9)", PAIRS9, s9, "pl_name")]
for setname, PP, dfS, gcol in SETS9b:
    PPx = dict(PP); PPx["lnS"] = add_lnz(PP["S"], dfS, gcol)
    for name in ["S", "lnS", "Teff", "Rstar", "Rp"]:
        pr = PPx[name].dropna(subset=["z"])
        g = pr.iloc[:, 0]
        for wlab, w in [("pairs", np.ones(len(pr))), ("equal_per_group", 1.0 / g.map(g.value_counts()).values)]:
            f1, f2, f3, f5, rob = wstats(pr["z"], w)
            rows.append({"set": setname, "param": name, "weight": wlab, "n_pairs": len(pr), "groups": g.nunique(),
                         "f1": f1, "f2": f2, "f3": f3, "f_gt5": f5, "robust_scale": rob})
R9b = pd.DataFrame(rows)
R9b.to_csv("Q2F9b_robustness_%s.csv" % TAG9, index=False)
print("expected for correct errors: f1 0.68, f2 0.95, f3 0.997, f_gt5 ~0, robust_scale 1.0")
print(R9b.round(3).to_string(index=False))
