# ===== F9. All-planet error-bar test (frozen PS file, no download) =====
# Every planet with >= 2 Published Confirmed solutions, same z / Birge / robust-scale method as F3.
# (1) duplicate (pl_name, pl_refname) rows -> one row per planet and paper (default_flag first, then most complete);
#     supplement columns kept only where all duplicate rows agree (else NaN; limit flags: max).
# (2) borrowed stellar parameters counted archive-wide, then the same collapse as F2b.
# Uses sided(), pair_table(), birge_table(), summarise() from F2/F3. Does not change sol, star, ps or PAIRS.
K9 = ["pl_name", "pl_refname"]
ps9 = pd.read_csv(PS_FILE, low_memory=False)
ps9 = ps9[ps9["soltype"] == "Published Confirmed"].copy()
sup9 = pd.read_csv(SUPP_FILE, low_memory=False)
print("(1) PC rows:", len(ps9), "| planets:", ps9["pl_name"].nunique(),
      "| duplicate-key rows:", ps9.duplicated(K9, keep=False).sum(),
      "in", ps9[ps9.duplicated(K9, keep=False)].groupby(K9).ngroups, "groups")

# (1a) supplement: one row per key; columns that differ inside a duplicate group -> NaN (limits -> max)
sc = [c for c in sup9.columns if c not in K9]
dup = sup9.duplicated(K9, keep=False)
s1 = sup9[~dup]
g = sup9[dup].groupby(K9)
s2 = g[sc].first()
for c in sc:
    nu = g[c].apply(lambda s: s.nunique(dropna=False))
    if c.endswith("lim"):
        s2[c] = g[c].max()
    else:
        s2.loc[nu > 1, c] = np.nan
s2 = s2.reset_index()
sup9u = pd.concat([s1, s2], ignore_index=True)
ec = [c for c in sc if not c.endswith("lim")]
print("    supplement keys:", len(sup9u), "| error values set to NaN because duplicates disagree:",
      int(s2[ec].isna().sum().sum() - g[ec].first().isna().sum().sum()))

# (1b) PS rows: keep one per key (default_flag, then number of non-empty values; stable order)
diff_cols = ["st_teff", "st_rad", "pl_rade", "pl_orbsmax", "st_lum", "st_mass"]
dd = ps9[ps9.duplicated(K9, keep=False)]
n_conf = int((dd.groupby(K9)[diff_cols].nunique() > 1).any(axis=1).sum())
ps9["_nfill"] = ps9.notna().sum(axis=1)
ps9 = ps9.sort_values(["default_flag", "_nfill"], ascending=False, kind="mergesort")
ps9 = ps9[~ps9.duplicated(K9)].sort_index().drop(columns="_nfill")
print("    groups whose rows differ in T_eff, R*, R_p, a, L or M*:", n_conf, "(first complete row kept)")
n0 = len(ps9)
ps9 = ps9.merge(sup9u, on=K9, how="left")
assert len(ps9) == n0 and not ps9.duplicated(K9).any()
print("    rows after fix:", len(ps9), "| keys missing in supplement:", (~ps9.set_index(K9).index.isin(sup9u.set_index(K9).index)).sum())

# (2) S for every row (same formulas as F2)
a, ea_p, ea_m = sided(ps9, "pl_orbsmax"); logL, eL_p, eL_m = sided(ps9, "st_lum")
T, eT_p, eT_m = sided(ps9, "st_teff");    R, eR_p, eR_m = sided(ps9, "st_rad")
M, eM_p, eM_m = sided(ps9, "st_mass");    Pyr = ps9["pl_orbper"].astype(float) / 365.25
use_lum = logL.notna(); use_a = a.notna()
L = (10.0 ** logL).where(use_lum, R**2 * (T / 5772.0)**4)
rL_p = (LN10 * eL_p).where(use_lum, np.sqrt((2*eR_p/R)**2 + (4*eT_p/T)**2))
rL_m = (LN10 * eL_m).where(use_lum, np.sqrt((2*eR_m/R)**2 + (4*eT_m/T)**2))
A = a.where(use_a, (M * Pyr**2) ** (1.0/3.0))
rA_p = (ea_p / a).where(use_a, eM_p / M / 3.0); rA_m = (ea_m / a).where(use_a, eM_m / M / 3.0)
ps9["S_F"] = L / A**2
ps9["S_F_ep"] = ps9["S_F"] * np.sqrt(rL_p**2 + (2*rA_m)**2)
ps9["S_F_em"] = ps9["S_F"] * np.sqrt(rL_m**2 + (2*rA_p)**2)

# (2b) borrowed stellar parameters, archive-wide, then the F2b collapse
nref = lambda s: ref(s).str.replace("_", "", regex=False)       # "DALAL_ET_AL_2024" == "DALAL_ET_AL__2024"
ps9["pl_ref_id"] = nref(ps9["pl_refname"]); ps9["st_ref_id"] = nref(ps9["st_refname"])
has_st = ps9[["st_teff", "st_rad", "st_mass", "st_lum"]].notna().any(axis=1)
ps9["st_borrowed"] = (ps9["pl_ref_id"] != ps9["st_ref_id"]) & ps9["st_ref_id"].notna()
print("\n(2) rows with stellar values:", has_st.sum(), "| borrowed (st_refname != pl_refname):",
      (ps9["st_borrowed"] & has_st).sum(), "| planets affected:", ps9.loc[ps9["st_borrowed"] & has_st, "pl_name"].nunique())
print("    main sources of borrowed stellar values:")
print(ps9.loc[ps9["st_borrowed"] & has_st, "st_ref_id"].value_counts().head(8).to_string())
o = ps9.sort_values("st_borrowed", kind="mergesort")
ps9c = ps9.loc[sorted(o.index[~o.duplicated(["pl_name", "st_ref_id"])])].copy()
print("    collapse:", len(ps9), "->", len(ps9c), "rows")

# (3) planets with >= 2 independent solutions; F3 tests
nsol = ps9c.groupby("pl_name")["pl_refname"].transform("nunique")
s9 = ps9c[nsol >= 2].copy()
s9["pl_rade_ep"] = s9["pl_radeerr1"].abs(); s9["pl_rade_em"] = s9["pl_radeerr2"].abs()
s9.loc[s9["pl_radelim"].fillna(0) != 0, ["pl_rade_ep", "pl_rade_em"]] = np.nan
star9 = s9.drop_duplicates(subset=["hostname", "st_ref_id"]).copy()
for c in ["st_teff", "st_rad"]:
    star9[c + "_ep"] = star9[c + "err1"].abs(); star9[c + "_em"] = star9[c + "err2"].abs()
    star9.loc[star9[c + "lim"].fillna(0) != 0, [c + "_ep", c + "_em"]] = np.nan
print("\n(3) planets with >= 2 independent solutions:", s9["pl_name"].nunique(), "| rows:", len(s9),
      "| hosts:", star9["hostname"].nunique())
TAG9 = TAG + "_allpl"
TESTS9 = [("S",     s9,    "pl_name",  "S_F",     "S_F_ep",     "S_F_em"),
          ("Teff",  star9, "hostname", "st_teff", "st_teff_ep", "st_teff_em"),
          ("Rstar", star9, "hostname", "st_rad",  "st_rad_ep",  "st_rad_em"),
          ("Rp",    s9,    "pl_name",  "pl_rade", "pl_rade_ep", "pl_rade_em")]
summary9, PAIRS9, BIRGE9 = [], {}, {}
for name, df, gcol, c, ep, em in TESTS9:
    pr = pair_table(df, gcol, c, ep, em); bt = birge_table(df, gcol, c, ep, em)
    pr.to_csv("Q2F9_pairs_%s_%s.csv" % (name, TAG9), index=False)
    bt.to_csv("Q2F9_birge_%s_%s.csv" % (name, TAG9), index=False)
    PAIRS9[name] = pr; BIRGE9[name] = bt
    summary9.append(summarise(pr, bt, name))
pd.DataFrame(summary9).to_csv("Q2F9_summary_%s.csv" % TAG9, index=False)

# (4) robust scale, all / excluding identical values / by subset (43 HZ candidates vs rest; M dwarfs vs hotter)
hostT = s9.groupby("hostname")["st_teff"].median()
mdw = set(hostT[hostT < 3900].index)
hz_pl = set(cand["pl_name"]); hz_host = set(cand["hostname"]) if "hostname" in cand else set(sol["hostname"])
rows = []
for name, pr in PAIRS9.items():
    by_pl = pr.columns[0] == "pl_name"
    key = pr.iloc[:, 0]
    host = key.map(s9.drop_duplicates("pl_name").set_index("pl_name")["hostname"]) if by_pl else key
    sets = [("all", pr.index == pr.index), ("not_identical", ~pr["identical"]),
            ("HZ43", key.isin(hz_pl) if by_pl else key.isin(hz_host)),
            ("not_HZ43", ~(key.isin(hz_pl) if by_pl else key.isin(hz_host))),
            ("Mdwarf_<3900K", host.isin(mdw)), ("hotter", ~host.isin(mdw) & host.notna())]
    for lab, m in sets:
        z = pr.loc[np.asarray(m), "z"].dropna().abs()
        rows.append({"param": name, "set": lab, "n": len(z), "f1": (z < 1).mean(), "f2": (z < 2).mean(),
                     "f3": (z < 3).mean(), "f_gt5": (z > 5).mean(),
                     "robust_scale": z.median() / 0.6745 if len(z) else np.nan})
rob9 = pd.DataFrame(rows)
rob9.to_csv("Q2F9_robust_%s.csv" % TAG9, index=False)
print("\n(4) expected for correct errors: f1 0.68, f2 0.95, f3 0.997, f_gt5 ~0, robust_scale 1.0")
print(rob9.round(3).to_string(index=False))

# (5) |z| histograms, all planets
fig, axs = plt.subplots(1, 4, figsize=(14, 3.2))
xx = np.linspace(0, 6, 200); hn = 2 * np.exp(-xx**2 / 2) / math.sqrt(2 * math.pi)
for ax, (name, *_ ) in zip(axs, TESTS9):
    z = PAIRS9[name]["z"].dropna().abs().clip(upper=6)
    ax.hist(z, bins=np.arange(0, 6.25, 0.5), density=True, color="0.6")
    ax.plot(xx, hn, "k-"); ax.set_title("%s, all planets (n=%d)" % (name, len(z)), fontsize=9)
    ax.set_xlabel("|z| (clipped at 6)")
axs[0].set_ylabel("density")
plt.tight_layout(); plt.savefig("Q2F9_absz_hist_%s.png" % TAG9, dpi=200); plt.show()
