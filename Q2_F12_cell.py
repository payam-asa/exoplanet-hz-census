# ===== F12. Homogeneous M-dwarf radii from absolute K magnitude (Mann et al. 2015, ApJ 804, 64, eq. 4) =====
# R* = 1.9515 - 0.3520 M_K + 0.01680 M_K^2 (R_sun), scatter 2.89% (Mann et al. 2015 and erratum, Table 1).
# Calibrated on K7-M7 dwarfs with interferometric radii; used only for 4.6 <= M_K <= 9.8 (verify range in Table 1).
# M_K = K_s(2MASS) - 5 log10(d / 10 pc), K_s from the frozen Stellar Hosts table; d = 1000 / sy_plx (parallax, mas)
#   where available, else sy_dist (the two archive columns disagree for some hosts, e.g. GJ 273; counted below).
# Missing distances for the 43 candidate hosts: Gaia DR3 parallax (I/355/gaiadr3) from the VizieR mirror at CfA Harvard
#   (CDS Strasbourg degraded on 2 Dec 2026), frozen once in PLX_FILE.
# (1) papers' own R* vs R_Mann (all hosts in range); (2) S and R_p of every candidate solution recomputed with
#     R_Mann: only the radius changes (paper's L scaled by (R_Mann/R*_paper)^2, or L = R_Mann^2 T^4 if no L given;
#     paper's T_eff and a kept; R_p scaled by R_Mann/R*_paper). P(HZ), P(rocky HZ) as in F5b (sin i on).
# Caveat: unresolved binaries make K too bright -> R_Mann too large (systems with sy_snum > 1 are flagged).
import io, urllib.request, urllib.parse
MANN = (1.9515, -0.3520, 0.01680); MANN_SCAT = 0.0289; MK_RANGE = (4.6, 9.8)
PLX_FILE = "gaiadr3_plx_missing_2026-12-02.csv"
VIZ_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/gaiadr3&-out=Source,Plx,e_Plx&Source="

def read_asu(raw):
    """VizieR ASU tab-separated output -> Source, Plx, e_Plx (comment, units and dashes rows dropped)"""
    t = pd.read_csv(io.StringIO(raw.decode("utf-8", "replace")), sep="\t", comment="#", dtype=str, skip_blank_lines=True)
    t = t[t["Source"].astype(str).str.strip().str.isdigit()].copy(); t["Source"] = t["Source"].str.strip()
    for c in ["Plx", "e_Plx"]:
        t[c] = pd.to_numeric(t[c], errors="coerce")
    return t[["Source", "Plx", "e_Plx"]]

agg = sh.groupby("hostname").agg(K=("sy_kmag", "median"), eK=("sy_kmagerr1", "median"), dist=("sy_dist", "median"),
                                 ed1=("sy_disterr1", "median"), ed2=("sy_disterr2", "median"), plx=("sy_plx", "median"),
                                 eplx=("sy_plxerr1", "median"), snum=("sy_snum", "max"), gid=("gaia_dr3_id", "first"))
use_plx = agg["plx"] > 0
agg["d"] = np.where(use_plx, 1000.0 / agg["plx"], agg["dist"])
agg["ed"] = np.where(use_plx, 1000.0 * agg["eplx"].abs() / agg["plx"]**2, 0.5 * (agg["ed1"].abs() + agg["ed2"].abs()))
bad_d = use_plx & agg["dist"].notna() & ((agg["dist"] * agg["plx"] / 1000.0 - 1).abs() > 0.05)
print("hosts where sy_dist and 1000/sy_plx differ by > 5%:", int(bad_d.sum()), "of", int((use_plx & agg["dist"].notna()).sum()),
      "| candidate hosts:", sorted(set(agg.index[bad_d]) & set(sol["hostname"])))
# fill missing distances of candidate hosts from Gaia DR3 parallaxes (VizieR)
need = agg[agg.index.isin(set(sol["hostname"])) & agg["d"].isna() & agg["gid"].notna()].copy()
need["source_id"] = need["gid"].str.extract(r"^Gaia DR3 (\d+)\s*$", expand=False)
need = need.dropna(subset=["source_id"])
if len(need):
    if os.path.exists(PLX_FILE):
        plx = pd.read_csv(PLX_FILE, dtype={"Source": str})
    else:
        try:
            parts = []
            for sid in need["source_id"]:
                with urllib.request.urlopen(VIZ_ASU + sid, timeout=60) as f:
                    parts.append(read_asu(f.read()))
            plx = pd.concat(parts, ignore_index=True)
            plx.to_csv(PLX_FILE, index=False); print("saved", PLX_FILE, len(plx), "rows (VizieR mirror, CfA Harvard)")
        except Exception as e:
            print("VizieR not reachable (%s) -> hosts without distance stay n/a" % e); plx = pd.DataFrame(columns=["Source", "Plx", "e_Plx"])
    plx = plx.dropna(subset=["Plx"]); plx = plx[plx["Plx"] > 0]
    m = need.reset_index().merge(plx, left_on="source_id", right_on="Source", how="inner").set_index("hostname")
    agg.loc[m.index, "d"] = 1000.0 / m["Plx"]; agg.loc[m.index, "ed"] = 1000.0 * m["e_Plx"] / m["Plx"]**2
    print("distances added from Gaia DR3 parallax:", list(m.index), "| still missing:", sorted(set(need.index) - set(m.index)))

agg[["K", "eK", "d", "ed"]] = agg[["K", "eK", "d", "ed"]].astype(float)   # older pandas can leave these as 'object'
agg["MK"] = agg["K"] - 5 * np.log10(agg["d"] / 10.0)
agg["eMK"] = np.sqrt(agg["eK"].fillna(0.02)**2 + (5 / LN10 * agg["ed"].fillna(0) / agg["d"])**2)
agg["R_mann"] = MANN[0] + MANN[1] * agg["MK"] + MANN[2] * agg["MK"]**2
dR = np.abs(MANN[1] + 2 * MANN[2] * agg["MK"]) * agg["eMK"]
agg["eR_mann"] = np.sqrt(dR**2 + (MANN_SCAT * agg["R_mann"])**2)
agg["in_range"] = agg["MK"].between(*MK_RANGE)
man = agg[agg["in_range"]].copy()
print("hosts with M_K:", agg["MK"].notna().sum(), "| in Mann range:", len(man), "| flagged sy_snum > 1:", int((man["snum"] > 1).sum()))

# (1) papers' own R* (pp from F10: own stellar values, one row per host and paper) vs R_Mann
d = pp[["hostname", "pl_name", "st_ref_id", "year", "st_rad", "st_raderr1", "st_raderr2", "st_radlim"]].merge(
    man[["R_mann", "eR_mann", "MK", "snum"]], left_on="hostname", right_index=True, how="inner")
d = d[d["st_rad"].notna() & (d["st_radlim"].fillna(0) == 0)].copy()
sp = np.where(d["st_rad"] >= d["R_mann"], d["st_raderr2"].abs(), d["st_raderr1"].abs())   # paper error on the side facing R_Mann
d["rel"] = d["st_rad"] / d["R_mann"] - 1
d["z"] = (d["st_rad"] - d["R_mann"]) / np.sqrt(sp**2 + d["eR_mann"]**2)
d["HZ43"] = d["hostname"].isin(set(sol["hostname"]))
d.to_csv("Q2F12_Rstar_vs_Mann_%s.csv" % TAG9, index=False)
rows = []
for lab, mm in [("all", d.index == d.index), ("HZ43_hosts", d["HZ43"]), ("single (sy_snum=1)", d["snum"] <= 1),
                ("paper<2018", d["year"] < 2018), ("paper>=2018", d["year"] >= 2018)]:
    x = d[np.asarray(mm)]; z = x["z"].dropna().abs()
    rows.append({"set": lab, "n": len(x), "hosts": x["hostname"].nunique(), "median_rel": x["rel"].median(),
                 "f1": (z < 1).mean(), "f2": (z < 2).mean(), "f3": (z < 3).mean(), "f_gt5": (z > 5).mean(),
                 "robust_scale": z.median() / 0.6745 if len(z) else np.nan})
S12 = pd.DataFrame(rows); S12.to_csv("Q2F12_summary_%s.csv" % TAG9, index=False)
print("\n(1) papers' R* vs R_Mann (expected: median_rel ~0, f1 0.68, f2 0.95, f3 0.997, robust 1.0)")
print(S12.round(3).to_string(index=False))

# (2) HZ classification of the 43 candidates with R_Mann
rng = np.random.RandomState(20261205)
rm = man["R_mann"]; erm = man["eR_mann"]
res12 = []
for pl, sub in sol.groupby("pl_name"):
    use = sub[sub["S_F"].notna()].copy(); h = sub["hostname"].iloc[0]
    row = {"pl_name": pl, "hostname": h, "MK": agg["MK"].get(h, np.nan), "R_mann": rm.get(h, np.nan),
           "R_papers": "%.3f-%.3f" % (sub["st_rad"].min(), sub["st_rad"].max()) if sub["st_rad"].notna().any() else "n/a",
           "n_S": len(use), "n_mann": 0}
    if h in rm.index and len(use):
        ok = (use["st_rad"] > 0) & use["st_teff"].notna()  # rows whose radius can be replaced
        ratio = rm[h] / use["st_rad"]
        for c in ["pl_rade", "pl_radeerr1", "pl_radeerr2"]:
            use.loc[ok, c] = use.loc[ok, c] * ratio[ok]
        use.loc[ok, "st_lum"] = use.loc[ok, "st_lum"] + 2 * np.log10(ratio[ok])   # L x (R_Mann/R_paper)^2; NaN stays NaN
        use.loc[ok, "st_rad"] = rm[h]; use.loc[ok, "st_raderr1"] = erm[h]; use.loc[ok, "st_raderr2"] = -erm[h]
        row["n_mann"] = int(ok.sum())
        for kk, vv in mix_P(use, sini=True).items():       # mix_P from F5b
            row[kk + "_mann"] = vv
    res12.append(row)
H12 = pd.DataFrame(res12).merge(R5[["pl_name", "P_opt_mix", "P_rockyHZ_mix_sini"]], on="pl_name", how="left")
lab = lambda p: np.where(p.isna(), "n/a", np.where(p >= 0.95, "in", np.where(p <= 0.05, "out", "unc")))
H12["state_before"] = lab(H12["P_rockyHZ_mix_sini"]); H12["state_mann"] = lab(H12["P_rockyHZ_mann"])
H12.loc[H12["n_mann"] == 0, "state_mann"] = "n/a (no R_Mann)"
H12.to_csv("Q2F12_HZ_Mann_%s.csv" % TAG9, index=False)
t = H12[H12["n_mann"] > 0]
print("\n(2) candidates with R_Mann:", len(t), "of", len(H12), "| P(rocky HZ) >= 0.95 before:", int((t["state_before"] == "in").sum()),
      "| with R_Mann:", int((t["state_mann"] == "in").sum()), "| label changes:", int((t["state_before"] != t["state_mann"]).sum()))
cols = ["pl_name", "MK", "R_mann", "R_papers", "n_mann", "P_opt_mix", "P_opt_mann", "P_rockyHZ_mix_sini", "P_rockyHZ_mann", "state_before", "state_mann"]
print(H12[cols].sort_values("MK").round(3).to_string(index=False))

# Figure: papers' R* relative to R_Mann against M_K
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.axhspan(-MANN_SCAT, MANN_SCAT, color="0.85", label="Mann et al. 2015 scatter (2.9%)")
ax.scatter(d["MK"], d["rel"], s=4, color="0.5", alpha=0.6, label="papers' own R$_\\star$ (all hosts)")
hz = d[d["HZ43"]]; ax.scatter(hz["MK"], hz["rel"], s=14, color="C3", label="hosts of the 43 HZ candidates")
ax.axhline(0, color="k", lw=0.6); ax.set_ylim(-0.6, 0.6)
ax.set_xlabel("M$_K$ (mag)"); ax.set_ylabel("R$_\\star$(paper) / R$_\\star$(Mann) - 1"); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig("Q2F12_Rstar_vs_Mann_%s.png" % TAG9, dpi=200); plt.show()
