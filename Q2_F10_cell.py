# ===== F10. Each paper's own T_eff and R* against one homogeneous catalogue =====
# Reference rows from the frozen Stellar Hosts table (sh, F1): TIC v8 (Stassun et al. 2019, main) and
# Gaia DR2 (Gaia Collaboration 2018, contrast only: DR2 T_eff is poor for cool stars). No download.
# Paper rows = F9 rows whose stellar values come from the same paper (not borrowed), one per host and paper;
# rows from the reference itself are excluded. z = (x_paper - x_ref) / sqrt(sigma_paper^2 + sigma_ref^2), side-matched.
# compare_ref() is reused by F11 (Gaia DR3).
pp = ps9c[~ps9c["st_borrowed"]].drop_duplicates(["hostname", "st_ref_id"]).copy()
pp["year"] = pd.to_numeric(pp["pl_refname"].astype(str).str.extract(r"(\d{4})\s*</a>", expand=False), errors="coerce")
HZ_HOSTS = set(sol["hostname"])

def compare_ref(rs, label, exclude_id=None):
    """rs: one row per hostname with st_teff, st_rad and their err1/err2/lim columns."""
    p = pp if exclude_id is None else pp[pp["st_ref_id"] != exclude_id]
    rows = []
    for c, name in [("st_teff", "Teff"), ("st_rad", "Rstar")]:
        r = rs[["hostname", c, c + "err1", c + "err2", c + "lim"]].rename(
            columns={c: "x_ref", c + "err1": "ep_ref", c + "err2": "em_ref", c + "lim": "lim_ref"})
        d = p[["pl_name", "hostname", "st_ref_id", "year", c, c + "err1", c + "err2", c + "lim"]].rename(
            columns={c: "x", c + "err1": "ep", c + "err2": "em", c + "lim": "lim"}).merge(r, on="hostname", how="inner")
        d = d[d["x"].notna() & d["x_ref"].notna() & (d["lim"].fillna(0) == 0) & (d["lim_ref"].fillna(0) == 0)].copy()
        hi = d["x"] >= d["x_ref"]
        s = np.where(hi, np.sqrt(d["em"].abs()**2 + d["ep_ref"].abs()**2), np.sqrt(d["ep"].abs()**2 + d["em_ref"].abs()**2))
        d["param"] = name; d["diff"] = d["x"] - d["x_ref"]; d["rel"] = d["diff"] / d["x_ref"]
        d["z"] = np.where(s > 0, d["diff"] / s, np.nan); d["identical"] = d["x"] == d["x_ref"]
        rows.append(d)
    C = pd.concat(rows, ignore_index=True)
    C["HZ43"] = C["hostname"].isin(HZ_HOSTS)
    C["Teff_ref"] = C["hostname"].map(rs.set_index("hostname")["st_teff"]); C["Mdwarf"] = C["Teff_ref"] < 3900
    C.to_csv("Q2F10_vs_%s_%s.csv" % (label, TAG9), index=False)
    out = []
    for name in ["Teff", "Rstar"]:
        d0 = C[C["param"] == name]
        for lab, m in [("all", d0.index == d0.index), ("HZ43_hosts", d0["HZ43"]), ("Mdwarf_<3900K", d0["Mdwarf"]),
                       ("hotter", ~d0["Mdwarf"] & d0["Teff_ref"].notna()), ("paper<2018", d0["year"] < 2018),
                       ("paper>=2018", d0["year"] >= 2018)]:
            d = d0[np.asarray(m)]; z = d["z"].dropna().abs()
            out.append({"ref": label, "param": name, "set": lab, "n": len(d), "n_z": len(z),
                        "identical": int(d["identical"].sum()), "median_diff": d["diff"].median(),
                        "median_rel": d["rel"].median(), "f1": (z < 1).mean(), "f2": (z < 2).mean(),
                        "f3": (z < 3).mean(), "f_gt5": (z > 5).mean(),
                        "robust_scale": z.median() / 0.6745 if len(z) else np.nan})
    S = pd.DataFrame(out)
    S.to_csv("Q2F10_summary_%s_%s.csv" % (label, TAG9), index=False)
    print("\n=== reference:", label, "| hosts:", len(rs), "| expected: median_diff ~0, f1 0.68, f2 0.95, f3 0.997, robust 1.0")
    print(S.drop(columns="ref").round(3).to_string(index=False))
    h = C[C["HZ43"] & (C["z"].abs() > 3)].sort_values(["hostname", "param"])
    print("HZ hosts, |z| > 3:"); print(h[["hostname", "param", "st_ref_id", "x", "x_ref", "rel", "z"]].round(3).to_string(index=False))
    # figure: difference from the reference against reference T_eff, running median
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.8))
    for ax, name, col, ylab in [(axs[0], "Teff", "diff", "T$_{eff}$(paper) - T$_{eff}$(ref) (K)"),
                                (axs[1], "Rstar", "rel", "R$_\\star$(paper) / R$_\\star$(ref) - 1")]:
        d = C[(C["param"] == name) & C["Teff_ref"].between(2500, 7500)]
        ax.scatter(d["Teff_ref"], d[col], s=2, color="0.6", alpha=0.5, rasterized=True)
        hz = d[d["HZ43"]]; ax.scatter(hz["Teff_ref"], hz[col], s=10, color="C3", label="hosts of the 43 HZ candidates")
        bins = np.arange(2500, 7600, 250); mid = 0.5 * (bins[1:] + bins[:-1])
        ax.plot(mid, d.groupby(pd.cut(d["Teff_ref"], bins))[col].median().values, "k-", lw=1.2, label="running median")
        ax.axhline(0, color="k", lw=0.6, ls=":")
        lim = np.nanpercentile(d[col].abs(), 99) if len(d) else 1; ax.set_ylim(-lim, lim)
        ax.set_xlabel("reference T$_{eff}$ (K)"); ax.set_ylabel(ylab); ax.set_title(label, fontsize=9)
    axs[0].legend(fontsize=7)
    plt.tight_layout(); plt.savefig("Q2F10_vs_%s_%s.png" % (label, TAG9), dpi=200); plt.show()
    return C, S

print("paper rows (own stellar values):", len(pp), "| hosts:", pp["hostname"].nunique())
shn = sh.copy(); shn["st_ref_id"] = nref(shn["st_refname"])
C10, S10 = {}, {}
for rid in ["STASSUNETAL2019", "GAIACOLLABORATIONETAL2018"]:
    C10[rid], S10[rid] = compare_ref(shn[shn["st_ref_id"] == rid].drop_duplicates("hostname"), rid, exclude_id=rid)
