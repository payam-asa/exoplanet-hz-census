# ===== F14. One comparison figure: papers' own T_eff and R* against all four homogeneous references =====
# Uses C10 from F10 (TIC v8, Gaia DR2) and F11 (Gaia DR3 GSP-Phot; GSP-Spec T_eff with FLAME R*). No download.
# Lines: median of (paper - reference) in 250 K bins of reference T_eff (bins with >= 20 rows);
# bands: 16th-84th percentiles. Red ticks at the bottom: reference T_eff (TIC v8) of the 43 HZ candidates' hosts.
REFS = [("STASSUNETAL2019", "TIC v8", "k"),
        ("GAIACOLLABORATIONETAL2018", "Gaia DR2", "C0"),
        ("GAIADR3_GSPPHOT", "Gaia DR3 GSP-Phot", "C1"),
        ("GAIADR3_SPEC", "Gaia DR3 GSP-Spec / FLAME", "C2")]
BINS = np.arange(2500, 7600, 250); MID = 0.5 * (BINS[1:] + BINS[:-1]); NMIN = 20


def binned(x, v):
    """median and 16th/84th percentiles of v in BINS of x (NaN where fewer than NMIN rows)"""
    x = np.asarray(x, dtype=float); v = np.asarray(v, dtype=float)
    idx = np.digitize(x, BINS) - 1
    out = np.full((3, len(MID)), np.nan)
    for i in range(len(MID)):
        s = v[(idx == i) & np.isfinite(v)]
        if len(s) >= NMIN:
            out[:, i] = np.percentile(s, [50, 16, 84])
    return out


rows = []
fig, axs = plt.subplots(1, 2, figsize=(12, 4.4))
for ax, name, col, ylab, sc, ylim in [
        (axs[0], "Teff", "diff", "T$_{eff}$(paper) $-$ T$_{eff}$(ref) (K)", 1.0, (-500, 400)),
        (axs[1], "Rstar", "rel", "R★(paper) / R★(ref) $-$ 1 (%)", 100.0, (-30, 15))]:
    for key, lab, colr in REFS:
        if key not in C10:
            print("missing in C10 (run F10 and F11 first):", key); continue
        d = C10[key]
        d = d[(d["param"] == name) & d["Teff_ref"].between(2500, 7500)].copy()
        d[col] = d[col].astype(float) * sc
        med, lo, hi = binned(d["Teff_ref"], d[col])
        ok = np.isfinite(med)
        ax.plot(MID[ok], med[ok], "-", color=colr, lw=1.7, label=lab)
        ax.fill_between(MID[ok], lo[ok], hi[ok], color=colr, alpha=0.12, lw=0)
        for reg, m in [("M dwarfs <3900 K", d["Teff_ref"] < 3900), ("hotter >=3900 K", d["Teff_ref"] >= 3900),
                       ("HZ43 hosts", d["HZ43"])]:
            m = np.asarray(m, dtype=bool)
            rows.append({"param": name, "reference": lab, "set": reg, "n": int(m.sum()),
                         "median": float(np.nanmedian(d[col].values[m])) if m.sum() else np.nan})
    ax.axhline(0, color="k", lw=0.6, ls=":")
    ax.axvline(3900, color="0.5", lw=0.8, ls="--")
    ax.text(3850, ylim[1] * 0.92, "M dwarfs", ha="right", va="top", fontsize=8, color="0.4")
    t_hz = C10["STASSUNETAL2019"]
    t_hz = t_hz.loc[t_hz["HZ43"], ["hostname", "Teff_ref"]].drop_duplicates("hostname")["Teff_ref"].dropna().values
    ax.plot(t_hz, np.full(len(t_hz), 0.03), "|", color="C3", ms=9, transform=ax.get_xaxis_transform(),
            label="hosts of the 43 HZ candidates")
    ax.set_xlim(2500, 7500); ax.set_ylim(*ylim)
    ax.set_xlabel("reference T$_{eff}$ (K)", fontsize=10); ax.set_ylabel(ylab, fontsize=10)
    ax.tick_params(labelsize=9)
axs[0].set_title("Effective temperature", fontsize=10); axs[1].set_title("Stellar radius", fontsize=10)
axs[0].legend(fontsize=8, loc="lower left")
plt.tight_layout(); plt.savefig("Q2F14_refs_compare_%s.png" % TAG9, dpi=300); plt.show()

T14 = pd.DataFrame(rows)
T14.to_csv("Q2F14_refs_compare_%s.csv" % TAG9, index=False)
print("median (paper - reference): T_eff in K, R* in %")
print(T14.pivot_table(index=["param", "reference"], columns="set", values="median").round(1).to_string())
print("\nsaved Q2F14_refs_compare_%s.png and .csv" % TAG9)
