# ===== F9c. Mixture model for |z|: Gaussian core + outlier component =====
# |z| ~ (1 - f) * HalfNormal(s_core) + f * HalfNormal(s_out),  s_out > s_core.
# s_core = factor by which quoted errors should be scaled for most pairs (1 = correct);
# f      = fraction of pairs in the broad (outlier) component.
# Fitted by EM (numpy only) on all planets (F9), excluding pairs with identical values (copied numbers, z = 0).
# The 43-candidate set alone (F3, ~130-220 pairs) is too small for a stable fit, so the HZ43 pairs are
# described by their mean probability of belonging to the outlier component, compared with all other pairs.
# 16-84% intervals from a bootstrap over planets/hosts (pairs of one planet or host are not independent).
rng = np.random.RandomState(20261206)
NBOOT = 200

def hn_pdf(z, s):
    return np.sqrt(2 / np.pi) / s * np.exp(-z**2 / (2 * s**2))

def em_mix(z, n_iter=300, tol=1e-8):
    z = np.abs(np.asarray(z, float)); z = z[np.isfinite(z)]
    s1 = max(np.median(z) / 0.6745, 0.05); s2 = 5 * s1; f = 0.05; ll0 = -np.inf
    for _ in range(n_iter):
        p1 = (1 - f) * hn_pdf(z, s1); p2 = f * hn_pdf(z, s2); tot = p1 + p2 + 1e-300
        r = p2 / tot
        f = r.mean()
        s1 = math.sqrt(((1 - r) * z**2).sum() / max((1 - r).sum(), 1e-12))
        s2 = math.sqrt((r * z**2).sum() / max(r.sum(), 1e-12))
        if s2 < s1:
            s1, s2, f = s2, s1, 1 - f
        ll = np.log(tot).sum()
        if ll - ll0 < tol:
            break
        ll0 = ll
    return s1, f, s2, ll

def responsibility(z, s1, f, s2):
    z = np.abs(np.asarray(z, float)); p1 = (1 - f) * hn_pdf(z, s1); p2 = f * hn_pdf(z, s2)
    return p2 / (p1 + p2 + 1e-300)

def boot_mix(pr, hz):
    g = pr.iloc[:, 0].values; groups = np.unique(g)
    idx = {k: np.where(g == k)[0] for k in groups}; z = pr["z"].values; out = []
    for _ in range(NBOOT):
        take = np.concatenate([idx[k] for k in rng.choice(groups, len(groups), replace=True)])
        s1, f, s2, _ = em_mix(z[take]); r = responsibility(z, s1, f, s2)
        out.append((s1, f, s2, r[hz].mean(), r[~hz].mean()))
    return np.array(out)

rows = []
PP13 = dict(PAIRS9); PP13["lnS"] = add_lnz(PAIRS9["S"], s9, "pl_name")     # add_lnz from F9b
for name in ["S", "lnS", "Teff", "Rstar", "Rp"]:
    pr = PP13[name].dropna(subset=["z"]); pr = pr[~pr["identical"].fillna(False).astype(bool)]
    key = pr.iloc[:, 0]
    hz = (key.isin(set(cand["pl_name"])) if pr.columns[0] == "pl_name" else key.isin(set(sol["hostname"]))).values
    s1, f, s2, ll = em_mix(pr["z"]); r = responsibility(pr["z"], s1, f, s2); b = boot_mix(pr, hz)
    q = lambda k: np.percentile(b[:, k], [16, 84])
    rows.append({"param": name, "n_pairs": len(pr), "n_HZ43": int(hz.sum()),
                 "s_core": s1, "s_core_16": q(0)[0], "s_core_84": q(0)[1],
                 "f_out": f, "f_out_16": q(1)[0], "f_out_84": q(1)[1],
                 "s_out": s2, "s_out_16": q(2)[0], "s_out_84": q(2)[1],
                 "p_out_HZ43": r[hz].mean(), "p_out_HZ43_16": q(3)[0], "p_out_HZ43_84": q(3)[1],
                 "p_out_rest": r[~hz].mean(), "p_out_rest_16": q(4)[0], "p_out_rest_84": q(4)[1]})
M13 = pd.DataFrame(rows)
M13.to_csv("Q2F9c_mixture_%s.csv" % TAG9, index=False)
print("all planets, identical pairs excluded | s_core 1 = quoted errors right for the core; f_out = outlier fraction;"
      " p_out = mean probability that a pair is an outlier | 16-84% from bootstrap over planets/hosts")
print(M13.round(3).to_string(index=False))

# Figure: |z| histograms (all planets) with the fitted mixture and the plain half-normal
fig, axs = plt.subplots(1, 4, figsize=(14, 3.2))
xx = np.linspace(0, 8, 300)
for ax, name in zip(axs, ["S", "Teff", "Rstar", "Rp"]):
    pz = PAIRS9[name].dropna(subset=["z"]); z = pz.loc[~pz["identical"].astype(bool), "z"].abs()
    m = M13[M13["param"] == name].iloc[0]
    ax.hist(z.clip(upper=8), bins=np.arange(0, 8.25, 0.25), density=True, color="0.75")
    ax.plot(xx, hn_pdf(xx, 1.0), "k:", lw=1, label="quoted errors (s = 1)")
    ax.plot(xx, (1 - m["f_out"]) * hn_pdf(xx, m["s_core"]) + m["f_out"] * hn_pdf(xx, m["s_out"]), "C3-", lw=1.2,
            label="mixture fit")
    ax.set_yscale("log"); ax.set_ylim(1e-4, 3); ax.set_xlabel("|z| (clipped at 8)")
    ax.set_title("%s: s$_{core}$ %.2f, f$_{out}$ %.3f" % (name, m["s_core"], m["f_out"]), fontsize=9)
axs[0].set_ylabel("density"); axs[0].legend(fontsize=7)
plt.tight_layout(); plt.savefig("Q2F9c_mixture_%s.png" % TAG9, dpi=200); plt.show()
