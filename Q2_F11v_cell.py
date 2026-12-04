# ===== F11. Independent reference: Gaia DR3 astrophysical parameters (Gaia Collaboration, Vallenari et al. 2023) =====
# The frozen file gaiadr3_ap_hosts_2026-12-03.csv (4,739 hosts) is the file from the Gaia ESA Archive web interface:
# gaiadr3.astrophysical_parameters joined on source_id with the uploaded host list gaia_dr3_host_ids.csv (user table),
# downloaded on 2026-12-03. This cell reads that file; it is never overwritten. The VizieR (I/355/paramp, CfA mirror)
# download below runs only if the file is missing, as a fallback. Hosts matched by gaia_dr3_id from the frozen Stellar
# Hosts table. Errors from the 16th/84th percentiles. Two versions:
#   GSPPHOT : teff_gspphot + radius_gspphot (photometry + parallax; widest coverage)
#   SPEC    : teff_gspspec + radius_flame   (RVS spectra; brighter stars only)
# Caveat for the paper: GSP-Phot T_eff and radius are known to be less reliable for M dwarfs.
import io, time, urllib.request, urllib.parse
G3_DATE = "2026-12-03"
G3_FILE = "gaiadr3_ap_hosts_" + G3_DATE + ".csv"
VIZ_AP = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/paramp&-out.max=9999"
          "&-out=Source,Teff,b_Teff,B_Teff,Rad,b_Rad,B_Rad,Rad-Flame,b_Rad-Flame,B_Rad-Flame,Teff-S,b_Teff-S,B_Teff-S"
          "&Source=")
REN = {"Teff": "teff_gspphot", "b_Teff": "teff_gspphot_lower", "B_Teff": "teff_gspphot_upper",
       "Rad": "radius_gspphot", "b_Rad": "radius_gspphot_lower", "B_Rad": "radius_gspphot_upper",
       "Rad-Flame": "radius_flame", "b_Rad-Flame": "radius_flame_lower", "B_Rad-Flame": "radius_flame_upper",
       "Teff-S": "teff_gspspec", "b_Teff-S": "teff_gspspec_lower", "B_Teff-S": "teff_gspspec_upper"}


def viz_ap(constraint, tries=4):
    """one VizieR ASU request -> DataFrame with Gaia archive column names (empty if no star matched)"""
    raw = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(VIZ_AP + urllib.parse.quote(constraint, safe=","), timeout=300) as f:
                raw = f.read().decode("utf-8", "replace")
            break
        except Exception as e:                      # dropped connection / IncompleteRead: wait and try again
            print("    retry %d after: %s" % (k + 1, repr(e)[:80]))
            if k == tries - 1:
                raise
            time.sleep(5 * (k + 1))
    try:
        t = pd.read_csv(io.StringIO(raw), sep="\t", comment="#", dtype=str, skip_blank_lines=True)
    except Exception:
        t = pd.DataFrame()
    t.columns = [str(c).strip() for c in t.columns]
    if "Source" not in t.columns:
        return pd.DataFrame(columns=["source_id"] + list(REN.values()))
    t = t[t["Source"].astype(str).str.strip().str.isdigit()].copy()   # drops the units and dashes rows
    out = pd.DataFrame({"source_id": t["Source"].str.strip().astype("int64").values})
    for k, v in REN.items():
        out[v] = pd.to_numeric(t[k].astype(str).str.strip(), errors="coerce").values if k in t.columns else np.nan
    return out


hid = sh.dropna(subset=["gaia_dr3_id"]).drop_duplicates("hostname")[["hostname", "gaia_dr3_id"]].copy()
sid = hid["gaia_dr3_id"].str.extract(r"^Gaia DR3 (\d+)\s*$", expand=False)   # companions ("... B/C") have no own source
hid = hid[sid.notna()].copy(); hid["source_id"] = sid[sid.notna()].astype("int64")
print("hosts with a Gaia DR3 id:", len(hid), "of", sh["hostname"].nunique())

if os.path.exists(G3_FILE):
    g3 = pd.read_csv(G3_FILE)
    print("exists, not downloaded again:", G3_FILE, len(g3), "rows")
else:
    ids = [str(x) for x in hid["source_id"].unique()]
    # test on 20 hosts: one request per star (as in F12) against one request for a list ("=,a,b,c" VizieR syntax)
    one = pd.concat([viz_ap(s) for s in ids[:20]], ignore_index=True)
    lst = viz_ap("=," + ",".join(ids[:20]))
    print("test on 20 hosts: one by one %d rows, as a list %d rows" % (len(one), len(lst)))
    use_list = len(one) > 0 and len(lst) == len(one)
    parts = []
    if use_list:
        n = 200
        for i in range(0, len(ids), n):
            parts.append(viz_ap("=," + ",".join(ids[i:i + n])))
            print("  chunk", i // n + 1, "of", (len(ids) - 1) // n + 1, "rows", len(parts[-1])); time.sleep(1)
    else:
        print("list syntax not accepted -> one request per star (about 40 min)")
        for i, s in enumerate(ids):
            parts.append(viz_ap(s)); time.sleep(0.2)
            if (i + 1) % 250 == 0:
                print("  ", i + 1, "of", len(ids))
    g3 = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    g3.to_csv(G3_FILE, index=False)
    print("saved", G3_FILE, len(g3), "rows (VizieR I/355/paramp, CfA mirror; note access date for the paper)")

g3 = g3.merge(hid[["hostname", "source_id"]], on="source_id", how="inner")
print("hosts with Gaia DR3 astrophysical parameters:", g3["hostname"].nunique())


def g3_ref(tcol, rcol):
    r = pd.DataFrame({"hostname": g3["hostname"]})
    for out, c in [("st_teff", tcol), ("st_rad", rcol)]:
        r[out] = g3[c]; r[out + "err1"] = g3[c + "_upper"] - g3[c]; r[out + "err2"] = g3[c + "_lower"] - g3[c]
        r[out + "lim"] = 0
    return r.drop_duplicates("hostname")


for label, tc, rc in [("GAIADR3_GSPPHOT", "teff_gspphot", "radius_gspphot"), ("GAIADR3_SPEC", "teff_gspspec", "radius_flame")]:
    rs = g3_ref(tc, rc)
    print("\n%s: hosts with T_eff %d, with R* %d" % (label, rs["st_teff"].notna().sum(), rs["st_rad"].notna().sum()))
    C10[label], S10[label] = compare_ref(rs, label)
pd.concat(S10.values(), ignore_index=True).to_csv("Q2F10_summary_allrefs_%s.csv" % TAG9, index=False)
print("\nsaved Q2F10_summary_allrefs_%s.csv" % TAG9)
