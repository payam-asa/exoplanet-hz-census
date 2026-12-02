# ===== F11. Independent reference: Gaia DR3 astrophysical parameters (Gaia Collaboration, Vallenari et al. 2023) =====
# Hosts matched by gaia_dr3_id from the frozen Stellar Hosts table. One download, frozen with today's date;
# never overwritten. Errors from the 16th/84th percentiles (_lower/_upper). Two versions:
#   GSPPHOT : teff_gspphot + radius_gspphot (photometry + parallax; widest coverage)
#   SPEC    : teff_gspspec + radius_flame   (RVS spectra; brighter stars only)
# Caveat for the paper: GSP-Phot T_eff and radius are known to be less reliable for M dwarfs (check
# Andrae et al. 2023 / Fouesneau et al. 2023 before citing).
import io, time, urllib.request, urllib.parse
G3_DATE = "2026-12-02"
G3_FILE = "gaiadr3_ap_hosts_" + G3_DATE + ".csv"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
G3_COLS = ("source_id, teff_gspphot, teff_gspphot_lower, teff_gspphot_upper, "
           "radius_gspphot, radius_gspphot_lower, radius_gspphot_upper, "
           "radius_flame, radius_flame_lower, radius_flame_upper, "
           "teff_gspspec, teff_gspspec_lower, teff_gspspec_upper")

def gaia_query(adql):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode()
    with urllib.request.urlopen(urllib.request.Request(GAIA_TAP, data=data), timeout=300) as f:
        raw = f.read()
    try:
        return pd.read_csv(io.BytesIO(raw))
    except Exception:
        print("Gaia archive did not return a table. Its message:\n", raw[:1500].decode("utf-8", "replace"))
        raise

hid = sh.dropna(subset=["gaia_dr3_id"]).drop_duplicates("hostname")[["hostname", "gaia_dr3_id"]].copy()
sid = hid["gaia_dr3_id"].str.extract(r"^Gaia DR3 (\d+)\s*$", expand=False)   # 4 companions ("... B/C") have no own source
hid = hid[sid.notna()].copy(); hid["source_id"] = sid[sid.notna()].astype("int64")   # text -> int64 directly (floats lose digits)
print("hosts with a Gaia DR3 id:", len(hid), "of", sh["hostname"].nunique())

if os.path.exists(G3_FILE):
    g3 = pd.read_csv(G3_FILE)
    print("exists, not downloaded again:", G3_FILE, len(g3), "rows")
else:
    # smoke test: 2 stars, prints values before the full download
    print(gaia_query("select " + G3_COLS + " from gaiadr3.astrophysical_parameters where source_id in (%s)"
                     % ",".join(str(x) for x in hid["source_id"].iloc[:2])).T)
    ids = hid["source_id"].unique(); parts = []
    for i in range(0, len(ids), 400):
        parts.append(gaia_query("select " + G3_COLS + " from gaiadr3.astrophysical_parameters where source_id in (%s)"
                                % ",".join(str(x) for x in ids[i:i + 400])))
        print("  chunk", i // 400 + 1, "of", (len(ids) - 1) // 400 + 1, "rows", len(parts[-1])); time.sleep(1)
    g3 = pd.concat(parts, ignore_index=True)
    g3.to_csv(G3_FILE, index=False)
    print("saved", G3_FILE, len(g3), "rows (note access date/time for the paper)")

g3 = g3.merge(hid[["hostname", "source_id"]], on="source_id", how="inner")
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
