"""Spot-check data/hyg_kinematic_stars.tsv against its two sources.

Every row copied from HYG v4.1 is compared verbatim with hygdata_v41.csv. Vega, the three
stars of the limiting links and ten random rows are then rebuilt from catalogue observables
(HYG ra/dec/dist/pm/rv, or a live Gaia DR3 TAP query for rows carrying a Gaia source id).

Run:  python3 scripts/galaxy_provenance.py hygdata_v41.csv data/hyg_kinematic_stars.tsv
"""
import csv, sys, math, random, urllib.request, urllib.parse, io
hyg = {}
for r in csv.DictReader(open(sys.argv[1])):
    hyg[r["id"]] = r
rows = []
for line in open(sys.argv[2]):
    if line.startswith("#") or line.startswith("cohort") or not line.strip(): continue
    rows.append(line.rstrip("\n").split("\t"))
B = [r for r in rows if r[0] == "B"]
A = [r for r in rows if r[0] == "A"]
print("A rows", len(A), "B rows", len(B), "B with Gaia id", sum(r[10] not in ("", "-") for r in B))
# every HYG-copied row must equal the catalogue verbatim
bad = 0
for r in rows:
    if r[10] in ("", "-"):
        h = hyg[r[1]]
        for k, i in zip(("x","y","z","vx","vy","vz"), range(4, 10)):
            if float(h[k]) != float(r[i]): bad += 1
        if (h["hip"] or "") != r[2]: bad += 1
print("HYG-copied rows:", sum(r[10] in ("","-") for r in rows), "component mismatches:", bad)
# HYG's own vx,vy,vz from its ra/dec/dist/pm/rv (independent of the tsv)
def six(ra_deg, dec_deg, dist_pc, pmra_mas, pmdec_mas, rv_kms):
    a, d = math.radians(ra_deg), math.radians(dec_deg)
    k = 4.740470463533349  # km/s per (AU/yr)
    pc_per_yr = 1.0227121650537077e-6  # 1 km/s in pc/yr
    va = k * pmra_mas / 1000 * dist_pc; vd = k * pmdec_mas / 1000 * dist_pc
    x = dist_pc * math.cos(d) * math.cos(a); y = dist_pc * math.cos(d) * math.sin(a); z = dist_pc * math.sin(d)
    vx = rv_kms * math.cos(d) * math.cos(a) - va * math.sin(a) - vd * math.sin(d) * math.cos(a)
    vy = rv_kms * math.cos(d) * math.sin(a) + va * math.cos(a) - vd * math.sin(d) * math.sin(a)
    vz = rv_kms * math.sin(d) + vd * math.cos(d)
    return [x, y, z, vx * pc_per_yr, vy * pc_per_yr, vz * pc_per_yr]
random.seed(7)
named = [r for r in B if r[3] == "Vega" or r[2] in ("89596", "40233", "28500")]
sample = named + random.sample([r for r in B if r not in named], 10)
ids = [r[10] for r in sample if r[10] not in ("", "-")]
gaia = {}
def tap(q):
    for base in ("https://gea.esac.esa.int/tap-server/tap/sync", "https://gaia.ari.uni-heidelberg.de/tap/sync"):
        try:
            url = base + "?" + urllib.parse.urlencode({"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":q})
            txt = urllib.request.urlopen(url, timeout=120).read().decode()
            out = [{k.lower(): v for k, v in g.items()} for g in csv.DictReader(io.StringIO(txt))]
            if out and "source_id" in out[0]:
                print("TAP service:", base); return out
        except Exception as e:
            print("TAP failed", base, repr(e)[:100])
    raise SystemExit("no TAP")
if ids:
    q = "SELECT source_id,ra,dec,parallax,parallax_over_error,pmra,pmdec,radial_velocity,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE source_id IN (%s)" % ",".join(ids)
    for g in tap(q):
        gaia[g["source_id"]] = g
    q = "SELECT original_ext_source_id,source_id FROM gaiadr3.hipparcos2_best_neighbour WHERE source_id IN (%s)" % ",".join(ids)
    hipmap = {g["source_id"]: g["original_ext_source_id"] for g in tap(q)}
for r in sample:
    t = [float(v) for v in r[4:10]]
    h = hyg[r[1]]
    if r[10] in ("", "-"):
        mine = six(float(h["ra"]) * 15, float(h["dec"]), float(h["dist"]), float(h["pmra"]), float(h["pmdec"]), float(h["rv"]))
        src = "HYG ra/dec/dist/pm/rv"
    else:
        g = gaia[r[10]]
        mine = six(float(g["ra"]), float(g["dec"]), 1000 / float(g["parallax"]), float(g["pmra"]), float(g["pmdec"]), float(g["radial_velocity"]))
        mine = [mine[i] - 16 * mine[i + 3] for i in range(3)] + mine[3:]
        src = "Gaia DR3 TAP (plx S/N %.0f, G %.2f, HIP per Gaia %s, HYG dist %s pc)" % (float(g["parallax_over_error"]), float(g["phot_g_mean_mag"]), hipmap.get(r[10]), h["dist"])
    dpos = math.dist(t[:3], mine[:3]); dv = math.dist(t[3:], mine[3:]) * 977792.2216807891
    print(f"HIP {r[2]:>6} {r[3][:18]:18} |x| {math.hypot(*t[:3]):9.3f} pc  dpos {dpos:.2e} pc  dvel {dv:.2e} km/s  speed {math.hypot(*t[3:])*977792.22:7.2f} km/s  <- {src}")
