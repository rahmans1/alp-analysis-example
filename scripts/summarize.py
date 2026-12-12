#!/usr/bin/env python3
"""Summary numbers and plots from the per-sample .npz files of extract.py.

    summarize.py <npz dir> <plot dir> [--widths mg_widths.json] [--table-ctau 13] [--table-mass 0.1]

Writes <plot dir>/summary.json and four PNG plots: pair_mass, eff_res,
decay_length, compton_eff. --widths is the output of mg_widths.py; without it
the decay-length plot shows the measured points only.
"""
import glob, json, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import argparse
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("src"); ap.add_argument("dst")
ap.add_argument("--widths", help="JSON from mg_widths.py: sample -> {width_GeV, ctau_mm}")
ap.add_argument("--table-ctau", type=float, default=13.0, help="c*tau in the Geant4 particle table, mm (drawn for reference)")
ap.add_argument("--table-mass", type=float, default=0.1, help="ALP mass in the Geant4 particle table, GeV")
a = ap.parse_args()
src, dst, CTAU, M_TABLE = a.src, a.dst, a.table_ctau, a.table_mass
WIDTHS = json.load(open(a.widths)) if a.widths else {}
os.makedirs(dst, exist_ok=True)


def p3(d, pre):
    return np.stack([d[pre + "_px"], d[pre + "_py"], d[pre + "_pz"]], axis=1)


def eta(v):
    p = np.linalg.norm(v, axis=1)
    with np.errstate(all="ignore"):
        return 0.5 * np.log((p + v[:, 2]) / (p - v[:, 2]))


def pair_mass(a, b, m):
    E = np.sqrt((a**2).sum(1) + m**2) + np.sqrt((b**2).sum(1) + m**2)
    s = a + b
    return np.sqrt(np.clip(E**2 - (s**2).sum(1), 0, None))


def width68(x):
    x = x[np.isfinite(x)]
    if len(x) < 20:
        return np.nan
    lo, hi = np.percentile(x, [16, 84])
    return (hi - lo) / 2


S = {}
for f in sorted(glob.glob(f"{src}/*.npz")):
    name = os.path.basename(f)[:-4].replace("madgraph5-3.8.1-1.0_", "")
    d = dict(np.load(f))
    n = len(d["alp_m"])
    rec = {"events": int(n), "files": int(d["nfiles"])}
    m = re.match(r"(aem-ax-emee|aem-ax-emmupmum|aem-axem)_10x100_ma_([\d.]+)", name)
    if m:
        fam, ma = m[1], float(m[2])
        rec.update(family=fam, mass=ma)
        e_true = p3(d, "e"); e_reco = p3(d, "re")
        rec["electron_reco_eff"] = float(np.isfinite(e_reco[:, 0]).mean())
        rec["electron_eta_median"] = float(np.nanmedian(eta(e_true)))
        alp = p3(d, "alp"); pa = np.linalg.norm(alp, axis=1)
        rec["alp_p_median"] = float(np.nanmedian(pa))
        rec["alp_eta_median"] = float(np.nanmedian(eta(alp)))
        rec["alp_found"] = float(np.isfinite(d["alp_m"]).mean())
        if fam != "aem-axem":
            ml = np.nanmedian(d["l_mass"])
            l1, l2, r1, r2 = p3(d, "l1"), p3(d, "l2"), p3(d, "r1"), p3(d, "r2")
            has2 = np.isfinite(l1[:, 0])
            both = has2 & np.isfinite(r1[:, 0]) & np.isfinite(r2[:, 0])
            rec["daughters_found"] = float(has2.mean())
            rec["pair_reco_eff"] = float(both.sum() / max(has2.sum(), 1))
            mt = pair_mass(l1, l2, ml); mr = pair_mass(r1, r2, ml)
            rel = (mr - mt) / mt
            rec["mass_true_median"] = float(np.nanmedian(mt[has2]))
            rec["mass_reco_median"] = float(np.nanmedian(mr[both]))
            rec["mass_rel_bias"] = float(np.nanmedian(rel[both]))
            rec["mass_rel_res68"] = float(width68(rel[both]))
            # decay length: L = (p/m) c tau; proper c tau under each mass hypothesis
            L = d["dec_L"]; ok = has2 & np.isfinite(L) & (pa > 0)
            rec["dec_L_median_mm"] = float(np.median(L[ok]))
            rec["ctau_if_table_mass"] = float(np.mean(L[ok] * M_TABLE / pa[ok]))
            rec["ctau_if_true_mass"] = float(np.mean(L[ok] * ma / pa[ok]))
            rec["frac_decay_beyond_10cm"] = float((L[ok] > 100).mean())
            rec["frac_decay_beyond_1mm"] = float((L[ok] > 1).mean())
            if name in WIDTHS:
                rec["ctau_madgraph_mm"] = WIDTHS[name]["ctau_mm"]
            S[name] = dict(rec, _mr=mr[both], _mt=mt[both], _L=L[ok], _pa=pa[ok])
        else:
            S[name] = rec
        continue
    m = re.match(r"qed-compton_10x100_eta_(.+)", name)
    if m:
        rec.update(family="qed-compton", bin=m[1])
        e_true, g_true = p3(d, "e"), p3(d, "g")
        e_ok = np.isfinite(d["re_px"]); g_ok = np.isfinite(d["rg_px"])
        rec["electron_reco_eff"] = float(e_ok.mean())
        rec["photon_reco_eff"] = float(g_ok.mean())
        rec["both_reco_eff"] = float((e_ok & g_ok).mean())
        rec["photon_eta_range"] = [float(np.nanpercentile(eta(g_true), q)) for q in (1, 99)]
        rec["electron_eta_range"] = [float(np.nanpercentile(eta(e_true), q)) for q in (1, 99)]
        S[name] = dict(rec, _ge=eta(g_true), _gok=g_ok, _ee=eta(e_true), _eok=e_ok)

fams = {"aem-ax-emee": ("ALP → e⁺e⁻", "#1240e0"), "aem-ax-emmupmum": ("ALP → μ⁺μ⁻", "#d4380d"), "aem-axem": ("ALP unseen", "#555")}
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})

# 1. reconstructed pair mass, per generated mass
fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
for ax, fam in zip(axs, ("aem-ax-emee", "aem-ax-emmupmum")):
    rows = sorted([v for v in S.values() if v.get("family") == fam], key=lambda v: v["mass"])
    for v in rows:
        mr = v["_mr"]; ma = v["mass"]
        bins = np.geomspace(ma * 0.7, ma * 1.3, 61)
        h, b = np.histogram(mr, bins)
        ax.step(b[:-1] / ma, h / max(h.max(), 1), where="post", label=f"{ma:g} GeV")
    ax.set_xlabel("reconstructed pair mass / generated ALP mass"); ax.set_ylabel("events (peak = 1)")
    ax.set_title(fams[fam][0]); ax.legend(fontsize=8, ncol=2, frameon=False)
fig.tight_layout(); fig.savefig(f"{dst}/pair_mass.png", dpi=130); plt.close(fig)

# 2. efficiency and resolution vs mass
fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
for fam in ("aem-ax-emee", "aem-ax-emmupmum"):
    rows = sorted([v for v in S.values() if v.get("family") == fam], key=lambda v: v["mass"])
    x = [v["mass"] for v in rows]
    axs[0].plot(x, [v["pair_reco_eff"] for v in rows], "o-", color=fams[fam][1], label=fams[fam][0] + ": both leptons")
    axs[1].plot(x, [100 * v["mass_rel_res68"] for v in rows], "o-", color=fams[fam][1], label=fams[fam][0])
for fam in ("aem-ax-emee", "aem-ax-emmupmum", "aem-axem"):
    rows = sorted([v for v in S.values() if v.get("family") == fam], key=lambda v: v["mass"])
    axs[0].plot([v["mass"] for v in rows], [v["electron_reco_eff"] for v in rows], "s--", color=fams[fam][1], alpha=.6, ms=4, label=fams[fam][0] + ": outgoing e⁻")
axs[0].set_xscale("log"); axs[0].set_ylim(0, 1.02); axs[0].set_xlabel("ALP mass (GeV)"); axs[0].set_ylabel("reconstructed fraction"); axs[0].legend(fontsize=8, frameon=False)
axs[1].set_xscale("log"); axs[1].set_xlabel("ALP mass (GeV)"); axs[1].set_ylabel("mass resolution, 68% half-width (%)"); axs[1].legend(fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig(f"{dst}/eff_res.png", dpi=130); plt.close(fig)

# 3. decay length: measured mean proper decay distance against MadGraph's width and the table
fig, ax = plt.subplots(figsize=(6.5, 4.2))
xs = np.geomspace(0.08, 25, 50)
for fam in ("aem-ax-emee", "aem-ax-emmupmum"):
    rows = sorted([v for v in S.values() if v.get("family") == fam], key=lambda v: v["mass"])
    x = [v["mass"] for v in rows]
    if all("ctau_madgraph_mm" in v for v in rows):
        ax.plot(x, [v["ctau_madgraph_mm"] for v in rows], "-", color=fams[fam][1], alpha=.5, lw=3, label=fams[fam][0] + ": MadGraph width, cτ = ħc/Γ")
    meas = [v["ctau_if_true_mass"] for v in rows]
    ax.plot(x, meas, "o", color=fams[fam][1], label=fams[fam][0] + ": measured ⟨L·m/p⟩")
ax.axhline(CTAU, color="k", lw=1, ls="--"); ax.text(0.09, CTAU * 1.3, f"particle table, cτ = {CTAU:g} mm", fontsize=9)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("ALP mass (GeV)"); ax.set_ylabel("mean proper decay distance cτ (mm)")
ax.legend(fontsize=8, frameon=False, loc="lower left"); fig.tight_layout(); fig.savefig(f"{dst}/decay_length.png", dpi=130); plt.close(fig)

# 4. Compton: reco efficiency vs truth eta
fig, axs = plt.subplots(1, 2, figsize=(12, 4.0), sharey=True)
bins = np.linspace(-4.5, 4.5, 37)
for ax, (k_eta, k_ok, lab) in zip(axs, (("_ee", "_eok", "outgoing electron"), ("_ge", "_gok", "photon"))):
    for v in sorted([v for v in S.values() if v.get("family") == "qed-compton"], key=lambda v: float(v["bin"].split("to")[0])):
        e, ok = v[k_eta], v[k_ok]
        n, _ = np.histogram(e, bins); k, _ = np.histogram(e[ok], bins)
        c = (bins[1:] + bins[:-1]) / 2; m = n > 50
        ax.plot(c[m], k[m] / n[m], "o-", ms=3, label=f"η bin {v['bin']}")
    ax.set_title(lab); ax.set_xlabel("true η"); ax.set_ylim(0, 1.02)
axs[0].set_ylabel("reconstructed fraction"); axs[1].legend(fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig(f"{dst}/compton_eff.png", dpi=130); plt.close(fig)

out = {k: {a: b for a, b in v.items() if not a.startswith("_")} for k, v in S.items()}
json.dump(out, open(f"{dst}/summary.json", "w"), indent=1)
for k, v in out.items():
    print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in v.items() if a not in ("family",)})
