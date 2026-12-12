#!/usr/bin/env python3
"""Per-event truth and reco quantities for one ALP e+Au 10x100 sample (all its RECO files).

Truth (MCParticles, through the parents relation):
  the ALP (PDG 9000005, or PDG 0 in the unseen samples) and its two daughters,
  the outgoing electron (parents = the two beams), the Compton photon.
Reco: each truth particle is matched to a ReconstructedParticle through
ReconstructedParticleAssociations (highest weight wins).

Writes one .npz with one entry per event; the decay length is the distance from
the ALP's production vertex to its daughters' start.

    extract.py "<glob of one sample's RECO files>" <out.npz>
"""
import glob, sys
import awkward as ak, numpy as np, uproot

def arr(e, k): return e[k].array()

def one(path):
    e = uproot.open(path)["events"]
    pdg = arr(e, "MCParticles.PDG"); st = arr(e, "MCParticles.generatorStatus")
    mass = arr(e, "MCParticles.mass"); mom = arr(e, "MCParticles.momentum"); vtx = arr(e, "MCParticles.vertex")
    pb = arr(e, "MCParticles.parents_begin"); par = arr(e, "_MCParticles_parents.index")
    rp = arr(e, "ReconstructedParticles.momentum"); rq = arr(e, "ReconstructedParticles.charge"); rE = arr(e, "ReconstructedParticles.energy")
    arec = arr(e, "_ReconstructedParticleAssociations_rec.index"); asim = arr(e, "_ReconstructedParticleAssociations_sim.index")
    aw = arr(e, "ReconstructedParticleAssociations.weight")
    N = len(pdg)
    # generator particles are the first ones; index layout is fixed per process (checked): beams 0,1
    out = {k: np.full(N, np.nan) for k in (
        "alp_m","alp_px","alp_py","alp_pz","dec_r","dec_z","dec_L","pv_z",
        "l1_px","l1_py","l1_pz","l2_px","l2_py","l2_pz","l_mass",
        "r1_px","r1_py","r1_pz","r2_px","r2_py","r2_pz",
        "e_px","e_py","e_pz","re_px","re_py","re_pz","re_E",
        "g_px","g_py","g_pz","rg_px","rg_py","rg_pz","rg_E")}
    out["l_pdg"] = np.zeros(N)
    for i in range(N):
        P = ak.to_numpy(pdg[i]); S = ak.to_numpy(st[i]); B = ak.to_numpy(pb[i]); PA = ak.to_numpy(par[i])
        parent = np.array([PA[b] if b < len(PA) and (j>1) else -1 for j, b in enumerate(B)])
        gen = np.where(S > 0)[0]
        alp = [j for j in gen if S[j] in (1, 2) and (P[j] in (9000005, 6000001, 0))]
        el = [j for j in gen if S[j] == 1 and P[j] == 11 and parent[j] in (0, 1)]
        ph = [j for j in gen if S[j] == 1 and P[j] == 22 and parent[j] in (0, 1)]
        # reco match: best-weight association per sim index
        sims = ak.to_numpy(asim[i]); recs = ak.to_numpy(arec[i]); ws = ak.to_numpy(aw[i])
        best = {}
        for s_, r_, w_ in zip(sims, recs, ws):
            if s_ not in best or w_ > best[s_][1]: best[s_] = (r_, w_)
        RP = rp[i]
        def reco(j):
            if j in best:
                r = best[j][0]
                return float(RP.x[r]), float(RP.y[r]), float(RP.z[r]), float(rE[i][r])
            return None
        M = mom[i]; V = vtx[i]
        if alp:
            a = alp[0]
            out["alp_m"][i] = mass[i][a]; out["alp_px"][i], out["alp_py"][i], out["alp_pz"][i] = M.x[a], M.y[a], M.z[a]
            ds = [j for j in gen if parent[j] == a]
            if len(ds) == 2:
                d1, d2 = ds
                # displacement from where the ALP was made (not from the detector origin)
                dx, dy, dz = V.x[d1] - V.x[a], V.y[d1] - V.y[a], V.z[d1] - V.z[a]
                out["dec_r"][i] = np.hypot(V.x[d1], V.y[d1]); out["dec_z"][i] = V.z[d1]
                out["dec_L"][i] = np.sqrt(dx**2 + dy**2 + dz**2)
                out["pv_z"][i] = V.z[a]
                out["l_pdg"][i] = abs(P[d1]); out["l_mass"][i] = mass[i][d1]
                for tag, d in (("1", d1), ("2", d2)):
                    out[f"l{tag}_px"][i], out[f"l{tag}_py"][i], out[f"l{tag}_pz"][i] = M.x[d], M.y[d], M.z[d]
                    r = reco(d)
                    if r: out[f"r{tag}_px"][i], out[f"r{tag}_py"][i], out[f"r{tag}_pz"][i] = r[:3]
        if el:
            j = el[0]; out["e_px"][i], out["e_py"][i], out["e_pz"][i] = M.x[j], M.y[j], M.z[j]
            r = reco(j)
            if r: out["re_px"][i], out["re_py"][i], out["re_pz"][i], out["re_E"][i] = r
        if ph:
            j = ph[0]; out["g_px"][i], out["g_py"][i], out["g_pz"][i] = M.x[j], M.y[j], M.z[j]
            r = reco(j)
            if r: out["rg_px"][i], out["rg_py"][i], out["rg_pz"][i], out["rg_E"][i] = r
    return out

if __name__ == "__main__":
    files = sorted(glob.glob(sys.argv[1]))
    parts = []
    for k, f in enumerate(files):
        try: parts.append(one(f))
        except Exception as x: print("FAIL", f, repr(x)[:200], flush=True)
        print(k + 1, len(files), flush=True)
    res = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    res["nfiles"] = np.array(len(parts))
    np.savez_compressed(sys.argv[2], **res)
    print("events", len(res["alp_m"]))
