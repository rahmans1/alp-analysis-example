#!/usr/bin/env python3
"""ALP and QED Compton events, read with uproot and awkward array.

uproot reads the RNTuple in pure Python (no ROOT) into awkward arrays: one
jagged array per field, one entry per event. The per-event work is written as
whole-array operations, with no loop over events.

Each needed field is read on its own (``events['MCParticles.momentum'].array()``):
with uproot 5.7, ``events.arrays([...])`` returns records with no fields from
an RNTuple. Each file is read according to its own format, TTree or RNTuple,
so a list that mixes the two works.

The per-event quantities are defined in ``common.py``. The relations are
stored as index columns (``_MCParticles_parents.index``,
``_ReconstructedParticleAssociations_rec.index`` and ``_sim.index``), which
index into a collection of the same event. ``offsets`` turns them into indices
of the flattened arrays, so they become numpy fancy indices.

    analyse_uproot.py --selection selection.json --out result.uproot.json [-j 8]
"""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor

import awkward as ak
import numpy as np
import uproot

import common

MC = ['PDG', 'generatorStatus', 'mass', 'momentum', 'vertex', 'parents_begin', 'parents_end']
INDEX = ['_MCParticles_parents.index', '_ReconstructedParticleAssociations_rec.index',
         '_ReconstructedParticleAssociations_sim.index', 'ReconstructedParticleAssociations.weight']


def field(events, name):
    """One field; a TTree has only the leaves of a vector (``.x``, ``.y``, ``.z``), an RNTuple the record."""
    if 'RNTuple' in events.classname or name in events:
        return events[name].array()
    return ak.zip({c: events[f'{name}.{c}'].array() for c in 'xyz'})


def starts(counts):
    """Where each event begins in a flattened collection."""
    return np.concatenate([[0], np.cumsum(counts)[:-1]]).astype(np.int64)


def flat(x):
    return ak.to_numpy(ak.flatten(x))


def first_where(mask_flat, n):
    """Flat index of the first True entry of each event, -1 where there is none."""
    ev = np.repeat(np.arange(len(n)), n)
    out = np.full(len(n), -1, dtype=np.int64)
    hit = np.flatnonzero(mask_flat)[::-1]          # written last to first, so the first one stays
    out[ev[hit]] = hit
    return out


def eta(px, py, pz):
    p = np.sqrt(px * px + py * py + pz * pz)
    with np.errstate(all='ignore'):
        return 0.5 * np.log((p + pz) / (p - pz))


def one(url):
    events = uproot.open(url)['events']
    mc = {f: field(events, f'MCParticles.{f}') for f in MC}
    rp = field(events, 'ReconstructedParticles.momentum')
    parents, rec, sim, weight = (events[k].array() for k in INDEX)

    n_mc = ak.to_numpy(ak.num(mc['PDG']))
    n_ev = len(n_mc)
    mc0 = starts(n_mc)
    pdg, status = flat(mc['PDG']), flat(mc['generatorStatus'])
    mass = flat(mc['mass'])
    px, py, pz = (flat(mc['momentum'][c]) for c in 'xyz')
    vx, vy, vz = (flat(mc['vertex'][c]) for c in 'xyz')
    ev_of = np.repeat(np.arange(n_ev), n_mc)

    # first parent of each particle, as a flat index into MCParticles (-1 where none)
    pb, pe = flat(mc['parents_begin']).astype(np.int64), flat(mc['parents_end']).astype(np.int64)
    par_flat = flat(parents).astype(np.int64)
    par0 = starts(ak.to_numpy(ak.num(parents)))
    has_parent = pe > pb
    first_parent = np.full(len(pdg), -1, dtype=np.int64)
    first_parent[has_parent] = mc0[ev_of[has_parent]] + par_flat[par0[ev_of[has_parent]] + pb[has_parent]]
    parent_status = np.where(has_parent, status[np.maximum(first_parent, 0)], -1)

    # best-weight match: for each MC particle, the reconstructed particle (flat index), -1 where none
    n_rp = ak.to_numpy(ak.num(rp.x))
    n_as = ak.to_numpy(ak.num(sim))
    ev_as = np.repeat(np.arange(n_ev), n_as)
    s, r, w = flat(sim).astype(np.int64), flat(rec).astype(np.int64), flat(weight)
    ok = (s >= 0) & (s < n_mc[ev_as]) & (r >= 0) & (r < n_rp[ev_as])
    # ascending weight, and on a tie the later association first: the best is written last and stays
    order = np.lexsort((-np.arange(len(s)), w))
    order = order[ok[order]]
    best = np.full(len(pdg), -1, dtype=np.int64)
    best[mc0[ev_as[order]] + s[order]] = starts(n_rp)[ev_as[order]] + r[order]
    rx, ry, rz = (flat(rp[c]).astype(np.float64) for c in 'xyz')

    gen = status > 0
    alp = first_where(gen & np.isin(status, (1, 2)) & np.isin(pdg, common.ALP_PDG), n_mc)
    has_alp = alp >= 0
    # daughters: generator particles whose first parent is the ALP
    is_dau = gen & has_parent & (first_parent == np.where(has_alp, alp, -2)[ev_of])
    n_dau = np.bincount(ev_of[is_dau], minlength=n_ev)
    d1 = first_where(is_dau, n_mc)
    second = is_dau.copy()
    second[d1[d1 >= 0]] = False
    d2 = first_where(second, n_mc)
    pair = has_alp & (n_dau == 2)

    def pmass(a, b, x, y, z, m):
        E = np.sqrt(x[a]**2 + y[a]**2 + z[a]**2 + m**2) + np.sqrt(x[b]**2 + y[b]**2 + z[b]**2 + m**2)
        return np.sqrt(np.clip(E**2 - (x[a] + x[b])**2 - (y[a] + y[b])**2 - (z[a] + z[b])**2, 0, None))

    i1, i2 = np.maximum(d1, 0), np.maximum(d2, 0)
    m_l = mass[i1]
    m_true = np.where(pair, pmass(i1, i2, px, py, pz, m_l), -1.0)
    b1, b2 = best[i1], best[i2]
    found2 = pair & (b1 >= 0) & (b2 >= 0)
    m_reco = np.where(found2, pmass(np.maximum(b1, 0), np.maximum(b2, 0), rx, ry, rz, m_l), -1.0)

    ia = np.maximum(alp, 0)
    L = np.sqrt((vx[i1] - vx[ia])**2 + (vy[i1] - vy[ia])**2 + (vz[i1] - vz[ia])**2)
    pa = np.sqrt(px[ia]**2 + py[ia]**2 + pz[ia]**2)
    ctau = np.where(pair & (pa > 0), L * mass[ia] / np.where(pa > 0, pa, 1), -1.0)

    from_beam = (status == 1) & (parent_status == 4)
    out = []
    for p in (11, 22):
        j = first_where(from_beam & (pdg == p), n_mc)
        has, jj = j >= 0, np.maximum(j, 0)
        out += [np.where(has, eta(px[jj], py[jj], pz[jj]), -99.0), (has & (best[jj] >= 0)).astype(float)]
    return common.Tally().fill(m_true, m_reco, ctau, *out, n_rp)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--selection', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('-j', '--jobs', type=int, default=8, help='files read at once')
    a = ap.parse_args()
    sel, urls = common.load_selection(a.selection)
    started = time.time()
    tally = common.Tally()
    with ProcessPoolExecutor(a.jobs) as pool:
        for t in pool.map(one, urls):
            tally.add(t)
    common.write_result(a.out, 'uproot', tally, sel, a.selection, urls, started,
                        {'uproot': uproot.__version__, 'awkward': ak.__version__, 'numpy': np.__version__})


if __name__ == '__main__':
    main()
