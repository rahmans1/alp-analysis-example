#!/usr/bin/env python3
"""ALP and QED Compton events, read with podio's reader.

podio gives back the EDM itself: a frame per event, collections of typed
objects with their accessors (``getPDG()``, ``getVertex()``), and the
relations between them. Code written this way reads like the C++ of an
EICrecon algorithm. The work is a Python loop over events and particles, so
it is slow. Use it for a few files, or when relations matter.

Name the collections in ``reader.get('events', COLLECTIONS)``: without them
podio builds every collection of the event. With podio 1.9 the whole event is
still read from the file, so naming the collections saves object building,
not bytes.

The per-event quantities are defined in ``common.py``. Here the relations are
plain accessors: ``p.getParents()`` gives the parent particles, and an
association's ``getSim()``, ``getRec()`` and ``getWeight()`` give the two
objects it links and its weight; objects are compared by
``getObjectID().index``.

``podio.reading.get_reader`` picks the TTree or the RNTuple reader for each
file. It decides from the first file of a list, so a list that mixes the two
formats crashes it (podio 1.9). Here each file gets its own reader.

    analyse_podio.py --selection selection.json --out result.podio.json [-j 8]
"""
import argparse
import math
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import common

COLLECTIONS = ['MCParticles', 'ReconstructedParticles', 'ReconstructedParticleAssociations']


def pair_mass(a, b, m):
    E = math.sqrt(a.x**2 + a.y**2 + a.z**2 + m * m) + math.sqrt(b.x**2 + b.y**2 + b.z**2 + m * m)
    return math.sqrt(max(E * E - (a.x + b.x)**2 - (a.y + b.y)**2 - (a.z + b.z)**2, 0.0))


def eta(p):
    mag = math.sqrt(p.x**2 + p.y**2 + p.z**2)
    return 0.5 * math.log((mag + p.z) / (mag - p.z))


def first_parent(p):
    parents = p.getParents()
    return parents[0] if len(parents) else None


def one(url):
    from podio.reading import get_reader       # imported in the worker, after the fork
    cols = {k: [] for k in common.NAMES}
    for frame in get_reader(url).get('events', COLLECTIONS):   # TTree or RNTuple, as the file is
        mc = frame.get('MCParticles')
        reco = frame.get('ReconstructedParticles')
        best = {}                                    # MC index -> (weight, reconstructed particle)
        for a in frame.get('ReconstructedParticleAssociations'):
            sim, rec = a.getSim(), a.getRec()
            if not (sim.isAvailable() and rec.isAvailable()):
                continue
            i, w = sim.getObjectID().index, a.getWeight()
            if i not in best or w > best[i][0]:      # highest weight wins; on a tie, the first
                best[i] = (w, rec)

        v = {'m_true': -1.0, 'm_reco': -1.0, 'ctau': -1.0, 'e_eta': -99.0, 'e_found': 0.0,
             'g_eta': -99.0, 'g_found': 0.0, 'ntrk': len(reco)}
        alp = next((p for p in mc if p.getGeneratorStatus() in (1, 2) and p.getPDG() in common.ALP_PDG), None)
        if alp is not None:
            ia = alp.getObjectID().index
            dau = [p for p in mc if p.getGeneratorStatus() > 0 and first_parent(p) is not None
                   and first_parent(p).getObjectID().index == ia]
            if len(dau) == 2:
                d1, d2 = dau
                m = d1.getMass()
                v['m_true'] = pair_mass(d1.getMomentum(), d2.getMomentum(), m)
                i1, i2 = d1.getObjectID().index, d2.getObjectID().index
                if i1 in best and i2 in best:
                    v['m_reco'] = pair_mass(best[i1][1].getMomentum(), best[i2][1].getMomentum(), m)
                pa = alp.getMomentum()
                p = math.sqrt(pa.x**2 + pa.y**2 + pa.z**2)
                x, y = d1.getVertex(), alp.getVertex()
                if p > 0:
                    v['ctau'] = math.sqrt((x.x - y.x)**2 + (x.y - y.y)**2 + (x.z - y.z)**2) * alp.getMass() / p
        for pdg, k in ((11, 'e'), (22, 'g')):
            for p in mc:
                fp = first_parent(p)
                if p.getGeneratorStatus() == 1 and p.getPDG() == pdg and fp is not None and fp.getGeneratorStatus() == 4:
                    v[f'{k}_eta'] = eta(p.getMomentum())
                    v[f'{k}_found'] = float(p.getObjectID().index in best)
                    break
        for k in cols:
            cols[k].append(v[k])
    return common.Tally().fill(*(cols[k] for k in common.NAMES))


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
    import ROOT
    common.write_result(a.out, 'podio', tally, sel, a.selection, urls, started,
                        {'ROOT': ROOT.gROOT.GetVersion(), 'numpy': np.__version__})


if __name__ == '__main__':
    main()
