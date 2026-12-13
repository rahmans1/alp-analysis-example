#!/usr/bin/env python3
"""ALP and QED Compton events, read with ROOT RDataFrame.

RDataFrame reads the RNTuple columns by name (``MCParticles.momentum.x`` ...)
over all files at once and on several threads. The code follows RDataFrame
practice (see ``rdf_common.py``): ``Define`` with C++ helpers, named
``Filter``s, lazily booked ``Count``/``Sum``/``Histo1D``/``Report``, one event
loop. It is the fastest of the readers here.

The per-event quantities are defined in ``common.py``. The relations are
followed by hand on the flat columns in ``alp::analyse`` (``rdf_common.py``):
``MCParticles.parents_begin`` points into the index column
``_MCParticles_parents.index``, and an association is two index columns,
``_ReconstructedParticleAssociations_rec.index`` and ``..._sim.index``, with a
weight.

    analyse_rdf.py --selection selection.json --out result.rdf.json [--threads 8]
"""
import argparse
import time

import numpy as np
import ROOT

import common
import rdf_common


def frame(urls):
    """The data frame over the files, with the columns of common.NAMES defined. Nothing is read yet."""
    mc, rp, a = 'MCParticles', 'ReconstructedParticles', 'ReconstructedParticleAssociations'
    df = ROOT.RDataFrame('events', urls).Define('res', (
        f'alp::analyse({mc}.PDG, {mc}.generatorStatus, {mc}.mass,'
        f' {mc}.momentum.x, {mc}.momentum.y, {mc}.momentum.z, {mc}.vertex.x, {mc}.vertex.y, {mc}.vertex.z,'
        f' {mc}.parents_begin, {mc}.parents_end, _{mc}_parents.index,'
        f' {rp}.momentum.x, {rp}.momentum.y, {rp}.momentum.z,'
        f' _{a}_rec.index, _{a}_sim.index, {a}.weight)'))
    return rdf_common.define_outputs(df).Define('ntrk', f'(int){rp}.momentum.x.size()')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--selection', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=8)
    a = ap.parse_args()
    sel, urls = common.load_selection(a.selection)
    started = time.time()
    if a.threads > 1:
        ROOT.EnableImplicitMT(a.threads)

    groups = rdf_common.group_by_format(urls)    # one frame per storage format
    print('formats:', {k: len(v) for k, v in groups.items()})
    tally, cutflow = rdf_common.run({k: frame(v) for k, v in groups.items()}, concurrent=True)
    common.write_result(a.out, 'rdataframe', tally, sel, a.selection, urls, started,
                        {'ROOT': ROOT.gROOT.GetVersion(), 'numpy': np.__version__},
                        {'cutflow': cutflow, 'formats': {k: len(v) for k, v in groups.items()}})


if __name__ == '__main__':
    main()
