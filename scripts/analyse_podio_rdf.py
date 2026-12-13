#!/usr/bin/env python3
"""ALP and QED Compton events: RDataFrame on top of podio's reader.

``podio::CreateDataFrame`` puts podio's own reader under RDataFrame
(``podio/DataSource.h``). The columns are not flat numbers but whole
collections, ``edm4hep::MCParticleCollection`` and so on, so the code in
``Define`` works with the EDM objects as EICrecon does (``p.getParents()``,
``a.getSim()``), while RDataFrame runs the event loop. The per-event code is
C++ compiled at run time. Only the collections named are built. Booking and
the event loop follow the same RDataFrame practice as ``analyse_rdf.py``
(``rdf_common.py``).

It builds every object of the collections it reads, so it is slower than
plain RDataFrame. Run it on one thread (the default): with ``--threads 4`` it
hung in testing on the Upsilon example (podio 1.9, ROOT 6.40, files read over
root://).

The per-event quantities are defined in ``common.py``.

    analyse_podio_rdf.py --selection selection.json --out result.podio_rdf.json [--threads 1]
"""
import argparse
import time

import numpy as np
import ROOT

import common
import rdf_common

COLLECTIONS = ['MCParticles', 'ReconstructedParticles', 'ReconstructedParticleAssociations']

for lib in ('libpodioDataSourceDict', 'libedm4hepDict', 'libedm4eicDict'):
    if ROOT.gSystem.Load(lib) < 0:
        raise SystemExit(f'cannot load {lib}: run inside eic-shell')

ROOT.gInterpreter.Declare(r'''
#include "podio/DataSource.h"
#include "edm4hep/MCParticleCollection.h"
#include "edm4eic/ReconstructedParticleCollection.h"
#include "edm4eic/MCRecoParticleAssociationCollection.h"
#include <map>
namespace alp {
// The per-event quantities of common.py, with the EDM's own accessors and relations.
inline int index_of(const edm4hep::MCParticle& p) { return p.getObjectID().index; }
inline bool first_parent_is(const edm4hep::MCParticle& p, int index) {
  const auto parents = p.getParents();
  return !parents.empty() && index_of(parents[0]) == index;
}
template <class V> double mag(const V& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }
inline RVecD edm(const edm4hep::MCParticleCollection& mc, const edm4eic::MCRecoParticleAssociationCollection& assoc) {
  std::map<int, std::pair<float, edm4eic::ReconstructedParticle>> best;   // highest weight; on a tie, the first
  for (const auto& a : assoc) {
    const auto sim = a.getSim();
    const auto rec = a.getRec();
    if (!sim.isAvailable() || !rec.isAvailable()) continue;
    const auto it = best.find(index_of(sim));
    if (it == best.end()) best.emplace(index_of(sim), std::make_pair(a.getWeight(), rec));
    else if (a.getWeight() > it->second.first) it->second = {a.getWeight(), rec};
  }
  RVecD out{-1, -1, -1, -99, 0, -99, 0};
  for (const auto& alp : mc) {
    if (!((alp.getGeneratorStatus() == 1 || alp.getGeneratorStatus() == 2) && (alp.getPDG() == 9000005 || alp.getPDG() == 0))) continue;
    std::vector<edm4hep::MCParticle> dau;
    for (const auto& p : mc)
      if (p.getGeneratorStatus() > 0 && first_parent_is(p, index_of(alp))) dau.push_back(p);
    if (dau.size() == 2) {
      const double m = dau[0].getMass();
      const auto a = dau[0].getMomentum(), b = dau[1].getMomentum();
      out[0] = pair_mass(a.x, a.y, a.z, b.x, b.y, b.z, m);
      const auto r1 = best.find(index_of(dau[0])), r2 = best.find(index_of(dau[1]));
      if (r1 != best.end() && r2 != best.end()) {
        const auto c = r1->second.second.getMomentum(), d = r2->second.second.getMomentum();
        out[1] = pair_mass(c.x, c.y, c.z, d.x, d.y, d.z, m);
      }
      const double p = mag(alp.getMomentum());
      const auto x = dau[0].getVertex(), y = alp.getVertex();
      if (p > 0) out[2] = std::sqrt(std::pow(x.x - y.x, 2) + std::pow(x.y - y.y, 2) + std::pow(x.z - y.z, 2)) * alp.getMass() / p;
    }
    break;                                                      // the first ALP only
  }
  const int want[2] = {11, 22};
  for (int k = 0; k < 2; ++k)
    for (const auto& p : mc) {
      const auto parents = p.getParents();
      if (p.getGeneratorStatus() == 1 && p.getPDG() == want[k] && !parents.empty() && parents[0].getGeneratorStatus() == 4) {
        const auto v = p.getMomentum();
        out[3 + 2 * k] = eta(v.x, v.y, v.z);
        out[4 + 2 * k] = best.count(index_of(p)) ? 1 : 0;
        break;
      }
    }
  return out;
}
}
''')


def strings(xs):
    v = ROOT.std.vector['std::string']()
    for x in xs:
        v.push_back(x)
    return v


def frame(urls):
    """The data frame over the files, with the columns of common.NAMES defined. Nothing is read yet."""
    df = (ROOT.podio.CreateDataFrame(strings(urls), strings(COLLECTIONS))
          .Define('res', 'alp::edm(MCParticles, ReconstructedParticleAssociations)'))
    return rdf_common.define_outputs(df).Define('ntrk', '(int)ReconstructedParticles.size()')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--selection', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=1, help='more than 1 hung in testing')
    a = ap.parse_args()
    sel, urls = common.load_selection(a.selection)
    started = time.time()
    if a.threads > 1:
        ROOT.EnableImplicitMT(a.threads)

    groups = rdf_common.group_by_format(urls)    # one frame per storage format
    print('formats:', {k: len(v) for k, v in groups.items()})
    tally, cutflow = rdf_common.run({k: frame(v) for k, v in groups.items()}, concurrent=False)
    import podio
    common.write_result(a.out, 'podio_rdf', tally, sel, a.selection, urls, started,
                        {'ROOT': ROOT.gROOT.GetVersion(), 'podio': podio.__version__, 'numpy': np.__version__},
                        {'cutflow': cutflow, 'formats': {k: len(v) for k, v in groups.items()}})


if __name__ == '__main__':
    main()
