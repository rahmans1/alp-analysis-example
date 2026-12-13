"""What the two RDataFrame readers share: the per-event helpers and the booked results.

Follows RDataFrame practice: per-event quantities are ``Define``d with C++
helpers; the selections are named ``Filter``s; every result (``Count``,
``Sum``, ``Histo1D``, ``Report``) is booked lazily first and the event loop
runs once, when the first result is read. The histograms come back to numpy
through ROOT's UHI interface (``h.values()``).

One data frame reads one storage format. In a list that mixes TTree and
RNTuple files, ``group_by_format`` splits the files and ``run`` runs one frame
per format and merges the results. The column names of podio files are the
same in both formats, so one ``Define`` serves both.
"""
from concurrent.futures import ThreadPoolExecutor

import ROOT

import common

ROOT.gInterpreter.Declare(r'''
#include "ROOT/RVec.hxx"
#include "Math/Vector4D.h"
#include <cmath>
namespace alp {
using ROOT::RVecD;
// The per-event quantities of common.py, in its order: m_true, m_reco, ctau, e_eta, e_found,
// g_eta, g_found. -1 (-99 for an angle) where there is none.
inline double pair_mass(double x1, double y1, double z1, double x2, double y2, double z2, double m) {
  const ROOT::Math::PxPyPzMVector a(x1, y1, z1, m), b(x2, y2, z2, m);
  return std::max((a + b).M(), 0.);
}
inline double eta(double x, double y, double z) {
  const double p = std::sqrt(x * x + y * y + z * z);
  return 0.5 * std::log((p + z) / (p - z));
}
// Flat columns, followed by hand: the parents of particle i are entries parents_begin[i] to
// parents_end[i] of the index column `parent`; association a links rec[a] (a reconstructed
// particle) to sim[a] (an MC particle) with weight w[a].
template <class PDG, class ST, class M, class D, class F, class B, class E, class P, class R, class S, class W>
RVecD analyse(const PDG& pdg, const ST& status, const M& mass, const D& px, const D& py, const D& pz,
              const D& vx, const D& vy, const D& vz, const B& pb, const E& pe, const P& parent,
              const F& rx, const F& ry, const F& rz, const R& rec, const S& sim, const W& w) {
  const long n = pdg.size(), nr = rx.size();
  std::vector<long> first(n, -1), best(n, -1);
  std::vector<double> bw(n, 0);
  for (long i = 0; i < n; ++i) if (pe[i] > pb[i]) first[i] = parent[pb[i]];
  for (size_t a = 0; a < sim.size(); ++a) {               // highest weight wins; on a tie, the first
    const long s = sim[a], r = rec[a];
    if (s < 0 || s >= n || r < 0 || r >= nr) continue;
    if (best[s] < 0 || w[a] > bw[s]) { best[s] = r; bw[s] = w[a]; }
  }
  RVecD out{-1, -1, -1, -99, 0, -99, 0};
  long alp = -1, d1 = -1, d2 = -1, nd = 0;
  for (long i = 0; i < n && alp < 0; ++i)
    if ((status[i] == 1 || status[i] == 2) && (pdg[i] == 9000005 || pdg[i] == 0)) alp = i;
  if (alp >= 0)
    for (long i = 0; i < n; ++i)
      if (status[i] > 0 && first[i] == alp) { ++nd; if (d1 < 0) d1 = i; else if (d2 < 0) d2 = i; }
  if (alp >= 0 && nd == 2) {
    const double ml = mass[d1];
    out[0] = pair_mass(px[d1], py[d1], pz[d1], px[d2], py[d2], pz[d2], ml);
    if (best[d1] >= 0 && best[d2] >= 0) {
      const long r1 = best[d1], r2 = best[d2];
      out[1] = pair_mass(rx[r1], ry[r1], rz[r1], rx[r2], ry[r2], rz[r2], ml);
    }
    const double pa = std::sqrt(px[alp] * px[alp] + py[alp] * py[alp] + pz[alp] * pz[alp]);
    const double L = std::sqrt(std::pow(vx[d1] - vx[alp], 2) + std::pow(vy[d1] - vy[alp], 2) + std::pow(vz[d1] - vz[alp], 2));
    if (pa > 0) out[2] = L * mass[alp] / pa;
  }
  const int want[2] = {11, 22};
  for (int k = 0; k < 2; ++k)
    for (long i = 0; i < n; ++i)
      if (status[i] == 1 && pdg[i] == want[k] && first[i] >= 0 && status[first[i]] == 4) {
        out[3 + 2 * k] = eta(px[i], py[i], pz[i]);
        out[4 + 2 * k] = best[i] >= 0;
        break;
      }
  return out;
}
}
''')


def define_outputs(df, vector='res'):
    """Unpack the vector the per-event helper returns into the named columns of common.py."""
    for i, k in enumerate(common.NAMES[:-1]):
        df = df.Define(k, f'{vector}[{i}]')
    return df


def book(df):
    """Book everything on a frame with the columns of common.NAMES. Nothing runs yet."""
    def model(name, e):
        return (name, '', len(e) - 1, float(e[0]), float(e[-1]))
    hi = common.REL_EDGES[-1] - 1e-9
    lo_c, hi_c = common.LOG_CTAU_EDGES[0], common.LOG_CTAU_EDGES[-1] - 1e-9
    pair = df.Filter('m_true > 0', 'truth ALP pair')
    both = (pair.Filter('m_reco >= 0', 'and both daughters matched')
                .Define('rel', f'std::clamp((m_reco - m_true) / m_true, -1.0, {hi})'))
    near = both.Filter('std::abs(rel) < 0.1', 'reco mass within 10 % of truth')
    dec = (df.Filter('ctau >= 0', 'ALP decay')
             .Define('log_ctau', f'std::clamp(std::log10(std::max(ctau, 1e-300)), {lo_c}, {hi_c})'))
    e = df.Filter('e_eta > -90', 'outgoing electron')
    e_ok = e.Filter('e_found > 0', 'electron matched')
    g = df.Filter('g_eta > -90', 'outgoing photon')
    g_ok = g.Filter('g_found > 0', 'photon matched')
    eg = e_ok.Filter('g_eta > -90 && g_found > 0', 'electron and photon matched')
    return {
        'events': df.Count(), 'true_pairs': pair.Count(), 'reco_pairs': both.Count(), 'within_10pc': near.Count(),
        'decays': dec.Count(), 'ctau_sum': dec.Sum('ctau'),
        'true_electrons': e.Count(), 'found_electrons': e_ok.Count(),
        'true_photons': g.Count(), 'found_photons': g_ok.Count(), 'found_both': eg.Count(),
        'rel': both.Histo1D(model('rel', common.REL_EDGES), 'rel'),
        'log_ctau': dec.Histo1D(model('log_ctau', common.LOG_CTAU_EDGES), 'log_ctau'),
        'e_eta': e.Histo1D(model('e_eta', common.ETA_EDGES), 'e_eta'),
        'e_eta_found': e_ok.Histo1D(model('e_eta_found', common.ETA_EDGES), 'e_eta'),
        'g_eta': g.Histo1D(model('g_eta', common.ETA_EDGES), 'g_eta'),
        'g_eta_found': g_ok.Histo1D(model('g_eta_found', common.ETA_EDGES), 'g_eta'),
        'ntrk': df.Histo1D(model('ntrk', common.NTRK_EDGES), 'ntrk'),
        'reports': [near.Report(), eg.Report()],      # a Report lists the filters above its node
    }


def tally(booked):
    """Run the event loop (once) and hand the results over as a common.Tally."""
    t = common.Tally()
    for k in common.Tally.COUNTS:
        setattr(t, k, int(booked[k].GetValue()))
    t.ctau_sum = float(booked['ctau_sum'].GetValue())
    for k in t.h:
        t.h[k] = booked[k].GetValue().values().astype(float)       # UHI
    cutflow = [{'cut': c.GetName(), 'pass': int(c.GetPass()), 'all': int(c.GetAll())}
               for r in booked['reports'] for c in r.GetValue()]
    return t, cutflow


def file_format(url):
    """'RNTuple' or 'TTree': the name says so when it ends in .rnt.root, otherwise the file is asked."""
    if url.endswith('.rnt.root'):
        return 'RNTuple'
    f = ROOT.TFile.Open(url)
    if not f or f.IsZombie():
        raise OSError(f'cannot open {url}')
    key = f.GetKey('events')
    kind = key.GetClassName() if key else ''
    f.Close()
    if not kind:
        raise OSError(f'no "events" in {url}')
    return 'RNTuple' if 'RNTuple' in kind else 'TTree'


def group_by_format(urls, workers=16):
    """The files split by storage format, in their order. One data frame cannot mix TTree and RNTuple."""
    ROOT.EnableThreadSafety()
    with ThreadPoolExecutor(workers) as pool:
        kinds = list(pool.map(file_format, urls))
    groups = {}
    for url, kind in zip(urls, kinds):
        groups.setdefault(kind, []).append(url)
    return groups


def run(frames_by_format, concurrent=True):
    """Book every frame, run their event loops (together with RunGraphs when concurrent), merge the results."""
    booked = {k: book(df) for k, df in frames_by_format.items()}
    if concurrent and len(booked) > 1:
        ROOT.RDF.RunGraphs([b['events'] for b in booked.values()])
    total, cut = common.Tally(), {}
    for b in booked.values():
        t, cutflow = tally(b)
        total.add(t)
        for c in cutflow:
            m = cut.setdefault(c['cut'], {'cut': c['cut'], 'pass': 0, 'all': 0})
            m['pass'] += c['pass']
            m['all'] += c['all']
    return total, list(cut.values())
