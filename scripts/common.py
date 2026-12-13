"""What the four readers share: the per-event definitions, the binning and the result file.

Each ``analyse_*.py`` reads the files its own way and hands this module the
same per-event numbers, so the four can be compared number for number, and
``scan.py`` can put the results of many samples together.

Per event, every reader computes (-1, or -99 for an angle, where there is none):

  m_true    mass of the ALP's two daughters (truth)
  m_reco    mass of the two reconstructed particles matched to them, given the daughter mass;
            -1 unless both are matched
  ctau      proper decay distance L*m/p of the ALP: L from its production vertex to its
            daughters' vertex, m and p its mass and momentum
  e_eta     pseudorapidity of the outgoing electron (truth)
  e_found   1 if a reconstructed particle is matched to it
  g_eta     pseudorapidity of the outgoing photon (truth; QED Compton samples)
  g_found   1 if a reconstructed particle is matched to it
  ntrk      number of reconstructed particles

The truth particles come from MCParticles and its parents relation:
  the ALP        the first particle with PDG 9000005 (decaying) or 0 (unseen) and generator
                 status 1 or 2
  its daughters  the generator particles whose first parent is the ALP; a pair needs exactly two
  outgoing e-    the first final-state electron whose first parent is a beam (status 4)
  outgoing γ     the first final-state photon whose first parent is a beam

A truth particle is matched to the reconstructed particle that
ReconstructedParticleAssociations links to it with the highest weight; on a
tie, the first such association.
"""
import datetime as dt
import json
import os
import re
import time

import numpy as np

ALP_PDG = (9000005, 0)                      # decaying ALP; the unseen ALP is written as PDG 0
REL_EDGES = np.linspace(-1.0, 1.0, 2001)    # (m_reco - m_true) / m_true, 0.1 % bins
LOG_CTAU_EDGES = np.linspace(-6.0, 6.0, 241)  # log10 of the proper decay distance in mm
ETA_EDGES = np.linspace(-4.5, 4.5, 37)
NTRK_EDGES = np.arange(-0.5, 20.0, 1.0)
NAMES = ('m_true', 'm_reco', 'ctau', 'e_eta', 'e_found', 'g_eta', 'g_found', 'ntrk')


def process_seconds():
    """Wall time since this process started, imports and start-up included (Linux /proc)."""
    try:
        start_ticks = int(open('/proc/self/stat').read().rsplit(')', 1)[1].split()[19])
        boot = next(int(l.split()[1]) for l in open('/proc/stat') if l.startswith('btime'))
        return time.time() - (boot + start_ticks / os.sysconf('SC_CLK_TCK'))
    except (OSError, ValueError, IndexError, StopIteration):
        return None


def load_selection(path):
    sel = json.load(open(path))
    return sel, [f['url'] for f in sel['files']]


def sample_info(sample):
    """Process family and its parameter from a sample name: ('aem-ax-emee', 1.0), ('qed-compton', '-1.0to1.0')."""
    m = re.search(r'(aem-ax-emee|aem-ax-emmupmum|aem-axem)_\d+x\d+_ma_([\d.]+)', sample)
    if m:
        return m[1], float(m[2])
    m = re.search(r'(qed-compton)_\d+x\d+_eta_(.+)$', sample)
    if m:
        return m[1], m[2]
    return None, None


class Tally:
    """Counts, sums and histograms, filled from per-event arrays (see the module docstring)."""
    COUNTS = ('events', 'true_pairs', 'reco_pairs', 'within_10pc', 'decays', 'true_electrons',
              'found_electrons', 'true_photons', 'found_photons', 'found_both')

    def __init__(self):
        for k in self.COUNTS:
            setattr(self, k, 0)
        self.ctau_sum = 0.0
        z = lambda e: np.zeros(len(e) - 1)
        self.h = {'rel': z(REL_EDGES), 'log_ctau': z(LOG_CTAU_EDGES),
                  'e_eta': z(ETA_EDGES), 'e_eta_found': z(ETA_EDGES),
                  'g_eta': z(ETA_EDGES), 'g_eta_found': z(ETA_EDGES), 'ntrk': z(NTRK_EDGES)}

    def fill(self, m_true, m_reco, ctau, e_eta, e_found, g_eta, g_found, ntrk):
        m_true, m_reco, ctau, e_eta, e_found, g_eta, g_found, ntrk = (
            np.asarray(x, dtype=float) for x in (m_true, m_reco, ctau, e_eta, e_found, g_eta, g_found, ntrk))
        pair = m_true > 0
        both = pair & (m_reco >= 0)
        rel = np.clip((m_reco[both] - m_true[both]) / m_true[both], REL_EDGES[0], REL_EDGES[-1] - 1e-9)
        dec = ctau >= 0
        has_e, has_g = e_eta > -90, g_eta > -90
        self.events += len(m_true)
        self.true_pairs += int(pair.sum())
        self.reco_pairs += int(both.sum())
        self.within_10pc += int((np.abs(rel) < 0.1).sum())
        self.decays += int(dec.sum())
        self.ctau_sum += float(ctau[dec].sum())
        self.true_electrons += int(has_e.sum())
        self.found_electrons += int((has_e & (e_found > 0)).sum())
        self.true_photons += int(has_g.sum())
        self.found_photons += int((has_g & (g_found > 0)).sum())
        self.found_both += int((has_e & has_g & (e_found > 0) & (g_found > 0)).sum())
        self.h['rel'] += np.histogram(rel, REL_EDGES)[0]
        self.h['log_ctau'] += np.histogram(np.clip(np.log10(np.maximum(ctau[dec], 1e-300)),
                                                   LOG_CTAU_EDGES[0], LOG_CTAU_EDGES[-1] - 1e-9), LOG_CTAU_EDGES)[0]
        for k, has, found, eta in (('e_eta', has_e, e_found, e_eta), ('g_eta', has_g, g_found, g_eta)):
            self.h[k] += np.histogram(eta[has], ETA_EDGES)[0]
            self.h[k + '_found'] += np.histogram(eta[has & (found > 0)], ETA_EDGES)[0]
        self.h['ntrk'] += np.histogram(ntrk, NTRK_EDGES)[0]
        return self

    def add(self, other):
        for k in self.COUNTS:
            setattr(self, k, getattr(self, k) + getattr(other, k))
        self.ctau_sum += other.ctau_sum
        for k in self.h:
            self.h[k] += other.h[k]
        return self


def quantile(counts, edges, q):
    """The q-quantile of a histogram, interpolated linearly within the bin."""
    c = np.cumsum(counts)
    if c[-1] == 0:
        return None
    t = q * c[-1]
    i = int(np.searchsorted(c, t))
    below = c[i - 1] if i else 0.0
    return float(edges[i] + (edges[i + 1] - edges[i]) * (t - below) / max(counts[i], 1e-300))


def mass_summary(tally):
    """Median and 68 % half-width (half the 16-84 % range) of (m_reco - m_true) / m_true."""
    h = tally.h['rel']
    if h.sum() < 20:
        return None
    q16, q50, q84 = (quantile(h, REL_EDGES, q) for q in (0.16, 0.5, 0.84))
    return {'median': q50, 'res68': (q84 - q16) / 2}


def write_result(path, reader, tally, sel, selection_path, urls, started, versions, extra=None):
    hist = lambda k, e: {'lo': float(e[0]), 'hi': float(e[-1]), 'counts': tally.h[k].tolist()}
    family, param = sample_info(sel['sample'])
    out = {
        'reader': reader, 'versions': versions,
        'sample': sel['sample'], 'family': family, 'parameter': param,
        'selection': selection_path, 'base': sel['base'],
        'files_read': len(urls), 'files_in_sample': sel['files_in_sample'], 'files': urls,
        'made': dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds'),
        'seconds': round(time.time() - started, 1),               # after imports and start-up
        'seconds_total': round(process_seconds() or -1, 1),        # whole run, from process start
        **{k: getattr(tally, k) for k in Tally.COUNTS},
        'ctau_mean_mm': tally.ctau_sum / tally.decays if tally.decays else None,
        'mass': mass_summary(tally),
        'hist': {'rel': hist('rel', REL_EDGES), 'log_ctau': hist('log_ctau', LOG_CTAU_EDGES),
                 **{k: hist(k, ETA_EDGES) for k in ('e_eta', 'e_eta_found', 'g_eta', 'g_eta_found')},
                 'ntrk': hist('ntrk', NTRK_EDGES)},
    }
    out.update(extra or {})
    json.dump(out, open(path, 'w'), indent=1)
    print(f'[{reader}] {out["events"]} events from {len(urls)} files in {out["seconds_total"]} s '
          f'({out["seconds"]} s after start-up); {out["true_pairs"]} truth pairs, {out["reco_pairs"]} reco pairs, '
          f'{out["found_electrons"]} of {out["true_electrons"]} electrons found')
    print(f'wrote {path}')
    return out
