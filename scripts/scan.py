#!/usr/bin/env python3
"""Put the results of many samples together: four plots across ALP mass and Compton η bin.

    scan.py RESULT_DIR PLOT_DIR [--widths mg_widths.json] [--table-ctau 13]

RESULT_DIR holds one result per sample, from any reader (``analyse_*.py``);
``find_files.py --select-all`` writes the selections to make them from.
Writes into PLOT_DIR:

  pair_mass.png     reconstructed / truth pair mass per ALP mass, ALP → e+e- and ALP → μ+μ-
  eff_res.png       how often both daughters and the outgoing electron are reconstructed, and
                    the mass resolution (68 % half-width), against ALP mass
  decay_length.png  mean proper decay distance ⟨L·m/p⟩ against ħc/Γ from MadGraph's width
                    (``--widths``) and the cτ of the Geant4 particle table (``--table-ctau``)
  compton_eff.png   QED Compton: how often the electron and the photon are reconstructed,
                    against their true η, per generated η bin
  summary.json      the numbers behind the plots, one entry per sample

Every number comes from the results; nothing is read from storage.
"""
import argparse
import glob
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

PREFIX = 'madgraph5-3.8.1-1.0_'
HERE = os.path.dirname(os.path.abspath(__file__))
FAMS = {'aem-ax-emee': ('ALP → e⁺e⁻', '#1240e0'), 'aem-ax-emmupmum': ('ALP → μ⁺μ⁻', '#d4380d'),
        'aem-axem': ('ALP unseen', '#555')}


def edges(h):
    return np.linspace(h['lo'], h['hi'], len(h['counts']) + 1)


def summarise(r, widths):
    short = r['sample'].replace(PREFIX, '')
    s = {'sample': short, 'family': r['family'], 'parameter': r['parameter'], 'reader': r['reader'],
         'files': r['files_read'], 'events': r['events']}
    if r['true_electrons']:
        s['electron_reco_eff'] = r['found_electrons'] / r['true_electrons']
    if r['true_pairs']:
        s['daughters_found'] = r['true_pairs'] / r['events']
        s['pair_reco_eff'] = r['reco_pairs'] / r['true_pairs']
        if r['mass']:
            s['mass_rel_median'], s['mass_rel_res68'] = r['mass']['median'], r['mass']['res68']
        s['ctau_mean_mm'] = r['ctau_mean_mm']
        if short in widths:
            s['ctau_madgraph_mm'] = widths[short]['ctau_mm']
    if r['true_photons']:
        s['photon_reco_eff'] = r['found_photons'] / r['true_photons']
        s['both_reco_eff'] = r['found_both'] / r['events']
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('results')
    ap.add_argument('plots')
    ap.add_argument('--widths', default=os.path.join(HERE, '..', 'mg_widths.json'))
    ap.add_argument('--table-ctau', type=float, default=13.0,
                    help='c*tau of the ALP in the Geant4 particle table, mm (drawn for reference)')
    a = ap.parse_args()
    widths = json.load(open(a.widths)) if os.path.exists(a.widths) else {}
    rs = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(a.results, '*.json')))]
    rs = [r for r in rs if 'reader' in r and r.get('family')]
    if not rs:
        raise SystemExit(f'no results in {a.results}')
    os.makedirs(a.plots, exist_ok=True)
    plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False})
    by = lambda fam: sorted([r for r in rs if r['family'] == fam], key=lambda r: r['parameter'])
    S = [summarise(r, widths) for r in rs]
    sb = lambda fam: sorted([s for s in S if s['family'] == fam], key=lambda s: s['parameter'])

    # 1. reconstructed / truth pair mass, per ALP mass
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
    out_edges = np.geomspace(0.7, 1.3, 61)
    for ax, fam in zip(axs, ('aem-ax-emee', 'aem-ax-emmupmum')):
        for r in by(fam):
            h = r['hist']['rel']
            e = 1 + edges(h)
            centres = 0.5 * (e[1:] + e[:-1])
            c = np.histogram(centres, out_edges, weights=h['counts'])[0]      # 0.1 % bins regrouped
            ax.step(out_edges[:-1], c / max(c.max(), 1), where='post', label=f'{r["parameter"]:g} GeV')
        ax.set_xlabel('reconstructed pair mass / truth pair mass')
        ax.set_ylabel('events (peak = 1)')
        ax.set_title(FAMS[fam][0])
        ax.legend(fontsize=8, ncol=2, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(a.plots, 'pair_mass.png'), dpi=130)
    plt.close(fig)

    # 2. efficiency and resolution against mass
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
    for fam in ('aem-ax-emee', 'aem-ax-emmupmum'):
        rows = [s for s in sb(fam) if 'mass_rel_res68' in s]
        x = [s['parameter'] for s in rows]
        axs[0].plot(x, [s['pair_reco_eff'] for s in rows], 'o-', color=FAMS[fam][1],
                    label=FAMS[fam][0] + ': both daughters')
        axs[1].plot(x, [100 * s['mass_rel_res68'] for s in rows], 'o-', color=FAMS[fam][1], label=FAMS[fam][0])
    for fam in FAMS:
        rows = [s for s in sb(fam) if 'electron_reco_eff' in s]
        axs[0].plot([s['parameter'] for s in rows], [s['electron_reco_eff'] for s in rows], 's--',
                    color=FAMS[fam][1], alpha=.6, ms=4, label=FAMS[fam][0] + ': outgoing e⁻')
    axs[0].set_xscale('log'); axs[0].set_ylim(0, 1.02)
    axs[0].set_xlabel('ALP mass (GeV)'); axs[0].set_ylabel('reconstructed fraction')
    axs[0].legend(fontsize=8, frameon=False)
    axs[1].set_xscale('log'); axs[1].set_xlabel('ALP mass (GeV)')
    axs[1].set_ylabel('mass resolution, 68% half-width (%)'); axs[1].legend(fontsize=9, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(a.plots, 'eff_res.png'), dpi=130)
    plt.close(fig)

    # 3. decay length: measured mean proper decay distance against MadGraph's width and the table
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for fam in ('aem-ax-emee', 'aem-ax-emmupmum'):
        rows = [s for s in sb(fam) if s.get('ctau_mean_mm')]
        x = [s['parameter'] for s in rows]
        if rows and all('ctau_madgraph_mm' in s for s in rows):
            ax.plot(x, [s['ctau_madgraph_mm'] for s in rows], '-', color=FAMS[fam][1], alpha=.5, lw=3,
                    label=FAMS[fam][0] + ': MadGraph width, cτ = ħc/Γ')
        ax.plot(x, [s['ctau_mean_mm'] for s in rows], 'o', color=FAMS[fam][1], label=FAMS[fam][0] + ': measured ⟨L·m/p⟩')
    ax.axhline(a.table_ctau, color='k', lw=1, ls='--')
    ax.text(0.09, a.table_ctau * 1.3, f'particle table, cτ = {a.table_ctau:g} mm', fontsize=9)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlabel('ALP mass (GeV)'); ax.set_ylabel('mean proper decay distance cτ (mm)')
    ax.legend(fontsize=8, frameon=False, loc='lower left')
    fig.tight_layout()
    fig.savefig(os.path.join(a.plots, 'decay_length.png'), dpi=130)
    plt.close(fig)

    # 4. Compton: reconstructed fraction against true eta
    comp = sorted([r for r in rs if r['family'] == 'qed-compton'], key=lambda r: float(r['parameter'].split('to')[0]))
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.0), sharey=True)
    for ax, (k, label) in zip(axs, (('e_eta', 'outgoing electron'), ('g_eta', 'photon'))):
        for r in comp:
            n, f = np.array(r['hist'][k]['counts']), np.array(r['hist'][k + '_found']['counts'])
            e = edges(r['hist'][k])
            c, m = 0.5 * (e[1:] + e[:-1]), n > 50
            ax.plot(c[m], f[m] / n[m], 'o-', ms=3, label=f'η bin {r["parameter"]}')
        ax.set_title(label); ax.set_xlabel('true η'); ax.set_ylim(0, 1.02)
    axs[0].set_ylabel('reconstructed fraction'); axs[1].legend(fontsize=9, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(a.plots, 'compton_eff.png'), dpi=130)
    plt.close(fig)

    json.dump(S, open(os.path.join(a.plots, 'summary.json'), 'w'), indent=1)
    for s in S:
        print(s['sample'], {k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()
                            if k not in ('sample', 'family', 'parameter', 'reader')})
    print(f'wrote 4 plots and summary.json into {a.plots}')


if __name__ == '__main__':
    main()
