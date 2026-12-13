#!/usr/bin/env python3
"""Write the report of one analysis result: a plot and a short markdown page.

    report.py result.json [--outdir DIR] [--widths mg_widths.json]

Takes the result of any of ``analyse_rdf.py``, ``analyse_uproot.py``,
``analyse_podio.py``, ``analyse_podio_rdf.py``. Writes
``<sample>.<reader>.png`` and ``<sample>.<reader>.report.md`` into DIR
(default: beside the result). Every number in the report is taken from the
result file, and the ALP width from ``--widths`` (default: ``mg_widths.json``
at the top of this repository); nothing is read from storage.
"""
import argparse
import json
import math
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

PREFIX = 'madgraph5-3.8.1-1.0_'
HERE = os.path.dirname(os.path.abspath(__file__))


def frac(k, n):
    """k/n as text with its binomial error."""
    if not n:
        return 'n/a'
    p = k / n
    return f'{100 * p:.1f} ± {100 * math.sqrt(p * (1 - p) / n):.1f} %'


def edges(h):
    return np.linspace(h['lo'], h['hi'], len(h['counts']) + 1)


def mg_ctau(sample, path):
    widths = json.load(open(path)) if path and os.path.exists(path) else {}
    w = widths.get(sample.replace(PREFIX, ''))
    return w['ctau_mm'] if w else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('result')
    ap.add_argument('--outdir')
    ap.add_argument('--widths', default=os.path.join(HERE, '..', 'mg_widths.json'))
    a = ap.parse_args()
    r = json.load(open(a.result))
    outdir = a.outdir or os.path.dirname(os.path.abspath(a.result))
    os.makedirs(outdir, exist_ok=True)
    stem = f'{r["sample"]}.{r["reader"]}'
    png, md = os.path.join(outdir, f'{stem}.png'), os.path.join(outdir, f'{stem}.report.md')
    ctau_mg = mg_ctau(r['sample'], a.widths)
    short = r['sample'].replace(PREFIX, '')

    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(15, 4.2))
    h = r['hist']['rel']
    if r['reco_pairs']:
        e = 1 + edges(h)
        c = np.array(h['counts']).reshape(-1, 10).sum(1)          # 1 % bins
        ax.stairs(c, e[::10], color='C0', lw=1.5)
        ax.set_xlim(0, 2)
        ax.axvline(1, color='0.6', lw=0.8)
    else:
        ax.text(0.5, 0.5, 'no ALP → ℓ⁺ℓ⁻ pair\nin this sample', ha='center', va='center', transform=ax.transAxes)
    ax.set_xlabel('reconstructed / truth pair mass')
    ax.set_ylabel('events / 1 %')
    ax.set_title('ALP daughters, both matched', fontsize=10)

    h = r['hist']['log_ctau']
    if r['decays']:
        e = edges(h)
        bx.stairs(h['counts'], e, color='C0', lw=1.5, label='measured L·m/p')
        if ctau_mg:
            x = 10 ** e
            bx.plot(0.5 * (e[1:] + e[:-1]), r['decays'] * (np.exp(-x[:-1] / ctau_mg) - np.exp(-x[1:] / ctau_mg)),
                    'C3--', lw=1, label=f'exponential, MadGraph cτ = {ctau_mg:.3g} mm')
        nz = np.flatnonzero(h['counts'])
        bx.set_xlim(e[max(nz[0] - 5, 0)], e[min(nz[-1] + 6, len(e) - 1)])
        bx.legend(fontsize=8)
    else:
        bx.text(0.5, 0.5, 'no ALP decay\nin this sample', ha='center', va='center', transform=bx.transAxes)
    bx.set_xlabel('log10( proper decay distance / mm )')
    bx.set_ylabel('events')
    bx.set_title('ALP proper decay distance', fontsize=10)

    for k, label, style in (('e_eta', 'outgoing electron', 'o-'), ('g_eta', 'outgoing photon', 's-')):
        n, f = np.array(r['hist'][k]['counts']), np.array(r['hist'][k + '_found']['counts'])
        if n.sum():
            e = edges(r['hist'][k])
            c, m = 0.5 * (e[1:] + e[:-1]), n > 20
            cx.plot(c[m], f[m] / n[m], style, ms=3, label=label)
    cx.set_ylim(0, 1.02)
    cx.set_xlabel('true η')
    cx.set_ylabel('reconstructed fraction')
    cx.set_title('outgoing electron and photon', fontsize=10)
    cx.legend(fontsize=8)
    fig.suptitle(f'{short}: {r["events"]} events, {r["files_read"]} files, read with {r["reader"]}', fontsize=10)
    fig.tight_layout()
    fig.savefig(png, dpi=130)

    n = r['events']
    lines = [f'# {short}', '',
             f'Read {r["files_read"]} of the sample\'s {r["files_in_sample"]} files ({n} events) in '
             f'{r.get("seconds_total", r["seconds"])} s (whole run; {r["seconds"]} s after start-up) with the '
             f'{r["reader"]} reader ({", ".join(f"{k} {v}" for k, v in r["versions"].items())}), on {r["made"]}.', '',
             '| Quantity | Value |', '|---|---|', f'| Events read | {n} |']
    if r['true_pairs']:
        m = r['mass']
        lines += [
            f'| With an ALP and its two daughters | {r["true_pairs"]} ({frac(r["true_pairs"], n)}) |',
            f'| Both daughters matched to reconstructed particles | {r["reco_pairs"]} ({frac(r["reco_pairs"], r["true_pairs"])} of those) |',
            f'| Reconstructed pair mass within 10 % of the truth | {r["within_10pc"]} ({frac(r["within_10pc"], r["reco_pairs"])} of the matched) |',
            f'| Reco / truth pair mass, median | {1 + m["median"]:.4f} |' if m else '| Mass summary | too few pairs |',
            f'| Mass resolution, 68 % half-width | {100 * m["res68"]:.2f} % |' if m else '',
            f'| Mean proper decay distance ⟨L·m/p⟩ | {r["ctau_mean_mm"]:.4g} mm |',
            f'| cτ = ħc/Γ from the MadGraph width | {ctau_mg:.4g} mm |' if ctau_mg else '| MadGraph width | not given |']
    if r['true_electrons']:
        lines.append(f'| Outgoing electron matched | {r["found_electrons"]} ({frac(r["found_electrons"], r["true_electrons"])}) |')
    if r['true_photons']:
        lines += [f'| Outgoing photon matched | {r["found_photons"]} ({frac(r["found_photons"], r["true_photons"])}) |',
                  f'| Electron and photon both matched | {r["found_both"]} ({frac(r["found_both"], n)}) |']
    lines = [l for l in lines if l]
    if r.get('cutflow'):
        lines += ['', '| RDataFrame filter | Passed | Of |', '|---|---|---|']
        lines += [f'| {c["cut"]} | {c["pass"]} | {c["all"]} |' for c in r['cutflow']]
    lines += ['', f'![{short}]({os.path.basename(png)})', '',
              'A truth particle counts as reconstructed when ReconstructedParticleAssociations links it to a '
              'reconstructed particle (highest weight wins). The reconstructed pair mass gives both particles the '
              'daughter mass. No particle identification or event selection is applied. The proper decay distance is '
              'measured from the ALP\'s production vertex to its daughters\' vertex, times m/p; for an exponential '
              'decay its mean is cτ.', '',
              f'Area: `{r["base"]}`. The files read are listed in `{os.path.basename(a.result)}`.', '']
    open(md, 'w').write('\n'.join(lines))
    print(f'wrote {png}\nwrote {md}')


if __name__ == '__main__':
    main()
