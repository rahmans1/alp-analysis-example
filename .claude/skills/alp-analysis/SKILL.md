---
name: alp-analysis
description: Example analysis workflow over RNTuple RECO files in a user test area on an XRootD door (default the ALP e+Au 10x100 set, USER_TEST/alp-50k at JLab - axion-like particles decaying to e+e- or mu+mu-, unseen ALPs, and QED Compton). It finds the files of a sample by words, analyses them in place with one of four readers (ROOT RDataFrame, uproot with awkward array, podio RNTupleReader, RDataFrame on podio via podio::CreateDataFrame) - ALP pair mass and resolution, ALP proper decay distance against the MadGraph width, how often the outgoing electron and photon are reconstructed - and reports the result as a plot and a markdown page; scan.py puts all samples together into the plots across ALP mass. Use when someone asks to "analyse the ALP files", "check the ALP mass peak / decay length in <sample>", the reconstruction efficiency of the ALP daughters or the Compton electron and photon, which ALP samples or files the area holds, how to follow podio relations (parents, weighted associations) with uproot, podio or RDataFrame, or for a template of a find → analyse → report workflow on files outside Rucio. Needs eic-shell only; no Rucio, no credential.
---

# Find, analyse and report: the ALP example

The scripts are in `scripts/` at the top of this repository; the README has the details. Run them inside eic-shell. When running non-interactively, pipe the commands to the container on stdin.

| Step | Script | Takes | Writes |
|---|---|---|---|
| Find | `find_files.py` | words | `selection.json`, or one per sample with `--select-all DIR` |
| Analyse | `analyse_rdf.py`, `analyse_uproot.py`, `analyse_podio.py` or `analyse_podio_rdf.py` | a selection | `result.<reader>.json` |
| Report | `report.py` | a result | `<sample>.<reader>.png`, `<sample>.<reader>.report.md` |
| Compare | `compare_results.py` | several results of one sample | the readers side by side |
| Scan | `scan.py` | a directory of results, one per sample | `pair_mass.png`, `eff_res.png`, `decay_length.png`, `compton_eff.png`, `summary.json` |

## Find

The search works on words, not meaning, so turning what the user said into words that appear in sample names is your job:

| The user says | Words |
|---|---|
| ALP to electrons / to muons | `ax-emee`, `ax-emmupmum` |
| invisible / unseen / stable ALP | `axem` (the decaying samples are written `ax-em...`, so it does not match them) |
| an ALP mass of 1 GeV | `ma_1.0` (masses are written `0.1`, `0.22`, `2.0`, `20.0`) |
| QED Compton, central / backward / forward | `compton` with `-1.0to1.0`, `-4.5to-1.0`, `1.0to4.5` |

Words match anywhere in the name, ignoring case. A word starting with `-` excludes names containing it (so `ma_1.0` alone also matches `ma_10.0`; give `ma_1.0 -ma_10` or the whole name). A whole sample name, with or without the prefix `madgraph5-3.8.1-1.0_`, selects only that sample. Run without `--select` first and read what matches. When the description leaves more than one sample, show the user the choices and ask; do not pick for them. Then use `--select selection.json`, with `--max-files N` for a quick look; the default is all files of the sample (50 files of 1,000 events here).

`--from-list lists/alp-50k.files.txt.gz` selects from the file list kept in the repository, not from the door. Use it when the door is slow or down, or for a quick answer about what the area holds. The list shows the area as it was when the list was made (the date is in its header and in the selection's `source`), so state that date when you answer from it. `--write-list` refreshes the list; do this only when the user asks.

## Analyse: which reader

The user asked for a reader → use that one. Otherwise use `analyse_rdf.py` (the ROOT way), or `analyse_uproot.py` when ROOT is not wanted; both read only the columns used. To show or check the readers against each other, run all four on the same selection, then `compare_results.py`; it exits non-zero if they differ.

| Reader | Suits | Relations followed |
|---|---|---|
| `analyse_rdf.py --threads N` | many files; whole samples | by hand, through the index columns, in the C++ helper `alp::analyse` (`rdf_common.py`) |
| `analyse_uproot.py -j N` | no ROOT, a numpy/awkward workflow | by hand, through the index columns, as flat numpy fancy indexing |
| `analyse_podio.py -j N` | EDM objects and relations as in EICrecon, in Python; a few files | `p.getParents()`, `a.getSim()`, `a.getRec()`, `a.getWeight()` |
| `analyse_podio_rdf.py` | the same in C++ under RDataFrame; one thread only | the same accessors |

The README's "The four readers" and "Where the time goes" give measured times; quote them with the time they are. The two podio readers read whole events (podio 1.9), so avoid them for whole samples.

## Across samples

For the plots across ALP mass (the ones in the README), write one selection per sample with `find_files.py --select-all selections`, run one reader on each into one directory, and run `scan.py results plots`. On a batch system, one job per sample.

## Report

`report.py result.<reader>.json` for one sample. Every number on the page comes from the result. When telling the user, give the headline numbers one line each: events read, fraction with both daughters reconstructed, mass resolution, mean proper decay distance against the MadGraph cτ, fraction with the outgoing electron reconstructed, and the reader used. Give the paths of the page and the plot. Do not paste the page.

## Limits to state when they bear on the answer

- **Truth-matched.** A particle counts as reconstructed when the truth-matching links it to a reconstructed particle; there is no particle identification and no event selection. Both daughters get the true daughter mass.
- **The resolution is a 68 % half-width,** half the 16-84 % range of (reco - truth) / truth, so it includes the tails.
- **The decay distance comes from the generator record.** The displaced decay vertex was set before simulation, from the MadGraph width at the true mass; the Geant4 particle table's width does not enter.
- **Test files, not production.** They have no Rucio record; 50 of the 200 generator files per sample were simulated. The listing is whatever the door shows at the time of the run.
