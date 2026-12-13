# alp-analysis-example

An example ePIC analysis workflow for RNTuple RECO files on an XRootD door, on simulated axion-like particle (ALP) samples in e+Au collisions at 10x100 GeV, made with MadGraph5. It has three steps: find the files, analyse them, and report the result. The analysis step is written four times, once for each way of reading the files: ROOT RDataFrame on the raw columns, uproot with awkward array, podio's `RNTupleReader` in a Python loop, and RDataFrame on top of podio's reader (`podio::CreateDataFrame`). All four versions do the same work and write the same result format, so their outputs can be compared number for number. A fourth step, `scan.py`, puts the results of all samples together into plots across ALP mass.

The analysis follows two podio relations, the `MCParticles` parents and the weighted truth-matching associations between reconstructed and MC particles, so it shows how each reader gets at a relation.

By default it reads 26 samples of 50 files of 1,000 events each (1.3M events, 228 GB), readable without a credential at

```
root://dtn2304.jlab.org:8443//jlab-osdf-ro/eic/EPIC/work/USER_TEST/alp-50k
```

| Process | Sample name (after `madgraph5-3.8.1-1.0_`) | Masses or bins | Truth record |
|---|---|---|---|
| ALP → e⁺e⁻ | `aem-ax-emee_10x100_ma_<mass>` | 0.1, 0.2, 0.5, 1, 2, 5, 10, 20 GeV | γ e⁻ → ALP e⁻; the ALP is PDG 9000005, status 2, with two daughters at a displaced vertex |
| ALP → μ⁺μ⁻ | `aem-ax-emmupmum_10x100_ma_<mass>` | 0.22, 0.5, 1, 2, 5, 10, 20 GeV | as above |
| ALP that leaves unseen | `aem-axem_10x100_ma_<mass>` | as e⁺e⁻ | the ALP is written as PDG 0, status 1 |
| QED Compton | `qed-compton_10x100_eta_<low>to<high>` | electron η in -4.5 to -1, -1 to 1, 1 to 4.5 | γ e⁻ → γ e⁻ |

## The plots across samples

`examples/scan/plots/`, made by `scan.py` from the RDataFrame results of all 26 samples (`examples/scan/results/`, 50 files each):

![decay length](examples/scan/plots/decay_length.png)

**Decay length.** The mean proper decay distance ⟨L·m/p⟩ measured in the files, against cτ = ħc/Γ from the width MadGraph computed (`mg_widths.json`). They agree within 0.3 % at every mass, inside the statistical error of 50,000 decays (0.45 %): the displaced vertex follows the MadGraph width at the true mass. The cτ of the Geant4 particle table (13 mm, dashed) does not enter.

![pair mass](examples/scan/plots/pair_mass.png)

**Pair mass.** Reconstructed over truth pair mass of the two daughters, both matched. The peak is sharp from 2 GeV and broad at 1 GeV and below.

![efficiency and resolution](examples/scan/plots/eff_res.png)

**Efficiency and resolution.** Left: how often both daughters are reconstructed (solid) and how often the outgoing electron is (dashed). Right: the mass resolution, half the 16-84 % range of (reco - truth) / truth.

![Compton](examples/scan/plots/compton_eff.png)

**QED Compton.** How often the outgoing electron and the photon are reconstructed, against their true η, per generated η bin. The bins cut on the electron only; the photon goes backward.

## Steps

```mermaid
flowchart LR
    door[("XRootD door<br/>USER_TEST/alp-50k<br/>26 samples, 1,300 files")]
    list[("lists/alp-50k.files.txt.gz<br/>file list with sizes")]
    find["find_files.py<br/>match words to sample names"]
    sel[/"selection.json<br/>one sample, a root:// URL per file"/]
    sels[/"selections/*.selection.json<br/>one per sample"/]

    door -->|"xrdfs ls"| find
    list -->|"--from-list"| find
    find -.->|"--write-list"| list
    find -->|"--select"| sel
    find -->|"--select-all"| sels

    subgraph analyse ["Analyse: pick one reader"]
        rdf["analyse_rdf.py<br/>ROOT RDataFrame"]
        upr["analyse_uproot.py<br/>uproot + awkward"]
        pod["analyse_podio.py<br/>podio RNTupleReader"]
        prd["analyse_podio_rdf.py<br/>RDataFrame on podio"]
    end

    sel & sels --> analyse
    door ==>|"root:// reads of the RNTuple files"| analyse

    res[/"result.json per sample and reader<br/>counts, histograms, files read"/]
    analyse --> res

    res --> rep["report.py"] --> out[/"*.png and *.report.md"/]
    res --> cmp["compare_results.py"] --> verdict[/"do the readers agree?"/]
    res --> scan["scan.py"] --> plots[/"pair_mass, eff_res,<br/>decay_length, compton_eff"/]
    mg[("mg_widths.json<br/>MadGraph width per sample")] --> rep & scan
```

| Step | Script | Takes | Writes |
|---|---|---|---|
| Find | `scripts/find_files.py` | words | `selection.json`: the sample and the `root://` address and size of each file; or, with `--select-all DIR`, one selection per sample |
| Analyse | `scripts/analyse_rdf.py`, `analyse_uproot.py`, `analyse_podio.py` or `analyse_podio_rdf.py` | a selection | `result.<reader>.json`: counts, histograms, the files read |
| Report | `scripts/report.py` | a result | `<sample>.<reader>.png` and `<sample>.<reader>.report.md` |
| Compare | `scripts/compare_results.py` | several results of one sample | a side-by-side table, and whether they agree |
| Scan | `scripts/scan.py` | a directory of results, one per sample | the four plots above and `summary.json` |
| Profile | `scripts/profile_readers.py` | a selection and one reader | start-up, time and bytes per file on one core |
| Widths | `scripts/mg_widths.py` | MadGraph run banners | `mg_widths.json`: the ALP width (`DECAY 9000005` line) and cτ = ħc/Γ per sample |

`lists/alp-50k.files.txt.gz` lists every file in the area with its size; its header records when it was made. `find_files.py --from-list` selects from it without contacting the door, which is instant and works when the door is down, but shows the area as it was then. `find_files.py --write-list lists/alp-50k.files.txt.gz` refreshes it.

`common.py` holds the per-event definitions, the binning and the result format that the readers share. `rdf_common.py` holds what the two RDataFrame readers share, including the C++ helper that follows the relations on the flat columns.

## Running

Run everything inside [eic-shell](https://github.com/eic/eic-shell), which provides `xrdfs`, ROOT with RNTuple, podio, uproot and matplotlib.

```bash
cd examples
python3 ../scripts/find_files.py                                    # list the samples
python3 ../scripts/find_files.py ax-emee                            # narrow by words; -word excludes
python3 ../scripts/find_files.py aem-ax-emee_10x100_ma_1.0 --select selection.json --max-files 4

python3 ../scripts/analyse_rdf.py    --selection selection.json --out result.rdf.json
python3 ../scripts/analyse_uproot.py --selection selection.json --out result.uproot.json -j 4
python3 ../scripts/analyse_podio.py  --selection selection.json --out result.podio.json  -j 4
python3 ../scripts/analyse_podio_rdf.py --selection selection.json --out result.podio_rdf.json

python3 ../scripts/report.py result.rdf.json
python3 ../scripts/compare_results.py result.rdf.json result.uproot.json result.podio.json result.podio_rdf.json
```

The plots across samples, as in `examples/scan/`:

```bash
cd examples/scan
python3 ../../scripts/find_files.py --select-all selections         # one selection per sample, all 50 files
for s in selections/*.selection.json; do
    n=$(basename $s .selection.json)
    python3 ../../scripts/analyse_rdf.py --threads 4 --selection $s --out results/$n.rdf.json
done
python3 ../../scripts/scan.py results plots
```

Each sample took about 45 s with 4 threads on a batch node (50 files over the door), so the 26 take about 20 min one after another. On a batch system, run one job per sample. `scan.py` reads only the results, so `examples/scan/results/` is enough to remake the plots.

Give `--base root://host:port//path` to `find_files.py` to use another area with the layout `<base>/FILE/<sample>_run<NNN>/plain/RECO/<sample>_run<NNN>.<chunk>.eicrecon.edm4eic.rnt.root`.

## The analysis

```mermaid
flowchart TB
    ev(["one event"])
    ev --> mc["MCParticles"]
    ev --> as["ReconstructedParticleAssociations"]
    ev --> rp["ReconstructedParticles"]

    mc --> alp["the ALP: first particle with PDG 9000005 or 0,<br/>generator status 1 or 2"]
    alp --> dau["its daughters: generator particles whose<br/>first parent is the ALP; a pair needs two"]
    mc --> beam["outgoing e⁻ and γ: first final-state electron,<br/>photon, whose first parent is a beam (status 4)"]

    as --> best["best match per MC particle:<br/>highest-weight association"]
    rp --> best

    dau --> mt["m_true: daughter pair mass"]
    dau & best --> mr["m_reco: mass of the two matched<br/>reconstructed particles, given the daughter mass"]
    dau & alp --> ct["ctau: |vertex(daughter) - vertex(ALP)| · m / p"]
    beam --> eta["e_eta, g_eta: true η"]
    beam & best --> found["e_found, g_found"]

    mt & mr & ct & eta & found --> tally["common.Tally<br/>counts, ⟨cτ⟩, histograms:<br/>(reco - truth) / truth, log10 cτ,<br/>η of all and of matched e⁻ and γ"]
    tally --> res[/"result.json"/]
```

Per event, every reader computes the quantities defined in `common.py`:

- **The ALP and its daughters.** The first particle with PDG 9000005 (decaying) or 0 (unseen) and generator status 1 or 2; its daughters are the generator particles whose first parent it is. An event has a pair when there are exactly two.
- **The outgoing electron and photon.** The first final-state electron, and photon, whose first parent is a beam (status 4). The photon exists only in the QED Compton samples.
- **Matching.** A truth particle is matched to the reconstructed particle that `ReconstructedParticleAssociations` links to it with the highest weight; on a tie, the first such association.
- **Pair mass.** The truth mass of the two daughters, and the mass of their two matched reconstructed particles, each given the daughter mass. The summary is the median and the 68 % half-width (half the 16-84 % range) of (reco - truth) / truth, taken from a histogram in 0.1 % bins.
- **Proper decay distance.** The distance from the ALP's production vertex to its first daughter's vertex, times m/p of the ALP. For an exponential decay its mean is cτ.

There is no particle identification and no event selection: the particles are chosen through the truth-matching, so the numbers describe the reconstruction of each particle, not a selection.

### How each reader follows a relation

A podio relation is stored as index columns. The parents of particle `i` are the entries `parents_begin[i]` to `parents_end[i]` of `_MCParticles_parents.index`, each an index into `MCParticles` of the same event. An association is one entry each in `_ReconstructedParticleAssociations_rec.index` (the reconstructed particle) and `_ReconstructedParticleAssociations_sim.index` (the MC particle), with `ReconstructedParticleAssociations.weight`.

| Reader | Parents | Best-weight association |
|---|---|---|
| RDataFrame | `alp::analyse` in `rdf_common.py`: a C++ loop over the per-event index columns | the same loop keeps, per MC particle, the association with the highest weight |
| uproot + awkward | the index columns are flattened and offset by where each event starts, then used as numpy fancy indices | the associations are sorted by weight and written into a per-MC-particle array, so the best is written last |
| podio | `p.getParents()[0]` | `a.getSim()`, `a.getRec()`, `a.getWeight()`; objects compared by `getObjectID().index` |
| RDataFrame on podio | the same accessors in C++ | the same accessors in C++ |

## The four readers

The `examples/` run reads 4 files of `aem-ax-emee_10x100_ma_1.0` over the door. All four readers give the same counts and histograms:

| | Value |
|---|---|
| Events | 4,000 |
| With an ALP and its two daughters | 3,902 |
| Both daughters reconstructed | 3,649 (93.5 % of those) |
| Reconstructed pair mass within 10 % of the truth | 2,017 |
| Reco / truth pair mass: median; 68 % half-width | 0.939; 33.1 % |
| Mean proper decay distance; MadGraph cτ | 3.006 mm; 3.039 mm |
| Outgoing electron reconstructed | 2,483 (62.1 %) |

![example report](examples/madgraph5-3.8.1-1.0_aem-ax-emee_10x100_ma_1.0.rdataframe.png)

| | RDataFrame | uproot + awkward | podio | RDataFrame on podio |
|---|---|---|---|---|
| Needs ROOT | yes | no | yes | yes |
| Data as | columns by name (`MCParticles.vertex.x`) | jagged arrays, one per field | frames of typed EDM objects (`p.getVertex()`) | columns that are whole collections of EDM objects |
| Per-event code | `Define` with a C++ helper (JIT) | flat numpy operations, no event loop | Python loop | `Define` with C++ (JIT) using the EDM accessors |
| Relations | by hand, through index columns | by hand, through index columns | EDM accessors | EDM accessors |
| Parallel | threads (`--threads`) | processes, one file each (`-j`) | processes, one file each (`-j`) | one thread (4 threads hung in testing on the Υ example) |
| 4 files, whole run | 17.5 s, 8 threads | 9.8 s, 4 processes | 50.4 s, 4 processes | 70.6 s, 1 thread |
| the same, after start-up | 13.4 s | 5.1 s | 48.9 s | 65.0 s |

Each result file records two times: `seconds_total` is the whole run from process start, and `seconds` is the time after imports and start-up. The times vary with load on the door.

## Where the time goes

`scripts/profile_readers.py` runs one reader's own code on one core, with no parallel work: start-up once, then the files one after another, recording wall time, CPU time and bytes read (`rchar`) per phase. From the 4 example files (`examples/profile.*.json`, files of about 230 MB):

| Reader | Start-up, once | Each file, one core | Read per file |
|---|---|---|---|
| RDataFrame | 9 s | 1.7 s | 65 MB |
| uproot + awkward | 4 s | 4.3 s | 60 MB |
| podio | 4 s | 36 s for the first file, 22 s after | 236 MB |
| RDataFrame on podio | 15 s, of which 216 MB read | 14 s | 234 MB |

The column readers fetch only the columns they use, here including the vertices and the association weights. The two podio readers fetch the whole event, even when given a collection list (podio 1.9). For the 1,300 files of the area on one core, that comes to about 40 min for RDataFrame and 1.5 h for uproot; either podio reader would take 5-8 h and read about 300 GB. These are estimates from the rates above.

## TTree and RNTuple in one list

The readers handle a list that mixes the two storage formats as in the [DDVCS example](https://github.com/rahmans1/ddvcs-analysis-example): the RDataFrame readers run one frame per format (`rdf_common.group_by_format`) and merge the results; uproot reads each file according to its format; podio gets one reader per file. The files in this area are all RNTuple.

## As a Claude Code skill

`.claude/skills/alp-analysis/SKILL.md` describes the workflow for Claude Code. In a session started in this repository, a request such as "check the mass resolution of the 2 GeV muon sample" runs find → analyse → report.
