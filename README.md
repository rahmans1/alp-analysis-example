# alp-analysis-example

An example ePIC analysis of simulated axion-like particle (ALP) samples in e+Au collisions at 10x100 GeV, made with MadGraph5. It reads RNTuple RECO files with uproot and awkward array, follows the `MCParticles` parents relation and the reconstruction's truth links, and makes four plots:

| Plot | Shows |
|---|---|
| `decay_length.png` | measured mean proper decay distance ⟨L·m/p⟩ per ALP mass, against ħc/Γ from MadGraph's width and against the c·τ of the Geant4 particle table |
| `pair_mass.png` | reconstructed lepton-pair mass divided by the generated ALP mass, for ALP → e⁺e⁻ and ALP → μ⁺μ⁻ |
| `eff_res.png` | how often both leptons and the outgoing electron are reconstructed, and the mass resolution, against ALP mass |
| `compton_eff.png` | QED Compton background: how often the electron and the photon are reconstructed, against their true η |

"Reconstructed" means the truth particle has a matched `ReconstructedParticle` through `ReconstructedParticleAssociations` (highest weight wins). No physics selection is applied.

## Samples

| Process | Sample name | Truth record |
|---|---|---|
| ALP that leaves unseen | `aem-axem_10x100_ma_<mass>` | γ e⁻ → ALP e⁻; the ALP is written as PDG 0, status 1 |
| ALP → e⁺e⁻ | `aem-ax-emee_10x100_ma_<mass>` | ALP is PDG 9000005, status 2, with two daughters |
| ALP → μ⁺μ⁻ | `aem-ax-emmupmum_10x100_ma_<mass>` | as above |
| QED Compton | `qed-compton_10x100_eta_<low>to<high>` | γ e⁻ → γ e⁻ |

The sample name is taken from the `.npz` file name, with the generator prefix `madgraph5-3.8.1-1.0_` removed; `summarize.py` groups samples by these patterns.

## Steps

```mermaid
flowchart LR
    reco[("RECO files<br/>one directory per input file")]
    ext["extract.py<br/>one sample per run"]
    npz[/"<sample>.npz<br/>per-event truth and reco"/]
    logs[("MadGraph run banners")]
    mgw["mg_widths.py"]
    w[/"mg_widths.json<br/>width, c·τ per sample"/]
    sum["summarize.py"]
    out[/"summary.json<br/>four PNG plots"/]

    reco --> ext --> npz --> sum --> out
    logs --> mgw --> w -.->|"--widths"| sum
```

| Step | Script | Takes | Writes |
|---|---|---|---|
| Extract | `scripts/extract.py` | a glob of one sample's RECO files | `<sample>.npz`: ALP mass, momentum and decay displacement; the two leptons, truth and reconstructed; the outgoing electron and the Compton photon, truth and reconstructed |
| Widths | `scripts/mg_widths.py` | `<sample>=<banner file>` pairs | `mg_widths.json`: the ALP width (`DECAY 9000005` line) and c·τ = ħc/Γ per sample |
| Summarize | `scripts/summarize.py` | the `.npz` directory, optionally `--widths` | `summary.json` and the plots |

The decay displacement is measured from the ALP's production vertex to the start of its daughters, so the beam spot does not enter it.

## Running

Inside the ePIC container (`eic-shell` or an `eic_xl` image, which ship uproot, awkward and matplotlib):

```bash
python3 scripts/extract.py "<run dir>/<sample>_run*/plain/RECO/*.root" npz/<sample>.npz
python3 scripts/mg_widths.py mg_widths.json \
    aem-ax-emee_10x100_ma_1.0=<generator log dir>/ma_1.0/mg5out_0.log  # one pair per decaying-ALP sample
python3 scripts/summarize.py npz plots --widths mg_widths.json
```

`extract.py` takes about 15 s per 1,000-event file. For many samples, run it as one Condor job per sample: fill in the paths at the top of `condor/extract.sub`, list the sample names in `condor/samples.txt`, create `condor/logs/`, and run `condor_submit extract.sub` from `condor/`.

`summarize.py` also accepts `--table-ctau` and `--table-mass`, the values in the Geant4 particle table used for the simulation (defaults 13 mm and 0.1 GeV), which are drawn for reference.
