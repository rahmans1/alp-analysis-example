# aem-ax-emee_10x100_ma_1.0
Read 4 of the sample's 50 files (4000 events) in 70.6 s (whole run; 65.0 s after start-up) with the podio_rdf reader (ROOT 6.40.04, podio 1.9.0, numpy 2.2.6), on 2026-12-13T01:12:48+00:00.
| Quantity | Value |
|---|---|
| Events read | 4000 |
| With an ALP and its two daughters | 3902 (97.5 ± 0.2 %) |
| Both daughters matched to reconstructed particles | 3649 (93.5 ± 0.4 % of those) |
| Reconstructed pair mass within 10 % of the truth | 2017 (55.3 ± 0.8 % of the matched) |
| Reco / truth pair mass, median | 0.9389 |
| Mass resolution, 68 % half-width | 33.13 % |
| Mean proper decay distance ⟨L·m/p⟩ | 3.006 mm |
| cτ = ħc/Γ from the MadGraph width | 3.039 mm |
| Outgoing electron matched | 2483 (62.1 ± 0.8 %) |

| RDataFrame filter | Passed | Of |
|---|---|---|
| truth ALP pair | 3902 | 4000 |
| and both daughters matched | 3649 | 3902 |
| reco mass within 10 % of truth | 2017 | 3649 |
| outgoing electron | 4000 | 4000 |
| electron matched | 2483 | 4000 |
| electron and photon matched | 0 | 2483 |

![aem-ax-emee_10x100_ma_1.0](madgraph5-3.8.1-1.0_aem-ax-emee_10x100_ma_1.0.podio_rdf.png)

A truth particle counts as reconstructed when ReconstructedParticleAssociations links it to a reconstructed particle (highest weight wins). The reconstructed pair mass gives both particles the daughter mass. No particle identification or event selection is applied. The proper decay distance is measured from the ALP's production vertex to its daughters' vertex, times m/p; for an exponential decay its mean is cτ.

Area: `root://dtn2304.jlab.org:8443//jlab-osdf-ro/eic/EPIC/work/USER_TEST/alp-50k`. The files read are listed in `result.podio_rdf.json`.
