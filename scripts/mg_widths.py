#!/usr/bin/env python3
"""ALP width and c*tau per sample, read from MadGraph run banners.

Each sample's generation directory holds MadGraph banners (the run's param card
is in them) with a line ``DECAY 9000005 <width in GeV>``. c*tau = hbar*c / width.

    mg_widths.py <out.json> <sample-name>=<banner file> [...]

e.g. ``aem-ax-emee_10x100_ma_0.1=<log dir>/ma_0.1/mg5out_0.log``. The sample
names are the names find_files.py lists, without the generator prefix; the
result is ``mg_widths.json`` at the top of this repository, which
``report.py`` and ``scan.py`` read.
"""
import json, re, sys

HBARC_GEV_MM = 1.9732698e-13
out = {}
for arg in sys.argv[2:]:
    name, path = arg.split("=", 1)
    width = None
    for line in open(path):
        m = re.match(r"^DECAY\s+(9000005|6000001)\s+([0-9eE.+\-]+)", line)
        if m:
            width = float(m[2]); break
    if not width:
        sys.exit(f"no ALP width in {path}")
    out[name] = {"width_GeV": width, "ctau_mm": HBARC_GEV_MM / width}
json.dump(out, open(sys.argv[1], "w"), indent=1)
print(len(out), "samples")
