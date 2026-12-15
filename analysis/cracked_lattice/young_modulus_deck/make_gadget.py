#!/usr/bin/env python3
"""Builds the self-contained WebGL gadget from its template and the lattice.

    python make_gadget.py [output.html]

Puts fig/lattice.json (written by make_assets.py) in place of the /*DATA*/ mark of
gadget_template.html. The default output is ../young_modulus_gadget.html.
"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(ROOT), "young_modulus_gadget.html")
template = open(os.path.join(ROOT, "gadget_template.html")).read()
lattice = json.load(open(os.path.join(ROOT, "fig", "lattice.json")))
data = json.dumps({key: lattice[key] for key in ("R", "Q", "edges", "T")}, separators=(",", ":"))   # all the gadget reads
assert template.count("/*DATA*/") == 1
with open(out, "w") as handle:
    handle.write(template.replace("/*DATA*/", data))
print(out, os.path.getsize(out), "bytes")
