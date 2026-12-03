#!/usr/bin/env python3
"""Narrow, audited LTK/Flang-21 LLVM type metadata bridge, NOT a generic pass.

The pinned differentiated source uses COMPLEX*16/REAL*8 numerical storage and
32-bit INTEGER metadata. At Flang -O1 the audited call graph has no integer/FP
bitcasts or integer-encoded floating memory accesses. Restore scalar load/
store types through Enzyme's enzyme_truetype metadata; never set activity,
replace an operation, insert a derivative, or mark a communication inactive.

Reject unsupported lowering patterns rather than interpreting integer-encoded
floating values as metadata. Source/ABI provenance is checked by build.sh.
"""
import json
import re
import sys
from pathlib import Path

source, destination, report = map(Path, sys.argv[1:])
text = source.read_text()
functions = dict(re.findall(r"^define [^\n]*@([\w.$]+)\([^\n]*\).*?\{\n(.*?)^}", text, re.M | re.S))
roots = {"_QMltk_fermion_bridgePclover_bilinear", "_QMltk_fermion_bridgePgauge_loss"}
assert roots <= functions.keys(), "Missing differentiated entry points"
reachable = set()
pending = list(roots)
while pending:
    name = pending.pop()
    if name in reachable:
        continue
    reachable.add(name)
    body = functions[name]
    calls = set(re.findall(r"\bcall\b[^\n@]*@([\w.$]+)\(", body))
    for callee in calls:
        if callee in functions:
            pending.append(callee)
        elif not callee.startswith("llvm."):
            raise SystemExit(f"Unsupported opaque call in AD path: {name} -> {callee}")
    for line in body.splitlines():
        if re.search(r"\b(bitcast|inttoptr|ptrtoint|atomicrmw|cmpxchg)\b", line):
            raise SystemExit(f"Unsupported reinterpretation/atomic in {name}: {line}")
        if re.search(r"\b(?:load|store) (?:i64|i16|i8|float|<)", line):
            raise SystemExit(f"Unaudited load/store lowering in {name}: {line}")
        if re.search(r"\bcall\b[^@\n]*%[\w.]+\(", line):
            raise SystemExit(f"Unsupported indirect call in {name}: {line}")

first_id = max(map(int, re.findall(r"^!(\d+) =", text, re.M))) + 1
counts = {"integer_load_store": 0, "double_load_store": 0}
current = None
out = []
for line in text.splitlines():
    start = re.match(r"define .*?@([\w.$]+)\(", line)
    if start:
        current = start[1]
    if current in reachable:
        if re.search(r"\b(?:load|store) i32\b", line):
            line += f", !enzyme_truetype !{first_id}"
            counts["integer_load_store"] += 1
        elif re.search(r"\b(?:load|store) double\b", line):
            line += f", !enzyme_truetype !{first_id+1}"
            counts["double_load_store"] += 1
    out.append(line)
    if line == "}":
        current = None
assert all(counts.values()), "No mixed numeric/metadata accesses found"
out.extend([f'!{first_id} = !{{!"Integer", i64 0}}',
            f'!{first_id+1} = !{{!"Float@double", i64 0}}'])
destination.write_text("\n".join(out) + "\n")
report.write_text(json.dumps({"roots": sorted(roots), "reachable": sorted(reachable),
                             "annotations": counts}, indent=2) + "\n")
