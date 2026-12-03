#!/usr/bin/env python3
"""Verify pinned source bytes, stage the small primal dependency closure."""
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

source, output, tools_root = map(Path, sys.argv[1:4])
shape = tuple(map(int, sys.argv[4].split(',')))
if len(shape) != 4 or any(n < 2 or n % 2 for n in shape):
    raise SystemExit('This fixture requires four even extents >= 2')
commit = 'd1cb032f7851f73f0e9a750ed5c6d258f5d621f0'
enzyme_commit = '6d31bfedec0202322bb29e7f3130817680bac66c'
def git(path, *args):
    return subprocess.check_output(['git', '-C', str(path), *args])
if git(source, 'rev-parse', 'HEAD').decode().strip() != commit:
    raise SystemExit('Unsupported LTK revision; re-audit the type bridge first')
if git(tools_root/'Enzyme', 'rev-parse', 'HEAD').decode().strip() != enzyme_commit:
    raise SystemExit('Unsupported Enzyme revision; revalidate the binding first')
compiler = subprocess.check_output([str(tools_root/'llvm/bin/flang'), '--version']).decode()
if not compiler.startswith('flang version 21.1.8 '):
    raise SystemExit('This experiment is pinned to Flang 21.1.8')
files = ['MODULE/g_module0.f', 'LIBRARY/su3.f', 'LIBRARY/rand.f',
         'LIBRARY/boundary_gauge.f', 'GAUGE/meas1.f',
         'INCLUDE/para_geometry', 'INCLUDE/para.h']
hashes = {}
for name in files:
    data = (source/name).read_bytes()
    if data != git(source, 'show', f'{commit}:{name}'):
        raise SystemExit(f'Modified upstream source: {name}')
    dst = output/name
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_bytes(data)
    hashes[name] = hashlib.sha256(data).hexdigest()
geometry = output/'INCLUDE/para_geometry'
text = geometry.read_text()
old = text
for dim, size in zip(['NX', 'NY', 'NZ', 'NT'], shape):
    text, count = re.subn(rf'\b{dim}=4\b', f'{dim}={size}', text)
    assert count == 1, f'Unexpected geometry declaration for {dim}'
geometry.write_text(text)
record = dict(ltk_commit=commit, enzyme_commit=enzyme_commit,
              compiler=compiler, shape=shape, upstream_sha256=hashes,
              upstream_numerical_source_modified=False,
              staged_changes=['INCLUDE/para_geometry lattice extents'] if text != old else [],
              staged_geometry_sha256=hashlib.sha256(geometry.read_bytes()).hexdigest(),
              enzyme_plugin_sha256=hashlib.sha256((tools_root/'enzyme-build/Enzyme/FlangEnzyme-21.so').read_bytes()).hexdigest())
(output.parent/'provenance.json').write_text(json.dumps(record, indent=2)+'\n')
