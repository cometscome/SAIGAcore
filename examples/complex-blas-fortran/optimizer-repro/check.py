#!/usr/bin/env python3
import os
from pathlib import Path
import resource
import subprocess
resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
opt = Path(os.environ.get('SAIGA_FORTRAN_TOOLS', '/tmp/saiga-fortran-tools')) / 'llvm/bin/opt'
source = Path(__file__).with_name('minimal.ll')
for mode in ('verify', 'raw-gvn', 'guarded-gvn'):
    flags = ['-passes=verify'] if mode == 'verify' else ['-passes=function(gvn)', '-verify-each']
    if mode == 'guarded-gvn':
        flags.append('-enable-gvn-memdep=false')
    p = subprocess.run([str(opt), *flags, '-disable-output', str(source)], capture_output=True, text=True)
    if mode == 'raw-gvn':
        assert p.returncode != 0 and 'Referring to an instruction in another function!' in p.stderr
        print('PASS: raw GVN reproduces the cross-function reference bug')
    else:
        assert p.returncode == 0, p.stderr
        print('PASS:', mode)
