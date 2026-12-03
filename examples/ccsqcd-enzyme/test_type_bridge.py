"""Metadata-only equivalence and rejection checks for the bounded compiler bridge."""
from pathlib import Path
import re
import sys
import argparse
from annotate_types import annotate

parser=argparse.ArgumentParser()
parser.add_argument('sources',nargs='+')
parser.add_argument('--mpi',action='store_true')
parser.add_argument('--heap-bytes',type=int,default=110592)
args=parser.parse_args()
def checked(text):
    return annotate(text,args.mpi,args.heap_bytes)

for filename in args.sources:
    original=Path(filename).read_text()
    typed,report=checked(original)
    n=max(map(int,re.findall(r'^!(\d+) =',original,re.M)))+1
    restored=[]
    for line in typed.splitlines():
        m=re.match(r'!(\d+) =',line)
        if m and int(m[1])>=n:
            continue
        restored.append(re.sub(r', !enzyme_(?:truetype|type) !\d+','',line))
    assert '\n'.join(restored)+'\n'==original
    # Known unsafe counterexamples must be rejected, not relabeled inactive.
    marker='define double @_QMccs_operator_adPbilinear'
    start=original.index('\n',original.index(marker))+1
    for instruction in ['  %bad = bitcast i64 0 to double\n',
                        '  %bad = load i64, ptr null\n',
                        '  call void @opaque_numerics()\n',
                        '  %bad = alloca { { double, double }, i32 }, align 8\n']:
        try:
            checked(original[:start]+instruction+original[start:])
        except ValueError:
            pass
        else:
            raise AssertionError(f'Unsafe lowering accepted: {instruction}')
    if '@malloc(' in original:
        bad=original.replace(f'@malloc(i64 {args.heap_bytes})',f'@malloc(i64 {args.heap_bytes+8})',1)
        assert bad!=original
        try:
            checked(bad)
        except ValueError:
            pass
        else:
            raise AssertionError('Changed heap extent accepted')
    print(filename, 'metadata equivalence and rejection checks PASS', report['annotations'])
