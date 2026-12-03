#!/usr/bin/env python3
"""Bounded CCS/Flang-21 type bridge. Adds metadata, never changes instructions.

Only the reachable explicit-shape numerical graph is audited. Complex allocas
must be homogeneous arrays of {double,double}; blanket typing of mixed records,
integer-encoded floating data, opaque calls or descriptor storage is rejected.
The alloca rule describes the whole allocation, unlike a slice access annotation.
"""
import json
import re
import sys
from pathlib import Path


def annotate(text,mpi=False,heap_bytes=110592):
    functions = dict(re.findall(r'^define [^\n]*@([\w.$]+)\([^\n]*\).*?\{\n(.*?)^}', text, re.M | re.S))
    root = '_QMccs_operator_adPbilinear'
    if root not in functions:
        raise ValueError('Missing CCS bilinear root')
    reachable, pending = set(), [root]
    while pending:
        name = pending.pop()
        if name in reachable:
            continue
        reachable.add(name)
        body = functions[name]
        for callee in re.findall(r'\bcall\b[^\n@]*@([\w.$]+)\(', body):
            if callee in functions:
                pending.append(callee)
            elif mpi and callee in {'ccs_halo_g','ccs_halo_s'}:
                # Explicit communication boundaries with separately registered
                # Enzyme rules in mpi_rules.c; never declared inactive.
                pass
            elif name == '_QMccs_operator_adPclover' and callee in {'malloc','free'}:
                # Pinned clover's two complex work arrays lower directly to
                # malloc/free, without descriptors or runtime allocation calls.
                # These supported backend operations are NOT marked inactive.
                pass
            elif not callee.startswith('llvm.'):
                raise ValueError(f'Opaque call: {name} -> {callee}')
        if name == '_QMccs_operator_adPclover':
            allocated=re.findall(r'(%[\w.]+) = .*?call .*?ptr @malloc\(i64 (\d+)\)',body)
            freed=re.findall(r'call void @free\(ptr (%[\w.]+)\)',body)
            if len(allocated)!=2 or any(int(size)!=heap_bytes for _,size in allocated):
                raise ValueError('Unaudited Clover allocation geometry')
            if sorted(freed)!=sorted(ptr for ptr,_ in allocated):
                raise ValueError('Unaudited Clover allocation lifetime')
        for line in body.splitlines():
            if re.search(r'\b(bitcast|inttoptr|ptrtoint|atomicrmw|cmpxchg)\b', line):
                raise ValueError(f'Unsupported reinterpretation: {line}')
            if re.search(r'\b(?:load|store) (?:i64|i16|i8|float|<)', line):
                raise ValueError(f'Unsupported memory representation: {line}')
            if re.search(r'\bcall\b[^@\n]*%[\w.]+\(', line):
                raise ValueError(f'Indirect call: {line}')
            if ' = alloca ' in line and '{ double, double }' in line:
                typ=line.split(' = alloca ',1)[1].split(', align',1)[0]
                # Prove homogeneity syntactically, including arbitrarily nested
                # fixed arrays. No pointers, integers, padding fields or descriptors.
                reduced=typ.replace('{ double, double }','D')
                while re.search(r'\[\d+ x D\]',reduced):
                    reduced=re.sub(r'\[\d+ x D\]','D',reduced)
                if reduced != 'D':
                    raise ValueError(f'Mixed or dynamic complex allocation: {typ}')
    n = max(map(int,re.findall(r'^!(\d+) =',text,re.M)))+1
    counts={'complex_allocas':0,'double_accesses':0,'integer_accesses':0}
    out=[]; current=None
    for line in text.splitlines():
        start=re.match(r'define .*?@([\w.$]+)\(',line)
        if start:
            current=start[1]
        if current in reachable:
            if ' = alloca ' in line and '{ double, double }' in line:
                line+=f', !enzyme_type !{n}'; counts['complex_allocas']+=1
            if re.search(r'\b(load|store) double\b',line):
                line+=f', !enzyme_truetype !{n+3}'; counts['double_accesses']+=1
            if re.search(r'\b(load|store) i32\b',line):
                line+=f', !enzyme_truetype !{n+4}'; counts['integer_accesses']+=1
        out.append(line)
        if line=='}':
            current=None
    if not counts['complex_allocas'] or not counts['double_accesses']:
        raise ValueError('Unexpected numerical lowering')
    out += [f'!{n} = !{{!"Unknown", i32 -1, !{n+1}}}',
            f'!{n+1} = !{{!"Pointer", i32 -1, !{n+2}}}',
            f'!{n+2} = !{{!"Float@double"}}',
            f'!{n+3} = !{{!"Float@double", i64 0}}',
            f'!{n+4} = !{{!"Integer", i64 0}}']
    return '\n'.join(out)+'\n', {'reachable':sorted(reachable),'annotations':counts}


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('source',type=Path);parser.add_argument('destination',type=Path);parser.add_argument('report',type=Path)
    parser.add_argument('--mpi',action='store_true');parser.add_argument('--heap-bytes',type=int,default=110592)
    args=parser.parse_args();source,destination,report=args.source,args.destination,args.report
    result,details=annotate(source.read_text(),args.mpi,args.heap_bytes)
    destination.write_text(result)
    report.write_text(json.dumps(details,indent=2)+'\n')
