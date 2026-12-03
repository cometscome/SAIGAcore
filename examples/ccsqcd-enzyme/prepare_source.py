#!/usr/bin/env python3
"""Extract the pinned release with recorded geometry/MPI/diagnostic adaptations."""
import hashlib
import json
from pathlib import Path
import re
import sys
import tarfile
import argparse

ROOT=Path(__file__).resolve().parent
ARCHIVE=ROOT/'vendor/CCS_QCD_Solver_Bench-r248.tar.gz'
SHA256='43e0440777bbdaaa144b33667d17d91303f2ff3bf5e98fe730d6bc34c5bd3e8d'
URL='https://www.ccs.tsukuba.ac.jp/wp-content/uploads/sites/14/2017/02/CCS_QCD_Solver_Bench-r248.tar_.gz'


def prepare(destination,shape=(2,2,2,4),grid=(1,1,1),mpi=False,quiet_solver=False):
    if hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()!=SHA256:
        raise ValueError('Upstream archive hash mismatch')
    destination.mkdir(parents=True,exist_ok=True)
    hashes={}
    with tarfile.open(ARCHIVE) as tar:
        for member in tar.getmembers():
            relative=Path(member.name)
            if relative.is_absolute() or '..' in relative.parts or member.issym() or member.islnk():
                raise ValueError('Unexpected archive path')
            target=destination/relative
            if member.isdir():
                target.mkdir(parents=True,exist_ok=True)
            elif member.isfile():
                data=tar.extractfile(member).read()
                target.write_bytes(data)
                hashes[str(relative)]=hashlib.sha256(data).hexdigest()
            else:
                raise ValueError('Unsupported archive member')
    source=destination/'CCS_QCD_Solver_Bench-r248'
    config=(source/'config.h').read_text()
    if len(shape)!=4 or len(grid)!=3 or any(v<=0 or v%2 for v in shape):
        raise ValueError('Unsupported lattice shape')
    if any(p<=0 or n%p or (n//p)%2 for n,p in zip(shape,grid)):
        raise ValueError('Only positive uniform even local spatial extents are supported')
    geometry=dict(zip(['NTX','NTY','NTZ','NTT','NDIMX','NDIMY','NDIMZ'],[*shape,*grid]))
    for key,val in geometry.items():
        config,count=re.subn(r'(#define _'+key+r')\s+\d+',rf'\g<1> {val}',config)
        assert count==1
    (source/'config.h').write_text(config)
    for name,digest in hashes.items():
        if name.endswith('/config.h'):
            continue
        assert hashlib.sha256((destination/name).read_bytes()).hexdigest()==digest
    changes=[f'config.h: global {shape}, process grid {grid}']
    if quiet_solver:
        # Timing variant: omit only complete, one-line diagnostic WRITE
        # statements. Preserve the solver arithmetic and stopping decisions.
        path=source/'bicgstab_hmc.h90'
        lines=path.read_text().splitlines(keepends=True)
        output=[];count=0
        for line in lines:
            if re.search(r'(?i)\bwrite\s*\(',line) and not line.lstrip().startswith('!'):
                if '&' in line or not re.match(r'(?i)^\s*(?:if\s*\(CHKFLG==1\)\s*)?write\s*\(',line):
                    raise ValueError('Unaudited solver diagnostic statement')
                output.append('! timing-only: omitted diagnostic WRITE\n');count+=1
            else:output.append(line)
        if count!=12:
            raise ValueError(f'Unexpected solver diagnostic count: {count}')
        path.write_text(''.join(output))
        changes.append(f'bicgstab_hmc.h90: omit {count} one-line diagnostic WRITE statements for matched timing; arithmetic unchanged')
    if mpi:
        # Open MPI was built by gfortran; its compiler-specific mpi.mod cannot
        # be consumed by Flang. Use the same legacy MPI symbols via mpif.h.
        comlib=(source/'comlib.F90').read_text()
        comlib,count=re.subn(r'(?im)^\s*use mpi\s*\n\s*implicit none\s*\n',
            "  implicit none\n  include 'mpif.h'\n",comlib)
        if not count or re.search(r'(?im)^\s*use mpi\b',comlib):
            raise ValueError('Unaudited MPI module import')
        (source/'comlib.F90').write_text(comlib)
        changes.append(f'comlib.F90: {count} use mpi imports -> mpif.h after implicit none; MPI calls unchanged')
    report={'url':URL,'archive_sha256':SHA256,'source_sha256':hashes,
            'source_changes':changes,'global_shape':shape,'process_grid':grid,
            'included_numerical_sources':'unmodified release files; native solver diagnostics omitted' if quiet_solver else 'unmodified release files'}
    (destination/'source-provenance.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('destination',type=Path)
    parser.add_argument('--shape',default='2,2,2,4')
    parser.add_argument('--grid',default='1,1,1')
    parser.add_argument('--mpi',action='store_true')
    parser.add_argument('--quiet-solver',action='store_true')
    args=parser.parse_args()
    prepare(args.destination.resolve(),tuple(map(int,args.shape.split(','))),tuple(map(int,args.grid.split(','))),args.mpi,args.quiet_solver)
