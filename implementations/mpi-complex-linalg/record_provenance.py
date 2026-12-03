"""Record the native providers and source files actually used for this run."""
import hashlib,json,os,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parent
tools=pathlib.Path(os.environ.get('SAIGA_FORTRAN_TOOLS','/tmp/saiga-fortran-tools'))
scalapack=pathlib.Path(os.environ['SCALAPACK_LIBRARY']).resolve()
blas=pathlib.Path(os.environ.get('SAIGA_BLAS_LIBRARY','/lib64/libopenblas.so')).resolve()
def output(*args):return subprocess.check_output(args,text=True).strip()
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
record=dict(llvm=output(str(tools/'llvm/bin/clang'),'--version'),enzyme_commit=output('git','-C',str(tools/'Enzyme'),'rev-parse','HEAD'),enzyme_plugin_sha256=digest(tools/'enzyme-build/Enzyme/FlangEnzyme-21.so'),mpi_compiler=output('mpicxx','--showme:version'),mpi_compile_flags=output('mpicxx','--showme:compile'),mpi_link_flags=output('mpicxx','--showme:link'),providers={str(p):digest(p) for p in (scalapack,blas)},source_sha256={str(p.relative_to(root)):digest(p) for sub in ('src','include','test','fortran','julia') for p in sorted((root/sub).glob('*')) if p.is_file()},scope='CPU complex128, LP64, synchronous block-cyclic, first-order; optional primitive companion, not package-wide AD')
scalasource=pathlib.Path(os.environ['SCALAPACK_SOURCE']) if os.environ.get('SCALAPACK_SOURCE') else None
if scalasource is not None and (scalasource/'.git').exists():
    record['scalapack_source']=dict(commit=output('git','-C',str(scalasource),'rev-parse','HEAD'),changes=output('git','-C',str(scalasource),'status','--short'))
record['harness_sha256']={p.name:digest(p) for pattern in ('*.sh','*.py') for p in sorted(root.glob(pattern))}
(root/'results/provenance.json').write_text(json.dumps(record,indent=2)+'\n')
print('Recorded native providers and source hashes')
