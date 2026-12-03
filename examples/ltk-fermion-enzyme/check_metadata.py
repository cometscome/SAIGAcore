"""Verify metadata-only recovery and fail-closed guards on this exact IR."""
import json,re,subprocess,sys,tempfile
from pathlib import Path
build=Path(sys.argv[1]);script=Path(__file__).with_name('annotate_types.py')
original=(build/'optimized.ll').read_text();typed=(build/'typed.ll').read_text()
recovered=re.sub(r', !enzyme_truetype !\d+','',typed)
recovered='\n'.join(recovered.splitlines()[:-2])+'\n'
assert recovered==original, 'numerical IR changed'
root=re.search(r'^define [^\n]*@_QMltk_fermion_bridgePclover_bilinear\([^\n]*\).*?\{\n',original,re.M)
assert root
with tempfile.TemporaryDirectory() as d:
 d=Path(d)
 for name,line in [('reinterpret','  %unsafe = inttoptr i64 1 to ptr\n'),('opaque','  call void @unaudited_external()\n')]:
  bad=original[:root.end()]+line+original[root.end():]
  (d/'input.ll').write_text(bad)
  p=subprocess.run([sys.executable,str(script),str(d/'input.ll'),str(d/'out.ll'),str(d/'out.json')],capture_output=True,text=True)
  assert p.returncode!=0,name
print('PASS metadata-only IR recovery; reinterpretation and opaque call rejected')
