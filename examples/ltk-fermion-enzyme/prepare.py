import hashlib,json,re,subprocess,sys,os
from pathlib import Path
src,out=map(Path,sys.argv[1:3]); shape=tuple(map(int,sys.argv[3].split(',')))
assert len(shape)==4 and all(v>=2 and v%2==0 for v in shape)
tools=Path(os.environ.get('SAIGA_FORTRAN_TOOLS','/tmp/saiga-fortran-tools'))
compiler=subprocess.check_output([str(tools/'llvm/bin/flang'),'--version'],text=True)
assert compiler.startswith('flang version 21.1.8 '), 'unsupported compiler; re-audit lowering'
enzyme_commit=subprocess.check_output(['git','-C',str(tools/'Enzyme'),'rev-parse','HEAD'],text=True).strip()
assert enzyme_commit=='6d31bfedec0202322bb29e7f3130817680bac66c', 'unsupported Enzyme revision'

commit='d1cb032f7851f73f0e9a750ed5c6d258f5d621f0'
# Content-addressed archive support: the shipped manifest is pinned to commit.
expected=json.loads((Path(__file__).parent/'upstream-sha256.json').read_text())
files=['MODULE/g_module0.f','MODULE/f_module.f','MODULE/fpara_module.f','LIBRARY/boundary_gauge.f','LIBRARY/boundary_fermi.f','LIBRARY/su3.f','LIBRARY/rand.f','FERMIONwithClover/CGwithClover.f','FERMIONwithClover/clover.f','INCLUDE/para_geometry','INCLUDE/para.h','GAUGE/meas1.f','MODULE/hmc_module.f','MODULE/debug1.f','MODULE/aniso_module.f','LIBRARY/su3_hmc.f','HMCwithClover/hmc.f','HMCwithClover/hmc_clover.f','HMCwithClover/staple.f']
hashes={}
for name in files:
 data=(src/name).read_bytes()
 assert hashlib.sha256(data).hexdigest()==expected[name], 'upstream content mismatch: '+name
 dest=out/name;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(data)
 hashes[name]=hashlib.sha256(data).hexdigest()
p=out/'INCLUDE/para_geometry';s=p.read_text()
for dim,value in zip(('NX','NY','NZ','NT'),shape):
 s,count=re.subn(rf'\b{dim}=4\b',f'{dim}={value}',s);assert count==1
p.write_text(s)
s=(out/'FERMIONwithClover/CGwithClover.f').read_text()
# Smooth operator family: remove both inconsistent magnitude cutoffs.
assert s.count('IF( abs(Csw) > 0.001 ) THEN')==3
s=s.replace('IF( abs(Csw) > 0.001 ) THEN','IF( .TRUE. ) THEN')
p=out/'HMCwithClover/hmc.f';force=p.read_text()
assert force.count('IF( ABS(Csw) > 0.00001d0 ) THEN')==1
p.write_text(force.replace('IF( ABS(Csw) > 0.00001d0 ) THEN','IF( .TRUE. ) THEN'))
index=s.index('      SUBROUTINE wxvect')
(out/'FERMIONwithClover/solver.f').write_text(s[:index])
(out/'FERMIONwithClover/operator.f').write_text(s[index:])
(out.parent/'provenance.json').write_text(json.dumps(dict(ltk_commit=commit,shape=shape,upstream_sha256=hashes,staged_changes=['geometry extents','split CGwithClover.f before wxvect; remove clover magnitude cutoffs in operator and force']),indent=2)+'\n')
# Binding copy: preserve arithmetic bodies; lift COMMON and workspace state,
# and use fixed-size local results instead of runtime allocation descriptors.
original=(out/'MODULE/f_module.f').read_text()
functions=[]
for name in ['fadd','fsub','fmul','dmul','cmulv','fshift']:
 match=re.search(rf'^      FUNCTION {name}\(.*?^      END FUNCTION',original,re.M|re.S)
 assert match,name
 body=match[0]
 body=re.sub(r', ALLOCATABLE ::', ' ::',body)
 body=re.sub(r'^      ALLOCATE\([^\n]+\)\n','',body,flags=re.M)
 if name=='fshift':
  body=body.replace('FUNCTION fshift(mu,a)','FUNCTION fshift(mu,a,u0)')
  body=body.replace('      common/ config/ u0','!     COMMON lifted to the explicit argument u0')
 functions.append(body)
header="""      MODULE field_f_bound
      USE field_f, ONLY: f_field
      USE field_g, ONLY: g_field0, NC
      IMPLICIT NONE
      include '../INCLUDE/para_geometry'
      PRIVATE NX,NY,NZ,NT,NV,NVH,NXH,NYH,NZH,NTH,NBUSH,NDW
      INTERFACE OPERATOR(+)
        MODULE PROCEDURE fadd
      END INTERFACE
      INTERFACE OPERATOR(-)
        MODULE PROCEDURE fsub
      END INTERFACE
      INTERFACE OPERATOR(*)
        MODULE PROCEDURE fmul,dmul,cmulv
      END INTERFACE
      CONTAINS
"""
(out/'MODULE/f_bound.f').write_text(header+'\n'.join(functions)+'\n      END MODULE\n')
# Extract the Wilson part of iflag=2; the AD root adds explicit clover arithmetic.
body=s[s.index('      else if (iflag == 2)'):s.index('      else if (iflag == 3)')]
body=body[body.index('\n')+1:]
body,count=re.subn(r'         IF\( \.TRUE\. \) THEN\n           CALL vclover\(y,x\)\n         ENDIF','',body)
assert count==1
body=body.replace('nu  .fshift. x','fshift(nu,x,u)')
body=body.replace('(-nu) .fshift. x','fshift(-nu,x,u)')
assert '.fshift.' not in body
header="""      SUBROUTINE wilson_bound(u,y,x)
      USE field_f_bound
      USE fpara
      TYPE(g_field0), INTENT(IN) :: u(4)
      TYPE(f_field), INTENT(OUT) :: y
      TYPE(f_field), INTENT(INOUT) :: x
      TYPE(f_field) :: temp,temp1,temp2
      INTEGER nu
      temp%f=(0.d0,0.d0)
"""
(out/'FERMIONwithClover/wilson_bound.f').write_text(header+body+'\n      END\n')
record=json.loads((out.parent/'provenance.json').read_text())
record['compiler']=compiler
record['enzyme_commit']=enzyme_commit
record['enzyme_plugin_sha256']=hashlib.sha256((tools/'enzyme-build/Enzyme/FlangEnzyme-21.so').read_bytes()).hexdigest()
record['binding_changes']=['extracted original Wilson part of iflag=2; clover added by explicit binding','COMMON gauge argument lifted in fshift','module scratch localized in wilson_bound','allocatable results replaced by fixed-size results for six field operators','original arithmetic bodies extracted; no derivatives supplied']
record['binding_sha256']={name:hashlib.sha256((out/name).read_bytes()).hexdigest() for name in ['MODULE/f_bound.f','FERMIONwithClover/wilson_bound.f']}
(out.parent/'provenance.json').write_text(json.dumps(record,indent=2)+'\n')

# Extract original clover arithmetic; lift all COMMON and active workspaces.
clover=(out/'FERMIONwithClover/clover.f').read_text()
mk=clover[clover.index('      SUBROUTINE  MKFmunu('):clover.index('      SUBROUTINE trlink(')]
mk=mk.replace('MKFmunu(U,hop,csw)', 'mkf_bound(U,hop,csw,fmunu,work1,work2,work3,work4)')
mk=re.sub(r'^      COMMON/ cwork/.*\n','',mk,flags=re.M)
mk=re.sub(r'^      COMMON /clover/.*\n','',mk,flags=re.M)
mk=mk.replace('      if (munu>6) stop "munu>6 ?"','!     3+2+1 plane pairs: munu is provably in 1:6')
mk=mk.replace('TYPE(g_field0), INTENT(IN) :: U(4)','TYPE(g_field0), INTENT(INOUT) :: U(4)')
mk=mk.replace('      COMPLEX*16  coe','      TYPE(ivec2) displacement\n      COMPLEX*16  coe')
# Avoid Flang runtime initialization of a trivial integer-only constructor.
mk=re.sub(r'^(      .*?)ivec2\(([^,]+),([^\)]+)\)(.*)$',
 lambda m:'      displacement%x='+m[2]+'\n      displacement%y='+m[3]+'\n'+m[1]+'displacement'+m[4],mk,flags=re.M)

# The original debug-only trace is dead; leave it to the compiler to eliminate.
vc=clover[clover.index('      SUBROUTINE  vclover ('):clover.index('      subroutine cimaglink(')]
vc=vc.replace('vclover (vec,X)', 'vclover_bound(vec,X,fmunu,y)')
vc=re.sub(r'^      common /clover/.*\n','',vc,flags=re.M)
# Make the original x/y alias explicit as one in-place dummy argument.
ci=clover[clover.index('      subroutine cimaglink('):clover.index('      subroutine cimaglink2(')]
ci=ci.replace('cimaglink(x,y,nv)','cimag_bound(x,nv)').replace('x(3,3,nv),y(3,3,nv)','x(3,3,nv)')
ci=re.sub(r'\by\(', 'x(',ci)
mk=mk.replace('CALL cimaglink(fmunu(1,1,1,munu),fmunu(1,1,1,munu),nv)', 'CALL cimag_bound(fmunu(1,1,1,munu),nv)')
(out/'FERMIONwithClover/clover_bound.f').write_text(mk+vc+ci)
record['binding_changes'] += ['ivec2 constructor lowered to explicit integer fields; unreachable munu>6 diagnostic removed (six plane pairs)', 'cimaglink aliased input/output represented by one in-place argument', 'explicit clover matrix and gauge/spinor workspaces; original MKFmunu/vclover arithmetic extracted', 'smooth clover family: operator and analytic force magnitude cutoffs removed (including Csw=0)']
for name in ['FERMIONwithClover/clover_bound.f','FERMIONwithClover/solver.f','FERMIONwithClover/operator.f','HMCwithClover/hmc.f']:
 record['binding_sha256'][name]=hashlib.sha256((out/name).read_bytes()).hexdigest()
(out.parent/'provenance.json').write_text(json.dumps(record,indent=2)+'\n')
