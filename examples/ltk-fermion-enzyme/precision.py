"""Documented shared numerical precision correction, not an AD rule."""
import hashlib,json,re,sys
from pathlib import Path
p=Path(sys.argv[1]);original=p.read_text();s=original
s,count=re.subn(r'\bCMPLX\(', 'DCMPLX(',s,flags=re.I)
assert count>0
start=s.index('      subroutine gprojct(u,v)')
end=s.index('      subroutine  algemat',start)
part=s[start:end]
part=part.replace('      REAL*8  coeff','      REAL*8  coeff, det')
assert part!=s[start:end]
part=part.replace('pi=3.141592653589, pi23=2.*pi/3.d0','pi=3.14159265358979323846d0, pi23=2.d0*pi/3.d0')
s=s[:start]+part+s[end:]
p.write_text(s)
Path(sys.argv[2]).write_text(json.dumps(dict(original_sha256=hashlib.sha256(original.encode()).hexdigest(),staged_sha256=hashlib.sha256(s.encode()).hexdigest(),changes=['CMPLX -> DCMPLX in su3_hmc', 'gprojct determinant declared REAL*8', 'gprojct pi constant in REAL*8'],complex_conversions=count),indent=2)+'\n')
