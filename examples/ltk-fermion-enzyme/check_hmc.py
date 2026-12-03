"""Parse wrapped Flang output and enforce precision-specific acceptance gates."""
import json,math,re,sys
from pathlib import Path
NUMBER=r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][-+]?\d+)?'
def rows(text,label,n):
 return [[float(x.replace('D','E').replace('d','e')) for x in re.findall(NUMBER,text[m.end():])[:n]] for m in re.finditer(re.escape(label),text)]
def parse(path):
 text=Path(path).read_text()
 return {'force':rows(text,'FORCE kind (1 gauge/2 fermion/3 both), max abs difference:',2),
 'trajectory':rows(text,'TRAJECTORY dt/steps/dH original/dH AD/state difference:',5),
 'reverse':rows(text,'\n REVERSE dt/state error:',2),
 'original_reverse':rows(text,'ORIGINAL REVERSE dt/state error:',2),
 'ratios':rows(text,'ENERGY error ratios h/h2:',2),
 'timing':rows(text,'TIMING kind (gauge/fermion/both/MD), original median, AD median, ratio:',4),
 'timing_ranges':rows(text,'TIMING ranges original/AD:',4)}
def check(data,precision):
 for key,count in [('force',3),('trajectory',3),('reverse',3),('original_reverse',3),('ratios',1),('timing',4),('timing_ranges',4)]:
  assert len(data[key])==count,(key,data[key])
  assert all(math.isfinite(x) for row in data[key] for x in row),key
 if precision=='fp64':
  assert max(x[1] for x in data['force'])<1e-12
  assert max(x[4] for x in data['trajectory'])<1e-9
  assert max(x[1] for x in data['reverse']+data['original_reverse'])<1e-9
 assert all(3<x<5 for x in data['ratios'][0])
if __name__=='__main__':
 data=parse(sys.argv[1]);check(data,sys.argv[2])
 print('PASS HMC precision-specific gates:',sys.argv[2])
 if len(sys.argv)>3:Path(sys.argv[3]).write_text(json.dumps(data,indent=2)+'\n')
