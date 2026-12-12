from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from adversary_Vreg import score
for t in ('type1','type2','base','marked','receiver'):
    print(t,*(min(score(i,k-i,t)*1000//1 for k in range(s,s+20) if k or t!='receiver'
                  for i in range(k+1) if t!='type1' or k-i<=3) for s in range(0,100,20)))
