
from fractions import Fraction as F
from time import perf_counter
from subprocess import check_output
import sys,types
from tools.risk_research import overlapping_chart_budgets as head
sha='79465e0a6e8f1a5adb8469e9c80ee71cca324473'
base=types.ModuleType('tools.risk_research._real_plateau_794');sys.modules[base.__name__]=base
exec(check_output(['git','show',sha+':tools/risk_research/overlapping_chart_budgets.py']),base.__dict__)
N=int(sys.argv[1]) if len(sys.argv)>1 else 32768
A=(1<<N)-1; D=1<<N
epsilon=F(1,A); avail=1-epsilon
h=F(1,1<<50); delta=h/8
center=F(1,2)
b_high=center-h-F(1,D)
a=tuple(map(F,(3,15,10,1))); b=tuple(map(F,(1,10,15,3))); zero=(F(0),)*4
rows=(a,tuple((1+delta)*v for v in b),b,tuple(F(3,4)*v for v in b),zero)
lo=(F(0),)*4+(epsilon,)
hi=(F(3,4),b_high,2*h,F(1,4),epsilon)
n=64; expected=(2*n,5*n,5*n,2*n)
target=14*(avail+delta*b_high)/(2*n)
both=[]
for label,m in [('794',base),('3e29',head)]:
 m._CHART_FAMILY_FRONTIER_BIT_BUDGET=4096
 trace=[]
 f=m._chart_family_grid_total if label=='794' else m._chart_family_grid_mean_total
 if label=='794':
  def checked(ks,available,grid):
   ks=tuple(ks); t=perf_counter(); result=f(iter(ks),available,grid)
   trace.append((len(ks),sum(k.reflected for k in ks),result,round(perf_counter()-t,6)))
   return result
  m._chart_family_grid_total=checked
 else:
  def checked(ks,i,j,available,grid):
   t=perf_counter(); result=f(ks,i,j,available,grid)
   trace.append((j-i,sum(k.reflected for k in ks[i:j]),result,round(perf_counter()-t,6)))
   return result
  m._chart_family_grid_mean_total=checked
 try: m._two_chart_family_frontier(rows,lo,hi)
 except m._ChartFamilyExpansionLimit as e:
  search=e.search
  print(label,'frontier',len(search.knots),flush=True)
 else: raise AssertionError('frontier should expand')
 current=tuple(m._chart_family_candidate_cuts(search,[1]*4,sum(expected)))
 print(label,'cuts',len(current),'grid',trace,flush=True)
 both.append(current)
 trace.clear()
 t=perf_counter(); result=m.minimum_chart_box_profile_counts(rows,[1]*4,lo,hi,target,sum(expected)-4)
 print(label,'public',result,'grid',trace,'seconds',round(perf_counter()-t,6),flush=True)
 assert result==expected
print('identical cuts',both[0]==both[1],flush=True)
