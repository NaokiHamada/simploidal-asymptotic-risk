import subprocess
from pathlib import Path
import sys

p=Path("docs/advanced/finite_design_risk.rst")
def git(*args):
    return subprocess.check_output(["git",*args])
stage=git("show",":2:"+p.as_posix())
other=git("show","CHERRY_PICK_HEAD:"+p.as_posix())
heading=(".. prf:corollary:: "+sys.argv[1]+"\n").encode()
end=b".. prf:corollary:: Certifying heterogeneous cover labels on tight crossing edges"
target=b".. prf:corollary:: A harmonic bound for bounded paid leaf relief"
lo=other.index(heading)
hi=other.index(end,lo)
snippet=other[lo:hi]
assert snippet.count(b".. prf:corollary:: ")==1
assert stage.count(target)==1
if len(sys.argv)>2 and sys.argv[2]=="cap-clarification":
    old=b"   Use finite reciprocal integer off-diagonal capacities\n   on a simple support, nonnegative integer clone margins\n"
    new=b"   Use finite nonnegative integer off-diagonal capacities\n   with :math:`C_{uv}=C_{vu}` on a simple support,\n   nonnegative integer clone margins\n"
    assert stage.count(old)==1 and new in other
    stage=stage.replace(old,new)
p.write_bytes(stage.replace(target,snippet+target))
