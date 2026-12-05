import subprocess
from pathlib import Path
p=Path("docs/advanced/finite_design_risk.rst")
def git(*args):
    return subprocess.check_output(["git",*args])
source=git("show","dee7af9d4b69fd1a1fa617500971407c41b46419:"+p.as_posix())
base=git("show","1e5faaa9356708beaffa7ef252d5d2b6ad6eb513:"+p.as_posix())
first=b".. prf:corollary:: Tighter directional layers in balanced transport blocks"
marker=b".. prf:corollary:: A harmonic bound for bounded paid leaf relief"
start=source.index(first)
theorem=source[start:source.index(marker,start)]
assert p.read_bytes()==base.replace(marker,theorem+marker)
assert git("rev-list","--count","1e5faaa9356708beaffa7ef252d5d2b6ad6eb513..HEAD").strip()==b"1"
print("New theorem is byte-identical to dee7; 1e5faaa is unchanged outside insertion.")
