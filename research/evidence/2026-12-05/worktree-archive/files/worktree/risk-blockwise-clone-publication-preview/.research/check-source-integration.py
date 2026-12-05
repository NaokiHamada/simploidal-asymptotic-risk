import subprocess
from pathlib import Path

p=Path("docs/advanced/finite_design_risk.rst")
def git(*args):
    return subprocess.check_output(["git",*args])
base=git("show","48a26634ff63f3b94737175c428e929ca1706537:"+p.as_posix())
source=git("show","1804ece5408fab239687e8c17f860b94320a76be:"+p.as_posix())
work=p.read_bytes()
first=b".. prf:corollary:: One unit of clone imbalance across a bipartite block"
source_end=b".. prf:corollary:: Certifying heterogeneous cover labels on tight crossing edges"
target_end=b".. prf:corollary:: A harmonic bound for bounded paid leaf relief"
i=source.index(first)
block=source[i:source.index(source_end,i)]
assert block.count(b".. prf:corollary:: ")==7
assert base.count(target_end)==1
assert work==base.replace(target_end,block+target_end)
assert git("rev-list","--count","48a26634ff63f3b94737175c428e929ca1706537..HEAD").strip()==b"7"
print("Seven source proofs byte-identical to corrected source; original 48a document byte-identical outside the insertion.")
