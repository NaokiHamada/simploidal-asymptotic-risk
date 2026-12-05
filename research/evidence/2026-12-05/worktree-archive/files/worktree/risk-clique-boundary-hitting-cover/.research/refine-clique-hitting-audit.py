from pathlib import Path
p=Path('.research/clique-hitting-exact-audit.py')
s=p.read_text()
s=s.replace("""    nodes=sum(r**depth for depth in range(k+1))
    return nodes+(nodes-1)*(m+1)""","""    return 1+r*(m+1+cap_search(m,r,k-1))""")
s=s.replace("    for offset in range(shore):\n        for width", """    if which=='cycle':
        left_gap={3*j:(j,(j+1)%5,j) for j in range(5)}
        right_gap={3*j+1:(j,(j+1)%5,j) for j in range(5)}
    for offset in range(shore):
        for width""")
s=s.replace("which in ('left','both')","which in ('left','both','cycle')").replace("which in ('right','both')","which in ('right','both','cycle')")
s=s.replace("""    for name,edges in (('triangle-packing-gap',no_common),('greedy-order-gap',poor_greedy),('rank-four-gap',rank4)):""","""    rank4_depth_two=list(combinations(range(6),4))
    fixtures=(('triangle-packing-gap',no_common),('greedy-order-gap',poor_greedy),
               ('rank-four-gap',rank4),('full-rank-four-depth-two',rank4_depth_two))
    for name,edges in fixtures:""")
s=s.replace("            for mode in ('none','left','right','both'):","            for mode in ('none','left','right','both','cycle'):")
p.write_text(s)
