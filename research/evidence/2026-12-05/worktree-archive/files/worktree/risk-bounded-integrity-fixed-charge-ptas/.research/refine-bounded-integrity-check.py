from pathlib import Path
p=Path('.research/bounded-integrity-check.py')
s=p.read_text()
s=s.replace("    cert=[]\n    for opened", "    cert=[]\n    approx=[]\n    for opened")
s=s.replace("            strongest=min(candidates)\n            assert opt<=strongest<=(1+epsilon)*opt","            approx.extend(candidates)")
s=s.replace("    else:\n        assert cert and min(z[0] for z in cert)<=opt<=min(z[1] for z in cert)\n    return opt,cert","    else:\n        assert cert and min(z[0] for z in cert)<=opt<=min(z[1] for z in cert)\n        if epsilon is not None:\n            assert opt<=min(approx)<=(1+epsilon)*opt\n    return opt,cert,(None if not approx else min(approx))")
s=s.replace("""    yield Case('parallel band split',q(1,1,4,2,4),q(1,1,4,2,4),{},dict.fromkeys((2,4),Q(4)),
        {2:Q(1),4:Q(1)},(0,1),(((2,3,4),((0,2,2),(2,3,2),(3,4,2),(4,1,2))),))""","""    interiors=[(2+3*i,3+3*i,4+3*i) for i in range(3)]
    offers=dict.fromkeys((v for a,b,c in interiors for v in (a,c)),Q(4))
    yield Case('parallel band split',q(3,3,*((4,2,4)*3)),q(3,3,*((4,2,4)*3)),{},offers,
        dict.fromkeys(offers,Q(1)),(0,1),tuple(((a,b,c),((0,a,2),(a,b,2),(b,c,2),(c,1,2))) for a,b,c in interiors))""")
s=s.replace("""q('7/3',2,2,2,2,2,1),q('7/3',2,2,2,2,2,1),{6:Q(1)},
        {2:Q(2),6:Q(0)},{2:Q('3/7')}""","""q('4/3',2,2,2,2,2,1),q('4/3',2,2,2,2,2,1),{6:Q(1)},
        {5:Q(1)},{5:Q('3/7')}""")
s=s.replace("((0,2,None),)+tuple((v,v+1,None) for v in range(2,n-1))","((0,2,None),(2,3,Q('1/2')))+tuple((v,v+1,None) for v in range(3,n-1))")
s=s.replace("    for case in examples():\n        opt, results=test_case","    expected=q(4,'3/7','1/100003',0,0,'2/3',0,0,0,0,'1/100003')\n    for i,case in enumerate(examples()):\n        opt, results, approx=test_case")
s=s.replace("        print(case.name,opt,results,flush=True)","        assert opt==(None if i==4 else expected[i]),(case.name,opt)\n        print(case.name,opt,results,'ptas',approx,flush=True)\n        if case.name=='parallel band split':\n            assert results[0][:3]==(3,4,1) and results[1][:3]==(3,4,1),results")
p.write_text(s)
