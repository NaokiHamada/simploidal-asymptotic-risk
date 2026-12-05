from pathlib import Path
p=Path('.research/bounded-integrity-check.py')
s=p.read_text()
i=s.index("    n=23\n")
s=s[:i]+"""    yield Case('directed sharp rank with three mixed modes',q(2,2,2,2,2,1),q(2,2,2,2,2,1),{},
        dict.fromkeys((2,3,4),Q(2)),dict.fromkeys((2,3,4),Q(1)),(0,1),
        (((2,),((0,2,None),(2,1,None))),((3,),((1,3,None),(3,0,None))),
          ((4,),((0,4,None),(4,0,None))),((5,),((1,5,None),(5,1,None)))),False)
"""+s[i:]
s=s.replace("q(4,'3/7','1/100003',0,0,'2/3',0,0,0,0,'1/100003')","q(4,'3/7','1/100003',0,0,'2/3',0,0,0,0,3,'1/100003')")
s=s.replace("        if case.name=='directed sharp rank three':","        if case.name=='directed sharp rank with three mixed modes':\n            assert results[0][:3]==(Q('3/2'),3,3) and results[1][:3]==(Q('3/2'),3,3),results\n        if case.name=='directed sharp rank three':")
p.write_text(s)
