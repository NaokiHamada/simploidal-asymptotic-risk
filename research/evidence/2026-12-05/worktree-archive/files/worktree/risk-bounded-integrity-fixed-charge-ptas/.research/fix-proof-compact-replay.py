from pathlib import Path
p=Path('.research/bounded-integrity-check.py')
s=p.read_text().replace("        blocks,target=make_blocks(case,opened,False)\n        compact_blocks,_=make_blocks(case,opened,True)", "        compact_blocks,target=make_blocks(case,opened,True)").replace("        if compare_column:\n            tests.append(column_lp(blocks,target))", "        if compare_column:\n            blocks,_=make_blocks(case,opened,False)\n            tests.append(column_lp(blocks,target))")
p.write_text(s)
