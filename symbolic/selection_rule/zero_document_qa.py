"""Repair and validate inline math delimiters in the zero-mode appendix only."""
from pathlib import Path
import re,json
root=Path(__file__).resolve().parent
p=root/'ZERO_MODES.md'
src=p.read_text(encoding='utf-8')
out=[]; indis=False; incode=False; repaired=0
for line in src.splitlines(keepends=True):
    if line.startswith(chr(96)*3):
        incode=not incode
    if line.strip()==r'\[':
        indis=True
    if indis or incode:
        out.append(line)
        if line.strip()==r'\]': indis=False
        continue
    protected=[]
    def protect(m):
        protected.append(m.group())
        return f'@@MATH{len(protected)-1}@@'
    line=re.sub(r'\\\(.*?\\\)',protect,line)
    stack=[]; replacements=[]
    for i,ch in enumerate(line):
        if ch=='(':
            stack.append(i)
        elif ch==')' and stack:
            j=stack.pop()
            if stack: continue
            body=line[j+1:i].removesuffix('\\')
            if body.startswith('http') or re.fullmatch(r'\d+',body): continue
            math=(any(t in body for t in ['\\','^','_','=','>','<'])
                  or body in ['h','a','B','V','D','G','n-1','(h,t,b)'])
            if math:
                replacements.append((j,i+1,r'\('+body+r'\)'))
    for a,b,repl in reversed(replacements):
        line=line[:a]+repl+line[b:]
        repaired+=1
    for i,original in enumerate(protected):
        line=line.replace(f'@@MATH{i}@@',original)
    out.append(line)
src=''.join(out)
p.write_text(src,encoding='utf-8')
record={'file':p.name,'repaired':repaired,'inline_open':src.count(r'\('),
        'inline_close':src.count(r'\)'),'display_open':src.count(r'\['),
        'display_close':src.count(r'\]')}
assert record['inline_open']==record['inline_close'],record
assert record['display_open']==record['display_close'],record
(root/'zero_document_qa.json').write_text(json.dumps(record,indent=2))
print(record)
