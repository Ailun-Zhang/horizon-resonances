"""Final read-back and hash inventory."""
import hashlib
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def read(n):return json.loads((ROOT/n).read_text(encoding='utf-8'))
rows=read('all_results.json')['records'];summary=read('summary.json')
assert len(rows)==146 and len({r['case_id'] for r in rows})==146
assert all(r['corrected'] is not None and float(r['last_s'])==1 for r in rows)
assert sum(r['status']=='survived' for r in rows)==145
assert sum(r['status']=='lost_strict_minimum' for r in rows)==1
assert all(r['fold'] is None for r in rows)
assert [(s['model'],s['threshold'],s['survived'],s['total']) for s in summary['summary']]==[
 ('bicubic',100,35,35),('bicubic',1000,35,35),('degree18',100,37,38),('degree18',1000,38,38)]
for f in ['verification.json','benchmark.json','sensitivity_checks.json','wolfram_endpoints.json']:
    assert read(f)['status']=='PASS',f
inputs=read('inputs.json');src=ROOT.parent/'survey'  # relocated; inputs['source'] records the survey folder
for f,metadata in inputs['files'].items():
    assert hashlib.sha256((src/f).read_bytes()).hexdigest()==metadata['sha256']
report=(ROOT/'REPORT.md').read_text(encoding='utf-8')
assert '\\\\' not in report,'Accidentally doubled LaTeX escapes'
assert '37/38' in report and 'transcritical' in report and '7,456' in report
assert len(report)>5000
for line in report.splitlines():
    if line.startswith('|'):assert line.count('|') in {5,9},'Malformed Markdown table'
assert report.count(chr(92)+'(')==report.count(chr(92)+')')
assert report.count(chr(92)+'[')==report.count(chr(92)+']')
paths=[p for p in ROOT.iterdir() if p.is_file() and p.name not in {'artifact_manifest.json','final_qa.json'}]
manifest={p.name:dict(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted(paths)}
(ROOT/'artifact_manifest.json').write_text(json.dumps(dict(files=manifest,excluded=['artifact_manifest.json (self)','final_qa.json (records this verification)']),indent=2),encoding='utf-8')
for name,record in manifest.items():
    assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==record['sha256']
out=dict(status='PASS',cases=146,endpoints=146,strict_survivors=145,stability_exchanges=1,fullsample_folds=0,
         report_sha256=manifest['REPORT.md']['sha256'],manifest_files=len(manifest),
         original_source_hashes_unchanged=True,report_read_back=True,
         canonical_trace_nodes=read('verification.json')['total_nodes'])
(ROOT/'final_qa.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(json.dumps(out,indent=2))
