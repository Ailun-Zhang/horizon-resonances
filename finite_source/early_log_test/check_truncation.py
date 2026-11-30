"""Targeted, equal-column-count test of omitted subleading logarithms."""
import sys
sys.dont_write_bytecode = True
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_earlylog as task

results = []
for key in ('exp_axis_0.3', 'delayed_diagonal_0.05', 't3_axis_0.3'):
    rows = task.ex.read_rows(task.PROD / 'data' / (key+'.jsonl'))
    for channel in ('F', 'S'):
        # Replace the top two analytic powers by the next two subleading-log
        # columns: same 42 rows and same 40/39 columns as requested variant 234.
        r = task.fit_two_df(rows, 25, '0.06', channel=channel, logstop=10,
                            extra_terms=task.VARIANTS['234'])
        r.update(key=key)
        r.update(task.extra_diagnostics(task.selected(rows), r))
        results.append(r)
        print(key, channel, [(e['power'], e['coefficient'][:14], e['abs_over_conditional_floor'][:12]) for e in r['early']], flush=True)

(HERE / 'truncation_check.json').write_text(json.dumps(results, indent=2)+'\n')
