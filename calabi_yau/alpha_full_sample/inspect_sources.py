"""Read-only source inventory and compact provenance, written only beside this file."""
import hashlib
import json
from pathlib import Path
import mpmath as mp

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / 'survey'
mp.mp.dps = 80

def write(name, data):
    (ROOT / name).write_text(json.dumps(data, indent=2), encoding='utf-8')

def main():
    paths = ['cy_core.py', 'correction_survey.py', 'alpha_fold.py']
    inventory = {}
    for name in ['bicubic', 'degree18']:
        paths += [f'data/{name}_certified.json', f'data/{name}_alpha.json']
        rows = json.loads((SOURCE / f'data/{name}_certified.json').read_text())['accepted']
        selected = []
        for i, row in enumerate(rows):
            if row['branch'] != 'unaligned' or row['minimum'] != 'strict':
                continue
            charges = [mp.mpf(v) for v in row['charges']]
            assert all(v == int(v) for v in charges)
            selected.append(dict(id=f'{name}:accepted[{i}]', accepted_index=i,
                                 **{k:row[k] for k in ['charge_index','discovery_index','point','volume','h','c','Z2_over_V']},
                                 charges=[int(v) for v in charges]))
        assert len(selected) == (35 if name == 'bicubic' else 38)
        inventory[name] = selected
    paths += ['data/degree18_alpha_fold.json']
    manifest = {p: {'sha256':hashlib.sha256((SOURCE/p).read_bytes()).hexdigest(),
                    'bytes':(SOURCE/p).stat().st_size} for p in paths}
    write('inputs.json', dict(source=str(SOURCE), files=manifest, selected=inventory))
    seed = next(r for r in inventory['degree18'] if r['charge_index']==20)
    fold = json.loads((SOURCE/'data/degree18_alpha_fold.json').read_text())
    dilation = (10/mp.mpf(seed['volume']))**(mp.mpf(1)/3)
    q=seed['charges']; scaled=[q[0]*dilation**3,q[1]*dilation**2,q[2]*dilation**2,q[3],q[4]*dilation,q[5]*dilation]
    differences=[abs(mp.mpf(a)-mp.mpf(b)) for a,b in zip(scaled,fold['charges'])]
    write('fold_provenance.json',dict(source_files=['alpha_fold.py','correction_survey.py','data/degree18_certified.json','data/degree18_alpha_fold.json'],
          seed=seed,classical_target_volume=10,dilation=mp.nstr(dilation,75),
          dilation_type='continuous, noninteger',charges=fold['charges'],
          max_charge_reconstruction_error=mp.nstr(max(differences),8),
          epsilon=fold['epsilon'],fold_candidate=fold['fold_candidate'],
          last_accepted_fraction=fold['accepted'][-1]['fraction'],failed_attempts=len(fold['failed'])))
    print('Inputs: 35 bicubic + 38 degree18. Fold D=10 L='+mp.nstr(dilation,16),flush=True)

if __name__ == '__main__': main()
