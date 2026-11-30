"""Independent 160-digit Householder QR checks of the highest-impact fits."""
import sys
sys.dont_write_bytecode = True
import json
from pathlib import Path
import mpmath as mp

HERE = Path(__file__).resolve().parent
PROD = HERE.parent / 'production'
sys.path.insert(0, str(PROD))
import extraction as ex
from thermal import arb, astr, ctx

mp.mp.dps = 160
ctx.dps = 160
all_results = json.loads((HERE / 'results.json').read_text())['results']
truncation = json.loads((HERE / 'truncation_check.json').read_text())
checks = []
for key in ('exp_axis_0.3', 'delayed_diagonal_0.05', 't3_axis_0.3'):
    rows = ex.read_rows(PROD / 'data' / (key + '.jsonl'))
    rows = [r for r in rows if mp.mpf(r['theta']) <= mp.mpf('.06') * (1+mp.mpf('1e-70'))
            and mp.mpf(r['theta']) >= mp.mpf('.001') * (1-mp.mpf('1e-70'))]
    for ch in ('F', 'S'):
        for variant in ('34', '234', 'p25_logstop10'):
            ref = (next(r for r in truncation if r['key'] == key and r['channel'] == ch)
                   if variant == 'p25_logstop10' else
                   next(r for r in all_results if r['key'] == key and r['channel'] == ch and r['variant'] == variant))
            terms = ref['terms']
            ts = [mp.mpf(r['theta']) for r in rows]
            t0 = max(ts)
            raw = [[(t/t0)**n * mp.log(t)**l for n, l in terms] for t in ts]
            scales = [mp.sqrt(mp.fsum(row[j]**2 for row in raw)) for j in range(len(terms))]
            mat = mp.matrix([[row[j]/scales[j] for j in range(len(terms))] for row in raw])
            # RN values share the verified production formula; matrix assembly,
            # Householder QR, back substitution and weight calculation are independent.
            y = mp.matrix([mp.mpf(r[ch]) - mp.mpf(astr(ex.rn(arb(r['theta']))[0 if ch == 'F' else 1], 155)) for r in rows])
            q, rr = mp.qr(mat)
            n = len(terms)
            qthin, rtri = q[:, :n], rr[:n, :]
            solution = mp.lu_solve(rtri, qthin.T * y)
            coeff = [solution[j]/scales[j]/t0**terms[j][0] for j in range(n)]
            coefficient_checks = []
            for entry in ref['early'] + [{'power': 5 if ch == 'F' else 4, 'coefficient': ref['coefficients'][terms.index([5 if ch == 'F' else 4, 1])], 'L1_gain': None}]:
                j = terms.index([entry['power'], 1])
                rel = abs(coeff[j] - mp.mpf(entry['coefficient'])) / max(abs(coeff[j]), mp.mpf('1e-100'))
                unit = mp.matrix(n, 1)
                unit[j] = 1 / scales[j] / t0**terms[j][0]
                weights = qthin * mp.lu_solve(rtri.T, unit)
                gain = mp.fsum(abs(x) for x in weights)
                if entry['L1_gain'] is None:
                    gain /= 1 if ch == 'F' else 10 * mp.pi
                    stored_gain = mp.mpf(ref['L1_noise_gain'])
                    gain_tol = mp.mpf('1e-23')
                else:
                    stored_gain = mp.mpf(entry['L1_gain'])
                    gain_tol = mp.mpf('1e-38')
                gain_rel = abs(gain/stored_gain-1)
                coefficient_checks.append({'power': entry['power'], 'coefficient_QR': mp.nstr(coeff[j], 80),
                                           'coefficient_relative_difference': mp.nstr(rel, 20),
                                           'gain_relative_difference': mp.nstr(gain_rel, 20),
                                           'pass': bool(rel < mp.mpf('1e-55') and gain_rel < gain_tol)})
            residual = mat * solution - y
            rms = mp.sqrt(mp.fsum(v*v for v in residual)/len(rows))
            rms_rel = abs(rms/mp.mpf(ref['rms'])-1)
            factorization_error = max(abs(v) for v in mat-qthin*rtri)
            rank = sum(rtri[j,j] != 0 for j in range(n))
            check = {'key': key, 'channel': ch, 'variant': variant, 'precision': mp.mp.dps,
                     'rows': len(rows), 'columns': n, 'QR_rank': rank,
                     'min_abs_R_diagonal': mp.nstr(min(abs(rtri[j,j]) for j in range(n)), 30),
                     'QR_factorization_max_error': mp.nstr(factorization_error, 20),
                     'rms_relative_difference': mp.nstr(rms_rel, 20),
                     'coefficient_checks': coefficient_checks,
                     'pass': all(x['pass'] for x in coefficient_checks) and rank == n
                             and rms_rel < mp.mpf('1e-23') and factorization_error < mp.mpf('1e-140')}
            checks.append(check)
            print(key, ch, variant, 'QR', check['pass'], flush=True)

(HERE / 'verification.json').write_text(json.dumps({'checks': checks, 'all_passed': all(r['pass'] for r in checks)}, indent=2)+'\n')
assert len(checks) == 18 and all(r['pass'] for r in checks)
