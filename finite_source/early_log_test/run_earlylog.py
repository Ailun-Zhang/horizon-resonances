"""Read-only production imports; all outputs are local. Run with python.exe -I."""
import sys
sys.dont_write_bytecode = True
import csv
import hashlib
import inspect
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROD = HERE.parent / 'production'
sys.path.insert(0, str(PROD))
import extraction as ex
from thermal import arb, arb_mat, ctx, powi, astr

VARIANTS = {'primary': [], '34': [(3, 1), (4, 1)],
            '234': [(2, 1), (3, 1), (4, 1)]}

# Preserve the production implementation verbatim except its sample-count guard.
# A 42 x 40 full-column-rank fit is overdetermined but has only two residual d.f.
source = inspect.getsource(ex.fit)
guard = 'if len(rows)<len(terms)+3:return None'
assert source.count(guard) == 1
relaxed_namespace = dict(vars(ex))
exec(source.replace(guard, 'if len(rows)<=len(terms):return None'), relaxed_namespace)
fit_two_df = relaxed_namespace['fit']


def selected(rows):
    return [r for r in rows if
            arb(r['theta']).mid() <= arb('0.06') * (1 + arb('1e-70')) and
            arb(r['theta']).mid() >= arb('0.001') * (1 - arb('1e-70'))]


def design(rows, terms):
    ts = [arb(r['theta']) for r in rows]
    t0 = max(ts)
    raw = [[powi(t / t0, n) * powi(t.log(), l) for n, l in terms] for t in ts]
    scale = [sum(powi(row[j], 2) for row in raw).sqrt() for j in range(len(terms))]
    matrix = arb_mat([[row[j] / scale[j] for j in range(len(terms))] for row in raw])
    return ts, t0, scale, matrix


def extra_diagnostics(rows, result):
    terms = [tuple(t) for t in result['terms']]
    ts, t0, scale, mat = design(rows, terms)
    indices = [terms.index((n if result['channel'] == 'F' else n-1, l))
               for n, l in result['extra_terms']]
    # Also recompute the primary coefficient gain to verify the normalization.
    lead = terms.index((5 if result['channel'] == 'F' else 4, 1))
    all_indices = indices + [lead]
    units = arb_mat(len(terms), len(all_indices))
    for k, j in enumerate(all_indices):
        units[j, k] = 1 / scale[j] / powi(t0, terms[j][0])
    weights = mat * ((mat.transpose() * mat).solve(units, algorithm='approx'))
    gains = [sum(abs(weights[i, k]).mid() for i in range(len(rows)))
             for k in range(len(all_indices))]
    # Check coefficient response to every design column. This is a numerical
    # left-inverse check; independent QR below checks rank and conditioning.
    identity_error = (mat.transpose() * weights) - units
    max_left_inverse_relative = max(
        abs(identity_error[i, k]).mid() / max(abs(units[all_indices[k], k]).mid(), arb(1))
        for i in range(len(terms)) for k in range(len(all_indices)))
    lead_gain = gains[-1] / (10 * arb.pi() if result['channel'] == 'S' else 1)
    gain_agreement = abs(lead_gain / arb(result['L1_noise_gain']) - 1).mid()
    assert gain_agreement < arb('1e-23')
    assert max_left_inverse_relative < arb('1e-60')
    low_analytic = [abs(arb(c)).mid() for (n, l), c in zip(terms, result['coefficients'])
                    if l == 0 and n <= (5 if result['channel'] == 'F' else 4)]
    scale_low = max(low_analytic)
    early = []
    for j, gain in zip(indices, gains):
        coefficient = arb(result['coefficients'][j])
        floor = gain * arb('1e-48')
        early.append({'power': terms[j][0], 'coefficient': astr(coefficient, 65),
                      'L1_gain': astr(gain, 40),
                      'conditional_floor_1e48': astr(floor, 40),
                      'abs_over_low_analytic_scale': astr(abs(coefficient) / scale_low, 40),
                      'abs_over_conditional_floor': astr(abs(coefficient) / floor, 40),
                      'within_conditional_floor': bool(abs(coefficient) <= floor),
                      'F_equivalent': astr(coefficient if result['channel'] == 'F' else
                                          -coefficient / (2 * arb.pi() * (terms[j][0]+1)), 65)})
    return {'early': early, 'low_analytic_scale': astr(scale_low, 50),
            'left_inverse_relative_residual': astr(max_left_inverse_relative, 30),
            'lead_gain_relative_agreement': astr(gain_agreement, 30)}


def main():
    ctx.dps = 160
    with (PROD / 'data' / 'coefficients.csv').open(newline='') as f:
        sources = list(csv.DictReader(f))
    assert len(sources) == 22
    paths = [PROD / 'extraction.py', PROD / 'thermal.py', PROD / 'data' / 'coefficients.csv']
    paths += [PROD / 'data' / (r['key'] + '.jsonl') for r in sources]
    before = {str(p.relative_to(PROD)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    results = []
    started = time.perf_counter()
    for s in sources:
        rows = ex.read_rows(PROD / 'data' / (s['key'] + '.jsonl'))
        chosen = selected(rows)
        assert len(rows) == 48 and len(chosen) == 42
        for channel in ('F', 'S'):
            primary = None
            for variant, extras in VARIANTS.items():
                r = ex.fit(rows, 27, '0.06', channel=channel, logstop=9, extra_terms=extras)
                relaxed = r is None
                if relaxed:
                    assert channel == 'F' and variant == '234'
                    r = fit_two_df(rows, 27, '0.06', channel=channel, logstop=9, extra_terms=extras)
                assert r and r['points'] == 42
                r.update(key=s['key'], model=s['model'], variant=variant,
                         relaxed_guard=relaxed, residual_df=r['points']-r['columns'])
                baseline = arb(s['C_F'] if channel == 'F' else s['C_from_S'])
                if variant == 'primary':
                    assert r['C_equivalent'] == s['C_F' if channel == 'F' else 'C_from_S']
                    primary = r
                r['delta_C_own_primary'] = astr(arb(r['C_equivalent']) - baseline, 60)
                r['relative_delta_C_own_primary'] = astr(
                    abs(arb(r['C_equivalent']) - baseline) / abs(baseline), 40)
                r['delta_C_F_primary'] = astr(arb(r['C_equivalent']) - arb(s['C_F']), 60)
                r['relative_delta_C_F_primary'] = astr(
                    abs(arb(r['C_equivalent']) - arb(s['C_F'])) / abs(arb(s['C_F'])), 40)
                r['production_C_F'] = s['C_F']
                r['production_C_from_S'] = s['C_from_S']
                r['production_error_estimate'] = s['error_estimate']
                r['rms_ratio_to_primary'] = astr(arb(r['rms']) / arb(primary['rms']), 30)
                r.update(extra_diagnostics(chosen, r))
                results.append(r)
        print(s['key'], '6 fits complete', flush=True)
    after = {str(p.relative_to(PROD)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    assert before == after
    payload = {'precision_decimal_digits': ctx.dps, 'source_count': len(sources),
               'fit_count': len(results), 'elapsed_seconds': time.perf_counter()-started,
               'input_sha256_before': before, 'input_sha256_after': after,
               'inputs_unchanged': before == after, 'results': results}
    (HERE / 'results.json').write_text(json.dumps(payload, indent=2)+'\n', encoding='utf-8')
    flat = []
    for r in results:
        if r['variant'] == 'primary':
            continue
        row = {k: r[k] for k in ['key','channel','variant','points','columns','residual_df',
               'C_equivalent','production_C_F','delta_C_F_primary','relative_delta_C_F_primary',
               'delta_C_own_primary','relative_delta_C_own_primary','rms','max_residual',
               'L1_noise_gain','low_analytic_scale']}
        for item in r['early']:
            for k, value in item.items():
                if k != 'power':
                    row[f'early_{item["power"]}_{k}'] = value
        flat.append(row)
    fields = list(dict.fromkeys(k for r in flat for k in r))
    with (HERE / 'earlylog_coefficients.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(flat)
    print('DONE', len(results), 'fits in', payload['elapsed_seconds'], 'seconds', flush=True)


if __name__ == '__main__':
    main()
