"""Refit the projected horizon fields in four original integer-spectrum data sets."""

import csv
import json
from pathlib import Path

import mpmath as mp


mp.mp.dps = 80
root = next(p for p in Path(__file__).resolve().parents if (p / "calabi_yau").is_dir() and (p / "finite_source").is_dir())
data = root / 'finite_source' / 'production' / 'data'
keys = ('exp_axis_0.2', 'exp_generic_0.2', 'delayed_diagonal_0.2', 'delayed_diagonal_0.05')
with (data / 'coefficients.csv').open(encoding='utf-8-sig', newline='') as file:
    thermal = {row['key']: mp.mpf(row['C_F']) for row in csv.DictReader(file)}


def fit(key, cutoff, max_power):
    design, observations = [], []
    with (data / (key + '.jsonl')).open(encoding='utf-8') as file:
        for line in file:
            point = json.loads(line)
            k = mp.mpf(point['k'])
            if k > cutoff:
                continue
            logk = mp.log(k)
            design.append([1, logk] + [k**j * logk**p for j in range(1, max_power + 1) for p in range(3)])
            observations.append(mp.mpf(point['horizon'][-1]) / k**2)
    coefficients, _ = mp.qr_solve(mp.matrix(design), mp.matrix(observations))
    return len(design), coefficients[1]


print('model, points, D_h, -D_h^2/C_F-1, alternate fit deviation in D_h')
for key in keys:
    count, horizon = fit(key, mp.mpf('0.025'), 4)
    _, alternate = fit(key, mp.mpf('0.022'), 3)
    mismatch = -(horizon**2) / thermal[key] - 1
    print(key, count, mp.nstr(horizon, 14), mp.nstr(mismatch, 6), mp.nstr(alternate - horizon, 5))
    assert count == 33 and abs(mismatch) < mp.mpf('1.5e-8')
