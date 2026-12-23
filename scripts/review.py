"""Recompute published diagnostic summaries from the review snapshot, without writes."""
import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def verify_snapshot():
    entries = (ROOT / 'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines()
    if not entries:
        raise ValueError('Empty evidence manifest')
    for line in entries:
        expected, name = line.split(maxsplit=1)
        with (ROOT / name).open('rb') as stream:
            actual = hashlib.file_digest(stream, 'sha256').hexdigest()
        if actual != expected:
            raise ValueError(f'Changed review artifact: {name}')
    print(f'Integrity: {len(entries)} files match the review snapshot')


def compare(path, fields, count):
    worst = 0.0
    rows = 0
    with (ROOT / path).open(encoding='utf-8', newline='') as stream:
        for rows, row in enumerate(csv.DictReader(stream), 1):
            left, right = (float(row[key]) for key in fields)
            error = abs(left - right)
            tolerance = float(row['tolerance'])
            if not math.isfinite(tolerance) or not error <= tolerance:
                raise ValueError(f'{path}:{rows + 1}: {error} exceeds {tolerance}')
            worst = max(worst, error)
    if rows != count:
        raise ValueError(f'{path}: expected {count} comparisons, found {rows}')
    print(f'{path}: {rows} within tolerance, max absolute difference {worst:.4g}')


def check_turns():
    attempt = ROOT / 'runs/T003/a002'
    config = json.loads((attempt / 'params/t003_params.json').read_text())['stage2']
    eps = config['dead_zone']
    rising = []
    for n in config['steps']:
        with (attempt / f'data/long_A_N{n}.csv').open(newline='', encoding='utf-8') as stream:
            rows = csv.DictReader(stream)
            q, energy = [], []
            for i, row in enumerate(rows):
                distance, total = float(row['q']), float(row['E'])
                if int(row['step']) != i or not (math.isfinite(distance) and math.isfinite(total)):
                    raise ValueError(f'Invalid trajectory at N={n}, step {i}')
                q.append(distance)
                energy.append(total)
        if len(q) != n + 1:
            raise ValueError(f'Incomplete trajectory: N={n}')
        outer = [energy[i] for i in range(1, n)
                 if q[i] > 1 and q[i - 1] <= q[i] >= q[i + 1]]
        if len(outer) < 8:
            raise ValueError(f'Insufficient outer turns: N={n}')
        if all(b - a > eps for a, b in zip(outer[:6], outer[1:7])):
            rising.append(n)
        fall = next((i + 1 for i in range(7, len(outer)) if outer[i - 1] - outer[i] > eps), None)
        peak = max(abs(e - energy[0]) for e in energy) / abs(energy[0])
        print(f'N={n}: peak |E-E0|/|E0|={peak:.4%}, first outer fall after turn 7: {fall}')
        if n == 12800 and fall != 12:
            raise ValueError('T003 reference fall not reproduced')
    if rising != [12800]:
        raise ValueError(f'Unexpected first-seven outer energy rise: {rising}')
    print(f'First seven outer-turn energies strictly rising: {rising}')


if __name__ == '__main__':
    verify_snapshot()
    compare('runs/T001/a001/data/fd_case_errors.csv', ('analytic', 'numeric'), 72)
    compare('runs/T002/a003/data/stage1_scalar_compare.csv', ('value', 'reference'), 230)
    check_turns()
