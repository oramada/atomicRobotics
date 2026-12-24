import sys, json, re
from pathlib import Path

BASE = Path('runs/T012/a001/evidence/upstream')
idx = json.loads((BASE/'upstream_index.json').read_text())

def lookup(key):
    hits = [u for u, r in idx.items() if r.get('status') == 200 and key.lower() in u.lower()]
    if not hits:
        # also search txt dir names or src names
        raise SystemExit(f'No URL containing {key!r}. Sample: {list(idx.keys())[:5]}')
    return hits

def show(u, pattern=None, ctx=2, maxhits=25, start=0, end=None):
    r = idx[u]
    p = Path(r['path'])
    lines = p.read_text(encoding='utf-8', errors='ignore').splitlines()
    print(f'=== URL: {u}\n=== Local: {p} ({len(lines)} lines)')
    if pattern is None:
        for i in range(max(start,0), min(end or len(lines), len(lines))):
            print(f'{i+1}: {lines[i][:240]}')
        return
    rx = re.compile(pattern, re.I)
    shown = 0
    last = -10
    for i, l in enumerate(lines):
        if i < start or (end and i > end): continue
        if rx.search(l):
            if shown >= maxhits:
                print('... (maxhits reached)')
                break
            s = max(0, i-ctx)
            e = min(len(lines), i+ctx+1)
            if s <= last:
                s = last + 1
            for j in range(s, e):
                print(f'{j+1}: {lines[j][:240]}')
            print('---')
            last = e - 1
            shown += 1

if __name__ == '__main__':
    key = sys.argv[1]
    pat = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != '-' else None
    ctx = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    mh = int(sys.argv[4]) if len(sys.argv) > 4 else 20
    for u in lookup(key):
        show(u, pat, ctx, mh)
