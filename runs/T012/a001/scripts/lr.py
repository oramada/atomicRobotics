import sys, json, subprocess, datetime
from pathlib import Path

LOG = Path(__file__).resolve().parents[1] / 'logs' / 'ledger_receipts.jsonl'

def add(task, kind, text):
    text = ' '.join(str(text).split())
    if len(text) > 3900:
        raise ValueError(f'ledger text too long ({len(text)})')
    r = subprocess.run([sys.executable, 'ledger.py', 'add', 'WB', task, kind, text],
                       cwd=Path(__file__).resolve().parents[3].parent if False else Path('E:/张志远自我提升/论文'),
                       capture_output=True, text=True, timeout=60)
    out = r.stdout.strip()
    rec = {'ts': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'task': task, 'kind': kind, 'rc': r.returncode, 'out': out, 'text': text}
    with LOG.open('a', encoding='utf-8') as f:
        f.write(json.dumps(rec, ensure_ascii=False) + '\n')
    if r.returncode != 0 or not out.startswith('OK E'):
        raise SystemExit(f'LEDGER WRITE FAILED rc={r.returncode} out={out} err={r.stderr}')
    print(out)

if __name__ == '__main__':
    add(sys.argv[1], sys.argv[2], sys.argv[3])
