"""Windows: one locked Markdown writer, local clients send JSON bytes only."""
import datetime as dt
import hashlib
import json
import msvcrt
import os
from pathlib import Path
import re
import sys
import _winapi
from multiprocessing.connection import Client, Listener

ROOT = Path(__file__).resolve().parent
FILE = ROOT / 'LEDGER.md'
PIPE = r'\\.\pipe\atomic-ledger-' + hashlib.sha256(str(ROOT).lower().encode()).hexdigest()[:20]


def record(data):
    actor, task, kind, text = json.loads(data)
    if not all(re.fullmatch('[A-Za-z0-9_-]{1,40}', x) for x in (actor, task, kind)):
        raise ValueError('Invalid actor, task or event')
    if not text.strip() or not text.isprintable() or len(text) > 4000:
        raise ValueError('Use one printable line, 1 to 4000 characters')
    stamp = dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
    return f'{stamp} | {actor} | {task} | {kind} | {text}'


def serve():
    # FILE_APPEND_DATA, FILE_SHARE_READ, OPEN_EXISTING: never recreate lost history.
    handle = _winapi.CreateFile(str(FILE), 4, 1, 0, 3, 0, 0)
    fd = msvcrt.open_osfhandle(handle, os.O_WRONLY | os.O_BINARY)
    with os.fdopen(fd, 'wb', buffering=0) as out, Listener(PIPE, family='AF_PIPE') as server:
        with FILE.open('rb') as source:
            digest = hashlib.sha256()
            count = 0
            for line in source:
                if not line.endswith(b'\n'):
                    raise SystemExit('Incomplete ledger line: review before resuming')
                digest.update(line)
                if line.startswith(b'- E'):
                    count += 1
        print('READY', count, digest.hexdigest(), flush=True)
        while True:
            with server.accept() as conn:
                try:
                    if not conn.poll(5):
                        continue
                    msg = record(conn.recv_bytes(32768))
                except (ValueError, TypeError, AttributeError, EOFError, OSError):
                    continue
                event = f'E{count+1:06}'
                line = f'- {event} | {msg}\n'.encode('utf-8')
                if out.write(line) != len(line):
                    raise OSError('Incomplete append')
                os.fsync(out.fileno())
                digest.update(line)
                count += 1
                receipt = f'OK {event} {digest.hexdigest()}'
                print(receipt, flush=True)
                try:
                    conn.send_bytes(receipt.encode())
                except OSError:
                    print('Receipt undelivered: check ledger before retry', flush=True)


def main(args):
    if args == ['serve']:
        serve()
    elif len(args) == 5 and args[0] == 'add':
        data = json.dumps(args[1:], ensure_ascii=False).encode()
        record(data)
        with Client(PIPE, family='AF_PIPE') as conn:
            conn.send_bytes(data)
            print(conn.recv_bytes(128).decode())
    else:
        raise SystemExit('ledger.py serve | ledger.py add ACTOR TASK EVENT "message"')


if __name__ == '__main__':
    try:
        main(sys.argv[1:])
    except KeyboardInterrupt:
        pass
