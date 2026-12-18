"""Retrieve the six pinned acquisition files; verify size and SHA-256.

Requires experiments/results/mtbls1311/input_manifest.json from the first verified
download. Partial downloads and all outputs remain under the artifact prefix.
"""
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path('/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109')


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()


def retrieve(record):
    target = ROOT / 'inputs' / record['url'].rsplit('/', 1)[-1]
    if target.exists():
        assert target.stat().st_size == record['bytes'] and digest(target) == record['sha256'], target
        return str(target)
    partial = target.with_suffix(target.suffix + '.part')
    subprocess.run(['curl', '--fail', '--location', '--retry', '3', '--max-time', '600',
                    '--silent', '--show-error', '--continue-at', '-', '--output', str(partial), record['url']], check=True)
    assert partial.stat().st_size == record['bytes'] and digest(partial) == record['sha256'], partial
    partial.rename(target)
    return str(target)


if __name__ == '__main__':
    manifest = Path(__file__).parent / 'results/mtbls1311/input_manifest.json'
    records = json.loads(manifest.read_text())
    assert len(records) == 6
    (ROOT / 'inputs').mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        for path in pool.map(retrieve, records):
            print(path, flush=True)
    (ROOT / 'input_manifest.json').write_text(json.dumps(records, indent=2) + '\n')
