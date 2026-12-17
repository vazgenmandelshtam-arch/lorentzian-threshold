"""Lightweight V13.1 checks on a temporary copy; never overwrite archived data."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import csv

ROOT = Path(__file__).resolve().parent
STEPS = [
    ('recurrence_degree4.py',),
    ('degree4_matching_symbolic.py',),
    ('v13_spectral_verify.py', '--mode', 'audit-tail'),
    ('v13_diagnostics.py',),
]

def main():
    with tempfile.TemporaryDirectory(prefix='lorentzian-smoke-') as tmp:
        dst = Path(tmp) / 'supplement'
        dst.mkdir()
        for name in ('code', 'data'):
            shutil.copytree(ROOT / 'supplement' / name, dst / name, ignore=shutil.ignore_patterns('__pycache__'))
        for script, *args in STEPS:
            print('RUN', script, *args, flush=True)
            result = subprocess.run([sys.executable, str(dst/'code'/script), *args], cwd=dst, text=True, capture_output=True, encoding='utf-8', errors='replace', timeout=180)
            if result.returncode:
                print(result.stdout); print(result.stderr, file=sys.stderr)
                raise SystemExit(result.returncode)
            print('\n'.join(result.stdout.splitlines()[-4:]), flush=True)
            if script in ('recurrence_degree4.py', 'degree4_matching_symbolic.py'):
                if 'PASS' not in result.stdout or 'FAIL' in result.stdout:
                    raise RuntimeError(f'Symbolic result needs inspection: {script}')
        with (dst/'data'/'v13_1_residuals_latest.csv').open(encoding='utf-8', newline='') as f:
            rows = list(csv.DictReader(f))
        assert len(rows) == 123, len(rows)
        # The diagnostics print the threshold counts. Check the actual status columns too.
        expected = {'status_R0':101, 'status_Qp':101, 'status_Q0':101, 'status_T0':100}
        for key, count in expected.items():
            actual = sum(r[key] == 'RESOLVED' for r in rows)
            assert actual == count, (key, actual, count)
        print('PASS: 123 unique levels; 101 resolved for R0, Qp, Q0; 100 for T0.')
        print('No source CSV was overwritten. No eigenvalue search was launched.')

if __name__ == '__main__':
    main()
