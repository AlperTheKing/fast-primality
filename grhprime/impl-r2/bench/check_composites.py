"""Exercise every certified timing composite through the scalar release CLI."""
import csv
import json
from pathlib import Path
import subprocess
import sys

BENCH = Path(__file__).resolve().parent
CORPUS = BENCH / 'corpus'
METHODS = [('ours-short', ['--method', 'ours', '--bases', 'short']),
           ('ours-wide', ['--method', 'ours', '--bases', 'wide']),
           *[(m, ['--method', m]) for m in ('mr7', 'gmp24', 'gmp31', 'flint')]]


def main():
    binary = BENCH.parent / 'target/release/grhprime'
    with (CORPUS / 'manifest.csv').open(newline='') as stream:
        composites = [r for r in csv.DictReader(stream) if r['kind'] == 'composite']
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(('file','sha256','bits','method','verdict','branch','explicit_rounds'))
    for row in composites:
        for method, flags in METHODS:
            result = json.loads(subprocess.check_output(
                [binary, *flags, '--threads', '1', '--file', CORPUS / row['file']]))
            expected = 'S7' if method.startswith('ours-') else method
            if result['verdict'] != 'composite' or result['branch'] != expected:
                raise RuntimeError(f'wrong decision for {row["file"]} {method}: {result}')
            explicit = method in ('ours-short', 'ours-wide', 'mr7')
            if explicit and result['rounds_run'] != 1:
                raise RuntimeError(f'expected one round: {result}')
            writer.writerow((row['file'],row['sha256'],row['bits'],method,
                             result['verdict'],result['branch'],result['rounds_run'] if explicit else ''))
        sys.stdout.flush()


if __name__ == '__main__':
    main()
