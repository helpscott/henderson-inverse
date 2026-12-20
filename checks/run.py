"""Offline replay of the finite calculations shipped with this edition."""
import argparse
import concurrent.futures
import difflib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
SMOKE = ('checks', 'check_links', 'check_information', 'verify_rangeproof',
         'check_errata', '07_support', '10_wick')


def normal(data):
    return data.decode('utf-8').replace('\r\n', '\n').rstrip('\n') + '\n'


def replay(key, cfg, compare=True):
    path = HERE / cfg['path']
    reference = HERE / 'expected' / (key + '.txt')
    if (not path.is_file() or not reference.is_file() or
            path.stem != key or path.resolve().parent.parent != HERE):
        return False, 'Missing or invalid input'
    argv = [sys.executable, '-E', '-s', '-B', '-X', 'utf8']
    if cfg['profile'] == 'core':
        argv.append('-S')
    argv.extend([path.name, *cfg['args']])
    with tempfile.TemporaryDirectory() as folder:
        export = Path(folder) / 'grid.csv'
        if key == 'export_grid':
            argv.append(str(export))
        result = subprocess.run(argv, cwd=path.parent, capture_output=True)
        if result.returncode:
            return False, (result.stderr or result.stdout).decode('utf-8', 'replace')[-2400:]
        if key == 'export_grid' and (not export.exists() or
            export.read_bytes() != (HERE / 'R' / 'grid.csv').read_bytes()):
            return False, 'Regenerated grid.csv differs'
    if compare:
        expected = normal(reference.read_bytes())
        observed = normal(result.stdout)
        if expected != observed:
            diff = difflib.unified_diff(expected.splitlines(), observed.splitlines(),
                                        'archived', 'observed', lineterm='', n=1)
            return False, '\n'.join(diff)[:1800]
    return True, ''


def main():
    if sys.version_info < (3, 11) or not __debug__:
        raise SystemExit('Use Python 3.11+ with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('suite', choices=['smoke', 'core', 'arb', 'all'], nargs='?', default='core')
    parser.add_argument('--only', nargs='+', help='Select one or more case IDs, overriding the suite.')
    parser.add_argument('--jobs', type=int, default=1, choices=range(1, 9))
    parser.add_argument('--list', action='store_true')
    parser.add_argument('--assertions-only', action='store_true',
                        help='Skip stdout comparison, while checking process status and exported CSV.')
    args = parser.parse_args()
    cases = json.loads((HERE / 'cases.json').read_text(encoding='utf-8'))
    actual = {p.relative_to(HERE).as_posix() for p in HERE.glob('*/*.py')}
    if {row['path'] for row in cases.values()} != actual or len(actual) != len(cases):
        raise SystemExit('cases.json and program paths disagree')
    if args.only:
        bad = set(args.only) - set(cases)
        if bad:
            parser.error('Unknown cases ' + ', '.join(sorted(bad)))
        keys = list(dict.fromkeys(args.only))
    elif args.suite == 'smoke':
        keys = list(SMOKE)
    else:
        keys = [k for k, row in cases.items()
                if args.suite in ('all', row['profile'])]
    if not keys:
        raise SystemExit('The selected suite is empty')
    if args.list:
        for key in keys:
            print(key, cases[key]['profile'], cases[key]['topic'], sep='\t')
        return
    failures = []
    if args.assertions_only:
        print('STDOUT COMPARISON DISABLED')
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(replay, key, cases[key], not args.assertions_only): key for key in keys}
        for future in concurrent.futures.as_completed(futures):
            key = futures[future]
            ok, why = future.result()
            print(('PASS ' if ok else 'FAIL ') + key, flush=True)
            if not ok:
                print(why, flush=True)
                failures.append(key)
    mode = 'process status only, CSV checked if selected' if args.assertions_only else 'archived output comparison'
    print(f'{len(keys)-len(failures)}/{len(keys)} finite programs passed ({mode}).')
    if failures:
        raise SystemExit('Check ' + ', '.join(failures))


if __name__ == '__main__':
    main()
