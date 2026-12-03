"""Require the complete MPI test matrix, then compare languages/decompositions."""
import json
import math
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent
EXPECTED_RUNS = [(language, ranks, '')
                 for language in ('cpp', 'fortran', 'rsvd', 'julia')
                 for ranks in (1, 2, 4)] + [
    (language, 4, '-reordered') for language in ('cpp', 'fortran', 'rsvd')
] + [('cpp', 4, '-row')]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate(results):
    records = []
    for language, ranks, suffix in EXPECTED_RUNS:
        file = results / f'{language}-{ranks}{suffix}.log'
        text = file.read_text()  # Missing language/rank cases must fail.
        require(f'MPI_{language.upper()}_PASS' in text.splitlines(),
                f'Missing completion marker: {file.name}')
        if language == 'julia':
            match = re.search(r'ranks (\d+) coordinates (\d+) max_fd ([^\n]+)', text)
            values = re.search(r'^values (.+)$', text, re.M)
            require(match is not None and values is not None, f'Missing Julia result: {file.name}')
            record = dict(ranks=int(match[1]), coordinates=int(match[2]),
                          max_fd=float(match[3]), values=json.loads(values[1]))
        else:
            lines = [line for line in text.splitlines() if line.startswith('{"status"')]
            require(len(lines) == 1, f'Expected one result: {file.name}')
            record = json.loads(lines[0])
            require(record['status'] == 'passed', f'Failed result: {file.name}')
            require(record['reordered'] == bool(suffix), f'Wrong communicator case: {file.name}')
            require(math.isfinite(record['max_primal']) and record['max_primal'] < 4e-7,
                    f'Invalid primal error: {file.name}')
        require(record['ranks'] == ranks, f'Wrong rank count: {file.name}')
        require(record['coordinates'] == (192 if language == 'rsvd' else 368),
                f'Incomplete coordinates: {file.name}')
        require(math.isfinite(record['max_fd']) and record['max_fd'] < 4e-7,
                f'Invalid derivative error: {file.name}')
        require(len(record['values']) == (2 if language == 'rsvd' else 10),
                f'Incomplete observables: {file.name}')
        if language == 'cpp':
            require(record['grid_rows'] == (2 if ranks == 4 and suffix != '-row' else 1),
                    f'Wrong process grid: {file.name}')
        records.append(dict(language=language, file=file.name, **record))

    reference = next(r['values'] for r in records if r['file'] == 'cpp-1.log')
    rsvd = next(r['values'] for r in records if r['file'] == 'rsvd-1.log')
    maxdiff = 0
    for record in records:
        ref = rsvd if record['language'] == 'rsvd' else reference
        for x, y in zip(ref, record['values']):
            require(math.isfinite(x) and math.isfinite(y) and abs(x-y) < 3e-10,
                    f'Observable mismatch: {record["file"]}')
            maxdiff = max(maxdiff, abs(x-y))
    for ranks in (1, 2, 4):
        text = (results / f'contracts-{ranks}.log').read_text()
        require(f'MPI_CONTRACTS_PASS ranks {ranks} block 2' in text.splitlines(),
                f'Missing contract completion: {ranks} ranks')
    return dict(status='passed', max_decomposition_language_difference=maxdiff, runs=records)


if __name__ == '__main__':
    results = ROOT / 'results'
    summary_path = results / 'validation.json'
    summary_path.unlink(missing_ok=True)  # Never leave an old success after failure.
    summary = validate(results)
    summary_path.write_text(json.dumps(summary, indent=2) + '\n')
    print('MPI_ALL_PASS', len(summary['runs']), 'AD runs, maximum decomposition/language difference',
          summary['max_decomposition_language_difference'])
