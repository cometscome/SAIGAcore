#!/usr/bin/env python3
"""Check a reviewed publication tree, without staging or removing user files."""
import argparse
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
from urllib.parse import unquote, urlsplit

MANIFEST = 'validation/distribution-files.txt'


def safe_path(path):
    p = PurePosixPath(path)
    return bool(path) and not p.is_absolute() and '..' not in p.parts and str(p) == path


def check(root, candidates):
    root = root.resolve()
    manifest = root / MANIFEST
    if not manifest.is_file():
        return [f'missing manifest: {MANIFEST}']
    lines = [s.strip() for s in manifest.read_text().splitlines()
             if s.strip() and not s.lstrip().startswith('#')]
    expected = set(lines)
    errors = []
    if len(expected) != len(lines):
        errors.append('duplicate manifest entries')
    for path in sorted(expected):
        if not safe_path(path):
            errors.append(f'unsafe manifest path: {path}')
            continue
        target = root / path
        if root not in target.resolve().parents or target.is_symlink():
            errors.append(f'nonportable or escaping path: {path}')
        elif not target.is_file():
            errors.append(f'missing file: {path}')
    errors += [f'unreviewed candidate file: {p}' for p in sorted(candidates - expected)]
    errors += [f'manifest file absent from candidate: {p}' for p in sorted(expected - candidates)]

    # Check the content that will be exported, not files elsewhere in a dirty
    # workspace. Anchors and external URLs are outside this structural check.
    for path in sorted(expected & candidates):
        if not safe_path(path) or not path.endswith('.md'):
            continue
        source = root / path
        if not source.is_file() or root not in source.resolve().parents:
            continue
        text = source.read_text()
        links = re.findall(r'\]\(([^\s)]+)\)', text)
        references = [(source.parent, link) for link in links]
        if path.startswith('skills/'):
            references += [(root, link) for link in re.findall(
                r'`((?:spec|docs|implementations|validation)/[^`\s]+)`', text)]
        for base, link in references:
            url = urlsplit(link)
            if url.scheme or url.netloc or not url.path:
                continue
            target = (base / unquote(url.path)).resolve()
            try:
                relative = target.relative_to(root).as_posix()
            except ValueError:
                errors.append(f'reference escapes distribution: {path} -> {link}')
                continue
            included = relative in expected or any(p.startswith(relative.rstrip('/') + '/') for p in expected)
            if not target.exists() or not included:
                errors.append(f'reference missing from distribution: {path} -> {link}')
    return sorted(set(errors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--archive', action='store_true', help='check all files in an exported tree without Git')
    args = parser.parse_args()
    root = args.root.resolve()
    if args.archive:
        candidates = {p.relative_to(root).as_posix() for p in root.rglob('*')
                      if p.is_file() and '.git' not in p.relative_to(root).parts}
    else:
        try:
            top = subprocess.check_output(['git', 'rev-parse', '--show-toplevel'], cwd=root, text=True).strip()
            if Path(top).resolve() != root:
                raise ValueError('root must be the publication repository root')
            names = subprocess.check_output(['git', 'ls-files', '--cached', '-z'], cwd=root)
            candidates = set(names.decode().strip('\0').split('\0')) - {''}
        except (subprocess.CalledProcessError, ValueError) as exc:
            parser.error(f'{exc}; use --archive for an exported tree')
        # A green result must describe the candidate contents, not an older index.
        if subprocess.call(['git', 'diff', '--quiet'], cwd=root) != 0:
            print('FAIL: unstaged tracked changes; validate a clean or fully staged publication tree', file=sys.stderr)
            return 1
    errors = check(root, candidates)
    if errors:
        print('\n'.join('FAIL: ' + error for error in errors), file=sys.stderr)
        return 1
    print(f'Distribution check passed: {len(candidates)} reviewed files; local references resolve.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
