#!/usr/bin/env python3
"""Find the RNTuple RECO files of one sample in a user test area on an XRootD door.

The area is laid out as

    <base>/FILE/<sample>_run<NNN>/plain/RECO/<sample>_run<NNN>.<chunk>.eicrecon.edm4eic.rnt.root

one directory per run (one generator file each). A sample is the run
directories that share a name before ``_run<NNN>``. The search is over sample
names: the ones that hold every word given are kept. A word is matched
anywhere in the name, whatever its case; a word that starts with ``-`` leaves
out the names that hold it; a word equal to a whole sample name, with or
without the generator prefix, selects that sample alone.

    find_files.py                                  # every sample in the area
    find_files.py emee                             # narrow by words
    find_files.py ax-emee ma_1.0 --select selection.json --max-files 4

``--select FILE`` writes the one sample left, with the root:// address and
size of each file, as the selection that the ``analyse_*.py`` scripts take.
It refuses while more than one sample matches. ``--select-all DIR`` writes
one selection per matching sample into DIR (``<sample>.selection.json``), for
``scan.py``.

By default it lists the door with ``xrdfs``. ``--from-list FILE`` reads a
file list written earlier instead (gzipped text, one ``<size> <path under
the base>`` per line, after ``#`` header lines naming the base and the time
it was made). That is instant and works when the door is down, but it shows
the area as it was when the list was made. ``--write-list FILE`` walks the
door once and writes such a list.

It reads no data file, and needs no credential on a read-only door.
``--selftest`` runs the matching alone.
"""
import argparse
import datetime as dt
import gzip
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

DEFAULT_BASE = 'root://dtn2304.jlab.org:8443//jlab-osdf-ro/eic/EPIC/work/USER_TEST/alp-50k'
FILE_SUFFIX = '.root'
FILE_DIR = '/plain/RECO/'
PREFIX = 'madgraph5-3.8.1-1.0_'
BASE_RE = re.compile(r'^(root://[^/]+)/(/.*?)/*$')
RUN_RE = re.compile(r'^(.*)_run(\d+)$')


def split_base(base):
    m = BASE_RE.match(base)
    if not m:
        sys.exit(f'--base must look like root://host:port//path, got {base}')
    return m.group(1), m.group(2)


def ls(door, path):
    """Entries of one directory as (is_dir, size, full path)."""
    r = subprocess.run(['xrdfs', door, 'ls', '-l', path], capture_output=True, text=True, timeout=300)
    if r.returncode != 0:
        raise RuntimeError(f'xrdfs ls {path}: {r.stderr.strip() or r.stdout.strip()}')
    out = []
    for line in r.stdout.splitlines():
        f = line.split()
        if len(f) < 7:
            continue
        out.append((f[0].startswith('d'), int(f[3]), f[-1]))
    return sorted(out, key=lambda e: e[2])


def group_runs(run_dirs):
    """{sample: [run directory, ...]} from the run directory names."""
    out = {}
    for d in run_dirs:
        m = RUN_RE.match(d)
        if m:
            out.setdefault(m.group(1), []).append(d)
    return {k: sorted(v) for k, v in sorted(out.items())}


def match(names, words):
    """Names that hold every word; a word that is a whole name (with or without the prefix) wins alone."""
    lower = {n.lower(): n for n in names}
    for w in words:
        for cand in (w.lower(), (PREFIX + w).lower()):
            if cand in lower:
                return [lower[cand]]
    keep = [w.lower() for w in words if not w.startswith('-')]
    drop = [w[1:].lower() for w in words if w.startswith('-') and len(w) > 1]
    return [n for n in names
            if all(w in n.lower() for w in keep) and not any(w in n.lower() for w in drop)]


def selftest():
    names = [PREFIX + s for s in ('aem-ax-emee_10x100_ma_0.1', 'aem-ax-emee_10x100_ma_1.0',
                                  'aem-ax-emmupmum_10x100_ma_1.0', 'aem-axem_10x100_ma_1.0',
                                  'qed-compton_10x100_eta_-1.0to1.0')]
    assert match(names, []) == names
    assert match(names, ['ma_1.0']) == names[1:4]
    assert match(names, ['ma_1.0', '-emmupmum', '-axem']) == [names[1]]
    assert match(names, ['aem-ax-emee_10x100_ma_0.1']) == [names[0]]
    assert match(names, ['compton']) == [names[4]]
    assert match(names, ['tcs']) == []
    assert group_runs(['a_b_run000', 'a_b_run001', 'c_run007', 'junk']) == {'a_b': ['a_b_run000', 'a_b_run001'],
                                                                            'c': ['c_run007']}
    assert split_base(DEFAULT_BASE + '/') == ('root://dtn2304.jlab.org:8443',
                                               '/jlab-osdf-ro/eic/EPIC/work/USER_TEST/alp-50k')
    print('selftest passed')


def run_files(door, root, run):
    try:
        return [(size, path) for d, size, path in ls(door, f'{root}/FILE/{run}/plain/RECO')
                if not d and path.endswith(FILE_SUFFIX)]
    except RuntimeError:
        return []


def sample_files(door, root, runs):
    """Every RNTuple RECO file of the runs of a sample, and the runs that have none."""
    with ThreadPoolExecutor(16) as pool:
        got = list(pool.map(lambda r: run_files(door, root, r), runs))
    files = [{'url': f'{door}/{path}', 'size': size, 'run': run} for run, g in zip(runs, got) for size, path in g]
    return files, [run for run, g in zip(runs, got) if not g]


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')


def write_list(base, path):
    """Walk the area once and write every RNTuple RECO file, with its size, to a gzipped list."""
    door, root = split_base(base)
    r = subprocess.run(['xrdfs', door, 'ls', '-l', '-R', root], capture_output=True, text=True, timeout=3600)
    if r.returncode != 0:
        sys.exit(f'xrdfs ls -R {root}: {r.stderr.strip()}')
    rows = []
    for line in r.stdout.splitlines():
        f = line.split()
        if len(f) >= 7 and not f[0].startswith('d') and FILE_DIR in f[-1] and f[-1].endswith(FILE_SUFFIX):
            rows.append((int(f[3]), f[-1][len(root) + 1:]))
    rows.sort(key=lambda x: x[1])
    with gzip.open(path, 'wt') as out:
        out.write(f'# RNTuple RECO files of a user test area: <size in bytes> <path under the base>\n'
                  f'# base: {base}\n# made: {now()}\n'
                  f'# files: {len(rows)}, bytes: {sum(s for s, _ in rows)}\n')
        out.writelines(f'{s} {p}\n' for s, p in rows)
    print(f'wrote {path}: {len(rows)} files, {sum(s for s, _ in rows) / 1e9:.1f} GB')


def read_list(path):
    """The base, the time made, and {sample: [file dict]} of a list."""
    head, by_sample = {}, {}
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                k, _, v = line[1:].partition(':')
                if k.strip() in ('base', 'made'):
                    head[k.strip()] = v.strip()
                continue
            size, rel = line.split()
            run = rel.split('/')[1]
            m = RUN_RE.match(run)
            if m:
                by_sample.setdefault(m.group(1), []).append((int(size), rel, run))
    if 'base' not in head:
        sys.exit(f'{path} has no "# base:" line')
    return head['base'], head.get('made', 'unknown'), by_sample


def write_selection(path, base, sample, words, source, total, files):
    with open(path, 'w') as f:
        json.dump({'base': base, 'sample': sample, 'words': words, 'source': source, 'made': now(),
                   'files_in_sample': total, 'files': files}, f, indent=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('words', nargs='*')
    ap.add_argument('--base', default=DEFAULT_BASE, help='root://host:port//path of the area')
    ap.add_argument('--select', metavar='FILE', help='write the one sample left as the selection')
    ap.add_argument('--select-all', metavar='DIR', help='write one selection per matching sample into DIR')
    ap.add_argument('--max-files', type=int, default=0, help='keep only the first N files (0 = all)')
    ap.add_argument('--from-list', metavar='FILE', help='read a file list written earlier instead of the door')
    ap.add_argument('--write-list', metavar='FILE', help='walk the door and write the file list, then stop')
    ap.add_argument('--selftest', action='store_true')
    a, extra = ap.parse_known_args()
    a.words += extra                      # words that start with '-' arrive here
    if a.selftest:
        return selftest()
    if a.write_list:
        return write_list(a.base, a.write_list)

    if a.from_list:
        a.base, made, listed = read_list(a.from_list)
        source = f'list {a.from_list}, made {made}'
        print(f'reading {a.from_list}, made {made}: the area as it was then')
        samples = {k: sorted({r for _, _, r in v}) for k, v in sorted(listed.items())}
    else:
        source = f'door, listed {now()}'
        door, root = split_base(a.base)
        samples = group_runs([p.rsplit('/', 1)[-1] for d, _, p in ls(door, f'{root}/FILE') if d])
    hits = match(list(samples), a.words)
    print(f'{len(hits)} of {len(samples)} samples match {" ".join(a.words) or "(no words)"}')
    if len(hits) != 1 or a.select_all:
        for n in hits:
            print(f'  {n}  ({len(samples[n])} runs)')
    if a.select and len(hits) != 1:
        sys.exit(f'--select needs exactly one sample, {len(hits)} match; add a word or give the whole name')
    if not (a.select or a.select_all or len(hits) == 1):
        return

    if a.select_all:
        os.makedirs(a.select_all, exist_ok=True)
    for sample in (hits if a.select_all else hits[:1]):
        if a.from_list:
            files = [{'url': f'{a.base}/{rel}', 'size': size, 'run': run} for size, rel, run in listed[sample]]
            empty = []                   # a list holds files only; runs with none show on the door
        else:
            files, empty = sample_files(door, root, samples[sample])
        total = len(files)
        print(f'{sample}: {total} files in {len(samples[sample])} runs, {sum(f["size"] for f in files) / 1e9:.1f} GB')
        if empty:
            print(f'  runs with no RNTuple file: {", ".join(empty)}')
        if not files:
            continue
        if a.max_files and a.max_files < total:
            files = files[:a.max_files]
            print(f'  keeping the first {len(files)}')
        if a.select_all:
            write_selection(os.path.join(a.select_all, f'{sample}.selection.json'), a.base, sample, a.words,
                            source, total, files)
        elif a.select:
            write_selection(a.select, a.base, sample, a.words, source, total, files)
            print(f'wrote {a.select}: {len(files)} files')
        else:
            print(' ', files[0]['url'])
    if a.select_all:
        print(f'wrote {len(hits)} selections into {a.select_all}')


if __name__ == '__main__':
    main()
