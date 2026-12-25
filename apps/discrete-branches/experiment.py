"""Reproduce the topology experiment with Python 3 and an installed executable.

Run from the repository root. All inputs, output trees, diagnostics and
measurements go into a new directory specified on the command line.
"""
import argparse
import csv
import gzip
import math
from pathlib import Path
import random
import subprocess
import time


def simulate(folder, seed, tips=32, sites=600):
    """Independent JC69 sites on a random binary tree with unequal lengths."""
    rng = random.Random(seed)
    groups = [f'T{i}' for i in range(tips)]
    # Merge uniformly chosen pairs until three subtrees meet. The storage
    # root has degree three, so every simulated length is an unrooted edge.
    while len(groups) > 3:
        a = groups.pop(rng.randrange(len(groups)))
        b = groups.pop(rng.randrange(len(groups)))
        groups.append((a, b))
    rows = {}

    def descend(group, parent):
        t = math.exp(rng.uniform(math.log(.002), math.log(.08)))
        # JC69 copies the parental state with probability exp(-4t/3).
        # Otherwise draw uniformly, including the possibility of no change.
        copy = math.exp(-4 * t / 3)
        child = ''.join(c if rng.random() < copy else rng.choice('ACGT') for c in parent)
        if isinstance(group, str):
            rows[group] = child
            label = group
        else:
            label = '(' + ','.join(descend(g, child) for g in group) + ')'
        return f'{label}:{t:.17g}'

    root = ''.join(rng.choice('ACGT') for _ in range(sites))
    tree = '[&U] (' + ','.join(descend(g, root) for g in groups) + ');\n'
    (folder / 'truth.nwk').write_text(tree)
    (folder / 'input.fa').write_text(''.join(f'>{name}\n{rows[name]}\n' for name in sorted(rows)))


def subset(folder, tips):
    """Keep complete FASTA records and every column in the original order."""
    source = Path('data/70s-resolution/16S23S5S_consensus.fasta.gz')
    count = 0
    with gzip.open(source, 'rt') as data, (folder / 'input.fa').open('w') as out:
        for line in data:
            if line.startswith('>'):
                count += 1
                if count > tips:
                    break
            out.write(line)
    if count < tips:
        raise ValueError(f'Only {count} sequences in {source}')


def fields(log, prefix):
    return [dict(item.split('=', 1) for item in line.split())
            for line in log.splitlines() if line.startswith(prefix)]


def run(folder, program, repeats, simulated, writer, direct_only=False):
    """Time whole processes, rotating the order. Compare to references separately."""
    commands = {'full': ['--mode', 'full']}
    modes = ('grid',) if direct_only else ('grid', 'refine')
    for mode in modes:
        for size in ('4', '8'):
            commands[mode + size] = ['--mode', mode, '--points', size]

    def invoke(name, extra=()):
        cmd = [program, *commands[name], *extra, folder / 'input.fa']
        start = time.perf_counter()
        p = subprocess.run(cmd, capture_output=True, text=True)
        elapsed = time.perf_counter() - start
        if p.returncode or 'stop=limit' in p.stderr:
            raise RuntimeError(f'{folder} {name}\n{p.stderr}')
        return p, elapsed

    names = list(commands)
    timings = {name: [] for name in names}
    for rep in range(repeats):
        for name in names:
            p, elapsed = invoke(name)
            tree = folder / (name + '.nwk')
            if rep and tree.read_text() != p.stdout:
                raise RuntimeError('Non-reproducible tree')
            tree.write_text(p.stdout)
            timings[name].append(f'{elapsed:.6f}')
        names.append(names.pop(0))

    reference = folder / ('truth.nwk' if simulated else 'full.nwk')
    for name in commands:
        p, _ = invoke(name, ['--reference', reference])
        if p.stdout != (folder / (name + '.nwk')).read_text():
            raise RuntimeError('Reference changed the search')
        (folder / (name + '.log')).write_text(p.stderr)
        phases = fields(p.stderr, 'search=')
        last = phases[-1]['search']
        distances = {d['distance']: d for d in fields(p.stderr, 'distance=')}
        start = distances['reference_start']
        result = distances['reference_' + last]
        writer.writerow([folder.name, name, '+'.join(x['moves'] for x in phases),
                         '+'.join(x['rounds'] for x in phases), start['rf'],
                         start['quartet_disagreements'], result['rf'], result['quartet_disagreements'],
                         result['quartets'], distances['start_' + last]['rf'],
                         distances['start_' + last]['quartet_disagreements'], *timings[name]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--program', default='discrete-branches')
    parser.add_argument('--replicates', type=int, default=30)
    parser.add_argument('--large-replicates', type=int, default=10)
    parser.add_argument('--repeats', type=int, default=5)
    args = parser.parse_args()
    if args.repeats < 1 or min(args.replicates, args.large_replicates) < 0:
        parser.error('Use positive repeats and non-negative replicates')
    args.output.mkdir()
    with (args.output / 'results.tsv').open('w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['sample', 'mode', 'moves', 'rounds', 'nj_reference_rf', 'nj_reference_qd',
                         'result_reference_rf', 'result_reference_qd', 'quartets', 'nj_result_rf',
                         'nj_result_qd', *[f'seconds_{r+1}' for r in range(args.repeats)]])
        for i in range(args.replicates):
            folder = args.output / f'seed-{2000+i}'
            folder.mkdir()
            simulate(folder, 2000+i)
            run(folder, args.program, args.repeats, True, writer)
            f.flush()
        for size in (16, 32, 64, 128):
            folder = args.output / f'70s-{size}'
            folder.mkdir()
            subset(folder, size)
            run(folder, args.program, args.repeats, False, writer)
            f.flush()

        # Check recovery on larger simulated trees using the three
        # direct searches, reserving a separate set of random seeds.
        for i in range(args.large_replicates):
            folder = args.output / f'large-{3000+i}'
            folder.mkdir()
            simulate(folder, 3000+i, tips=128)
            run(folder, args.program, args.repeats, True, writer, direct_only=True)
            f.flush()


if __name__ == '__main__':
    main()
