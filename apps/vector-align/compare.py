# SPDX-License-Identifier: MIT
"""Optional reproducible example. Run with Python 3 and the path to vector-align.
Set GNU_TIME to a GNU time executable to report peak resident memory on Linux.
"""
from pathlib import Path
from random import Random
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter
import os
import subprocess
import sys


def simulate(directory, length, dimensions, types):
    """Pair noisy observations of the same state, with known gaps and unrelated flanks."""
    rng = Random(42)

    def noise():
        return [rng.gauss(0, 1) for _ in range(dimensions)]

    prototypes = [noise() for _ in range(types)]

    def observe(state):
        return [a + 0.45 * b for a, b in zip(state, noise())]

    query, target, pairs = [], [noise() for _ in range(20)], set()
    for i in range(length):
        state = rng.choice(prototypes) if types else noise()
        query.append(observe(state))
        if i in (length // 3, 2 * length // 3):
            target.extend(noise() for _ in range(11))
        if i % 211 not in (60, 61, 62):
            target.append(observe(state))
            pairs.add((i + 1, len(target)))
    target.extend(noise() for _ in range(20))
    for name, rows in (("query", query), ("target", target)):
        with (directory / name).open("w") as f:
            for row in rows:
                print(*(format(x, ".7g") for x in row), sep="\t", file=f)
    return pairs


def run(directory, args):
    command = [sys.argv[1], *args.split(), directory / "query", directory / "target"]
    timer = os.environ.get("GNU_TIME")
    if timer:
        command = [timer, "-f", "%M", "-o", directory / "rss", *command]
    start = perf_counter()
    call = subprocess.run(command, capture_output=True, text=True, check=True)
    elapsed = (perf_counter() - start) * 1000
    peak = int((directory / "rss").read_text()) if timer else 0
    pairs = set()
    for line in call.stdout.splitlines()[1:]:
        i, j, _ = line.split()
        if "-" not in (i, j):
            pairs.add((int(i), int(j)))
    return pairs, elapsed, peak


def f1(a, b):
    return 2 * len(a & b) / (len(a) + len(b))


if __name__ == "__main__":
    print("types\toptions\twall_ms\tpeak_KiB\tF1_vs_full\tF1_vs_known")
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        for types in (16, 0):
            truth = simulate(directory, 1600, 128, types)
            for args in ("", "--project 32", "--symbols 32", "--band 2", "--band 16",
                         "--project 32 --band 16", "--project 32 --symbols 32 --band 16"):
                runs = [run(directory, args) for _ in range(3)]
                pairs = runs[0][0]
                if not args:
                    reference = pairs
                assert all(r[0] == pairs for r in runs)
                print(types, args or "full", round(median(r[1] for r in runs), 2),
                      max(r[2] for r in runs) or "NA", round(f1(pairs, reference), 5),
                      round(f1(pairs, truth), 5), sep="\t", flush=True)
