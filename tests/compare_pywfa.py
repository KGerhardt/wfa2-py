"""Compare wfa2py against pywfa on random and mutated sequence pairs.

Needs both packages installed in the same environment:
    python tests/compare_pywfa.py [n_pairs] [seed]

Checks score, status, cigartuples and pattern/text start and end for the two
aligner set-ups TIR-Learner uses (default, and pattern_begin_free=1 +
text_end_free=1), plus a few other ends-free combinations.
"""
import random
import sys
from collections import Counter

import pywfa
import wfa2py

CONFIGS = {
    "default (TIR arms)": {},
    "pbf=1,tef=1 (TSDs)": {"pattern_begin_free": 1, "text_end_free": 1},
    "all ends free=5": {"pattern_begin_free": 5, "pattern_end_free": 5,
                        "text_begin_free": 5, "text_end_free": 5},
    "end-to-end span": {"span": "end-to-end"},
}
FIELDS = ("score", "status", "cigartuples", "pattern_start", "pattern_end", "text_start", "text_end")


def mutate(seq, rng, rate):
    out = []
    for base in seq:
        r = rng.random()
        if r < rate * 0.6:
            out.append(rng.choice("ACGT"))                # substitution
        elif r < rate * 0.8:
            continue                                      # deletion
        elif r < rate:
            out.append(base + rng.choice("ACGT"))         # insertion
        else:
            out.append(base)
    return "".join(out) or rng.choice("ACGT")


def pairs(n, rng):
    for k in range(n):
        kind = k % 4
        if kind == 0:     # TSD-sized
            length = rng.randint(2, 20)
        elif kind == 1:   # TIR-arm-sized
            length = rng.randint(10, 200)
        elif kind == 2:   # longer
            length = rng.randint(200, 1000)
        else:             # tiny / edge
            length = rng.randint(1, 5)
        a = "".join(rng.choice("ACGT") for _ in range(length))
        if rng.random() < 0.05:
            a = a[:length // 2] + "N" * 3 + a[length // 2:]
        b = mutate(a, rng, rng.choice([0.0, 0.05, 0.15, 0.3, 0.6]))
        if rng.random() < 0.1:
            b = "".join(rng.choice("ACGT") for _ in range(rng.randint(1, max(2, length))))
        yield a, b


def run(n, seed):
    rng = random.Random(seed)
    data = list(pairs(n, rng))
    total_mismatch = 0
    for name, cfg in CONFIGS.items():
        diffs = Counter()
        example = None
        skipped = 0
        for pattern, text in data:
            if cfg.get("span") != "end-to-end" and (
                    max(cfg.get("pattern_begin_free", 0), cfg.get("pattern_end_free", 0)) > len(pattern)
                    or max(cfg.get("text_begin_free", 0), cfg.get("text_end_free", 0)) > len(text)):
                skipped += 1   # pywfa would exit(1) here; wfa2py raises ValueError (tested separately)
                continue
            # A new aligner per pair, as TIR-Learner does.
            r1 = pywfa.WavefrontAligner(pattern, **cfg)(text)
            r2 = wfa2py.WavefrontAligner(pattern, **cfg)(text)
            for f in FIELDS:
                if getattr(r1, f) != getattr(r2, f):
                    diffs[f] += 1
                    if example is None:
                        example = (f, pattern, text, getattr(r1, f), getattr(r2, f))
        n_bad = max(diffs.values(), default=0)
        total_mismatch += n_bad
        print(f"{name:22s} {len(data) - skipped} pairs  differences: {dict(diffs) or 'none'}")
        if example:
            print("   first difference:", example)
    return total_mismatch


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    sys.exit(1 if run(n, seed) else 0)
