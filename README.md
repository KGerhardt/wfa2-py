# wfa2-py

Python bindings for [WFA2-lib](https://github.com/smarco/WFA2-lib) wavefront
alignment, built with PyO3 and maturin.

It is a drop-in replacement for the commonly used part of
[pywfa](https://github.com/kcleal/pywfa): `WavefrontAligner`, `AlignmentResult`
and its helper functions, with the same defaults, CIGAR codes and coordinates.

Why it exists:

- **One wheel per platform covers every Python 3.9 and later.** It uses the stable
  Python ABI (`abi3`), so new Python releases don't need a new build.
- **No compiler needed to install.** Prebuilt wheels for Linux and macOS (Intel
  and Apple Silicon). WFA2-lib is compiled into the wheel, without OpenMP or
  `-march=native`.

## Install

```
conda install -c conda-forge -c bioconda wfa2-py
```

(bioconda recipe pending). Wheels for each release are also attached to the
[GitHub releases](https://github.com/KGerhardt/wfa2-py/releases).

## Usage

```python
from wfa2py import WavefrontAligner

aligner = WavefrontAligner("ACGTACGTAC")            # gap-affine 0/4/6/2, like pywfa
result = aligner("ACGTTCGTAC")
result.cigartuples   # [(0, 4), (8, 1), (0, 5)]   M=0 I=1 D=2 X=8
result.score         # -4

# Ends-free: free gaps at the start of the pattern and the end of the text
WavefrontAligner(left, pattern_begin_free=1, text_end_free=1)(right)
```

To switch from pywfa, change `from pywfa import WavefrontAligner` to
`from wfa2py import WavefrontAligner`.

Differences from pywfa 0.5.1:

- Uses WFA2-lib v2.3.6 (pywfa 0.5.1 bundles v2.2).
- Invalid arguments raise `ValueError`. pywfa printed a warning and carried on.
- Each aligner keeps its own settings. pywfa wrote them into a shared global.
- `aligned_pattern` / `aligned_text` place gaps correctly.

## License

MIT. WFA2-lib (vendored in `vendor/WFA2-lib`) is MIT licensed, © Santiago Marco-Sola.
