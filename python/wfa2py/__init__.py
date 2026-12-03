"""wfa2py: WFA2-lib wavefront alignment for Python.

Drop-in replacement for the parts of pywfa's API that most code uses:

    from wfa2py import WavefrontAligner
    aligner = WavefrontAligner(pattern)
    result = aligner(text)
    result.cigartuples, result.score, result.pattern_start, result.text_start, ...

Defaults, CIGAR operation codes (M=0, I=1, D=2, X=8, ...) and the
pattern_start/end and text_start/end rules all follow pywfa 0.5.1.
Differences from pywfa: bad arguments raise ValueError instead of printing
and carrying on, and aligners do not share settings through a global.
"""

from dataclasses import dataclass

from ._core import Aligner as _Aligner, WFA2_LIB_VERSION

__all__ = ["WavefrontAligner", "AlignmentResult", "clip_cigartuples",
           "cigartuples_to_str", "elide_mismatches_from_cigar", "WFA2_LIB_VERSION"]
__version__ = "0.1.0"

_STR_CODES = ["M", "I", "D", "N", "S", "H", "P", "=", "X", "B"]
_DISTANCES = {"affine": 0, "affine2p": 1}
_HEURISTICS = {None: 0, "adaptive": 1, "X-drop": 2}


@dataclass
class AlignmentResult:
    """The result of one alignment. Same fields as pywfa's AlignmentResult."""
    pattern_length: int
    text_length: int
    pattern_start: int
    pattern_end: int
    text_start: int
    text_end: int
    cigartuples: list
    score: int
    pattern: str
    text: str
    status: int

    @property
    def cigarstring(self):
        return cigartuples_to_str(self.cigartuples)

    @property
    def aligned_pattern(self):
        if self.pattern:
            return _aligned_sequence(self.pattern, self.cigartuples, gap_op=1)

    @property
    def aligned_text(self):
        if self.text:
            return _aligned_sequence(self.text, self.cigartuples, gap_op=2)


def _aligned_sequence(seq, cigartuples, gap_op):
    # gap_op is the operation that consumes no characters of this sequence
    # (insertions are gaps in the pattern, deletions are gaps in the text).
    out, i = [], 0
    for op, length in cigartuples:
        if op == gap_op:
            out.append("-" * length)
        elif op in (0, 1, 2, 7, 8):
            out.append(seq[i:i + length])
            i += length
    return "".join(out)


def _locations(ct, pattern_len, text_len):
    """pattern_start, pattern_end, text_start, text_end, exactly as pywfa computes them."""
    if not ct or text_len == 0 or pattern_len == 0:
        return 0, 0, 0, 0
    text_start = pattern_start = 0
    for op, length in ct:
        if op == 0:
            break
        elif op == 2:
            pattern_start += length
        elif op == 8:
            text_start += length
            pattern_start += length
        elif op == 1:
            text_start += length
    text_end, pattern_end = text_len, pattern_len
    for op, length in reversed(ct):
        if op == 0:
            break
        elif op == 2:
            pattern_end -= length
        elif op == 8:
            pattern_end -= length
            text_end -= length
        elif op == 1:
            text_end -= length
    return pattern_start, pattern_end, text_start, text_end


class WavefrontAligner:
    """WFA2 aligner. A pattern given here is reused by later calls."""

    def __init__(self, pattern=None, distance="affine", match=0, mismatch=4,
                 gap_opening=6, gap_extension=2, gap_opening2=24, gap_extension2=1,
                 scope="full", span="ends-free", pattern_begin_free=0, pattern_end_free=0,
                 text_begin_free=0, text_end_free=0, heuristic=None,
                 min_wavefront_length=10, max_distance_threshold=50,
                 steps_between_cutoffs=1, xdrop=20):
        if distance not in _DISTANCES:
            raise ValueError(f"{distance} distance not implemented")
        if scope not in ("full", "score"):
            raise ValueError(f"{scope} scope not understood")
        if span not in ("ends-free", "end-to-end"):
            raise ValueError(f"{span} span not implemented")
        if heuristic not in _HEURISTICS:
            raise ValueError(f"{heuristic} heuristic not implemented")
        self._pattern = pattern
        self._text = None
        # WFA2-lib calls exit(1) if an ends-free value exceeds its sequence length,
        # killing the whole process; we check first and raise ValueError instead.
        self._ends_free = (pattern_begin_free, pattern_end_free, text_begin_free, text_end_free) \
            if span == "ends-free" else (0, 0, 0, 0)
        self.score_only = scope == "score"
        self.match_score = match
        self.pattern_len = 0
        self.text_len = 0
        self._aligner = _Aligner(
            _DISTANCES[distance], match, mismatch, gap_opening, gap_extension,
            gap_opening2, gap_extension2, self.score_only, span == "ends-free",
            pattern_begin_free, pattern_end_free, text_begin_free, text_end_free,
            _HEURISTICS[heuristic], min_wavefront_length, max_distance_threshold,
            steps_between_cutoffs, xdrop)
        self._last_cigartuples = []
        self._last_score = 0

    def wavefront_align(self, text, pattern=None):
        """Align and return the score. Sequences should be uppercase ASCII."""
        if pattern is not None:
            self._pattern = pattern
        elif not self._pattern:
            raise ValueError("pattern is None")
        pbf, pef, tbf, tef = self._ends_free
        if max(pbf, pef) > len(self._pattern) or max(tbf, tef) > len(text):
            raise ValueError(
                f"ends-free values (pattern {pbf}/{pef}, text {tbf}/{tef}) must not exceed the "
                f"sequence lengths (pattern {len(self._pattern)}, text {len(text)})")
        self._text = text
        self.pattern_len = len(self._pattern)
        self.text_len = len(text)
        score, _status, ct = self._aligner.align(self._pattern, text)
        self._last_score, self._last_cigartuples = score, ct
        return score

    @property
    def status(self):
        return self._aligner.status()

    @property
    def score(self):
        return self._last_score

    @property
    def cigartuples(self):
        return list(self._last_cigartuples)

    @property
    def cigarstring(self):
        return cigartuples_to_str(self._last_cigartuples)

    @property
    def locations(self):
        if self.score_only:
            return [0, 0, 0, 0]
        return _locations(self._last_cigartuples, self.pattern_len, self.text_len)

    def __call__(self, text, pattern=None, clip_cigar=False, min_aligned_bases_left=1,
                 min_aligned_bases_right=1, elide_mismatches=False, supress_sequences=False):
        score = self.wavefront_align(text, pattern)
        p = self._pattern
        ct = self.cigartuples
        locs = self.locations
        res = AlignmentResult(len(p), len(text), locs[0], locs[1], locs[2], locs[3], ct, score,
                              "" if supress_sequences else p, "" if supress_sequences else text,
                              self.status)
        if not self.score_only:
            if clip_cigar:
                res = clip_cigartuples(res, min_aligned_bases_left, min_aligned_bases_right)
            if elide_mismatches:
                res.cigartuples = elide_mismatches_from_cigar(res.cigartuples)
        return res


def clip_cigartuples(align_result, min_aligned_bases_left=5, min_aligned_bases_right=5):
    """Soft-clip unaligned flanks and aligned blocks shorter than the thresholds (as pywfa)."""
    ct = align_result.cigartuples
    if not ct:
        return align_result
    i = 0
    text_start = pattern_start = 0
    for i in range(len(ct)):
        op, length = ct[i]
        if op == 0:
            if length >= min_aligned_bases_left:
                break
            text_start += length
            pattern_start += length
        elif op == 2:
            pattern_start += length
        elif op == 8:
            text_start += length
            pattern_start += length
        elif op == 1:
            text_start += length
    text_end = align_result.text_length
    pattern_end = align_result.pattern_length
    j = len(ct) - 1
    for j in range(len(ct) - 1, -1, -1):
        op, length = ct[j]
        if op == 0:
            if length >= min_aligned_bases_right:
                break
            text_end -= length
            pattern_end -= length
        elif op == 2:
            pattern_end -= length
        elif op == 8:
            pattern_end -= length
            text_end -= length
        elif op == 1:
            text_end -= length
    modified = []
    if align_result.text_start + text_start > 0:
        modified.append((4, text_start))
    modified += ct[i:j + 1]
    if align_result.text_length - text_end > 0:
        modified.append((4, align_result.text_length - text_end))
    align_result.cigartuples = modified
    align_result.text_start, align_result.text_end = text_start, text_end
    align_result.pattern_start, align_result.pattern_end = pattern_start, pattern_end
    return align_result


def elide_mismatches_from_cigar(cigartuples):
    """Merge mismatches (X) into match blocks (M)."""
    if not cigartuples:
        return []
    modified, block = [], 0
    for op, length in cigartuples:
        if op != 8 and op != 0:
            if block:
                modified.append((0, block))
                block = 0
            modified.append((op, length))
        else:
            block += length
    if block:
        modified.append((0, block))
    return modified


def cigartuples_to_str(cigartuples):
    """CIGAR tuples to a CIGAR string, e.g. [(0, 5), (8, 1)] -> '5M1X'."""
    if not cigartuples:
        return ""
    return "".join(f"{length}{_STR_CODES[op]}" for op, length in cigartuples)
