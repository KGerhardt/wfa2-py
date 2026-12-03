import pytest

from wfa2py import (WavefrontAligner, cigartuples_to_str, elide_mismatches_from_cigar,
                    WFA2_LIB_VERSION)


def test_mismatch():
    r = WavefrontAligner("ACGTACGTAC")("ACGTTCGTAC")
    assert r.cigartuples == [(0, 4), (8, 1), (0, 5)]
    assert r.score == -4
    assert r.cigarstring == "4M1X5M"
    assert (r.pattern_start, r.pattern_end, r.text_start, r.text_end) == (0, 10, 0, 10)


def test_insertion_and_deletion_codes():
    # Text has an extra base -> insertion (1); pattern has an extra base -> deletion (2).
    assert (1, 1) in WavefrontAligner("ACGTACGTAC")("ACGTAACGTAC").cigartuples
    assert (2, 1) in WavefrontAligner("ACGTAACGTAC")("ACGTACGTAC").cigartuples


def test_ends_free_tsd_setup():
    # The TIR-Learner TSD set-up: free gaps at pattern start and text end.
    r = WavefrontAligner("GGTA", pattern_begin_free=1, text_end_free=1)("GTAC")
    assert r.cigartuples[0] == (2, 1)
    assert r.pattern_start == 1


def test_pattern_reuse_and_override():
    a = WavefrontAligner("ACGT")
    assert a("ACGT").score == 0
    assert a("ACGA", pattern="ACGA").score == 0


def test_result_has_dict():
    d = WavefrontAligner("ACGT")("ACGT").__dict__
    assert d["pattern_start"] == 0 and d["text_start"] == 0


def test_ends_free_longer_than_sequence_raises():
    with pytest.raises(ValueError):
        WavefrontAligner("AC", pattern_begin_free=1, text_end_free=1)("")


def test_bad_arguments_raise():
    for kwargs in ({"distance": "edit"}, {"scope": "x"}, {"span": "x"}, {"heuristic": "x"}):
        with pytest.raises(ValueError):
            WavefrontAligner("ACGT", **kwargs)


def test_missing_pattern_raises():
    with pytest.raises(ValueError):
        WavefrontAligner()("ACGT")


def test_helpers():
    assert cigartuples_to_str([(0, 3), (8, 1), (1, 2)]) == "3M1X2I"
    assert elide_mismatches_from_cigar([(0, 3), (8, 1), (0, 2), (1, 1)]) == [(0, 6), (1, 1)]


def test_version():
    assert WFA2_LIB_VERSION == "2.3.6"
