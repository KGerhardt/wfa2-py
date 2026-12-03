/*
 * Thin C layer over WFA2-lib so the Rust side only deals with plain C types.
 *
 * Unlike pywfa, each aligner gets its OWN copy of the default attributes; pywfa
 * wrote into the global wavefront_aligner_attr_default, so settings could leak
 * between aligners. Every field pywfa sets is set here too, so results match.
 */
#include <stdlib.h>
#include "wavefront/wavefront_align.h"

enum { WFA2PY_AFFINE = 0, WFA2PY_AFFINE2P = 1 };
enum { WFA2PY_HEUR_NONE = 0, WFA2PY_HEUR_ADAPTIVE = 1, WFA2PY_HEUR_XDROP = 2 };

void* wfa2py_new(
    int distance, int match, int mismatch,
    int gap_opening, int gap_extension, int gap_opening2, int gap_extension2,
    int score_only, int ends_free,
    int pattern_begin_free, int pattern_end_free, int text_begin_free, int text_end_free,
    int heuristic, int min_wavefront_length, int max_distance_threshold,
    int steps_between_cutoffs, int xdrop) {
  wavefront_aligner_attr_t attr = wavefront_aligner_attr_default;

  if (distance == WFA2PY_AFFINE2P) {
    attr.distance_metric = gap_affine_2p;
    attr.affine2p_penalties.match = match;
    attr.affine2p_penalties.mismatch = mismatch;
    attr.affine2p_penalties.gap_opening1 = gap_opening;
    attr.affine2p_penalties.gap_extension1 = gap_extension;
    attr.affine2p_penalties.gap_opening2 = gap_opening2;
    attr.affine2p_penalties.gap_extension2 = gap_extension2;
  } else {
    attr.distance_metric = gap_affine;
    attr.affine_penalties.match = match;
    attr.affine_penalties.mismatch = mismatch;
    attr.affine_penalties.gap_opening = gap_opening;
    attr.affine_penalties.gap_extension = gap_extension;
  }

  attr.alignment_scope = score_only ? compute_score : compute_alignment;

  attr.alignment_form.span = ends_free ? alignment_endsfree : alignment_end2end;
  attr.alignment_form.pattern_begin_free = pattern_begin_free;
  attr.alignment_form.pattern_end_free = pattern_end_free;
  attr.alignment_form.text_begin_free = text_begin_free;
  attr.alignment_form.text_end_free = text_end_free;

  if (heuristic == WFA2PY_HEUR_ADAPTIVE) {
    attr.heuristic.strategy = wf_heuristic_wfadaptive;
    attr.heuristic.min_wavefront_length = min_wavefront_length;
    attr.heuristic.max_distance_threshold = max_distance_threshold;
    attr.heuristic.steps_between_cutoffs = steps_between_cutoffs;
  } else if (heuristic == WFA2PY_HEUR_XDROP) {
    attr.heuristic.strategy = wf_heuristic_xdrop;
    attr.heuristic.xdrop = xdrop;
    attr.heuristic.steps_between_cutoffs = steps_between_cutoffs;
  } else {
    attr.heuristic.strategy = wf_heuristic_none;
  }

  return wavefront_aligner_new(&attr);
}

void wfa2py_delete(void* aligner) {
  if (aligner) wavefront_aligner_delete((wavefront_aligner_t*)aligner);
}

/* Returns the WFA2 status code (0 = OK). */
int wfa2py_align(void* aligner, const char* pattern, int pattern_len,
                 const char* text, int text_len) {
  return wavefront_align((wavefront_aligner_t*)aligner,
                         pattern, pattern_len, text, text_len);
}

int wfa2py_score(void* aligner) {
  return ((wavefront_aligner_t*)aligner)->cigar->score;
}

int wfa2py_status(void* aligner) {
  return ((wavefront_aligner_t*)aligner)->align_status.status;
}

/* Points *ops at the raw operation chars ('M','X','I','D') and returns how many there are. */
int wfa2py_operations(void* aligner, const char** ops) {
  cigar_t* cigar = ((wavefront_aligner_t*)aligner)->cigar;
  int n = cigar->end_offset - cigar->begin_offset;
  if (n <= 0) { *ops = NULL; return 0; }
  *ops = cigar->operations + cigar->begin_offset;
  return n;
}
