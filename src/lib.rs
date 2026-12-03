//! Rust/PyO3 core for wfa2py. The Python package (python/wfa2py) wraps this
//! in a pywfa-compatible API; this layer only owns the aligner and turns the
//! raw WFA2 operation string into pywfa-style (op, length) tuples.

use std::os::raw::{c_char, c_int, c_void};

use pyo3::exceptions::{PyMemoryError, PyValueError};
use pyo3::prelude::*;

extern "C" {
    fn wfa2py_new(
        distance: c_int, match_: c_int, mismatch: c_int,
        gap_opening: c_int, gap_extension: c_int, gap_opening2: c_int, gap_extension2: c_int,
        score_only: c_int, ends_free: c_int,
        pattern_begin_free: c_int, pattern_end_free: c_int,
        text_begin_free: c_int, text_end_free: c_int,
        heuristic: c_int, min_wavefront_length: c_int, max_distance_threshold: c_int,
        steps_between_cutoffs: c_int, xdrop: c_int,
    ) -> *mut c_void;
    fn wfa2py_delete(aligner: *mut c_void);
    fn wfa2py_align(aligner: *mut c_void, pattern: *const c_char, pattern_len: c_int,
                    text: *const c_char, text_len: c_int) -> c_int;
    fn wfa2py_score(aligner: *mut c_void) -> c_int;
    fn wfa2py_status(aligner: *mut c_void) -> c_int;
    fn wfa2py_operations(aligner: *mut c_void, ops: *mut *const c_char) -> c_int;
}

/// pywfa / SAM operation codes: M=0 I=1 D=2 N=3 S=4 H=5 P=6 '='=7 X=8 B=9.
/// WFA2 emits 'M' for a match and 'X' for a mismatch, so a match is code 0, as in pywfa.
fn op_code(op: u8) -> u8 {
    match op {
        b'M' => 0, b'I' => 1, b'D' => 2, b'N' => 3, b'S' => 4,
        b'H' => 5, b'P' => 6, b'=' => 7, b'X' => 8, b'B' => 9,
        _ => 0, // pywfa maps any unknown char to 0 as well
    }
}

fn to_c_len(n: usize, what: &str) -> PyResult<c_int> {
    c_int::try_from(n).map_err(|_| PyValueError::new_err(format!("{what} is too long")))
}

#[pyclass(unsendable)]
struct Aligner {
    ptr: *mut c_void,
}

#[pymethods]
impl Aligner {
    #[new]
    #[allow(clippy::too_many_arguments)]
    fn new(
        distance: i32, match_: i32, mismatch: i32,
        gap_opening: i32, gap_extension: i32, gap_opening2: i32, gap_extension2: i32,
        score_only: bool, ends_free: bool,
        pattern_begin_free: i32, pattern_end_free: i32,
        text_begin_free: i32, text_end_free: i32,
        heuristic: i32, min_wavefront_length: i32, max_distance_threshold: i32,
        steps_between_cutoffs: i32, xdrop: i32,
    ) -> PyResult<Self> {
        let ptr = unsafe {
            wfa2py_new(
                distance, match_, mismatch, gap_opening, gap_extension, gap_opening2, gap_extension2,
                score_only as c_int, ends_free as c_int,
                pattern_begin_free, pattern_end_free, text_begin_free, text_end_free,
                heuristic, min_wavefront_length, max_distance_threshold, steps_between_cutoffs, xdrop,
            )
        };
        if ptr.is_null() {
            return Err(PyMemoryError::new_err("WFA2 could not allocate an aligner"));
        }
        Ok(Aligner { ptr })
    }

    /// Aligns `text` against `pattern`. Returns (score, status, cigartuples).
    fn align(&mut self, pattern: &str, text: &str) -> PyResult<(i32, i32, Vec<(u8, u32)>)> {
        let p = pattern.as_bytes();
        let t = text.as_bytes();
        let (pl, tl) = (to_c_len(p.len(), "pattern")?, to_c_len(t.len(), "text")?);
        let status = unsafe {
            wfa2py_align(self.ptr, p.as_ptr() as *const c_char, pl, t.as_ptr() as *const c_char, tl)
        };
        let score = unsafe { wfa2py_score(self.ptr) };
        Ok((score, status, self.cigartuples()))
    }

    /// Status of the last alignment (0 = OK).
    fn status(&self) -> i32 {
        unsafe { wfa2py_status(self.ptr) }
    }

    /// Run-length encoded operations of the last alignment, as (code, length) tuples.
    fn cigartuples(&self) -> Vec<(u8, u32)> {
        let mut ops: *const c_char = std::ptr::null();
        let n = unsafe { wfa2py_operations(self.ptr, &mut ops) };
        if n <= 0 || ops.is_null() {
            return Vec::new();
        }
        let ops = unsafe { std::slice::from_raw_parts(ops as *const u8, n as usize) };
        let mut out: Vec<(u8, u32)> = Vec::new();
        for &op in ops {
            match out.last_mut() {
                Some((code, len)) if *code == op => *len += 1,
                _ => out.push((op, 1)),
            }
        }
        out.into_iter().map(|(op, len)| (op_code(op), len)).collect()
    }
}

impl Drop for Aligner {
    fn drop(&mut self) {
        unsafe { wfa2py_delete(self.ptr) };
    }
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Aligner>()?;
    m.add("WFA2_LIB_VERSION", "2.3.6")?;
    Ok(())
}
