/*------------------------------------------------------------------------------
 * compactnsearch_rattle.h : C ABI header for proved Rattle CompactNSearch kernels
 *
 * Links against `libcompactnsearch_rattle.so` built from `rattle_opt/` on x86-64 Linux.
 * Every slice parameter in Rattle (`&[f64]` / `&mut [f64]` / `&mut [u32]`) crosses
 * the C ABI as an explicit `(pointer, element_count)` pair.
 *
 * Preconditions (matching the `requires` contracts in `rattle_opt/src/lib.rt`):
 *   - All pointers are non-NULL and valid for at least `*_len` elements.
 *   - Output buffers (`out_ptr`, `hits_ptr`) do not alias input coordinate arrays.
 *   - For `sqdist3_batch_{base,opt}`:
 *       cx_len >= n, cy_len >= n, cz_len >= n, out_len >= n.
 *   - For `filter_cell_base`:
 *       b_begin <= b_end <= 4294967295,
 *       cx_len >= b_end, cy_len >= b_end, cz_len >= b_end,
 *       hits_len >= b_end - b_begin.
 *   - For `filter_cell_opt` (padded SoA + 4-element hit padding):
 *       b_begin <= b_end, b_end + 4 <= 4294967295,
 *       cx_len >= b_end + 4, cy_len >= b_end + 4, cz_len >= b_end + 4,
 *       hits_len >= (b_end - b_begin) + 4.
 *----------------------------------------------------------------------------*/
#ifndef COMPACTNSEARCH_RATTLE_H
#define COMPACTNSEARCH_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Scalar binary64 3D squared distance batch (Regime B, exact non-FMA order).
 * Preconditions: cx_len >= n, cy_len >= n, cz_len >= n, out_len >= n.
 */
void compactnsearch_rattle_sqdist3_batch_base(
    double ax, double ay, double az,
    const double* cx_ptr, size_t cx_len,
    const double* cy_ptr, size_t cy_len,
    const double* cz_ptr, size_t cz_len,
    size_t n,
    double* out_ptr, size_t out_len);

/**
 * 4-lane AVX2 f64x4 3D squared distance batch (proved 0 ULP vs scalar).
 * Preconditions: cx_len >= n, cy_len >= n, cz_len >= n, out_len >= n.
 */
void compactnsearch_rattle_sqdist3_batch_opt(
    double ax, double ay, double az,
    const double* cx_ptr, size_t cx_len,
    const double* cy_ptr, size_t cy_len,
    const double* cz_ptr, size_t cz_len,
    size_t n,
    double* out_ptr, size_t out_len);

/**
 * Scalar binary64 branchless cell-candidate neighbor filter (`sqdist3 < r2`).
 * Preconditions: b_begin <= b_end <= UINT32_MAX; cx/cy/cz_len >= b_end; hits_len >= b_end - b_begin.
 * Returns number of hits written to `hits_ptr[0..return_value]` in ascending slot order.
 */
size_t compactnsearch_rattle_filter_cell_base(
    double ax, double ay, double az, double r2,
    const double* cx_ptr, size_t cx_len,
    const double* cy_ptr, size_t cy_len,
    const double* cz_ptr, size_t cz_len,
    size_t b_begin, size_t b_end,
    uint32_t* hits_ptr, size_t hits_len);

/**
 * 4-lane AVX2 f64x4 padded-SoA neighbor filter (proved bit-exact vs scalar).
 * Preconditions: b_begin <= b_end; b_end + 4 <= UINT32_MAX;
 *                cx/cy/cz_len >= b_end + 4; hits_len >= (b_end - b_begin) + 4.
 * Returns number of hits written to `hits_ptr[0..return_value]` in ascending slot order.
 */
size_t compactnsearch_rattle_filter_cell_opt(
    double ax, double ay, double az, double r2,
    const double* cx_ptr, size_t cx_len,
    const double* cy_ptr, size_t cy_len,
    const double* cz_ptr, size_t cz_len,
    size_t b_begin, size_t b_end,
    uint32_t* hits_ptr, size_t hits_len);

#ifdef __cplusplus
}
#endif

#endif /* COMPACTNSEARCH_RATTLE_H */
