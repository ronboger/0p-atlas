#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define HAVE_AVX2_KERNEL 1
#define AVX2_TARGET __attribute__((target("avx2")))
#endif

/* The low three bits record the H predecessor. Gap states have one flag each. */
enum { STOP, DIAG, U1, L1, U2, L2 };
enum { EXT_U1 = 8, EXT_L1 = 16, EXT_U2 = 32, EXT_L2 = 64 };

struct Gap {
    float open, extend;
};

struct Row {
    float *h, *before, *diagonal, *sub;
    float *gap[4], *old_gap[4];
};

static int cpu_has_avx2(void)
{
#ifdef HAVE_AVX2_KERNEL
    static int cached;
    int result = __atomic_load_n(&cached, __ATOMIC_RELAXED);
    if (result == 0) {
        result = __builtin_cpu_supports("avx2") ? 1 : -1;
        __atomic_store_n(&cached, result, __ATOMIC_RELAXED);
    }
    return result > 0;
#else
    return 0;
#endif
}

static void scalar_row(const struct Row *row, const struct Gap *penalty,
                       int states, uint8_t *trace, int lo, int hi)
{
    for (int i = lo; i <= hi; ++i) {
        float best = 0.0f;
        int direction = U1, flags = 0;
        for (int g = 0; g < states; ++g) {
            int prev_i = i - 1 + (g & 1);
            float opened = row->before[prev_i] - penalty[g / 2].open;
            float extended = row->old_gap[g][prev_i] - penalty[g / 2].extend;
            float value = extended > opened ? extended : opened;
            row->gap[g][i] = value;
            flags |= (extended > opened) * (EXT_U1 << g);
            if (g == 0 || value > best) {
                best = value;
                direction = U1 + g;
            }
        }
        float match = row->diagonal[i - 1] + row->sub[i];
        if (!(best > match)) {
            best = match;
            direction = DIAG;
        }
        row->h[i] = best > 0.0f ? best : 0.0f;
        trace[i - lo] = flags | (best > 0.0f ? direction : STOP);
    }
}

#ifdef HAVE_AVX2_KERNEL
static AVX2_TARGET int avx2_row(const struct Row *row, const struct Gap *penalty,
                               int states, uint8_t *trace, int lo, int hi)
{
    __m256 opens[2], extends[2];
    for (int pair = 0; pair < states / 2; ++pair) {
        opens[pair] = _mm256_set1_ps(penalty[pair].open);
        extends[pair] = _mm256_set1_ps(penalty[pair].extend);
    }
    __m256 zero = _mm256_setzero_ps();
    int i = lo;
    for (; hi - i >= 7; i += 8) {
        __m256 best = zero;
        __m256i direction = _mm256_set1_epi32(U1);
        __m256i flags = _mm256_setzero_si256();
        for (int g = 0; g < states; ++g) {
            int prev_i = i - 1 + (g & 1);
            __m256 opened = _mm256_sub_ps(_mm256_loadu_ps(row->before + prev_i),
                                          opens[g / 2]);
            __m256 extended = _mm256_sub_ps(_mm256_loadu_ps(row->old_gap[g] + prev_i),
                                            extends[g / 2]);
            __m256 value = _mm256_max_ps(extended, opened);
            _mm256_storeu_ps(row->gap[g] + i, value);
            if (g == 0) {
                best = value;
            } else {
                __m256i wins = _mm256_castps_si256(_mm256_cmp_ps(value, best, _CMP_GT_OQ));
                direction = _mm256_blendv_epi8(direction, _mm256_set1_epi32(U1 + g), wins);
                best = _mm256_max_ps(value, best);
            }
            flags = _mm256_or_si256(flags, _mm256_and_si256(_mm256_set1_epi32(EXT_U1 << g),
                _mm256_castps_si256(_mm256_cmp_ps(extended, opened, _CMP_GT_OQ))));
        }
        __m256 match = _mm256_add_ps(_mm256_loadu_ps(row->diagonal + i - 1),
                                    _mm256_loadu_ps(row->sub + i));
        __m256i gap_wins = _mm256_castps_si256(_mm256_cmp_ps(best, match, _CMP_GT_OQ));
        direction = _mm256_blendv_epi8(_mm256_set1_epi32(DIAG), direction, gap_wins);
        best = _mm256_max_ps(best, match);
        _mm256_storeu_ps(row->h + i, _mm256_max_ps(best, zero));
        direction = _mm256_and_si256(direction,
            _mm256_castps_si256(_mm256_cmp_ps(best, zero, _CMP_GT_OQ)));
        __m256i cell = _mm256_or_si256(direction, flags);
        __m128i packed = _mm_packs_epi32(_mm256_castsi256_si128(cell),
                                        _mm256_extracti128_si256(cell, 1));
        _mm_storel_epi64((__m128i *)(trace + (i - lo)), _mm_packus_epi16(packed, packed));
    }
    return i;
}
#endif

/* Trace stores just the valid cells on each anti-diagonal. */
static size_t trace_offset(size_t d, size_t nq, size_t nt)
{
    size_t short_side = nq < nt ? nq : nt, long_side = nq < nt ? nt : nq;
    if (d <= short_side + 1)
        return (d - 2) * (d - 1) / 2;
    if (d <= long_side + 1)
        return short_side * (short_side + 1) / 2 + (d - short_side - 2) * short_side;
    size_t remaining = nq + nt - d + 1;
    return nq * nt - remaining * (remaining + 1) / 2;
}

static int align_local(const float *score, int nq, int nt, const struct Gap *penalty,
                       int states, int32_t *mapping, int use_avx2)
{
    for (int i = 0; i < nq; ++i)
        mapping[i] = -1;
    if (nq <= 0 || nt <= 0)
        return 0;

    size_t stride = (size_t)nq + 1;
    size_t rows = 4 + 2 * (size_t)states;
    if ((size_t)nq > SIZE_MAX / (size_t)nt || stride > SIZE_MAX / rows / sizeof(float))
        return -1;
    uint8_t *trace = malloc((size_t)nq * nt);
    float *work = calloc(rows * stride, sizeof(*work));
    if (!trace || !work) {
        free(trace);
        free(work);
        return -1;
    }
    struct Row row = { .h = work, .before = work + stride,
                       .diagonal = work + 2 * stride, .sub = work + 3 * stride };
    for (int g = 0; g < states; ++g) {
        row.gap[g] = work + (4 + 2 * g) * stride;
        row.old_gap[g] = row.gap[g] + stride;
        /* Preserve the single-affine boundary values used by existing callers. */
        float boundary = states == 2 ? -penalty[0].open : -INFINITY;
        for (size_t i = 0; i < stride; ++i)
            row.gap[g][i] = row.old_gap[g][i] = boundary;
    }

    float best = 0.0f;
    int best_i = 0, best_j = 0;
    uint8_t *cells = trace;
    for (size_t d = 2; d <= (size_t)nq + nt; ++d) {
        int lo = d > (size_t)nt ? (int)(d - nt) : 1;
        int hi = d <= (size_t)nq ? (int)(d - 1) : nq;
        for (int i = lo; i <= hi; ++i)
            row.sub[i] = score[(size_t)(i - 1) * nt + (d - i - 1)];

        int tail = lo;
#ifdef HAVE_AVX2_KERNEL
        if (use_avx2 && hi - lo >= 7)
            tail = avx2_row(&row, penalty, states, cells, lo, hi);
#else
        (void)use_avx2;
#endif
        scalar_row(&row, penalty, states, cells + (tail - lo), tail, hi);
        cells += hi - lo + 1;
        for (int i = lo; i <= hi; ++i) {
            if (row.h[i] > best || (row.h[i] == best && i < best_i)) {
                best = row.h[i];
                best_i = i;
                best_j = (int)(d - i);
            }
        }
        float *swap = row.diagonal;
        row.diagonal = row.before;
        row.before = row.h;
        row.h = swap;
        for (int g = 0; g < states; ++g) {
            swap = row.old_gap[g];
            row.old_gap[g] = row.gap[g];
            row.gap[g] = swap;
        }
    }

    int i = best_i, j = best_j, state = STOP;
    while (i > 0 && j > 0) {
        size_t d = (size_t)i + j;
        size_t lo = d > (size_t)nt ? d - nt : 1;
        uint8_t cell = trace[trace_offset(d, nq, nt) + i - lo];
        if (state == STOP)
            state = cell & 7;
        if (state == STOP)
            break;
        if (state == DIAG) {
            mapping[--i] = --j;
            state = STOP;
        } else {
            int gap = state - U1;
            i -= !(gap & 1);
            j -= gap & 1;
            if (!(cell & (EXT_U1 << gap)))
                state = STOP;
        }
    }

    free(trace);
    free(work);
    return 0;
}

int gotoh_local(const float *score, int nq, int nt, float gap_open,
                float gap_extend, int32_t *mapping)
{
    const struct Gap penalty[] = {{gap_open, gap_extend}};
    return align_local(score, nq, nt, penalty, 2, mapping, cpu_has_avx2());
}

int gotoh_local_deep(const float *score, int nq, int nt, float open1, float extend1,
                     float open2, float extend2, int32_t *mapping)
{
    const struct Gap penalty[] = {{open1, extend1}, {open2, extend2}};
    return align_local(score, nq, nt, penalty, 4, mapping, cpu_has_avx2());
}
