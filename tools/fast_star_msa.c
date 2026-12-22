#include <stdint.h>
#include <stdlib.h>
#ifdef __AVX2__
#include <immintrin.h>
#endif

/* H directions use the low two bits. The remaining bits mark gap extensions. */
enum { DIAGONAL = 1, UP = 2, LEFT = 3, EXTEND_UP = 4, EXTEND_LEFT = 8 };

int gotoh_local(const float *score, int nq, int nt, float gap_open,
                float gap_extend, int32_t *mapping)
{
    for (int i = 0; i < nq; ++i)
        mapping[i] = -1;
    if (nq == 0 || nt == 0)
        return 0;

    /* Cells on the same anti-diagonal are independent and can use SIMD.
       Index rolling DP arrays by query row, with one boundary cell at zero. */
    size_t stride = (size_t)nq + 1;
    uint8_t *trace = malloc((nq + (size_t)nt + 1) * stride);
    float *work = calloc(8 * stride, sizeof(*work));
    if (!trace || !work) {
        free(trace);
        free(work);
        return -1;
    }
    float *h = work, *before = h + stride, *diagonal = before + stride;
    float *up = diagonal + stride, *old_up = up + stride;
    float *left = old_up + stride, *old_left = left + stride;
    float *sub = old_left + stride;
    for (size_t i = 0; i < stride; ++i)
        old_up[i] = up[i] = old_left[i] = left[i] = -gap_open;

    float best = 0.0f;
    int best_i = 0, best_j = 0;
    for (int d = 2; d <= nq + nt; ++d) {
        int lo = d > nt ? d - nt : 1;
        int hi = d <= nq ? d - 1 : nq;
        uint8_t *restrict dir = trace + d * stride;
        for (int i = lo; i <= hi; ++i)
            sub[i] = score[(size_t)(i - 1) * nt + (d - i - 1)];

        const float *restrict prev = before, *restrict diag = diagonal;
        const float *restrict prev_up = old_up, *restrict prev_left = old_left;
        float *restrict next_h = h, *restrict next_up = up, *restrict next_left = left;
        int i = lo;
#ifdef __AVX2__
        __m256 open = _mm256_set1_ps(gap_open), extend = _mm256_set1_ps(gap_extend);
        __m256 zero = _mm256_setzero_ps();
        for (; i + 7 <= hi; i += 8) {
            __m256 ou = _mm256_sub_ps(_mm256_loadu_ps(prev + i - 1), open);
            __m256 ol = _mm256_sub_ps(_mm256_loadu_ps(prev + i), open);
            __m256 eu = _mm256_sub_ps(_mm256_loadu_ps(prev_up + i - 1), extend);
            __m256 el = _mm256_sub_ps(_mm256_loadu_ps(prev_left + i), extend);
            __m256 u = _mm256_max_ps(eu, ou), l = _mm256_max_ps(el, ol);
            __m256 gap = _mm256_max_ps(l, u);
            __m256 match = _mm256_add_ps(_mm256_loadu_ps(diag + i - 1), _mm256_loadu_ps(sub + i));
            __m256 value = _mm256_max_ps(gap, match);
            _mm256_storeu_ps(next_h + i, _mm256_max_ps(zero, value));
            _mm256_storeu_ps(next_up + i, u);
            _mm256_storeu_ps(next_left + i, l);
            __m256i direction = _mm256_blendv_epi8(_mm256_set1_epi32(UP), _mm256_set1_epi32(LEFT),
                _mm256_castps_si256(_mm256_cmp_ps(l, u, _CMP_GT_OQ)));
            direction = _mm256_blendv_epi8(direction, _mm256_set1_epi32(DIAGONAL),
                _mm256_castps_si256(_mm256_cmp_ps(match, gap, _CMP_GE_OQ)));
            direction = _mm256_and_si256(direction, _mm256_castps_si256(_mm256_cmp_ps(value, zero, _CMP_GT_OQ)));
            direction = _mm256_or_si256(direction, _mm256_and_si256(_mm256_set1_epi32(EXTEND_UP),
                _mm256_castps_si256(_mm256_cmp_ps(eu, ou, _CMP_GT_OQ))));
            direction = _mm256_or_si256(direction, _mm256_and_si256(_mm256_set1_epi32(EXTEND_LEFT),
                _mm256_castps_si256(_mm256_cmp_ps(el, ol, _CMP_GT_OQ))));
            __m128i packed = _mm_packs_epi32(_mm256_castsi256_si128(direction),
                                            _mm256_extracti128_si256(direction, 1));
            _mm_storel_epi64((__m128i *)(dir + i), _mm_packus_epi16(packed, packed));
        }
#endif
        for (; i <= hi; ++i) {
            float ou = prev[i - 1] - gap_open, eu = prev_up[i - 1] - gap_extend;
            float ol = prev[i] - gap_open, el = prev_left[i] - gap_extend;
            float u = eu > ou ? eu : ou, l = el > ol ? el : ol;
            next_up[i] = u;
            next_left[i] = l;
            float match = diag[i - 1] + sub[i], gap = l > u ? l : u;
            float value = gap > match ? gap : match;
            next_h[i] = value > 0.0f ? value : 0.0f;
            int direction = DIAGONAL + (gap > match) * (1 + (l > u));
            dir[i] = direction * (value > 0.0f) | (eu > ou) * EXTEND_UP | (el > ol) * EXTEND_LEFT;
        }
        for (int i = lo; i <= hi; ++i) {
            int j = d - i;
            if (h[i] > best || (h[i] == best && i < best_i)) {
                best = h[i];
                best_i = i;
                best_j = j;
            }
        }
        float *swap = diagonal;
        diagonal = before; before = h; h = swap;
        swap = old_up; old_up = up; up = swap;
        swap = old_left; old_left = left; left = swap;
    }

    int i = best_i, j = best_j, state = 0;
    while (i > 0 && j > 0) {
        uint8_t cell = trace[(i + (size_t)j) * stride + i];
        if (state == 0)
            state = cell & 3;
        if (state == DIAGONAL) {
            mapping[--i] = --j;
            state = 0;
        } else if (state == UP) {
            --i;
            state = (cell & EXTEND_UP) ? UP : 0;
        } else if (state == LEFT) {
            --j;
            state = (cell & EXTEND_LEFT) ? LEFT : 0;
        } else {
            break;
        }
    }

    free(trace);
    free(work);
    return 0;
}
