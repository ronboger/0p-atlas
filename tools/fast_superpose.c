/* Fast C kernel for semi-global TM-style DP alignment in server.py::dp_align().
 * Matches the Python/NumPy recurrence:
 *   S[i,j] = 1 / (1 + ||A[i] - B[j]||^2 / d0^2)
 *   H[i,j] = max(H[i-1,j-1] + S[i-1,j-1], H[i-1,j] + gap, H[i,j-1] + gap)
 *   H[i,0] = 0, H[0,j] = 0 (free end gaps)
 * Computes distances row-by-row in L1 cache without allocating an L1*L2 float matrix.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

int dp_align_f32(const float *A, int L1, const float *B, int L2,
                 float d0, float gap,
                 int32_t *out_a, int32_t *out_b)
{
    if (L1 <= 0 || L2 <= 0 || !A || !B || !out_a || !out_b) {
        return 0;
    }
    const float inv_d0_2 = 1.0f / (d0 * d0);
    const size_t stride = (size_t)L2 + 1;
    uint8_t *ptr = (uint8_t *)malloc(((size_t)L1 + 1) * stride);
    float *hprev = (float *)calloc(stride, sizeof(float));
    float *hcur = (float *)malloc(stride * sizeof(float));
    if (!ptr || !hprev || !hcur) {
        free(ptr);
        free(hprev);
        free(hcur);
        return -1;
    }

    memset(ptr, 0, stride);
    float best_lastcol = -1e30f;
    int best_i = 0;

    for (int i = 1; i <= L1; ++i) {
        const float ax = A[3 * (i - 1) + 0];
        const float ay = A[3 * (i - 1) + 1];
        const float az = A[3 * (i - 1) + 2];
        uint8_t *prow = ptr + (size_t)i * stride;
        prow[0] = 0;
        hcur[0] = 0.0f;
        float left_h = 0.0f;

        for (int j = 1; j <= L2; ++j) {
            const float dx = ax - B[3 * (j - 1) + 0];
            const float dy = ay - B[3 * (j - 1) + 1];
            const float dz = az - B[3 * (j - 1) + 2];
            const float d2 = dx * dx + dy * dy + dz * dz;
            const float s = 1.0f / (1.0f + d2 * inv_d0_2);

            const float diag = hprev[j - 1] + s;
            const float up = hprev[j] + gap;
            float best;
            uint8_t p;
            if (diag >= up) {
                best = diag;
                p = 0;
            } else {
                best = up;
                p = 1;
            }
            const float left = left_h + gap;
            if (left > best + 1e-6f) {
                best = left;
                p = 2;
            }
            hcur[j] = best;
            prow[j] = p;
            left_h = best;
        }

        if (hcur[L2] > best_lastcol) {
            best_lastcol = hcur[L2];
            best_i = i;
        }

        float *tmp = hprev;
        hprev = hcur;
        hcur = tmp;
    }

    float best_lastrow = hprev[0];
    int best_j = 0;
    for (int j = 1; j <= L2; ++j) {
        if (hprev[j] > best_lastrow) {
            best_lastrow = hprev[j];
            best_j = j;
        }
    }

    int i, j;
    if (best_lastrow >= best_lastcol) {
        i = L1;
        j = best_j;
    } else {
        i = best_i;
        j = L2;
    }

    int n = 0;
    while (i > 0 && j > 0) {
        const uint8_t p = ptr[(size_t)i * stride + (size_t)j];
        if (p == 0) {
            out_a[n] = i - 1;
            out_b[n] = j - 1;
            ++n;
            --i;
            --j;
        } else if (p == 1) {
            --i;
        } else {
            --j;
        }
    }

    /* Reverse into ascending order */
    for (int lo = 0, hi = n - 1; lo < hi; ++lo, --hi) {
        int32_t ta = out_a[lo]; out_a[lo] = out_a[hi]; out_a[hi] = ta;
        int32_t tb = out_b[lo]; out_b[lo] = out_b[hi]; out_b[hi] = tb;
    }

    free(ptr);
    free(hprev);
    free(hcur);
    return n;
}
