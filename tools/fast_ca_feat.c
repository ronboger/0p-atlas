/* Exact 55-dimensional 0p descriptors from C-alpha coordinates.
 *
 * This is the published zero-parameter featurizer (doi:10.64898/2026.12.03.771265).
 * It writes the same int8 codes and per-residue scales that the .feat_u8 and .rscale_f32
 * files store, so the server can compute them on demand and skip 34 GB of files.
 * Arithmetic order matters: keep double precision and do not build with -ffast-math
 * or with fused multiply-add contraction.
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define DIM 55
#define Q_MAX 90
#define K_MAX 4
#define N_RADIAL 2049

typedef struct { double x, y, z; } vec3;
typedef struct { double mu[10], sd[10]; } moments;

static inline vec3 sub(vec3 a, vec3 b) { return (vec3){a.x - b.x, a.y - b.y, a.z - b.z}; }
static inline double dot(vec3 a, vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline double norm(vec3 a) { return sqrt(dot(a, a)); }
static inline vec3 cross(vec3 a, vec3 b) {
    return (vec3){a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
static inline vec3 unit(vec3 a) {
    const double n = norm(a), d = n > 1e-10 ? n : 1e-10;
    return (vec3){a.x / d, a.y / d, a.z / d};
}
static inline int finite3(vec3 a) { return isfinite(a.x) && isfinite(a.y) && isfinite(a.z); }

/* Null-model mean and standard deviation of the ten pair channels for a chain of length L. */
static void null_moments(int L, double *wt, moments *m) {
    double r[N_RADIAL], w[N_RADIAL], wsum = 0.0, mu_r = 0.0, var_r = 0.0;
    for (int i = 0; i < N_RADIAL; ++i) {
        r[i] = 3.8 + (20.0 - 3.8) * ((double)i / (double)(N_RADIAL - 1));
        w[i] = (r[i] * r[i]) * exp(-(r[i] * r[i]) / 32.0);
        wsum += w[i];
    }
    for (int i = 0; i < N_RADIAL; ++i) { w[i] /= wsum; mu_r += w[i] * r[i]; }
    for (int i = 0; i < N_RADIAL; ++i) { const double d = r[i] - mu_r; var_r += w[i] * d * d; }

    double sd_sep4 = 3.0, sd_log = log1p((double)(L > 2 ? L : 2)), mu_f = 0.1, sd_f = 0.15;
    if (L >= 4) {
        double s4 = 0.0, sl = 0.0, mf = 0.0, sf2 = 0.0;
        wsum = 0.0;
        for (int d = 2; d < L; ++d) wsum += wt[d - 2] = ((double)L - d) * pow((double)d, -1.5);
        for (int d = 2; d < L; ++d) {
            const double p = wt[d - 2] / wsum, c4 = d < 4 ? d : 4.0, lg = log1p((double)d);
            const double f = (double)d / (double)L;
            s4 += p * c4 * c4;
            sl += p * lg * lg;
            mf += p * f;
            sf2 += p * f * f;
        }
        const double var_f = sf2 - mf * mf;
        sd_sep4 = sqrt(s4);
        sd_log = sqrt(sl);
        mu_f = mf;
        sd_f = sqrt(var_f > 1e-6 ? var_f : 1e-6);
    }
    const double s_cos = 1.0 / sqrt(3.0);
    *m = (moments){
        {1.0 / 3.0, 0, 0, 0, mu_r, 0, 0, mu_f, 0, 0},
        {0.5 * s_cos, s_cos, s_cos, s_cos, sqrt(var_r), sd_sep4, sd_log, sd_f, sqrt(2.0) / 3.0, s_cos}};
}

static inline void insert_nearest(double d2, int j, int K, double *best_d2, int *best_j) {
    int pos = K - 1;
    for (; pos > 0 && d2 < best_d2[pos - 1]; --pos) {
        best_d2[pos] = best_d2[pos - 1];
        best_j[pos] = best_j[pos - 1];
    }
    best_d2[pos] = d2;
    best_j[pos] = j;
}

/* Fill best_* with the K nearest packed centres to (c.x, c.y, c.z) in [begin, end). Blocks with no
 * candidate are rejected with a vectorized comparison, so few distances reach the insertion step.
 * AVX2 changes the speed only: without FMA every lane rounds exactly like the scalar code. */
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && defined(__linux__)
__attribute__((target_clones("avx2", "default")))
#endif
static void scan_nearest(const double *restrict vx, const double *restrict vy, const double *restrict vz,
                         const int *restrict index, int begin, int end, vec3 c, int K,
                         double *restrict best_d2, int *restrict best_j) {
    enum { BLOCK = 32 };
    double d2[BLOCK];
    for (int b0 = begin; b0 < end; b0 += BLOCK) {
        const int len = end - b0 < BLOCK ? end - b0 : BLOCK;
        const double *px = vx + b0, *py = vy + b0, *pz = vz + b0, limit = best_d2[K - 1];
        int64_t hits = 0;
        for (int b = 0; b < len; ++b) {
            const double dx = px[b] - c.x, dy = py[b] - c.y, dz = pz[b] - c.z;
            d2[b] = dx * dx + dy * dy + dz * dz;
            hits += d2[b] < limit;
        }
        if (!hits) continue;
        for (int b = 0; b < len; ++b)
            if (d2[b] < best_d2[K - 1]) insert_nearest(d2[b], index[b0 + b], K, best_d2, best_j);
    }
}

/* ca: planar float32 [3, L]. feat_u8: [L, 55]. rscale: [L]. Returns 0, or -1 on bad input or no memory. */
int ca_feat55(const float *ca, int L, uint8_t *feat_u8, float *rscale) {
    if (!ca || !feat_u8 || !rscale || L <= 0) return -1;
    memset(feat_u8, Q_MAX, (size_t)L * DIM);   /* a zero descriptor, kept for residues without a frame */
    memset(rscale, 0, (size_t)L * sizeof(float));
    if (L < 3) return 0;

    const size_t n = (size_t)L;
    vec3 *vecs = malloc(4 * n * sizeof(vec3));
    double *nums = malloc(4 * n * sizeof(double));
    int *ints = malloc(3 * n * sizeof(int));
    if (!vecs || !nums || !ints) {
        free(vecs); free(nums); free(ints);
        return -1;
    }
    vec3 *x = vecs, *u1 = x + n, *u2 = u1 + n, *normal = u2 + n;
    double *vx = nums, *vy = vx + n, *vz = vy + n, *wt = vz + n;
    int *seg = ints, *slot = seg + n, *index = slot + n;   /* slot[i]: position of i in the packed list, or -1 */

    for (int i = 0; i < L; ++i) {
        x[i] = (vec3){ca[i], ca[n + i], ca[2 * n + i]};
        seg[i] = i ? seg[i - 1] : 1;
        if (i) {
            const double d = norm(sub(x[i], x[i - 1]));
            if (!(d > 2.5 && d < 4.5)) ++seg[i];
        }
    }
    /* Pack virtual-centre coordinates of chain-interior residues, so the neighbour scan vectorizes. */
    int m = 0;
    for (int i = 0; i < L; ++i) {
        const int prev = i ? i - 1 : 0, next = i < L - 1 ? i + 1 : L - 1;
        u1[i] = unit(sub(x[i], x[prev]));
        u2[i] = unit(sub(x[next], x[i]));
        normal[i] = unit(cross(u1[i], u2[i]));
        slot[i] = -1;
        if (i == 0 || i == L - 1 || seg[i - 1] != seg[i] || seg[i] != seg[i + 1]) continue;
        vec3 v = {2.0 * x[i].x - 0.5 * (x[i - 1].x + x[i + 1].x),
                  2.0 * x[i].y - 0.5 * (x[i - 1].y + x[i + 1].y),
                  2.0 * x[i].z - 0.5 * (x[i - 1].z + x[i + 1].z)};
        if (!finite3(v)) v = x[i];
        vx[m] = v.x; vy[m] = v.y; vz[m] = v.z;
        index[m] = i;
        slot[i] = m++;
    }

    moments mom;
    null_moments(L, wt, &mom);
    const double inv_s10 = 1.0 / sqrt(10.0), inv_s45 = 1.0 / sqrt(45.0), inv_L = 1.0 / (double)L;
    const int K = L - 1 < K_MAX ? L - 1 : K_MAX;

    for (int a = 0; a < m; ++a) {
        const int i = index[a];
        if (!finite3(x[i])) continue;
        /* Skip the residue itself and its bonded neighbours, unless nothing else exists. */
        int lo = a, hi = a + 1;
        if (slot[i - 1] >= 0 && seg[i - 1] == seg[i]) --lo;
        if (slot[i + 1] >= 0 && seg[i + 1] == seg[i]) ++hi;
        if (hi - lo == m) { lo = a; hi = a + 1; }
        double best_d2[K_MAX] = {INFINITY, INFINITY, INFINITY, INFINITY};
        int best_j[K_MAX] = {0, 1, 2, 3};
        const vec3 centre = {vx[a], vy[a], vz[a]};
        scan_nearest(vx, vy, vz, index, 0, lo, centre, K, best_d2, best_j);
        scan_nearest(vx, vy, vz, index, hi, m, centre, K, best_d2, best_j);
        if (!isfinite(best_d2[0])) continue;

        double w[K_MAX], wsum = 0.0, raw[K_MAX][10], mean[10];
        for (int k = 0; k < K; ++k) wsum += w[k] = isfinite(best_d2[k]) ? exp(-best_d2[k] / 32.0) : 0.0;
        const double inv_wsum = 1.0 / (wsum > 1e-30 ? wsum : 1e-30);
        for (int k = 0; k < K; ++k) {
            w[k] *= inv_wsum;
            int j = best_j[k];
            j = j < 1 ? 1 : j > L - 2 ? L - 2 : j;
            const vec3 d = sub(x[j], x[i]), dir = unit(d);
            const double sep = (double)(j - i), asep = fabs(sep), sgn = (sep > 0.0) - (sep < 0.0);
            raw[k][0] = dot(u1[j], u2[j]);
            raw[k][1] = dot(u1[i], u2[j]);
            raw[k][2] = dot(u2[i], u1[j]);
            raw[k][3] = dot(u1[i], u1[j]);
            raw[k][4] = norm(d);
            raw[k][5] = sgn * (asep < 4.0 ? asep : 4.0);
            raw[k][6] = sgn * log1p(asep);
            raw[k][7] = asep * inv_L;
            raw[k][8] = dot(cross(u1[i], u1[j]), dir);
            raw[k][9] = dot(normal[i], dir);
        }

        /* Ten standardized means, then the 45 standardized pairwise products. */
        float f[DIM];
        double sq = 0.0;
        for (int c = 0; c < 10; ++c) {
            mean[c] = 0.0;
            for (int k = 0; k < K; ++k) mean[c] += w[k] * raw[k][c];
            const double v = ((mean[c] - mom.mu[c]) / mom.sd[c]) * inv_s10;
            f[c] = isfinite(v) ? (float)v : 0.0f;
            sq += (double)f[c] * (double)f[c];
        }
        for (int r = 0, o = 10; r < 10; ++r) {
            for (int c = r + 1; c < 10; ++c, ++o) {
                double prod = 0.0;
                for (int k = 0; k < K; ++k) prod += w[k] * (raw[k][r] * raw[k][c]);
                const double v = ((prod - mom.mu[r] * mean[c] - mom.mu[c] * mean[r] + mom.mu[r] * mom.mu[c])
                                  / (mom.sd[r] * mom.sd[c])) * inv_s45;
                f[o] = isfinite(v) ? (float)v : 0.0f;
                sq += (double)f[o] * (double)f[o];
            }
        }

        const float len = sqrtf((float)sq), inv_len = 1.0f / (len > 1e-8f ? len : 1e-8f);
        float peak = 0.0f;
        for (int c = 0; c < DIM; ++c) {
            f[c] *= inv_len;
            if (fabsf(f[c]) > peak) peak = fabsf(f[c]);
        }
        if (!(peak > 1e-12f)) continue;
        rscale[i] = peak / (float)Q_MAX;
        const float inv_q = (float)Q_MAX / peak;
        for (int c = 0; c < DIM; ++c) {
            int q = (int)nearbyintf(f[c] * inv_q);
            q = q < -Q_MAX ? -Q_MAX : q > Q_MAX ? Q_MAX : q;
            feat_u8[(size_t)i * DIM + c] = (uint8_t)(q + Q_MAX);
        }
    }
    free(vecs); free(nums); free(ints);
    return 0;
}
