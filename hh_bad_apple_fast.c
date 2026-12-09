// Bad Apple!! rendered by one Hodgkin-Huxley squid giant-axon model per pixel.
//
// Input : raw 8-bit grayscale frames, thresholded at 128. White pixels
//         receive a constant injected current, black pixels receive none.
// Output: raw 8-bit grayscale frames. Brightness is the maximum membrane
//         potential reached by that pixel's axon during the frame interval,
//         mapped from [-70, +40] mV to [0, 255].
//
// Optimisations:
// 1. Exact: the model is deterministic and axons are independent, so pixels
//    with identical input histories have identical states and share one
//    simulated representative.
// 2. Settled-state skipping (bounded approximation): if a group's state at
//    the end of a frame matches its state at the start within tolerance
//    (V < 0.05 mV, gating variables < 0.001), its trajectory is periodic
//    with the frame period (white, repetitive firing) or has decayed to
//    rest (black). While its input bit stays the same, the group is not
//    re-simulated; the previous frame's Vmax is reused. The brightness
//    quantisation step is 110/255 = 0.43 mV, so the tolerance is far
//    below one grey level. This makes a full-length render feasible.
//    The repetitive-firing period is not exactly the frame duration, so
//    a frozen group's phase would go stale over a long skip. When its
//    input finally changes, the state is first advanced along the limit
//    cycle by (skipped time mod period), using a period measured at
//    startup for the white current. See validation/RESULTS.md.
//
// Gating variables use the Rush-Larsen update with rate constants tabulated
// every 0.05 mV; membrane potential uses forward Euler. Parameters are the
// classic Hodgkin-Huxley (1952) set in modern absolute-voltage form:
// Cm=1, gNa=120, gK=36, gL=0.3, ENa=+50, EK=-77, EL=-54.387.
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define V_MIN (-100.0f)
#define V_STEP 0.05f
#define N_BINS 3201

static float m_inf[N_BINS], m_dec[N_BINS];
static float h_inf[N_BINS], h_dec[N_BINS];
static float n_inf[N_BINS], n_dec[N_BINS];

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static void build_tables(float dt) {
    for (int i = 0; i < N_BINS; i++) {
        double V = V_MIN + i * V_STEP;
        double am = fabs(V + 40.0) < 1e-7 ? 1.0
                    : 0.1 * (V + 40.0) / (1.0 - exp(-(V + 40.0) / 10.0));
        double bm = 4.0 * exp(-(V + 65.0) / 18.0);
        double ah = 0.07 * exp(-(V + 65.0) / 20.0);
        double bh = 1.0 / (1.0 + exp(-(V + 35.0) / 10.0));
        double an = fabs(V + 55.0) < 1e-7 ? 0.1
                    : 0.01 * (V + 55.0) / (1.0 - exp(-(V + 55.0) / 10.0));
        double bn = 0.125 * exp(-(V + 65.0) / 80.0);
        m_inf[i] = (float)(am / (am + bm));
        m_dec[i] = (float)exp(-(am + bm) * dt);
        h_inf[i] = (float)(ah / (ah + bh));
        h_dec[i] = (float)exp(-(ah + bh) * dt);
        n_inf[i] = (float)(an / (an + bn));
        n_dec[i] = (float)exp(-(an + bn) * dt);
    }
}

// One production-scheme step; returns the new V.
static float step_state(float v, float *m, float *h, float *n,
                        float i_inj, float dt) {
    int bin = (int)((v - V_MIN) * (1.0f / V_STEP) + 0.5f);
    if (bin < 0) bin = 0;
    if (bin >= N_BINS) bin = N_BINS - 1;
    float mm = m_inf[bin] + (*m - m_inf[bin]) * m_dec[bin];
    float hh = h_inf[bin] + (*h - h_inf[bin]) * h_dec[bin];
    float nn = n_inf[bin] + (*n - n_inf[bin]) * n_dec[bin];
    *m = mm; *h = hh; *n = nn;
    float i_na = 120.0f * mm * mm * mm * hh * (v - 50.0f);
    float i_k  = 36.0f * nn * nn * nn * nn * (v + 77.0f);
    float i_l  = 0.3f * (v + 54.387f);
    return v + dt * (i_inj - i_na - i_k - i_l); // Cm = 1
}

// Mean interspike interval under constant white current, measured with
// the production scheme; 0 if the axon does not fire repetitively.
static double measure_period(float dt, float i_white) {
    int rest = (int)((-65.0f - V_MIN) / V_STEP + 0.5f);
    float v = -65.0f, m = m_inf[rest], h = h_inf[rest], n = n_inf[rest];
    int steps = (int)(2000.0 / dt);
    double first = -1, last = -1;
    int count = 0;
    for (int s = 1; s <= steps; s++) {
        float vn = step_state(v, &m, &h, &n, i_white, dt);
        if (v < 0 && vn >= 0 && s * dt >= 500.0) {
            double t = (s - 1 + (0 - v) / (vn - v)) * dt;
            if (first < 0) first = t;
            last = t; count++;
        }
        v = vn;
    }
    return count > 1 ? (last - first) / (count - 1) : 0.0;
}

typedef struct {
    float *V, *m, *h, *n, *vmax;
    float *startV, *startM, *startH, *startN; // state at frame start
    float *settled_vmax;
    int *count;
    int *spikes_frame;   // spikes per axon in the last simulated frame
    int *skipped;        // consecutive frames skipped while settled
    uint8_t *input;
    uint8_t *settled;
    int ngroups;
} Groups;

static int groups_alloc(Groups *g, size_t cap) {
    g->V = malloc(cap * sizeof(float));
    g->m = malloc(cap * sizeof(float));
    g->h = malloc(cap * sizeof(float));
    g->n = malloc(cap * sizeof(float));
    g->vmax = malloc(cap * sizeof(float));
    g->startV = malloc(cap * sizeof(float));
    g->startM = malloc(cap * sizeof(float));
    g->startH = malloc(cap * sizeof(float));
    g->startN = malloc(cap * sizeof(float));
    g->settled_vmax = malloc(cap * sizeof(float));
    g->count = malloc(cap * sizeof(int));
    g->spikes_frame = malloc(cap * sizeof(int));
    g->skipped = malloc(cap * sizeof(int));
    g->input = malloc(cap);
    g->settled = malloc(cap);
    g->ngroups = 0;
    return g->V && g->m && g->h && g->n && g->vmax && g->startV && g->startM
        && g->startH && g->startN && g->settled_vmax && g->count
        && g->spikes_frame && g->skipped && g->input && g->settled;
}

int main(int argc, char **argv) {
    if (argc != 8) {
        fprintf(stderr,
            "usage: %s WIDTH HEIGHT FRAMES STEPS_PER_FRAME DT_MS I_WHITE INPUT.raw > OUTPUT.raw\n",
            argv[0]);
        return 2;
    }
    const int W = atoi(argv[1]);
    const int H = atoi(argv[2]);
    const int frames = atoi(argv[3]);
    const int steps = atoi(argv[4]);
    const float dt = (float)atof(argv[5]);
    const float i_white = (float)atof(argv[6]);
    const size_t npix = (size_t)W * H;

    FILE *in = strcmp(argv[7], "-") == 0 ? stdin : fopen(argv[7], "rb");
    if (!in) { perror("input"); return 1; }

    build_tables(dt);
    const double period_ms = measure_period(dt, i_white);
    const double frame_ms = steps * (double)dt;

    Groups cur, nxt;
    if (!groups_alloc(&cur, npix) || !groups_alloc(&nxt, npix)) {
        fprintf(stderr, "allocation failed\n");
        return 1;
    }
    int *pixel_gid = calloc(npix, sizeof(int));
    int *key2gid = malloc(2 * npix * sizeof(int));
    int *active = malloc(npix * sizeof(int));
    uint8_t *frame = malloc(npix);
    uint8_t *out = malloc(npix);
    if (!pixel_gid || !key2gid || !active || !frame || !out) {
        fprintf(stderr, "allocation failed\n");
        return 1;
    }

    // All axons start at rest: V = -65 mV, steady-state gating variables.
    const int rest_bin = (int)((-65.0f - V_MIN) / V_STEP + 0.5f);
    cur.ngroups = 1;
    cur.V[0] = -65.0f;
    cur.m[0] = m_inf[rest_bin];
    cur.h[0] = h_inf[rest_bin];
    cur.n[0] = n_inf[rest_bin];
    cur.count[0] = (int)npix;
    cur.input[0] = 0;
    cur.settled[0] = 0;
    cur.spikes_frame[0] = 0;
    cur.skipped[0] = 0;

    const double t0 = now_sec();
    long long spikes = 0;
    long long group_steps = 0;
    int max_groups = 0;

    for (int f = 0; f < frames; f++) {
        if (fread(frame, 1, npix, in) != npix) {
            fprintf(stderr, "short input at frame %d\n", f);
            return 1;
        }

        // Split each group by this frame's input bit (identical histories).
        memset(key2gid, -1, 2 * npix * sizeof(int));
        nxt.ngroups = 0;
        for (size_t i = 0; i < npix; i++) {
            int bit = frame[i] >= 128 ? 1 : 0;
            int key = pixel_gid[i] * 2 + bit;
            int gid = key2gid[key];
            if (gid < 0) {
                gid = nxt.ngroups++;
                key2gid[key] = gid;
                int old = pixel_gid[i];
                float sv = cur.V[old], sm = cur.m[old];
                float sh = cur.h[old], sn = cur.n[old];
                nxt.skipped[gid] = 0;
                if (cur.settled[old] && bit != cur.input[old]
                    && cur.input[old] && cur.spikes_frame[old] > 0
                    && cur.skipped[old] > 0 && period_ms > 0) {
                    // Phase correction: advance the frozen limit-cycle
                    // state by the skipped time modulo the firing period.
                    double shift = fmod(cur.skipped[old] * frame_ms,
                                        period_ms);
                    int adv = (int)lround(shift / dt);
                    for (int a = 0; a < adv; a++)
                        sv = step_state(sv, &sm, &sh, &sn, i_white, dt);
                }
                nxt.V[gid] = sv;
                nxt.m[gid] = sm;
                nxt.h[gid] = sh;
                nxt.n[gid] = sn;
                nxt.count[gid] = 0;
                nxt.input[gid] = (uint8_t)bit;
                nxt.startV[gid] = sv;
                nxt.startM[gid] = sm;
                nxt.startH[gid] = sh;
                nxt.startN[gid] = sn;
                nxt.spikes_frame[gid] = cur.spikes_frame[old];
                if (cur.settled[old] && bit == cur.input[old]) {
                    // Input unchanged and trajectory settled: skip simulation.
                    nxt.settled[gid] = 1;
                    nxt.settled_vmax[gid] = cur.settled_vmax[old];
                    nxt.vmax[gid] = cur.settled_vmax[old];
                    nxt.skipped[gid] = cur.skipped[old] + 1;
                } else {
                    nxt.settled[gid] = 0;
                    nxt.vmax[gid] = sv;
                }
            }
            nxt.count[gid]++;
            pixel_gid[i] = gid;
        }
        Groups tmp = cur; cur = nxt; nxt = tmp;
        if (cur.ngroups > max_groups) max_groups = cur.ngroups;

        int nactive = 0;
        for (int i = 0; i < cur.ngroups; i++) {
            if (cur.settled[i]) {
                spikes += (long long)cur.spikes_frame[i] * cur.count[i];
            } else {
                cur.spikes_frame[i] = 0;
                active[nactive++] = i;
            }
        }
        group_steps += (long long)nactive * steps;

        for (int s = 0; s < steps; s++) {
#pragma omp parallel for schedule(static) reduction(+:spikes) if(nactive > 4096)
            for (int a = 0; a < nactive; a++) {
                int i = active[a];
                float v = cur.V[i];
                float v_new = step_state(v, &cur.m[i], &cur.h[i], &cur.n[i],
                                         cur.input[i] ? i_white : 0.0f, dt);
                if (v < 0.0f && v_new >= 0.0f) {
                    spikes += cur.count[i];
                    cur.spikes_frame[i]++;
                }
                cur.V[i] = v_new;
                if (v_new > cur.vmax[i]) cur.vmax[i] = v_new;
            }
        }

        // Mark groups whose end state matches their start state as settled.
        for (int a = 0; a < nactive; a++) {
            int i = active[a];
            if (fabsf(cur.V[i] - cur.startV[i]) < 0.05f
                && fabsf(cur.m[i] - cur.startM[i]) < 0.001f
                && fabsf(cur.h[i] - cur.startH[i]) < 0.001f
                && fabsf(cur.n[i] - cur.startN[i]) < 0.001f) {
                cur.settled[i] = 1;
                cur.settled_vmax[i] = cur.vmax[i];
            }
        }

        for (size_t i = 0; i < npix; i++) {
            float x = (cur.vmax[pixel_gid[i]] + 70.0f) * (255.0f / 110.0f);
            if (x < 0.0f) x = 0.0f;
            if (x > 255.0f) x = 255.0f;
            out[i] = (uint8_t)(x + 0.5f);
        }
        if (fwrite(out, 1, npix, stdout) != npix) {
            perror("output");
            return 1;
        }
        if ((f + 1) % 30 == 0 || f + 1 == frames) {
            fprintf(stderr, "frame %d/%d groups %d active %d elapsed %.1fs spikes %lld\n",
                    f + 1, frames, cur.ngroups, nactive, now_sec() - t0, spikes);
        }
    }
    fprintf(stderr,
        "done: %d frames, %zu axons (one per pixel), max %d distinct histories, "
        "%lld group-steps (vs %lld ungrouped), %d steps/frame, dt=%.4f ms, "
        "simulated %.1f ms, spikes %lld, wall %.2f s\n",
        frames, npix, max_groups, group_steps,
        (long long)frames * steps * (long long)npix,
        steps, dt, frames * steps * (double)dt, spikes, now_sec() - t0);
    return 0;
}
