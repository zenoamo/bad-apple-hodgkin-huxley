// Audio through a population of Hodgkin-Huxley squid giant axons.
//
// Input : raw float32 mono audio at 20 kHz (one sample = dt 0.05 ms).
//         The waveform is peak-normalised to 0.9, then encoded as an
//         injected current shared by every axon:
//             I(t) = I0 + Kp * x(t) + Kd * (x(t) - x(t-1))
//         Kp is the proportional (conductance) term and Kd is a
//         derivative pre-emphasis term that compensates, approximately,
//         for membrane capacitance. It is a fixed-coefficient encoder:
//         it does NOT cancel the axons' ionic currents, so the output
//         keeps the membrane's own filtering, nonlinearity and spikes.
// Output: raw float32, the population-mean membrane potential (mV) at
//         20 kHz. Decode by removing the mean and normalising.
//
// Each axon has slightly different conductances (uniform +/-15%) and a
// small current offset (uniform +/-1 uA/cm^2), so the population does
// not fire in perfect lockstep. Parameters are otherwise the classic
// Hodgkin-Huxley (1952) set in modern absolute-voltage form:
// Cm=1, gNa=120, gK=36, gL=0.3, ENa=+50, EK=-77, EL=-54.387.
// Gating variables use Rush-Larsen with rates tabulated every 0.05 mV;
// membrane potential uses forward Euler at dt = 0.05 ms.
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define V_MIN (-100.0f)
#define V_STEP 0.05f
#define N_BINS 3201
#define DT 0.05f

static float m_inf[N_BINS], m_dec[N_BINS];
static float h_inf[N_BINS], h_dec[N_BINS];
static float n_inf[N_BINS], n_dec[N_BINS];

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static void build_tables(void) {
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
        m_dec[i] = (float)exp(-(am + bm) * DT);
        h_inf[i] = (float)(ah / (ah + bh));
        h_dec[i] = (float)exp(-(ah + bh) * DT);
        n_inf[i] = (float)(an / (an + bn));
        n_dec[i] = (float)exp(-(an + bn) * DT);
    }
}

// Deterministic xorshift64* so runs are reproducible.
static uint64_t rng_state = 0x9E3779B97F4A7C15ULL;
static float rng_uniform(void) { // [0,1)
    uint64_t x = rng_state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_state = x;
    return (float)((x * 0x2545F4914F6CDD1DULL) >> 40) * (1.0f / 16777216.0f);
}

int main(int argc, char **argv) {
    if (argc != 7) {
        fprintf(stderr,
            "usage: %s AXONS I0 KP KD INPUT.f32 OUTPUT.f32\n"
            "  input/output: raw float32 mono at 20000 Hz\n", argv[0]);
        return 2;
    }
    const int nax = atoi(argv[1]);
    const float i0 = (float)atof(argv[2]);
    const float kp = (float)atof(argv[3]);
    const float kd = (float)atof(argv[4]);

    FILE *fin = fopen(argv[5], "rb");
    if (!fin) { perror("input"); return 1; }
    fseek(fin, 0, SEEK_END);
    long bytes = ftell(fin);
    fseek(fin, 0, SEEK_SET);
    const size_t nsamp = (size_t)bytes / sizeof(float);
    float *x = malloc(nsamp * sizeof(float));
    if (!x || fread(x, sizeof(float), nsamp, fin) != nsamp) {
        fprintf(stderr, "cannot read input\n");
        return 1;
    }
    fclose(fin);

    // Peak-normalise to 0.9, then encode as injected current.
    float peak = 0.0f;
    for (size_t i = 0; i < nsamp; i++)
        if (fabsf(x[i]) > peak) peak = fabsf(x[i]);
    float gain = peak > 0 ? 0.9f / peak : 1.0f;
    float *i_inj = malloc(nsamp * sizeof(float));
    if (!i_inj) return 1;
    float prev = 0.0f;
    for (size_t i = 0; i < nsamp; i++) {
        float s = x[i] * gain;
        i_inj[i] = i0 + kp * s + kd * (s - prev);
        prev = s;
    }
    free(x);

    build_tables();

    float *V = malloc(nax * sizeof(float));
    float *m = malloc(nax * sizeof(float));
    float *h = malloc(nax * sizeof(float));
    float *n = malloc(nax * sizeof(float));
    float *gna = malloc(nax * sizeof(float));
    float *gk = malloc(nax * sizeof(float));
    float *gl = malloc(nax * sizeof(float));
    float *ioff = malloc(nax * sizeof(float));
    float *out = calloc(nsamp, sizeof(float));
    if (!V || !m || !h || !n || !gna || !gk || !gl || !ioff || !out) {
        fprintf(stderr, "allocation failed\n");
        return 1;
    }
    const int rest_bin = (int)((-65.0f - V_MIN) / V_STEP + 0.5f);
    for (int i = 0; i < nax; i++) {
        V[i] = -65.0f;
        m[i] = m_inf[rest_bin];
        h[i] = h_inf[rest_bin];
        n[i] = n_inf[rest_bin];
        gna[i] = 120.0f * (0.85f + 0.30f * rng_uniform());
        gk[i]  = 36.0f  * (0.85f + 0.30f * rng_uniform());
        gl[i]  = 0.3f   * (0.85f + 0.30f * rng_uniform());
        ioff[i] = -1.0f + 2.0f * rng_uniform();
    }

    const double t0 = now_sec();
    long long spikes = 0;

    // Each thread owns a contiguous block of axons for the whole run and
    // accumulates its partial population sum; partials are added at the end.
#pragma omp parallel reduction(+:spikes)
    {
#ifdef _OPENMP
        int tid = omp_get_thread_num();
        int nth = omp_get_num_threads();
#else
        int tid = 0, nth = 1;
#endif
        int begin = (int)((long long)nax * tid / nth);
        int end = (int)((long long)nax * (tid + 1) / nth);
        float *partial = calloc(nsamp, sizeof(float));
        if (partial) {
            for (size_t s = 0; s < nsamp; s++) {
                float i_common = i_inj[s];
                double sum = 0.0;
                for (int i = begin; i < end; i++) {
                    float v = V[i];
                    int bin = (int)((v - V_MIN) * (1.0f / V_STEP) + 0.5f);
                    if (bin < 0) bin = 0;
                    if (bin >= N_BINS) bin = N_BINS - 1;

                    float mm = m_inf[bin] + (m[i] - m_inf[bin]) * m_dec[bin];
                    float hh = h_inf[bin] + (h[i] - h_inf[bin]) * h_dec[bin];
                    float nn = n_inf[bin] + (n[i] - n_inf[bin]) * n_dec[bin];
                    m[i] = mm; h[i] = hh; n[i] = nn;

                    float i_na = gna[i] * mm * mm * mm * hh * (v - 50.0f);
                    float i_k  = gk[i] * nn * nn * nn * nn * (v + 77.0f);
                    float i_l  = gl[i] * (v + 54.387f);

                    float v_new = v + DT * (i_common + ioff[i]
                                            - i_na - i_k - i_l); // Cm = 1
                    if (v < 0.0f && v_new >= 0.0f) spikes++;
                    V[i] = v_new;
                    sum += v_new;
                }
                partial[s] = (float)sum;
            }
#pragma omp critical
            {
                for (size_t s = 0; s < nsamp; s++) out[s] += partial[s];
            }
            free(partial);
        }
    }

    double mean = 0.0;
    float vmin = 1e9f, vmax = -1e9f;
    for (size_t s = 0; s < nsamp; s++) {
        out[s] /= (float)nax;
        mean += out[s];
        if (out[s] < vmin) vmin = out[s];
        if (out[s] > vmax) vmax = out[s];
    }
    mean /= (double)nsamp;

    FILE *fout = fopen(argv[6], "wb");
    if (!fout || fwrite(out, sizeof(float), nsamp, fout) != nsamp) {
        perror("output");
        return 1;
    }
    fclose(fout);

    fprintf(stderr,
        "done: %d axons, %zu samples (%.2f s at 20 kHz), I0=%.2f Kp=%.2f Kd=%.2f, "
        "spikes %lld (%.1f/axon), mean V %.2f mV, range [%.2f, %.2f] mV, wall %.2f s\n",
        nax, nsamp, nsamp / 20000.0, i0, kp, kd, spikes,
        (double)spikes / nax, mean, vmin, vmax, now_sec() - t0);
    return 0;
}
