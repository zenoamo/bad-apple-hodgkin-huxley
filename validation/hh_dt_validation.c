// Numerical convergence check for the Hodgkin-Huxley update used here.
//
// Two implementations are compared against a fine-step reference
// (exact rate functions, double precision, dt = 0.001 ms):
//   exact : exact rate functions, double precision
//   table : production scheme (float state, rates tabulated every
//           0.05 mV), as in hh_bad_apple_grouped.c / hh_audio.c
// Both use Rush-Larsen gating updates followed by forward Euler for V,
// in the same order as the production code.
//
// Protocols: constant injected current steps (I = 10 and 30 uA/cm^2)
// for 1000 ms from rest. Errors are sampled every 0.05 ms.
//
// Build: gcc -O3 -march=native -ffast-math -o hh_dt_validation hh_dt_validation.c -lm
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define T_MS 1000.0
#define SAMPLE_DT 0.05
#define NSAMP 20001 /* T_MS / SAMPLE_DT + 1 */
#define MAX_SPIKES 10000

typedef struct { double a, b; } Rates;

static Rates rates_m(double V) {
    double am = fabs(V + 40.0) < 1e-7 ? 1.0
                : 0.1 * (V + 40.0) / (1.0 - exp(-(V + 40.0) / 10.0));
    return (Rates){am, 4.0 * exp(-(V + 65.0) / 18.0)};
}
static Rates rates_h(double V) {
    return (Rates){0.07 * exp(-(V + 65.0) / 20.0),
                   1.0 / (1.0 + exp(-(V + 35.0) / 10.0))};
}
static Rates rates_n(double V) {
    double an = fabs(V + 55.0) < 1e-7 ? 0.1
                : 0.01 * (V + 55.0) / (1.0 - exp(-(V + 55.0) / 10.0));
    return (Rates){an, 0.125 * exp(-(V + 65.0) / 80.0)};
}

typedef struct {
    double v[NSAMP];
    double spike_t[MAX_SPIKES];
    int nspikes;
    double peak;
    double peak_late; /* max V in the last 100 ms (repetitive firing) */
    double wall;
} Result;

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static void run_exact(double dt, double i_inj, Result *r) {
    double t0 = now_sec();
    Rates rm = rates_m(-65), rh = rates_h(-65), rn = rates_n(-65);
    double V = -65, m = rm.a / (rm.a + rm.b);
    double h = rh.a / (rh.a + rh.b), n = rn.a / (rn.a + rn.b);
    int steps = (int)lround(T_MS / dt);
    int per_sample = (int)lround(SAMPLE_DT / dt);
    r->nspikes = 0; r->peak = V; r->peak_late = -1e9; r->v[0] = V;
    for (int s = 1; s <= steps; s++) {
        rm = rates_m(V); rh = rates_h(V); rn = rates_n(V);
        double mi = rm.a / (rm.a + rm.b), hi = rh.a / (rh.a + rh.b);
        double ni = rn.a / (rn.a + rn.b);
        m = mi + (m - mi) * exp(-(rm.a + rm.b) * dt);
        h = hi + (h - hi) * exp(-(rh.a + rh.b) * dt);
        n = ni + (n - ni) * exp(-(rn.a + rn.b) * dt);
        double ina = 120 * m * m * m * h * (V - 50);
        double ik = 36 * n * n * n * n * (V + 77);
        double il = 0.3 * (V + 54.387);
        double vn = V + dt * (i_inj - ina - ik - il);
        if (V < 0 && vn >= 0 && r->nspikes < MAX_SPIKES)
            r->spike_t[r->nspikes++] = (s - 1 + (0 - V) / (vn - V)) * dt;
        V = vn;
        if (V > r->peak) r->peak = V;
        if (s * dt >= T_MS - 100 && V > r->peak_late) r->peak_late = V;
        if (s % per_sample == 0) r->v[s / per_sample] = V;
    }
    r->wall = now_sec() - t0;
}

// Production scheme: float state, tabulated Rush-Larsen coefficients.
#define V_MIN (-100.0f)
#define V_STEP 0.05f
#define N_BINS 3201
static float m_inf[N_BINS], m_dec[N_BINS], h_inf[N_BINS], h_dec[N_BINS];
static float n_inf[N_BINS], n_dec[N_BINS];

static void build_tables(float dt) {
    for (int i = 0; i < N_BINS; i++) {
        double V = V_MIN + i * V_STEP;
        Rates rm = rates_m(V), rh = rates_h(V), rn = rates_n(V);
        m_inf[i] = (float)(rm.a / (rm.a + rm.b));
        m_dec[i] = (float)exp(-(rm.a + rm.b) * dt);
        h_inf[i] = (float)(rh.a / (rh.a + rh.b));
        h_dec[i] = (float)exp(-(rh.a + rh.b) * dt);
        n_inf[i] = (float)(rn.a / (rn.a + rn.b));
        n_dec[i] = (float)exp(-(rn.a + rn.b) * dt);
    }
}

static void run_table(float dt, float i_inj, Result *r) {
    double t0 = now_sec();
    build_tables(dt);
    int rest = (int)((-65.0f - V_MIN) / V_STEP + 0.5f);
    float V = -65, m = m_inf[rest], h = h_inf[rest], n = n_inf[rest];
    int steps = (int)lround(T_MS / dt);
    int per_sample = (int)lround(SAMPLE_DT / dt);
    r->nspikes = 0; r->peak = V; r->peak_late = -1e9; r->v[0] = V;
    for (int s = 1; s <= steps; s++) {
        int bin = (int)((V - V_MIN) * (1.0f / V_STEP) + 0.5f);
        if (bin < 0) bin = 0;
        if (bin >= N_BINS) bin = N_BINS - 1;
        m = m_inf[bin] + (m - m_inf[bin]) * m_dec[bin];
        h = h_inf[bin] + (h - h_inf[bin]) * h_dec[bin];
        n = n_inf[bin] + (n - n_inf[bin]) * n_dec[bin];
        float ina = 120.0f * m * m * m * h * (V - 50.0f);
        float ik = 36.0f * n * n * n * n * (V + 77.0f);
        float il = 0.3f * (V + 54.387f);
        float vn = V + dt * (i_inj - ina - ik - il);
        if (V < 0 && vn >= 0 && r->nspikes < MAX_SPIKES)
            r->spike_t[r->nspikes++] = (s - 1 + (0 - V) / (vn - V)) * dt;
        V = vn;
        if (V > r->peak) r->peak = V;
        if (s * dt >= T_MS - 100 && V > r->peak_late) r->peak_late = V;
        if (s % per_sample == 0) r->v[s / per_sample] = V;
    }
    r->wall = now_sec() - t0;
}

static void report(const char *method, double dt, double i_inj,
                   const Result *r, const Result *ref) {
    double se20 = 0, se100 = 0, se = 0, max100 = 0, maxall = 0;
    int n20 = (int)(20.0 / SAMPLE_DT) + 1;
    int n100 = (int)(100.0 / SAMPLE_DT) + 1;
    for (int i = 0; i < NSAMP; i++) {
        double e = fabs(r->v[i] - ref->v[i]);
        se += e * e;
        if (e > maxall) maxall = e;
        if (i < n20) se20 += e * e;
        if (i < n100) { se100 += e * e; if (e > max100) max100 = e; }
    }
    // Spike-time error over the spikes present in both runs.
    int common = r->nspikes < ref->nspikes ? r->nspikes : ref->nspikes;
    double st_se = 0, st_max = 0;
    for (int i = 0; i < common; i++) {
        double e = fabs(r->spike_t[i] - ref->spike_t[i]);
        st_se += e * e;
        if (e > st_max) st_max = e;
    }
    double isi = r->nspikes > 1
        ? (r->spike_t[r->nspikes - 1] - r->spike_t[0]) / (r->nspikes - 1) : 0;
    double isi_ref = ref->nspikes > 1
        ? (ref->spike_t[ref->nspikes - 1] - ref->spike_t[0])
              / (ref->nspikes - 1) : 0;
    printf("I=%4.0f %-5s dt=%.3f  spikes %3d (ref %d)  peak %7.3f late-peak %7.3f mV  "
           "first-spike %+.4f ms  mean-ISI %.4f (ref %.4f) ms  "
           "V-RMSE 0-20ms %.4f  0-100ms %.4f  0-1000ms %.4f  "
           "V-max %.3f/%.3f mV  spike-t RMSE %.4f max %.4f ms  wall %.3f s\n",
           i_inj, method, dt, r->nspikes, ref->nspikes, r->peak, r->peak_late,
           (r->nspikes && ref->nspikes) ? r->spike_t[0] - ref->spike_t[0] : 0,
           isi, isi_ref,
           sqrt(se20 / n20), sqrt(se100 / n100), sqrt(se / NSAMP),
           max100, maxall,
           common ? sqrt(st_se / common) : 0, st_max, r->wall);
}

int main(void) {
    const double currents[] = {10.0, 30.0};
    const double dts[] = {0.05, 0.025, 0.01, 0.005};
    Result *ref = malloc(sizeof(Result));
    Result *r = malloc(sizeof(Result));
    if (!ref || !r) return 1;
    for (int c = 0; c < 2; c++) {
        run_exact(0.001, currents[c], ref);
        printf("reference: exact dt=0.001, I=%.0f, spikes %d, peak %.3f late-peak %.3f mV\n",
               currents[c], ref->nspikes, ref->peak, ref->peak_late);
        for (int d = 0; d < 4; d++) {
            run_exact(dts[d], currents[c], r);
            report("exact", dts[d], currents[c], r, ref);
            run_table((float)dts[d], (float)currents[c], r);
            report("table", dts[d], currents[c], r, ref);
        }
    }
    return 0;
}
