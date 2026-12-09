#!/usr/bin/env python3
"""Compare source audio with the HH population-mean membrane potential.

Usage:
    analyze_audio_spectrum.py SOURCE.f32 HH_MEAN_V.f32 [SAMPLE_RATE] [OUT.svg]

Both inputs are raw float32 mono. The HH output is compared after mean
removal and one broadband optimal gain; no filtering or time shifting is
applied to the reported spectra. Welch PSDs use 4096-sample Hann windows
with 50% overlap.
"""
import sys
import numpy as np

BANDS = [(20, 100), (100, 300), (300, 1000), (1000, 3000),
         (3000, 6000), (6000, 10000)]


def welch(x, y, fs, nseg=4096):
    step = nseg // 2
    win = np.hanning(nseg)
    scale = fs * np.sum(win ** 2)
    sxx = syy = sxy = None
    count = 0
    for start in range(0, len(x) - nseg + 1, step):
        xf = np.fft.rfft(x[start:start + nseg] * win)
        yf = np.fft.rfft(y[start:start + nseg] * win)
        a = (xf.conj() * xf).real / scale
        b = (yf.conj() * yf).real / scale
        c = xf.conj() * yf / scale
        if sxx is None:
            sxx, syy, sxy = a, b, c
        else:
            sxx += a; syy += b; sxy += c
        count += 1
    if count == 0:
        raise ValueError("input shorter than one Welch segment")
    freqs = np.fft.rfftfreq(nseg, 1.0 / fs)
    return freqs, sxx / count, syy / count, sxy / count


def write_svg(path, freqs, sxx, syy, coherence):
    # Log-frequency PSD plot (20 Hz to Nyquist) plus coherence panel.
    width, height = 900, 560
    left, right = 70, 20
    panels = [(40, 230, "PSD (dB, each normalised to its max)"),
              (330, 180, "Magnitude-squared coherence")]
    fmin, fmax = 20.0, freqs[-1]
    mask = freqs >= fmin
    f = freqs[mask]

    def xpos(v):
        return left + (np.log10(v / fmin) / np.log10(fmax / fmin)) * (
            width - left - right)

    def series(values, top, ph, vmin, vmax):
        pts = []
        # Thin to at most ~900 points for a compact SVG.
        idx = np.linspace(0, len(f) - 1, min(900, len(f))).astype(int)
        for i in idx:
            v = min(max(values[i], vmin), vmax)
            x = xpos(f[i])
            y = top + (vmax - v) / (vmax - vmin) * ph
            pts.append(f"{x:.1f},{y:.1f}")
        return " ".join(pts)

    psd_x = 10 * np.log10(np.maximum(sxx[mask], 1e-30))
    psd_y = 10 * np.log10(np.maximum(syy[mask], 1e-30))
    psd_x -= psd_x.max(); psd_y -= psd_y.max()
    coh = coherence[mask]
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
           f'height="{height}" viewBox="0 0 {width} {height}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<style>text{font-family:sans-serif;font-size:13px}'
           '.grid{stroke:#ddd}.axis{stroke:#888}</style>']
    for top, ph, title in panels:
        out.append(f'<text x="{left}" y="{top - 12}">{title}</text>')
        out.append(f'<rect x="{left}" y="{top}" width="{width-left-right}" '
                   f'height="{ph}" fill="none" class="axis"/>')
        for tick in [20, 50, 100, 200, 500, 1000, 2000, 5000, 10000]:
            if tick <= fmax:
                x = xpos(tick)
                out.append(f'<line x1="{x:.1f}" y1="{top}" x2="{x:.1f}" '
                           f'y2="{top + ph}" class="grid"/>')
                out.append(f'<text x="{x - 12:.1f}" y="{top + ph + 18}">'
                           f'{tick}</text>')
    top, ph, _ = panels[0]
    out.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="1.5" '
               f'points="{series(psd_x, top, ph, -80, 0)}"/>')
    out.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="1.5" '
               f'points="{series(psd_y, top, ph, -80, 0)}"/>')
    out.append(f'<text x="{left + 10}" y="{top + 20}" fill="#2563eb">source</text>')
    out.append(f'<text x="{left + 80}" y="{top + 20}" fill="#dc2626">HH output</text>')
    top, ph, _ = panels[1]
    out.append(f'<polyline fill="none" stroke="#059669" stroke-width="1.5" '
               f'points="{series(coh, top, ph, 0, 1)}"/>')
    out.append(f'<text x="{width // 2 - 40}" y="{height - 8}">frequency (Hz)</text>')
    out.append('</svg>')
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write("\n".join(out) + "\n")


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    fs = float(sys.argv[3]) if len(sys.argv) > 3 else 20000.0
    x = np.fromfile(sys.argv[1], dtype=np.float32).astype(np.float64)
    y = np.fromfile(sys.argv[2], dtype=np.float32).astype(np.float64)
    n = min(len(x), len(y)); x, y = x[:n], y[:n]
    x -= x.mean(); y -= y.mean()
    gain = np.dot(x, y) / np.dot(x, x)       # y ~= gain * x
    resid = y - gain * x
    corr = np.dot(x, y) / np.sqrt(np.dot(x, x) * np.dot(y, y))
    snr = 10 * np.log10(np.dot(gain * x, gain * x) / np.dot(resid, resid))
    # Lag of y relative to x, searched over +/- 5 ms.
    max_lag = int(0.005 * fs)
    lags = range(-max_lag, max_lag + 1)
    vals = []
    for lag in lags:
        if lag >= 0:
            vals.append(np.dot(x[:n - lag], y[lag:]))
        else:
            vals.append(np.dot(x[-lag:], y[:n + lag]))
    lag = list(lags)[int(np.argmax(vals))]
    print(f"samples {n} ({n / fs:.2f} s at {fs:.0f} Hz)")
    print(f"correlation {corr:.4f}  SNR at optimal gain {snr:.2f} dB  "
          f"gain {gain:.4f} mV/unit  best lag {lag} samples "
          f"({lag / fs * 1000:.2f} ms, positive = HH output delayed)")

    freqs, sxx, syy, sxy = welch(x, y, fs)
    coherence = np.abs(sxy) ** 2 / np.maximum(sxx * syy, 1e-30)
    transfer = sxy / np.maximum(sxx, 1e-30)
    total = np.trapz(sxx[freqs >= 20], freqs[freqs >= 20])
    print("\nband (Hz)   source power   band power ratio   coherence   "
          "|H|/gain")
    print("              share          (dB, gain-norm.)  (src-weighted)")
    for lo, hi in BANDS:
        if lo >= fs / 2:
            continue
        hi = min(hi, fs / 2)
        m = (freqs >= lo) & (freqs < hi)
        px = np.trapz(sxx[m], freqs[m])
        py = np.trapz(syy[m], freqs[m]) / gain ** 2
        w = sxx[m]
        coh = np.sum(coherence[m] * w) / np.sum(w)
        hdb = 20 * np.log10(np.sum(np.abs(transfer[m]) * w)
                             / np.sum(w) / abs(gain))
        print(f"{lo:5.0f}-{hi:<6.0f} {100 * px / total:9.2f}%"
              f"      {10 * np.log10(py / px):+9.2f} dB"
              f"      {coh:.4f}      {hdb:+.2f} dB")
    if len(sys.argv) > 4:
        write_svg(sys.argv[4], freqs, sxx, syy, coherence)
        print(f"\nwrote {sys.argv[4]}")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
