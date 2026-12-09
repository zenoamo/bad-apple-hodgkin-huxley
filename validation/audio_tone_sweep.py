#!/usr/bin/env python3
"""Frequency/amplitude response of hh_audio, measured with sine tones.

Usage: audio_tone_sweep.py [PATH_TO_hh_audio] [AXONS]

Each tone lasts 2 s at 20 kHz; the second second is analysed.
hh_audio peak-normalises its input to 0.9, so amplitude tests put a
single full-scale sample at t=0 (outside the analysis window) and vary
the sine amplitude relative to it.
"""
import subprocess
import sys
import tempfile
import os
import numpy as np

FS = 20000


def measure(binary, axons, freq, rel_amp, tmp):
    t = np.arange(FS * 2) / FS
    x = (rel_amp * np.sin(2 * np.pi * freq * t)).astype(np.float32)
    x[0] = 1.0  # sets hh_audio's peak normalisation
    inp = os.path.join(tmp, 'tone.f32')
    outp = os.path.join(tmp, 'tone_out.f32')
    x.tofile(inp)
    proc = subprocess.run([binary, str(axons), '-4', '2.5', '150', inp, outp],
                          capture_output=True, text=True, check=True)
    y = np.fromfile(outp, dtype=np.float32).astype(np.float64)
    yy = y[FS:] - y[FS:].mean()
    tt = t[FS:]
    basis = np.column_stack([np.sin(2 * np.pi * freq * tt),
                             np.cos(2 * np.pi * freq * tt)])
    coef, *_ = np.linalg.lstsq(basis, yy, rcond=None)
    resid = yy - basis @ coef
    amp = np.hypot(*coef)
    phase = np.degrees(np.arctan2(coef[1], coef[0]))
    thd = np.sqrt(np.mean(resid ** 2)) / (amp / np.sqrt(2))
    spikes = proc.stderr.split('spikes ')[1].split(' ')[0]
    return amp / (0.9 * rel_amp), phase, 100 * thd, spikes


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else './hh_audio'
    axons = int(sys.argv[2]) if len(sys.argv) > 2 else 2048
    with tempfile.TemporaryDirectory() as tmp:
        print(f"full-scale tones ({axons} axons)")
        for freq in [30, 50, 100, 200, 500, 1000, 2000, 4000, 8000]:
            gain, phase, thd, spikes = measure(binary, axons, freq, 1.0, tmp)
            print(f"{freq:5d} Hz  gain {gain:.3f} mV/unit  "
                  f"phase {phase:+7.2f} deg  THD+N {thd:.3f}%  "
                  f"spikes {spikes}")
        print("\namplitude dependence")
        for freq in [50, 100, 1000]:
            for rel in [0.1, 0.3, 0.6, 1.0]:
                gain, phase, thd, spikes = measure(
                    binary, axons, freq, rel, tmp)
                print(f"{freq:5d} Hz  amp {0.9 * rel:.2f}  "
                      f"gain {gain:.3f} mV/unit  THD+N {thd:.3f}%  "
                      f"spikes {spikes}")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
