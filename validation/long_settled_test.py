#!/usr/bin/env python3
"""Long-duration settled-state skipping error: exact grouped vs fast.

Usage: long_settled_test.py [EXACT_BINARY] [FAST_BINARY]

Protocol A (32x24): 120 frames of random binary patterns (many distinct
input histories), the last pattern frozen for 3000 frames, inverted and
held for 1000 frames, then 120 random frames again. This exercises
settled groups that stay skipped for a long time and then see an input
change with a frozen (phase-stale) state.

Protocol B (16x16): all white for 6569 frames (full Bad Apple!! length),
then all black for 120 frames.
"""
import re
import subprocess
import sys
import tempfile
import os
import numpy as np


def run(binary, frames, width, height, tmp, tag):
    inp = os.path.join(tmp, f'{tag}.raw')
    frames.astype(np.uint8).tofile(inp)
    proc = subprocess.run(
        [binary, str(width), str(height), str(len(frames)),
         '200', '0.05', '30', inp],
        capture_output=True, check=True)
    out = np.frombuffer(proc.stdout, dtype=np.uint8).astype(np.int16)
    out = out.reshape(len(frames), width * height)
    log = proc.stderr.decode()
    spikes = int(re.search(r'spikes (\d+), wall', log).group(1))
    wall = float(re.search(r'wall ([\d.]+) s', log).group(1))
    steps = int(re.search(r'(\d+) group-steps', log).group(1))
    return out, spikes, wall, steps


def segment(diff, lo, hi, label):
    d = diff[lo:hi]
    if len(d) == 0:
        return
    print(f"  {label:34s} frames {lo:4d}-{hi - 1:4d}  "
          f"identical {100 * np.mean(d == 0):7.3f}%  "
          f"MAE {np.abs(d).mean():.4f}  RMSE "
          f"{np.sqrt(np.mean(d.astype(float) ** 2)):.4f}  "
          f"max {np.abs(d).max()} grey")


def compare(name, frames, width, height, segments, exact, fast, tmp):
    e, es, ew, est = run(exact, frames, width, height, tmp, name + '_in')
    f, fs_, fw, fst = run(fast, frames, width, height, tmp, name + '_in')
    print(f"{name}: {len(frames)} frames, {width}x{height}")
    print(f"  exact: spikes {es}  group-steps {est}  wall {ew:.2f} s")
    print(f"  fast : spikes {fs_}  group-steps {fst}  wall {fw:.2f} s")
    print(f"  spike difference {fs_ - es:+d} "
          f"({100 * (fs_ - es) / max(es, 1):+.4f}%)")
    diff = f - e
    for lo, hi, label in segments:
        segment(diff, lo, hi, label)


def main():
    exact = sys.argv[1] if len(sys.argv) > 1 else './hh_bad_apple_grouped'
    fast = sys.argv[2] if len(sys.argv) > 2 else './hh_bad_apple_fast'
    rng = np.random.default_rng(20261209)
    with tempfile.TemporaryDirectory() as tmp:
        w, h = 32, 24
        random1 = (rng.random((120, w * h)) < 0.5) * 255
        frozen = np.repeat(random1[-1:], 3000, axis=0)
        inverted = np.repeat(255 - random1[-1:], 1000, axis=0)
        random2 = (rng.random((120, w * h)) < 0.5) * 255
        frames = np.vstack([random1, frozen, inverted, random2])
        compare('random-freeze-invert', frames, w, h, [
            (0, 120, 'random changing'),
            (120, 130, 'freeze +0..9'),
            (130, 220, 'freeze +10..99'),
            (220, 1120, 'freeze +100..999'),
            (1120, 3120, 'freeze +1000..2999'),
            (3120, 3121, 'invert frame'),
            (3121, 3130, 'after invert +1..9'),
            (3130, 3220, 'after invert +10..99'),
            (3220, 4120, 'inverted hold +100..999'),
            (4120, 4240, 'random changing again'),
        ], exact, fast, tmp)

        w, h = 16, 16
        frames = np.vstack([np.full((6569, w * h), 255),
                            np.zeros((120, w * h))])
        compare('all-white-then-black', frames, w, h, [
            (0, 120, 'white start'),
            (120, 6569, 'white long hold'),
            (6569, 6570, 'black first frame'),
            (6570, 6689, 'black after'),
        ], exact, fast, tmp)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
