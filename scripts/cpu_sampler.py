#!/usr/bin/env python3
"""Lightweight node-wide CPU utilization sampler (reads /proc/stat).

Usage: cpu_sampler.py <out.csv> [interval_s] [--pid-file <file>]
Writes: t_rel_s, busy_logical_cpus, busy_frac
Stops when the pid in --pid-file exits (or on SIGTERM).
"""
import os
import signal
import sys
import time


def read_stat():
    with open("/proc/stat") as f:
        parts = f.readline().split()[1:]
    vals = [int(x) for x in parts]
    idle = vals[3] + (vals[4] if len(vals) > 4 else 0)
    total = sum(vals[:8])
    return total - idle, total


def main():
    out = sys.argv[1]
    interval = float(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else 2.0
    pid = None
    if "--pid-file" in sys.argv:
        pf = sys.argv[sys.argv.index("--pid-file") + 1]
        for _ in range(600):
            if os.path.exists(pf):
                try:
                    pid = int(open(pf).read().strip())
                    break
                except ValueError:
                    pass
            time.sleep(0.5)
    ncpu = os.cpu_count() or 1
    stop = {"v": False}
    signal.signal(signal.SIGTERM, lambda *_: stop.__setitem__("v", True))
    t0 = time.time()
    b0, tot0 = read_stat()
    with open(out, "w", buffering=1) as fh:
        fh.write("t_rel_s,busy_logical_cpus,busy_frac\n")
        while not stop["v"]:
            time.sleep(interval)
            b1, tot1 = read_stat()
            db, dt = b1 - b0, tot1 - tot0
            frac = (db / dt) if dt > 0 else 0.0
            fh.write(f"{time.time() - t0:.1f},{frac * ncpu:.2f},{frac:.4f}\n")
            b0, tot0 = b1, tot1
            if pid is not None:
                try:
                    os.kill(pid, 0)
                except OSError:
                    break


if __name__ == "__main__":
    main()
