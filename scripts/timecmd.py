#!/usr/bin/env python3
"""Fallback for '/usr/bin/time -f "%e %U %S %M" -o FILE cmd...' on nodes without GNU time.
Usage: timecmd.py FILE cmd [args...]  -> writes 'wall_s user_s sys_s maxrss_kB' to FILE, exits with cmd's code."""
import resource, subprocess, sys, time
out, cmd = sys.argv[1], sys.argv[2:]
t0 = time.time(); rc = subprocess.call(cmd); wall = time.time() - t0
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
with open(out, "w") as f: f.write(f"{wall:.2f} {ru.ru_utime:.2f} {ru.ru_stime:.2f} {ru.ru_maxrss}\n")
sys.exit(rc if rc >= 0 else 128 - rc)
