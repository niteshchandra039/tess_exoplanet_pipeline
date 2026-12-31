"""How many CPU cores this process may use.

``os.cpu_count()`` counts every core on the machine. On a shared cluster node
that is the wrong number: in the Dec 2026 timing pilot TLS started 32 threads
in each of four processes that shared a 16-core PBS allocation.
"""
from __future__ import annotations

import os

ENV_VAR = "TESS_PIPELINE_THREADS"


def available_cpus() -> int:
    """Cores this process should use.

    In order: ``$TESS_PIPELINE_THREADS`` (set per process by the batch
    scripts), the CPU affinity mask (honours PBS/Slurm cpusets and
    ``taskset``), then ``os.cpu_count()``. Always at least 1.
    """
    env = os.environ.get(ENV_VAR, "").strip()
    if env:
        try:
            n = int(env)
            if n > 0:
                return n
        except ValueError:
            pass
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):  # not available on macOS/Windows
        return max(1, os.cpu_count() or 1)
