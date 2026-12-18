#!/usr/bin/env python3
"""Run one single-threaded process per bucket within a shared CPU and RAM budget."""

import os
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager

from buckets import load_buckets, parser, positive


class ResourcePool:
    """Reserve an allowed CPU and the estimated memory in one operation."""

    def __init__(self, cpus, total_mb):
        self.available = set(cpus)
        self.free_mb = total_mb
        self.condition = threading.Condition()

    @contextmanager
    def reserve(self, mb):
        with self.condition:
            self.condition.wait_for(lambda: self.available and self.free_mb >= mb)
            cpu = self.available.pop()
            self.free_mb -= mb
        try:
            yield cpu
        finally:
            with self.condition:
                self.available.add(cpu)
                self.free_mb += mb
                self.condition.notify_all()


def available_mb():
    with open("/proc/meminfo") as f:
        for line in f:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) // 1024
    return 0


def main():
    cli = parser(__doc__)
    allowed = sorted(os.sched_getaffinity(0))
    cli.add_argument("--cores", type=positive, default=len(allowed), help="concurrent processes")
    cli.add_argument("--mem-budget", type=positive, help="MB, default: MemAvailable minus 1 GiB")
    args = cli.parse_args()
    rows = load_buckets(cli, args)
    if args.cores > len(allowed):
        cli.error(f"only {len(allowed)} CPUs available")
    budget = args.mem_budget or (available_mb() - 1024)
    largest = max(2 * row.mb for row in rows)
    if largest > budget:
        cli.error(f"largest row needs about {largest} MB, budget is {budget} MB")
    pool = ResourcePool(allowed[:args.cores], budget)
    args.output.mkdir(parents=True, exist_ok=True)

    def run_job(row):
        with pool.reserve(2 * row.mb) as cpu:
            cmd = ["taskset", "-c", str(cpu), *row.command(args, 1)]
            out = args.output / f"out_{row.index}.txt"
            err = args.output / f"err_{row.index}.txt"
            with out.open("w") as stdout, err.open("w") as stderr:
                subprocess.run(cmd, check=True, stdout=stdout, stderr=stderr)

    print(f"Running {len(rows)} buckets on up to {args.cores} CPUs with a {budget} MB budget")
    with ThreadPoolExecutor(max_workers=args.cores) as executor:
        for _ in executor.map(run_job, rows):
            pass


if __name__ == "__main__":
    main()
