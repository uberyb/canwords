#!/usr/bin/env python3
"""Plan one Slurm job per bucket. Only --submit contacts Slurm."""

import shlex
import subprocess
import time
from math import ceil

from buckets import load_buckets, parser, positive


def wait_for_slot(limit):
    """Count the current user's queued and running jobs across partitions."""
    while True:
        queue = subprocess.run(
            ["squeue", "--me", "--noheader", "--format=%i"],
            check=True, capture_output=True, text=True,
        )
        if len(queue.stdout.splitlines()) < limit:
            return
        time.sleep(10)


def main():
    cli = parser(__doc__)
    cli.add_argument("--submit", action="store_true", help="submit instead of printing commands")
    cli.add_argument("--max-cores", type=positive, default=8, help="CPU limit per job")
    cli.add_argument("--max-jobs", type=positive, default=50, help="queue limit for this user")
    cli.add_argument("--time", help="Slurm time limit, e.g. 01:00:00")
    cli.add_argument("--mem-pad", type=int, default=2000, help="extra MB per job")
    args = cli.parse_args()
    if args.mem_pad < 0:
        cli.error("--mem-pad must be nonnegative")
    rows = load_buckets(cli, args)
    out = args.output.resolve()
    if args.submit:
        out.mkdir(parents=True, exist_ok=True)

    # Size each job relative to the largest selected table, capped at 2 GB/core.
    mb_per_cpu = min(ceil(max(row.mb for row in rows) / args.max_cores), 2000)
    for row in rows:
        memory = 2 * row.mb + args.mem_pad
        cpus = min(args.max_cores, ceil(memory / mb_per_cpu))
        cmd = [
            "sbatch", f"--job-name=canwords-{row.index}",
            f"--output={out}/out_{row.index}.txt", f"--error={out}/err_{row.index}.txt",
            f"--cpus-per-task={cpus}", f"--mem={memory}M",
        ]
        if args.time:
            cmd.append(f"--time={args.time}")
        cmd.extend(["--wrap", shlex.join(row.command(args, cpus))])
        if args.submit:
            wait_for_slot(args.max_jobs)
            subprocess.run(cmd, check=True)
        else:
            print(shlex.join(cmd))


if __name__ == "__main__":
    main()
