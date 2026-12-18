# canwords

A parallel meet-in-the-middle search for self-canceling words in two generators.
Uppercase letters denote the generators and lowercase letters their inverses.

The search groups reduced words by their signed counts of X and Y and their
signed inversion number. Each group (a bucket) can run independently. For each
bucket, the search stores sorted 64-bit fingerprints of left-half matrix
products modulo `p^k`. It then looks for matching right halves, pruning by
symmetry and by which bucket labels can still be reached. Only the fingerprints
need to stay in memory. A second, smaller search reconstructs possible left
halves. Matches are candidates and require independent verification.

## Build and try one bucket

Use Linux, GNU Make, a C++20 compiler with libstdc++ and pthreads, and
Python 3.9 or later. The local scheduler also uses `taskset` from util-linux.
Run from the repository root.

```sh
make -j3
mkdir -p output
python3 scripts/segtool.py -l 8 -o output/8.csv
python3 examples/search-local.py output/8.csv -l 8 -e 4 --stop 1 --cores 1 -o output/local
cat output/local/out_0.txt
```

Generate the CSV once. `segtool.py` appends to its output file, so use a fresh
filename when regenerating counts. This example searches the first of 1,226
buckets with two halves of length 8, 2 × 2 matrices, prime 29 and seed 1.
The search writes candidate right halves to `out_0.txt` and diagnostics,
including the table size and timings, to `err_0.txt`. Empty candidate files
are normal for many buckets.

For example, reconstruct left halves for the candidate `XYXYxyxY` by splitting
the original left length into two pieces of length 4. Use the same prime,
dimension, exponent and seed as in the search.

```sh
bin/smallwords -p 29 -d 2 -e 4 -s 1 -l 4 -m 4 -r 8 -w XYXYxyxY
```

## Schedule a search

Both examples read the same headerless CSV. The six columns are the X count,
Y count, signed inversion number, number of words, estimated table size in MB,
and initial letter (`Y` or `y`). Set `-l` to the length used to generate the
CSV. The right length `-r` defaults to the left length. Use `--start` and
`--stop` for a zero-based, half-open row range or `--rows-file` for a list
of individual indices or inclusive `first,last` ranges, one per line.
Omitting all row selectors processes the whole file. Use a separate output
directory per experiment to avoid overwriting logs.

**Local.** Each bucket runs in a separate single-threaded `bin/canwords`
process. The scheduler reserves a CPU from the process affinity mask and
twice the estimated table size per active bucket. This is an estimate, not
an operating-system memory limit.

```sh
python3 examples/search-local.py output/8.csv -l 8 -e 4 --stop 5 \
    --cores 2 --mem-budget 512 -o output/local-five
```

**Slurm.** Preview the first five jobs without contacting a cluster.

```sh
python3 examples/search-large-bucket.py output/8.csv -l 8 -e 4 --stop 5 \
    --max-cores 2 --time 00:05:00 -o output/slurm
```

Add `--submit` to queue the jobs. Use your site's Slurm defaults or set
`SBATCH_ACCOUNT` and `SBATCH_PARTITION` in your shell. The example uses
`squeue --me` to throttle submissions across all your partitions. The binaries
and output directory must be accessible at the same paths on the compute nodes.
Multi-CPU jobs run `bin/mcanwords`, which distributes prefixes among threads
and pins them to CPUs. Make sure the job's CPU affinity mask exposes at least
as many CPUs as requested.
