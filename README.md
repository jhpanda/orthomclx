# orthomclx

C/Python rewrite of the OrthoMCL workflow.

Python requirement: 3.9 or newer.

## Rationale

This project replaces the old Perl + MySQL OrthoMCL implementation with a
file-based Python/C pipeline that is easier to run on HPC systems.

The main goals are:

- keep the OrthoMCL algorithm and output structure
- remove the MySQL dependency and hidden database state
- replace legacy Perl scripts with maintainable Python code
- move heavy pair-building work into C for better runtime and memory behavior
- keep BLAST-like tabular input and MCL clustering support

This rewrite is meant to preserve the useful biology while making the workflow
simpler to install, easier to inspect, and more scalable for large datasets.

## What It Does

Current implemented workflow:

1. adjust FASTA headers into OrthoMCL-compatible IDs
2. filter compliant FASTA files
3. parse BLAST m8 into OrthoMCL-style similarity rows
4. compile parsed similarities into compact binary files
5. compute:
   - orthologs
   - inparalogs
   - co-orthologs
   - strict `1:1` reciprocal best hits (`rbh_1to1`)
6. generate `mclInput`
7. convert MCL output into `groups.txt`

External tools still expected:

- `blastp` or another search tool that produces BLAST-like tabular output
- `mcl` for clustering, either installed on `PATH` or vendored under `src/mcl/`

This repository currently vendors MCL version `14-137` under `src/mcl/`.
Users are also welcome to download and use the latest upstream MCL release from
[https://micans.org/mcl/](https://micans.org/mcl/).
Because this repo vendors MCL, the repository includes a top-level GPLv3
license file in [LICENSE](/Users/jpeng/Dropbox%20@RU%20Dropbox/Junhui%20Peng/MyDoc/Github/orthomcl_c/LICENSE).

## Why Python And C

Python is used for:

- CLI and workflow orchestration
- FASTA parsing and BLAST orchestration
- output handling

C is used for:

- indexed numeric computation on large similarity tables
- ortholog / inparalog / co-ortholog generation
- faster and more memory-efficient large-dataset processing

## Repository Layout

```text
src/
  orthomcl/   Python package
  c/          C source files
  mcl/        Vendored upstream MCL source (optional)
```

## Main CLI

The package exposes the `orthomclx` command:

```bash
orthomclx adjust-fasta
orthomclx filter-fasta
orthomclx parse-blast-compiled
orthomclx compile-similarities
orthomclx indexed-orthologs
orthomclx indexed-inparalogs
orthomclx indexed-coorthologs
orthomclx indexed-pairs
orthomclx mcl
orthomclx mcl-to-groups
orthomclx run
```

## Typical Usage

### 1. Integrated one-shot run

For the common case, you can run the whole file-based indexed workflow from the
top level:

```bash
orthomclx --input compliantFasta \
  --blast blast.tsv \
  --out run_dir \
  --pcut 30 \
  --ecut 1e-3 \
  --threads 2 \
  --run-mcl
```

Or, if BLAST outputs are split by species into a directory:

```bash
orthomclx --input compliantFasta \
  --blast alignments \
  --species-list species.txt \
  --out run_dir \
  --pcut 30 \
  --ecut 1e-3 \
  --threads 8 \
  --run-mcl
```

This parses BLAST output, compiles similarities, runs the indexed pair stages,
optionally runs `mcl`, and writes:

- `run_dir/compiled/`
- `run_dir/pairs/orthologs.txt`
- `run_dir/pairs/inparalogs.txt`
- `run_dir/pairs/coorthologs.txt`
- `run_dir/pairs/rbh_1to1.txt`
- `run_dir/mclInput`
- `run_dir/mclOutput` when `--run-mcl` is used
- `run_dir/groups.txt` when `--run-mcl` or `--mcl-output` is used

Long-running stages print progress messages so large BLAST and pair-building
runs are easier to monitor, and each major step prints an elapsed-time summary
when it completes. `--blast` can be either a single BLAST m8 file or a
directory of per-species BLAST files. When a directory is provided,
`parse-blast-compiled` builds the FASTA protein/taxon catalog once, fans out
across BLAST files, reuses that catalog in each parser shard, and merges the
resulting binary shards before building reusable indexes. If `--threads` is
omitted or set to `1`, the run is single-worker. If `--threads` is greater
than `1`, the parser uses up to that many file-level parser workers when
`--blast` is a directory, and the indexed pair stages use threaded OpenMP
execution where available.

If your inputs are organized by species basename, you can also provide a
species list file. For example:

- `compliantFasta/Drosophila_melanogaster.fasta`
- `alignments/Drosophila_melanogaster.tbl`
- `species.txt` containing `Drosophila_melanogaster`

In that layout, `orthomclx` can resolve BLAST files from `alignments/` using
the names listed in `species.txt`. When `--species-list` is provided, only
FASTA files whose basename appears in that list are indexed, and BLAST rows
whose query or subject protein is outside that selected catalog are skipped.

There are two ways to include the MCL step:

- use `--run-mcl` to run MCL directly after `mclInput` is generated
- use `--mcl-output existing_mclOutput` if you already ran MCL elsewhere

When `--run-mcl` is used, orthomclx first converts `mclInput` to native binary
MCL matrix format with `mcxload`, then runs `mcl` on that binary matrix. This is
the production path because large OrthoMCL graphs can contain millions to
billions of edges. `--mcl-threads` is passed to MCL as `-te`. If `--mcl-threads`
is omitted, orthomclx uses the main `--threads` value for MCL.

## Memory And Thread Sizing

Large OrthoMCL runs are usually limited by memory and disk I/O, not only by CPU
count. More threads can help, but too many threads can make the job unstable if
many workers allocate large buffers at the same time.

The most useful number is the number of BLAST similarity rows retained after
filtering. In the notes below:

```text
R = number of retained similarity records
```

If you already ran orthomclx once, the log prints this number. For example:

```text
[parse_blast_compiled] merged ... (1921886619 records, ...)
```

Here, `R = 1,921,886,619`.

If you have not run yet, estimate `R` from the total number of protein sequences:

```text
N = total number of protein sequences across all species
H = average number of retained BLAST hits per protein
R ~= N * H
```

`H` depends on the number of species, evolutionary distance, BLAST cutoff, and
whether low-quality proteins have been removed. As a rough starting point:

- sparse datasets: `H = 50-200`
- moderate datasets: `H = 200-500`
- dense or many-species datasets: `H = 500-2000`

Examples:

```text
100,000 proteins * 200 hits/protein ~= 20 million records
1,000,000 proteins * 500 hits/protein ~= 500 million records
2,500,000 proteins * 800 hits/protein ~= 2 billion records
2,500,000 proteins * 2,000 hits/protein ~= 5 billion records
```

Quick storage estimates:

```text
similarities.bin ~= 32 * R bytes
one reusable ref index ~= 8 * R bytes
three reusable ref indexes ~= 24 * R bytes
```

For easier mental math:

```text
1 billion records -> similarities.bin ~= 32 GB
1 billion records -> three ref indexes ~= 24 GB
5 billion records -> similarities.bin ~= 160 GB
5 billion records -> three ref indexes ~= 120 GB
```

Quick memory estimate for a safe run:

```text
minimum working memory ~= 50-60 * R bytes
```

That means:

```text
500 million records -> plan for about 25-30 GB
1 billion records   -> plan for about 50-60 GB
2 billion records   -> plan for about 100-120 GB
5 billion records   -> plan for about 250-300 GB
```

This is only a planning estimate. Real memory can be higher when many ortholog,
inparalog, or co-ortholog edges are produced.

For reliable Linux/HPC runs, do not plan to use all node memory. Linux also needs
memory for the operating system, filesystem cache, shared libraries, other users,
and temporary output growth. A conservative rule is to keep expected orthomclx
memory below about 50% of node RAM. On a dedicated node, 60-65% can be reasonable
after testing. Going higher is risky because Linux may kill the process before
orthomclx can print a useful error.

Suggested starting points:

```text
Retained records R       Suggested node RAM       Safe first --threads
< 250 million            128 GB                   4-8
250 million - 1 billion  256 GB                   8-12
1 - 3 billion            512 GB                   12-24
3 - 6 billion            512 GB-1 TB              16-24
> 6 billion              1 TB or more             24-36, then test higher
```

For a 512 GB node:

- If `R` is around `1-3 billion`, start with `--threads 16` or `--threads 24`.
- If `R` is around `3-6 billion`, start with `--threads 16` or `--threads 24`
  on a dedicated node and watch peak RSS.
- Use `--threads 36` only after confirming memory stays below about `300-330 GB`.
- Very high values such as `--threads 76` are not recommended unless profiling
  shows that memory, disk I/O, and CPU utilization all scale well.

When in doubt, start smaller, inspect the timing logs and peak memory, then
increase threads gradually. More threads help most when CPU is the bottleneck;
they help much less when the run is waiting on disk I/O or memory bandwidth.

### 2. Compile similarities into binary form

```bash
PYTHONPATH=src python3 -m orthomcl.cli compile-similarities similarSequences.txt compiled_dir
```

This produces:

- `similarities.bin`
- `proteins.tsv`
- `taxa.tsv`

Or parse BLAST directly into compiled form:

```bash
PYTHONPATH=src python3 -m orthomcl.cli parse-blast-compiled blast.tsv compliantFasta compiled_dir
```

Or parse a directory of per-species BLAST files in parallel:

```bash
PYTHONPATH=src python3 -m orthomcl.cli parse-blast-compiled blast_dir compliantFasta compiled_dir --threads 8
```

Or parse a BLAST directory using an explicit species list:

```bash
PYTHONPATH=src python3 -m orthomcl.cli parse-blast-compiled \
  alignments \
  compliantFasta \
  compiled_dir \
  --species-list species.txt \
  --threads 8
```

### 3. Run the indexed pipeline

```bash
PYTHONPATH=src python3 -m orthomcl.cli indexed-pairs compiled_dir out_dir \
  --percent-match-cutoff 30 \
  --evalue-cutoff 1e-3 \
  --threads 2
```

This writes:

- `out_dir/pairs/orthologs.txt`
- `out_dir/pairs/inparalogs.txt`
- `out_dir/pairs/coorthologs.txt`
- `out_dir/pairs/rbh_1to1.txt`
- `out_dir/mclInput`

### 4. Convert MCL output to groups

```bash
PYTHONPATH=src python3 -m orthomcl.cli mcl-to-groups mclOutput OG 1000 -o groups.txt
```

### 5. Run MCL directly

```bash
PYTHONPATH=src python3 -m orthomcl.cli mcl mclInput -o mclOutput --inflation 1.5 --threads 4
```

This command uses `mcxload` automatically and writes sidecar files next to the
input:

- `mclInput.mci`
- `mclInput.tab`

### Large MCL networks

For very large `mclInput` files, the upstream MCL protocol recommends loading
ABC text into native binary matrix format before clustering. orthomclx uses this
path automatically for `orthomclx mcl` and integrated `--run-mcl` runs.

For an orthomclx-generated `mclInput`, the edge weights are already similarity
weights. Do not add transformations such as `--stream-neg-log10` unless your
input values are actually probabilities or e-values.

The equivalent manual commands are:

```bash
mcxload -abc run_dir/mclInput \
  -ri max \
  --write-binary \
  -write-tab run_dir/mclInput.tab \
  -o run_dir/mclInput.mci

mcl run_dir/mclInput.mci \
  -use-tab run_dir/mclInput.tab \
  -I 1.5 \
  -o run_dir/mclOutput \
  -te 36
```

orthomclx uses `-ri max` rather than `--stream-mirror` for this conversion.
This keeps the same maximum-weight symmetrification behavior expected by MCL
while avoiding the extra stream expansion that can be expensive on very large
graphs.

See the upstream MCL notes on
[loading large networks](https://micans.org/mcl/man/clmprotocols.html#large)
for more detail.

If you vendor upstream MCL into `src/mcl/`, you can build a bundled binary with:

```bash
make build-mcl
```

This builds both `build/mcl` and `build/mcxload`. After that, `orthomclx mcl ...`
and `--run-mcl` will automatically prefer the bundled binaries over system tools
on `PATH`.

This repo currently includes MCL version `14-137`, but users are welcome to
replace it with a newer upstream release from
[https://micans.org/mcl/](https://micans.org/mcl/).

## Building C Components

```bash
make build-parse-blast-compiled
make build-indexed-orthologs
make build-indexed-inparalogs
make build-indexed-coorthologs
make build-indexed-rbh
make build-mcl
```

Or build all current binaries:

```bash
make
```

## Notes

The rewrite is already usable.

It also adds a strict `1:1` RBH output:

- `pairs/rbh_1to1.txt`

The rewrite does not try to exactly imitate every tiny floating-point score
difference from the old Perl/MySQL pipeline. The focus is correct relationships,
better runtime, simpler I/O, and easier HPC use.

`build/` is generated output and can be removed and rebuilt.
`src/mcl/` is reserved for vendored upstream MCL source.

## References

If you use this package in research, please cite the original OrthoMCL and MCL
work as appropriate.

OrthoMCL:

- Li L, Stoeckert CJ Jr, Roos DS. OrthoMCL: identification of ortholog groups
  for eukaryotic genomes. Genome Research. 2003;13(9):2178-2189.

MCL:

- van Dongen S. Graph Clustering by Flow Simulation. PhD thesis, University of
  Utrecht, 2000.
- van Dongen S. A cluster algorithm for graphs. Technical Report INS-R0010,
  National Research Institute for Mathematics and Computer Science in the
  Netherlands, 2000.
- Enright AJ, Van Dongen S, Ouzounis CA. An efficient algorithm for large-scale
  detection of protein families. Nucleic Acids Research. 2002;30(7):1575-1584.
