# tree_partition

`tree_partition` is a separate prototype for scaling `orthomclx` from hundreds of genomes toward 300-1000+ genomes by avoiding global all-vs-all protein comparison.

The first implementation target is a BUSCO-guided eukaryotic workflow:

1. Run BUSCO protein mode on each species proteome, using `eukaryota_odb12` by default.
2. Parse BUSCO marker calls into compact per-species/per-marker matrices.
3. Use high-confidence single-copy markers to build a guide species tree.
4. Partition the species tree into monophyletic clades.
5. Run existing `orthomclx` within clades instead of globally.
6. Merge clade orthogroups progressively using group representatives/profiles.

This directory is intentionally independent from the current `orthomclx` package. Useful utility code is copied here so the prototype can evolve without destabilizing the production path.

## Install for Development

From this directory:

```bash
python3 -m pip install -e .
```

Or run without installation:

```bash
PYTHONPATH=src python3 -m tree_partition.cli --help
```

## Input Layout

Recommended input layout:

```text
species.txt
compliantFasta/
  Species_A.faa
  Species_B.faa
  Species_C.faa
```

The species names in `species.txt` should match FASTA basenames. The runner accepts common protein FASTA suffixes:

```text
.faa .fa .fasta .fna .pep
```

## HPC Template

For a full source-tree run on HPC, edit and submit:

```bash
tree_partition/scripts/hpc_tree_partition_pipeline.sh
```

The script separates code from working data:

```text
CODE_DIR/
  build/orthomclx
  tree_partition/

WORK_DIR/
  species.txt
  compliantFasta/
  blastp_species_vs_all/
  tree_partition/database/eukaryota_odb12/refseq_db.faa.gz
```

You can override paths and resources with environment variables:

```bash
CODE_DIR=/path/to/orthomclx_source
WORK_DIR=/path/to/analysis_workdir
SPECIES_FILE=$WORK_DIR/species.txt
FASTA_DIR=$WORK_DIR/compliantFasta
BLAST_DIR=$WORK_DIR/blastp_species_vs_all
MARKERS=$WORK_DIR/tree_partition/database/eukaryota_odb12/refseq_db.faa.gz
OUT=$WORK_DIR/tree_partition/tests/test_run
NODE_THREADS=48
CLADE_THREADS=12
CLADE_JOBS=2
CLADE_MMSEQS_SHARD_JOBS=4
CLADE_MMSEQS_THREADS_PER_JOB=6
MERGE_JOBS=2
MERGE_THREADS=24
REP_ITERATIONS=0
REP_CANDIDATE_LIMIT=200

export CODE_DIR WORK_DIR SPECIES_FILE FASTA_DIR BLAST_DIR MARKERS OUT
export NODE_THREADS CLADE_THREADS CLADE_JOBS
export CLADE_MMSEQS_SHARD_JOBS CLADE_MMSEQS_THREADS_PER_JOB
export MERGE_JOBS MERGE_THREADS REP_ITERATIONS REP_CANDIDATE_LIMIT

bash $CODE_DIR/tree_partition/scripts/hpc_tree_partition_pipeline.sh
```

The intended input contract is:

```text
SPECIES_FILE     one species name per line
FASTA_DIR        per-species compliant FASTA files
BLAST_DIR        per-query-species all-vs-all BLASTP/MMseqs tables
```

Set `BLAST_DIR` when you already have all-vs-all results stored as per-query-species BLASTP/MMseqs tables. Leave it unset to run the within-clade MMseqs search stage. The older `GLOBAL_BLAST` environment variable is still accepted as an alias for `BLAST_DIR`.

The default HPC template targets one 48-thread node. During clade MMseqs it runs `CLADE_JOBS=2` clades at once, each with `CLADE_MMSEQS_SHARD_JOBS=4` shard searches and `CLADE_MMSEQS_THREADS_PER_JOB=6`, for `2 * 4 * 6 = 48` active MMseqs threads.

## Step 1: Run BUSCO

Default eukaryotic marker scan:

```bash
tree-partition busco \
  --species species.txt \
  --fasta-dir compliantFasta \
  --out busco_out \
  --lineage eukaryota_odb12 \
  --threads 8 \
  --jobs 4
```

This runs up to `--jobs` BUSCO processes at once. Each BUSCO process gets `--threads` CPUs.

Equivalent module form:

```bash
PYTHONPATH=src python3 -m tree_partition.cli busco \
  --species species.txt \
  --fasta-dir compliantFasta \
  --out busco_out \
  --lineage eukaryota_odb12 \
  --threads 8 \
  --jobs 4
```

## Step 2: Summarize BUSCO Markers

```bash
tree-partition summarize-busco \
  --species species.txt \
  --busco-out busco_out \
  --lineage eukaryota_odb12 \
  --out markers
```

Outputs:

```text
markers/busco_status_matrix.tsv
markers/single_copy_markers.tsv
markers/marker_occupancy.tsv
markers/species_busco_summary.tsv
```

These files are the starting point for marker alignment/tree construction.

## Fast Alternative: MMseqs Marker Tree

If you want a faster, lighter guide tree without full BUSCO classification, use marker protein sequences with MMseqs. For BUSCO odb datasets this marker FASTA is commonly:

```text
eukaryota_odb12/refseq_db.faa.gz
```

Run:

```bash
python3 tree_partition/scripts/build_mmseqs_marker_tree.py \
  --fasta-dir tests/compliantFasta \
  --markers /path/to/eukaryota_odb12/refseq_db.faa.gz \
  --out tree_partition/run_mmseqs_marker_tree \
  --marker-representatives 1 \
  --species-jobs 16 \
  --threads 1 \
  --sensitivity 2.0 \
  --mmseqs-max-seqs 3 \
  --mafft-threads 4 \
  --fasttree-threads 4 \
  --trim-gap-fraction 0.8
```

This mode does:

```text
BUSCO/OrthoDB marker proteins -> collapse to representative marker proteins
representative marker proteins as queries -> per-species MMseqs searches
best marker hit per species -> marker FASTA files
MAFFT marker alignments -> trim gappy columns -> concatenated supermatrix
FastTreeMP/FastTree rough guide tree -> species_tree.nwk
```

Use `--species-jobs 16 --threads 1` for many small independent searches, or `--species-jobs 4 --threads 4` if each species proteome is large. This avoids building one huge all-species target database.

The marker-tree search is intentionally fast rather than sensitive. By default it uses `--sensitivity 2.0` and `--mmseqs-max-seqs 3`, which means each query protein keeps at most three marker hits. This is usually enough for a rough partitioning tree and avoids spending tens of minutes on marker lookup.

For fast guide-tree construction, the script uses FastTree by default. It prefers `FastTreeMP` when available and runs the rough partitioning command with `-lg -nosupport -fastest -noml`. Add `--fasttree-ml` if you want FastTree ML refinement, or `--fasttree-support` if you want SH-like support values.

`--fasttree-threads` sets `OMP_NUM_THREADS` for FastTreeMP. The default is `4` so FastTreeMP does not consume an entire HPC node by accident; use `16` if you want a more aggressive but still bounded setting.

This tree is intended for scalable clade partitioning, not publication-quality phylogenetics. If you need a formal species tree, use the generated `marker_supermatrix.faa` with a dedicated tree workflow such as IQ-TREE, RAxML-NG, or another phylogenetics pipeline outside this helper.

The script also trims marker alignments before tree inference. By default, `--trim-gap-fraction 0.8` removes columns where more than 80% of species are gaps/unknowns, and `--trim-min-columns 30` skips markers that become too short.

By default, the script keeps the longest reference sequence for each marker ID with `--marker-representatives 1`. This avoids searching all tens of thousands of BUSCO reference proteins. Increase this to `3-5` for more sensitivity, or use `0` to keep every reference sequence.

This is much faster than BUSCO because it skips BUSCO's official Complete/Duplicated/Fragmented/Missing classification. The tradeoff is that marker calls are approximate and should be treated as a guide tree, not an official BUSCO assessment.

## Partition Tree And Run Clades

Split the guide tree into monophyletic clades with at most 30 species:

```bash
PYTHONPATH=tree_partition/src python3 -m tree_partition.cli partition-tree \
  --tree tree_partition/run_mmseqs_marker_tree/species_tree.nwk \
  --out tree_partition/run_mmseqs_marker_tree/clades_min15_target30 \
  --min-species 15 \
  --max-species 30
```

This writes:

```text
clades_min15_target30/clades.tsv
clades_min15_target30/clade_001/species.txt
clades_min15_target30/clade_001/subtree.nwk
...
```

`--max-species 30` is treated as the target size, while `--min-species 15` avoids tiny clades. If a small monophyletic branch cannot be merged without exceeding 30, the splitter keeps the minimum-size rule and prints a warning for the larger clade. This preserves tree-guided biological context rather than creating unhelpfully small OrthoMCL runs.

Prepare per-clade `orthomclx` commands:

```bash
PYTHONPATH=tree_partition/src python3 -m tree_partition.cli run-clades \
  --clades tree_partition/run_mmseqs_marker_tree/clades_min15_target30 \
  --input compliantFasta \
  --out tree_partition/run_mmseqs_marker_tree/orthomclx_clades \
  --orthomclx build/orthomclx \
  --mmseqs-binary mmseqs \
  --mmseqs-sensitivity 3 \
  --mmseqs-evalue 1e-5 \
  --mmseqs-max-seqs 5000 \
  --mmseqs-num-shards 200 \
  --mmseqs-shard-jobs 6 \
  --mmseqs-threads-per-job 6 \
  --pcut 30 \
  --ecut 1e-5 \
  --threads 8 \
  --jobs 2 \
  --run-mcl
```

By default `run-clades` is a dry run and only writes `run_clades.sh`. Add `--execute` to actually launch clade jobs.

If `--blast` points to a directory of existing species-vs-all BLASTP/MMseqs tables, each clade run resolves only the files for species in that clade and passes the clade `species.txt` to `orthomclx`. The parser builds a clade-only FASTA catalog, so rows whose subject protein belongs to a species outside the clade are skipped while parsing. This reuses a global all-vs-all search without doing any within-clade BLASTP/MMseqs searches. The directory should contain one plain-text tabular file per query species, named as one of:

```text
Species_A
Species_A.tbl
Species_A.tsv
Species_A.txt
Species_A.blast
Species_A.blastp.tbl
Species_A.<other_suffix>
```

If `--blast` is omitted, `run-clades` first builds a combined target FASTA for each clade, splits all query proteins into balanced shards by amino acid length, searches every shard against the complete clade target DB, writes per-shard BLAST-like tables under `shard_results/tables/`, then passes that table directory directly to `orthomclx` with the clade-local `query_fastas/` input directory. This avoids the extra species-splitting I/O pass and avoids slow-species MMseqs stragglers without losing edges, because every query shard still searches the complete target DB. A merged `within_clade_mmseqs.tsv` is still written for inspection and debugging.

`--mmseqs-num-shards` controls shard count, `--mmseqs-shard-jobs` controls how many shard searches run at once, and `--mmseqs-threads-per-job` controls MMseqs threads per shard. `--threads` is still passed to `orthomclx` after MMseqs finishes, while `--jobs` controls how many clades run at the same time. On shared HPC nodes, keep `--jobs * --mmseqs-shard-jobs * --mmseqs-threads-per-job` within the CPUs allocated to the job.

The shard runner is restartable. Existing non-empty shard tables are skipped. To force a clean rerun from `run_mmseqs.sh`, set `MMSEQS_SHARD_FORCE=1`.

If MMseqs crashes on a shard, the shard runner retries that shard once with `--retry-threads 1` by default. If it still fails, the run stops and reports the failed shard log so the problematic shard can be inspected without slowing every clade with recursive rescue work.

MMseqs temporary files are written to node-local scratch by default. The generated clade scripts use `ORTHOMCLX_TMP_ROOT` when set, otherwise `$SLURM_TMPDIR`, otherwise `/tmp/$USER/...`. The MMseqs target DB, query DBs, result DBs, indexes, and working tmp directories are placed under that tmp root. Durable shard tables, logs, and the merged BLAST-like table remain in the clade output directory.

## Merge Clade Orthogroups

After each clade has finished `orthomclx --run-mcl`, merge clade-specific groups at orthogroup scale instead of rerunning a global all-vs-all protein search.

The first merge implementation uses this conservative strategy:

```text
clade groups.txt files
  -> choose capped k-mer-diverse representatives per clade orthogroup
  -> MMseqs search among representatives in each merge job
  -> require reciprocal-best group-level evidence across clades
  -> write group_merge_edges.abc
  -> optionally run MCL on the group graph
  -> expand merged group clusters back to protein IDs
```

Run:

```bash
PYTHONPATH=tree_partition/src python3 -m tree_partition.cli merge-clades \
  --clades tree_partition/run_mmseqs_marker_tree/clades_min15_target30 \
  --clade-runs tree_partition/run_mmseqs_marker_tree/orthomclx_clades \
  --input compliantFasta \
  --out tree_partition/run_mmseqs_marker_tree/merged_clades \
  --tree tree_partition/run_mmseqs_marker_tree/species_tree.nwk \
  --merge-jobs 4 \
  --reps-per-group 3 \
  --rep-strategy kmer-diverse \
  --rep-iterations 0 \
  --rep-candidate-limit 200 \
  --rep-min-distance 0.1 \
  --reciprocal-best-ratio 0.90 \
  --threads 16 \
  --run-mcl \
  --mcl-inflation 3.0 \
  --mcl-threads 16
```

Outputs:

```text
merged_clades/group_representatives.faa
merged_clades/group_rep_hits.tsv
merged_clades/group_merge_edges.abc
merged_clades/group_mcl_output.txt
merged_clades/merged_groups.txt
```

With `--tree`, merging proceeds bottom-up in rounds. Independent sister-branch merge jobs within the same round can run in parallel with `--merge-jobs`. Each merge job uses its own MMseqs working directory, so parallel jobs do not collide.

Cross-clade merging is deliberately stringent. A group edge is retained only when both groups are reciprocal-best cross-branch hits within `--reciprocal-best-ratio` of their best score. The default `0.90` allows near-ties while still rejecting broad “any homologous hit” chaining, which otherwise over-merges large protein families. Increase it toward `0.95` for more conservative merging, or lower it for more recall. The merge MCL inflation defaults to `3.0` for tighter group-level clusters; lower values are more permissive.

The default representative strategy is `--rep-strategy kmer-diverse`. It treats `--reps-per-group` as a cap, not a forced count, and defaults to 3 representatives per group for speed. It initializes centers with farthest-first traversal over a capped candidate pool, then collapses centers that are closer than `--rep-min-distance`. Closely similar sequences therefore contribute one representative, while divergent paralog subfamilies can contribute multiple representatives. Use `--reps-per-group 5` for a more recall-oriented run. Use `--rep-strategy longest` only for quick debugging.

When clade `orthomclx` runs have `run/compiled/similarities.bin` and `run/compiled/proteins.tsv`, `merge-clades` automatically uses the C indexed representative selector. This selector streams compact clade similarity binaries, uses percent-match/identity as a sparse distance signal inside each current group, and runs bounded farthest-first selection for the final representatives. If compiled artifacts are not available, the workflow falls back to the Python sequence-sketch selector.

For large runs, keep `--rep-iterations 0` unless you are deliberately benchmarking medoid refinement. Positive values refine k-mer centers within each group and can dominate runtime on large merged groups. `--rep-candidate-limit 200` bounds the number of proteins considered per group before k-mer representative selection; use `0` only when you want the older uncapped behavior.

## Why BUSCO First?

The BUSCO scan is not the orthology inference itself. It is a lightweight guide-tree layer.

For `S` species with average `G` proteins, full global all-vs-all scales roughly as:

```text
O((S * G)^2)
```

If we partition the species tree into clades of size `K`, the dense within-clade comparison layer scales roughly as:

```text
O(S * K * G^2)
```

For `S = 1000` and `K = 30`, that dense comparison layer is about `30 / 1000 = 3%` of global all-vs-all.

## Current Status

Implemented:

- BUSCO batch runner.
- BUSCO `full_table.tsv` parser.
- Marker status matrix.
- Single-copy marker table.
- Marker/species occupancy summaries.
- Fast MMseqs marker-tree workflow using BUSCO/OrthoDB marker references.
- MAFFT alignment, gap trimming, FastTree guide-tree generation.
- Tree partitioning with `--min-species` and target `--max-species`.
- Per-clade `orthomclx` run planning/execution.
- Hierarchical clade-group merging with MMseqs representatives, MCL group graph clustering, dry-run merge plans, and parallel merge jobs.

Next engineering targets:

- Add lightweight regression fixtures for `merge-clades`.
- Add resume/skip logic for completed hierarchical merge rounds.
- Add optional profile-based group comparison after the representative-based path is validated on HPC.
