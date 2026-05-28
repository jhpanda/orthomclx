# Tree-Partition Merge Redesign

This document summarizes the current tree-partition redesign state so the design can be resumed later without reconstructing the full discussion.

## Problem

The original tree-partition merge stage used representative-to-representative MMseqs similarity between local clade orthogroups:

```text
clade_group_A <-> clade_group_B
```

This was fast, but it lost much of the protein-level graph topology used by OrthoMCL. Large orthogroups fragmented because a few representatives did not preserve all weak, partial, or bridge homology relationships.

Full OrthoMCL works on a protein-level graph:

```text
protein_A <-> protein_B
```

with weighted ortholog, inparalog, and coortholog edges, followed by MCL. The redesign tries to approximate this behavior with compressed group-level evidence.

## Current High-Level Design

The current design uses global all-vs-all BLAST/MMseqs results that already exist as species-vs-all tables.

Pipeline shape:

```text
global BLAST/MMseqs tables
  -> global compiled similarities
  -> global reciprocal protein-edge cache

tree partition
  -> within-clade OrthoMCLx groups

merge clades
  -> stream reciprocal protein edges
  -> map proteins to local clade groups
  -> accumulate group-group support
  -> MCL on compressed group graph
  -> merged_groups.txt
```

The merge stage no longer relies on representative sequence similarity.

## Global Compiled Data

The global compiled directory contains protein and taxon identifiers plus binary similarity records:

```text
global_compiled/
  similarities.bin
  proteins.tsv
  taxa.tsv
```

`similarities.bin` stores compact records:

```c
query_id
subject_id
query_taxon_id
subject_taxon_id
evalue_mant
evalue_exp
percent_identity
percent_match
```

The current fast merge path should eventually need only:

```text
similarities.bin
proteins.tsv
taxa.tsv
reciprocal_edges.bin
```

It should not require the large reusable global indexes:

```text
refs.query_taxon_best.bin
groups.query_taxon_best.bin
refs.query_subject.bin
ranges.query_subject.bin
refs.query_evalue.bin
groups.query_evalue.bin
```

Those indexes are still useful inside ordinary OrthoMCLx runs, but they are no longer needed for the cached reciprocal merge path.

## Reciprocal Protein-Edge Cache

The merge bottleneck was repeated reciprocal reverse lookup:

```text
for each forward hit query -> subject:
    binary-search subject -> query
```

Doing this inside every merge job caused random I/O/cache misses and poor scaling.

The redesign precomputes reciprocal protein evidence once globally:

```text
global_compiled/reciprocal_edges.bin
```

Each record stores:

```c
protein_a
protein_b
score
percent_match_min
```

where `protein_a < protein_b`, and `score` is the reciprocal OrthoMCL-style e-value score.

The first implementation did per-record reverse binary searches and was too slow on the real dataset. It was replaced with a bucketed algorithm:

```text
1. Stream similarities.bin once.
2. Filter directional hits by e-value and percent_match.
3. Write passing directional hits into unordered protein-pair buckets.
4. Sort buckets in parallel.
5. Match forward/reverse directions sequentially inside each bucket.
6. Write reciprocal_edges.bin.
```

This avoids global random reverse lookups.

Observed on 172 species:

```text
input records:          1,921,886,619
directional candidates: 1,360,945,073
reciprocal edges:       541,060,937
cache build time:       156.52s
```

## Merge Stage

The merge stage uses local clade group assignments plus the global reciprocal edge cache.

For every reciprocal protein edge:

```text
protein_a <-> protein_b
```

map proteins to local groups:

```text
protein_a -> group_X
protein_b -> group_Y
```

If groups are in different merge branches:

```text
group_support[X][Y] += reciprocal_score
```

Then support is normalized and filtered, and MCL is run on the compressed group graph.

Current normalization:

```text
sqrt_size
```

Current reciprocal group-edge filtering:

```text
reciprocal_best_ratio
```

A group edge is kept only if its normalized support is within this ratio of the best support for both endpoint groups.

## Current Important Parameters

`MERGE_EDGE_SOURCE=compiled_weighted`

Use the compiled protein-level evidence path.

`COMPILED_SCORE_MODE=reciprocal`

Use reciprocal OrthoMCL-style scoring.

`MERGE_EDGE_PIDENT`

Despite the name, this currently filters compiled `percent_match`, not pure BLAST percent identity. In the reciprocal cache builder, both directions must pass this threshold.

Example:

```text
MERGE_EDGE_PIDENT=50
```

means reciprocal evidence is retained only when both directions have:

```text
percent_match >= 50
```

Lowering it, for example to `30`, includes weaker bridge evidence and may improve recall, with some risk of over-merging.

`MERGE_RECIPROCAL_BEST_RATIO`

Controls conservative group-edge filtering after support accumulation.

Higher values are stricter:

```text
0.95 -> high precision, lower recall
0.85 -> still conservative
0.80 -> slightly more recall
0.70-0.75 -> candidate range to test for higher recall
```

## Current Results

Reference:

```text
tree_partition/test/groups.txt
groups: 148,169
proteins: 2,425,496
```

Latest cached reciprocal run:

```text
MERGE_RECIPROCAL_BEST_RATIO=0.85
MERGE_EDGE_PIDENT=50
merged groups: 162,775
proteins: 2,393,857
precision: 0.850736
recall:    0.526225
F1:        0.650241
```

Runtime:

```text
reciprocal cache build: 156.52s
merge stage:            2m 17.42s
```

Interpretation:

```text
precision is fairly high
recall is moderate/low
result is still under-merged relative to full global OrthoMCL
```

The output has more groups than the reference:

```text
reference groups: 148,169
merged groups:    162,775
```

So fragmentation remains the main accuracy issue.

## Scaling Notes For 700 Species

Current 172-species dataset:

```text
records:          1.92B
proteins:         2.68M
similarities.bin: about 61.5 GB
reciprocal_edges: about 8.7 GB
candidate temp:   about 32.7 GB
```

Approximate scaling if hit counts per protein saturate:

```text
records:          about 7.8B
similarities.bin: about 250 GB
candidate temp:   about 130 GB
reciprocal_edges: about 35 GB
```

Approximate scaling if hit counts grow closer to all-vs-all quadratic:

```text
records:          about 32B
similarities.bin: about 1 TB
candidate temp:   about 540 GB
reciprocal_edges: about 140 GB
```

The global compile/index stage is the largest memory concern. The current direction is to avoid global indexes that are not needed for merge.

## Within-Clade OrthoMCLx

Current pipeline still runs OrthoMCLx inside each clade. There is duplicate parsing/index work because the clade runs parse/filter BLAST/MMseqs evidence again.

Potential redesign:

```text
global similarities.bin
  -> tree partition
  -> clade species/taxon lists
  -> subset global similarities.bin by clade taxa
  -> write clade-specific compiled similarities.bin
  -> build only clade-local indexes
  -> run within-clade OrthoMCLx from compiled subset
```

This differs from reparsing text BLAST/MMseqs tables. It filters the binary compiled records instead.

Expected benefit:

```text
avoid repeated text parsing
avoid global reusable index memory
build indexes only on smaller clade subsets
```

For 172 species this may save only modest runtime, but for larger datasets it should reduce memory pressure and repeated I/O.

## Next Candidate Experiments

Accuracy sweeps are now practical because merge runtime is short.

Suggested one-at-a-time tests:

```text
MERGE_RECIPROCAL_BEST_RATIO=0.75
MERGE_RECIPROCAL_BEST_RATIO=0.70
MERGE_EDGE_PIDENT=40
MERGE_EDGE_PIDENT=30
```

Expected trends:

```text
lower reciprocal_best_ratio -> more group edges, higher recall, lower precision
lower MERGE_EDGE_PIDENT     -> more weak bridge evidence, higher recall, possible over-merging
```

## Current Priority Ideas

1. Keep `reciprocal_edges.bin` for fast merge.
2. Skip global reusable indexes not needed by the cached reciprocal merge path.
3. Make within-clade OrthoMCLx consume clade-subset `similarities.bin` directly.
4. Tune accuracy using fast cached reciprocal merge sweeps.
