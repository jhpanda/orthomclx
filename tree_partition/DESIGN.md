# Hierarchical Orthology Design Notes

This design targets 300-1000+ eukaryotic genomes by replacing global sequence all-vs-all with tree-guided local inference and group-level merging.

## Core Idea

Use BUSCO or equivalent conserved markers to build a guide species tree. Partition that tree into monophyletic clades, run dense `orthomclx` inference inside each clade, then merge clade orthogroups progressively along the tree using representatives, profiles, reciprocal group evidence, and MCL.

The important rule is: do not collapse a clade orthogroup to one arbitrary sequence. Use medoids, profiles, taxon coverage, copy-number statistics, and duplication flags.

## Recommended Flow

1. Run BUSCO protein mode per species with `eukaryota_odb12` by default.
2. Build marker matrices and extract high-confidence single-copy marker sequences.
3. Build a guide species tree, or accept a user-provided Newick tree.
4. Partition the tree into clades of about 20-40 species.
5. Run current `orthomclx` independently inside each clade.
6. Summarize each clade orthogroup into compact group objects.
7. Merge sibling-branch group objects progressively up the tree.
8. Run MCL on group-level graphs.
9. Refine large or paralog-rich groups with domain/gene-tree checks.

## Main Pitfalls

- BUSCO markers can be missing, duplicated, fragmented, or wrong paralogs.
- Weak species-tree branches should not become hard split points.
- One-representative-per-group loses paralog diversity.
- MCL can over-merge ancient paralogs through weak transitive bridges.
- Profile and representative scores need normalization before graph weighting.
- Incomplete genomes create false absences.
- Orthogroups need an LCA/tree-node level, otherwise local and global orthology levels get mixed.

## Complexity Sketch

Let `S` be species, `G` proteins per species, and `K` max species per clade.

Full all-vs-all:

```text
O((S * G)^2)
```

Tree partitioned dense within-clade comparisons:

```text
O(S * K * G^2)
```

Ratio:

```text
K / S
```

For `S = 1000` and `K = 30`, the dense comparison layer is about `3%` of full global all-vs-all.

## Relationship To Existing Tools

- OrthoMCL: keep its graph/MCL strengths locally, avoid global sequence graph blow-up.
- OrthoFinder: borrow phylogenetic interpretation, but partition before dense inference.
- Broccoli: borrow caution around tree-derived orthology and chimeric/domain artifacts.
- SonicParanoid: borrow candidate-pruning ideas for expensive cross-clade searches.
- Hieranoid: closest conceptual match; progressive guide-tree orthology is the right scaling pattern.

