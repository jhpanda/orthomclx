from __future__ import annotations

import argparse
from pathlib import Path
from typing import Optional

from tree_partition.busco import BuscoRunConfig, run_busco_batch, summarize_busco
from tree_partition.merge_clades import MergeConfig, merge_clade_groups
from tree_partition.orthomclx_runner import CladeRunConfig, run_clades
from tree_partition.partition import partition_tree_file
from tree_partition.species import read_species_list


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="tree-partition",
        description="BUSCO-guided tree partitioning prototype for large orthology inference.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    busco = subparsers.add_parser("busco", help="Run BUSCO protein mode for each species.")
    busco.add_argument("--species", required=True, type=Path, help="Species list, one species per line.")
    busco.add_argument("--fasta-dir", required=True, type=Path, help="Directory containing per-species FASTA files.")
    busco.add_argument("--out", required=True, type=Path, help="BUSCO output directory.")
    busco.add_argument("--lineage", default="eukaryota_odb12", help="BUSCO lineage dataset.")
    busco.add_argument("--threads", type=int, default=1, help="Threads per BUSCO process.")
    busco.add_argument("--jobs", type=int, default=1, help="Number of species-level BUSCO jobs to run concurrently.")
    busco.add_argument("--busco-binary", default="busco", help="BUSCO executable path.")
    busco.add_argument("--download-path", type=Path, help="BUSCO download/cache path.")
    busco.add_argument("--offline", action="store_true", help="Pass --offline to BUSCO.")
    busco.add_argument("--force", action="store_true", help="Pass --force to BUSCO.")

    summarize = subparsers.add_parser("summarize-busco", help="Summarize BUSCO full_table.tsv files.")
    summarize.add_argument("--species", required=True, type=Path, help="Species list used for BUSCO.")
    summarize.add_argument("--busco-out", required=True, type=Path, help="BUSCO output directory.")
    summarize.add_argument("--lineage", default="eukaryota_odb12", help="BUSCO lineage dataset.")
    summarize.add_argument("--out", required=True, type=Path, help="Summary output directory.")

    partition = subparsers.add_parser("partition-tree", help="Split a guide tree into monophyletic clades.")
    partition.add_argument("--tree", required=True, type=Path, help="Guide species tree in Newick format.")
    partition.add_argument("--out", required=True, type=Path, help="Directory for clade species lists.")
    partition.add_argument("--max-species", type=int, default=30, help="Maximum species per leaf clade.")
    partition.add_argument("--min-species", type=int, default=15, help="Minimum species per leaf clade when tree topology allows.")

    run = subparsers.add_parser("run-clades", help="Prepare or run orthomclx independently for each clade.")
    run.add_argument("--clades", required=True, type=Path, help="Directory from partition-tree.")
    run.add_argument("--input", required=True, type=Path, help="Shared compliant FASTA directory.")
    run.add_argument("--blast", type=Path, help="Optional existing BLAST/MMseqs tabular file or directory. If omitted, MMseqs is run within each clade.")
    run.add_argument("--out", required=True, type=Path, help="Output directory for clade orthomclx runs.")
    run.add_argument("--orthomclx", default="build/orthomclx", help="orthomclx executable.")
    run.add_argument("--mmseqs-binary", default="mmseqs", help="MMseqs executable for within-clade searches.")
    run.add_argument("--mmseqs-sensitivity", type=float, default=3.0, help="MMseqs sensitivity for within-clade searches.")
    run.add_argument("--mmseqs-evalue", default="1e-5", help="MMseqs e-value cutoff for within-clade searches.")
    run.add_argument("--mmseqs-max-seqs", type=int, default=5000, help="MMseqs max target sequences per query for within-clade searches.")
    run.add_argument("--mmseqs-num-shards", type=int, default=200, help="Number of balanced protein query shards per clade.")
    run.add_argument("--mmseqs-shard-jobs", type=int, default=6, help="Balanced query shard MMseqs jobs to run concurrently.")
    run.add_argument("--mmseqs-threads-per-job", type=int, default=6, help="MMseqs threads used by each query shard job.")
    run.add_argument("--pcut", type=float, default=30.0, help="Percent-match cutoff passed to orthomclx.")
    run.add_argument("--ecut", default="1e-5", help="E-value cutoff passed to orthomclx.")
    run.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Threads per clade orthomclx run; also the number of parallel single-threaded MMseqs species searches.",
    )
    run.add_argument("--jobs", type=int, default=1, help="Number of clades to run concurrently.")
    run.add_argument("--run-mcl", action="store_true", help="Run MCL inside each clade orthomclx run.")
    run.add_argument("--mcl-threads", type=int, help="Threads passed to MCL for each clade.")
    run.add_argument("--execute", action="store_true", help="Actually run commands. Default only writes run_clades.sh.")

    merge = subparsers.add_parser("merge-clades", help="Merge clade orthogroups using MMseqs representative searches.")
    merge.add_argument("--clades", required=True, type=Path, help="Directory from partition-tree.")
    merge.add_argument("--clade-runs", required=True, type=Path, help="Directory from run-clades.")
    merge.add_argument("--input", required=True, type=Path, help="Shared compliant FASTA directory.")
    merge.add_argument("--blast", type=Path, help="Optional global all-vs-all BLAST/MMseqs table or species-vs-all table directory for direct group-edge merging.")
    merge.add_argument("--compiled", type=Path, help="Compiled global similarity directory from orthomclx parse-blast-compiled.")
    merge.add_argument("--out", required=True, type=Path, help="Output directory for merged clade graph/groups.")
    merge.add_argument("--tree", type=Path, help="Guide tree for bottom-up hierarchical merging. Omit for one flat merge.")
    merge.add_argument("--merge-jobs", type=int, default=1, help="Independent sister-branch merge jobs to run in parallel.")
    merge.add_argument("--dry-run", action="store_true", help="Write hierarchical merge plan without running MMseqs/MCL.")
    merge.add_argument("--reps-per-group", type=int, default=3, help="Protein representatives kept per clade group.")
    merge.add_argument(
        "--rep-strategy",
        choices=("kmer-diverse", "species-diverse", "longest"),
        default="kmer-diverse",
        help="Representative selection strategy. kmer-diverse uses greedy k-center over k-mer sketch distance.",
    )
    merge.add_argument(
        "--rep-iterations",
        type=int,
        default=0,
        help="Medoid-refinement iterations for kmer-diverse representatives. Values above 0 can be expensive for large groups.",
    )
    merge.add_argument(
        "--rep-candidate-limit",
        type=int,
        default=200,
        help="Maximum candidate proteins considered per group before kmer-diverse representative selection; use 0 for no cap.",
    )
    merge.add_argument(
        "--rep-min-distance",
        type=float,
        default=0.1,
        help="Minimum k-mer sketch distance between kept kmer-diverse representatives.",
    )
    merge.add_argument("--min-group-size", type=int, default=1, help="Ignore clade groups smaller than this size.")
    merge.add_argument("--mmseqs-binary", default="mmseqs", help="MMseqs executable.")
    merge.add_argument("--threads", type=int, default=8, help="Threads for MMseqs search.")
    merge.add_argument("--sensitivity", type=float, default=5.7, help="MMseqs search sensitivity.")
    merge.add_argument("--evalue", default="1e-5", help="MMseqs search e-value cutoff.")
    merge.add_argument("--max-seqs", type=int, default=100, help="MMseqs max target sequences per representative.")
    merge.add_argument("--min-query-cov", type=float, default=0.3, help="Minimum representative query coverage.")
    merge.add_argument("--min-target-cov", type=float, default=0.3, help="Minimum representative target coverage.")
    merge.add_argument("--min-bits", type=float, default=50.0, help="Minimum bitscore for representative hits.")
    merge.add_argument(
        "--reciprocal-best-ratio",
        type=float,
        default=0.90,
        help=(
            "Keep a cross-branch group edge only when both groups hit each other within this fraction "
            "of their best cross-branch group hit. Lower values are more permissive."
        ),
    )
    merge.add_argument(
        "--min-reciprocal-rep-hits",
        type=int,
        default=1,
        help="Minimum reciprocal representative-hit support required for a group edge.",
    )
    merge.add_argument(
        "--edge-source",
        choices=("auto", "compiled_weighted", "blast", "blast_weighted", "mmseqs", "protein"),
        default="auto",
        help="Source for cross-group merge edges. compiled_weighted accumulates indexed protein-level evidence from compiled BLAST/MMseqs data.",
    )
    merge.add_argument(
        "--edge-pident",
        type=float,
        default=0.0,
        help="Minimum percent threshold for direct group-edge hits. compiled_weighted applies this to compiled percent_match.",
    )
    merge.add_argument(
        "--compiled-score-mode",
        choices=("reciprocal", "directional"),
        default="reciprocal",
        help="Scoring mode for compiled_weighted edges. reciprocal uses OrthoMCL-style reciprocal e-value scores; directional is faster.",
    )
    merge.add_argument("--protein-pairs", type=Path, help="Directory containing orthologs.txt, coorthologs.txt, inparalogs.txt, and optional rbh_1to1.txt.")
    merge.add_argument("--ortholog-weight", type=float, default=1.0, help="Weight multiplier for ortholog protein-pair evidence.")
    merge.add_argument("--coortholog-weight", type=float, default=0.7, help="Weight multiplier for coortholog protein-pair evidence.")
    merge.add_argument("--inparalog-weight", type=float, default=0.4, help="Weight multiplier for inparalog protein-pair evidence.")
    merge.add_argument("--rbh-bonus", type=float, default=1.25, help="Multiplier applied to protein edges that are strict reciprocal best hits.")
    merge.add_argument(
        "--support-normalization",
        choices=("none", "min_size", "sqrt_size", "density"),
        default="sqrt_size",
        help="Normalize accumulated group support by group sizes.",
    )
    merge.add_argument("--min-group-support", type=float, default=0.0, help="Minimum normalized group support edge to keep.")
    merge.add_argument("--run-mcl", action="store_true", help="Run MCL on reciprocal group merge graph.")
    merge.add_argument("--mcl-binary", default="mcl", help="MCL executable.")
    merge.add_argument("--mcxload-binary", default="mcxload", help="mcxload executable.")
    merge.add_argument("--mcl-inflation", type=float, default=3.0, help="MCL inflation for group merge graph.")
    merge.add_argument("--mcl-threads", type=int, help="Threads passed to MCL.")
    merge.add_argument("--group-prefix", default="HOG", help="Prefix for expanded merged groups.")
    merge.add_argument("--group-start", type=int, default=1000, help="Starting numeric ID for expanded merged groups.")

    return parser


def main(argv: Optional[list[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "busco":
        species = read_species_list(args.species)
        run_busco_batch(
            BuscoRunConfig(
                species=species,
                fasta_dir=args.fasta_dir,
                out_dir=args.out,
                lineage=args.lineage,
                threads=args.threads,
                jobs=args.jobs,
                busco_binary=args.busco_binary,
                force=args.force,
                offline=args.offline,
                download_path=args.download_path,
            )
        )
        return 0

    if args.command == "summarize-busco":
        species = read_species_list(args.species)
        summarize_busco(species, args.busco_out, args.lineage, args.out)
        return 0

    if args.command == "partition-tree":
        clades = partition_tree_file(
            args.tree,
            args.out,
            max_species=args.max_species,
            min_species=args.min_species,
        )
        sizes = [len(clade.species) for clade in clades]
        print(
            f"[tree_partition] wrote {len(clades)} clades to {args.out} "
            f"(max={max(sizes)}, min={min(sizes)})"
        )
        small = [clade for clade in clades if len(clade.species) < args.min_species]
        if small:
            names = ", ".join(f"{clade.name}:{len(clade.species)}" for clade in small)
            print(
                "[tree_partition] warning: some monophyletic clades are below "
                f"--min-species because merging them would exceed --max-species: {names}"
            )
        large = [clade for clade in clades if len(clade.species) > args.max_species]
        if large:
            names = ", ".join(f"{clade.name}:{len(clade.species)}" for clade in large)
            print(
                "[tree_partition] warning: some clades exceed --max-species so that "
                f"the --min-species constraint can be satisfied: {names}"
            )
        return 0

    if args.command == "run-clades":
        run_clades(
            CladeRunConfig(
                clades_dir=args.clades,
                fasta_dir=args.input,
                blast=args.blast,
                out_dir=args.out,
                orthomclx=args.orthomclx,
                mmseqs_binary=args.mmseqs_binary,
                mmseqs_sensitivity=args.mmseqs_sensitivity,
                mmseqs_evalue=args.mmseqs_evalue,
                mmseqs_max_seqs=args.mmseqs_max_seqs,
                mmseqs_num_shards=args.mmseqs_num_shards,
                mmseqs_shard_jobs=args.mmseqs_shard_jobs,
                mmseqs_threads_per_job=args.mmseqs_threads_per_job,
                pcut=args.pcut,
                ecut=args.ecut,
                threads=args.threads,
                jobs=args.jobs,
                run_mcl=args.run_mcl,
                mcl_threads=args.mcl_threads,
                execute=args.execute,
            )
        )
        return 0

    if args.command == "merge-clades":
        if args.reps_per_group > 5:
            parser.error("--reps-per-group cannot exceed 5 in the hierarchical merge workflow")
        merge_clade_groups(
            MergeConfig(
                clades_dir=args.clades,
                clade_runs=args.clade_runs,
                fasta_dir=args.input,
                blast=args.blast,
                compiled=args.compiled,
                out_dir=args.out,
                tree_path=args.tree,
                merge_jobs=args.merge_jobs,
                dry_run=args.dry_run,
                reps_per_group=args.reps_per_group,
                rep_strategy=args.rep_strategy,
                rep_iterations=args.rep_iterations,
                rep_candidate_limit=args.rep_candidate_limit,
                rep_min_distance=args.rep_min_distance,
                min_group_size=args.min_group_size,
                mmseqs_binary=args.mmseqs_binary,
                threads=args.threads,
                sensitivity=args.sensitivity,
                evalue=args.evalue,
                max_seqs=args.max_seqs,
                min_query_cov=args.min_query_cov,
                min_target_cov=args.min_target_cov,
                min_bits=args.min_bits,
                reciprocal_best_ratio=args.reciprocal_best_ratio,
                min_reciprocal_rep_hits=args.min_reciprocal_rep_hits,
                edge_source=args.edge_source,
                edge_pident=args.edge_pident,
                compiled_score_mode=args.compiled_score_mode,
                protein_pairs=args.protein_pairs,
                ortholog_weight=args.ortholog_weight,
                coortholog_weight=args.coortholog_weight,
                inparalog_weight=args.inparalog_weight,
                rbh_bonus=args.rbh_bonus,
                support_normalization=args.support_normalization,
                min_group_support=args.min_group_support,
                run_mcl=args.run_mcl,
                mcl_binary=args.mcl_binary,
                mcxload_binary=args.mcxload_binary,
                mcl_inflation=args.mcl_inflation,
                mcl_threads=args.mcl_threads,
                group_prefix=args.group_prefix,
                group_start=args.group_start,
            )
        )
        return 0

    parser.error(f"Unknown command: {args.command}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
