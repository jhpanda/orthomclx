from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path
from typing import List, Optional

from orthomcl.compile_similarities import compile_similarities
from orthomcl.evalue import parse_evalue_cutoff
from orthomcl.fasta import adjust_fasta, filter_fasta_dir
from orthomcl.groups import mcl_to_groups_file
from orthomcl.indexed_pairs import run_indexed_pairs
from orthomcl.mcl import MclRunConfig, run_mcl
from orthomcl.parse_blast_compiled import parse_blast_to_compiled
from orthomcl.pipeline import IntegratedRunConfig, RunConfig, run_integrated_pipeline, run_pipeline


def threaded_env(threads: int) -> dict[str, str]:
    env = dict(os.environ)
    thread_count = str(max(1, threads))
    env["ORTHOMCLX_THREADS"] = thread_count
    env["OMP_NUM_THREADS"] = thread_count
    env.setdefault("OMP_PROC_BIND", "true")
    env.setdefault("OMP_PLACES", "cores")
    return env


def format_duration(seconds: float) -> str:
    return f"{seconds:.2f}s"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="orthomclx")
    parser.add_argument(
        "--input",
        help="Integrated mode: directory of compliant FASTA files named as taxon.fasta",
    )
    parser.add_argument(
        "--blast",
        help="Integrated mode: BLAST output in m8 format",
    )
    parser.add_argument(
        "--species-list",
        dest="integrated_species_list",
        help="Integrated mode: optional file listing species names to resolve against a BLAST directory",
    )
    parser.add_argument(
        "--out",
        "--out-dir",
        dest="integrated_out_dir",
        help="Integrated mode: output directory",
    )
    parser.add_argument(
        "--pcut",
        "--percent-match-cutoff",
        dest="integrated_percent_match_cutoff",
        type=float,
        help="Integrated mode: minimum percent match cutoff",
    )
    parser.add_argument(
        "--ecut",
        "--evalue-cutoff",
        "--evalue-exp-cutoff",
        dest="integrated_evalue_exp_cutoff",
        type=float,
        help="Integrated mode: maximum allowed e-value, for example 1e-3 or 0.05",
    )
    parser.add_argument(
        "--threads",
        dest="integrated_threads",
        type=int,
        default=1,
        help="Integrated mode: number of worker threads to use; values > 1 enable the threaded path where available",
    )
    parser.add_argument(
        "--run-mcl",
        dest="integrated_run_mcl",
        action="store_true",
        help="Integrated mode: run the external mcl binary on the generated mclInput",
    )
    parser.add_argument(
        "--mcl-output",
        dest="integrated_mcl_output",
        help="Integrated mode: optional MCL label-format output file to convert into groups.txt",
    )
    parser.add_argument(
        "--mcl-binary",
        dest="integrated_mcl_binary",
        default="mcl",
        help="Integrated mode: MCL executable to run when --run-mcl is used",
    )
    parser.add_argument(
        "--mcxload-binary",
        dest="integrated_mcxload_binary",
        default="mcxload",
        help="Integrated mode: mcxload executable used to convert mclInput before --run-mcl",
    )
    parser.add_argument(
        "--inflation",
        dest="integrated_mcl_inflation",
        type=float,
        default=1.5,
        help="Integrated mode: MCL inflation value when --run-mcl is used",
    )
    parser.add_argument(
        "--mcl-threads",
        dest="integrated_mcl_threads",
        type=int,
        help="Integrated mode: MCL thread count when --run-mcl is used; defaults to --threads",
    )
    parser.add_argument(
        "--mcl-scheme",
        dest="integrated_mcl_scheme",
        type=int,
        help="Integrated mode: MCL pruning scheme, 1-7; lower is faster/leaner, default leaves MCL unchanged",
    )
    parser.add_argument(
        "--mcl-resource",
        dest="integrated_mcl_resource",
        type=int,
        help="Integrated mode: MCL resource cap passed as -resource",
    )
    parser.add_argument(
        "--groups-prefix",
        dest="integrated_groups_prefix",
        default="OG",
        help="Integrated mode: group ID prefix for groups.txt generation",
    )
    parser.add_argument(
        "--start-group-id",
        dest="integrated_start_group_id",
        type=int,
        default=1000,
        help="Integrated mode: starting numeric suffix for groups.txt generation",
    )

    subparsers = parser.add_subparsers(dest="command", required=False)

    adjust = subparsers.add_parser(
        "adjust-fasta",
        help="Convert FASTA headers into OrthoMCL-compliant taxon|id headers",
    )
    adjust.add_argument("taxon_code", help="Three or four letter taxon code")
    adjust.add_argument("fasta_file", help="Input FASTA file")
    adjust.add_argument("id_field", type=int, help="1-based field number holding the protein ID")
    adjust.add_argument(
        "-o",
        "--output",
        help="Output FASTA path; defaults to <taxon_code>.fasta in the current directory",
    )

    filter_parser = subparsers.add_parser(
        "filter-fasta",
        help="Filter compliant FASTA files into good and poor protein files",
    )
    filter_parser.add_argument("input_dir", help="Directory containing compliant *.fasta files")
    filter_parser.add_argument("min_length", type=int, help="Minimum allowed protein length")
    filter_parser.add_argument(
        "max_percent_stop",
        type=float,
        help="Maximum allowed percent non-letter residues in a sequence",
    )
    filter_parser.add_argument(
        "--good-output",
        default="goodProteins.fasta",
        help="Path for accepted proteins",
    )
    filter_parser.add_argument(
        "--poor-output",
        default="poorProteins.fasta",
        help="Path for rejected proteins",
    )

    mcl_runner = subparsers.add_parser(
        "mcl",
        help="Run the external MCL binary on an mclInput file",
    )
    mcl_runner.add_argument("mcl_input", help="Path to mclInput in ABC format")
    mcl_runner.add_argument(
        "-o",
        "--output",
        default="mclOutput",
        help="Path to the generated MCL label-format output",
    )
    mcl_runner.add_argument(
        "--binary",
        default="mcl",
        help="MCL executable to run",
    )
    mcl_runner.add_argument(
        "--mcxload-binary",
        default="mcxload",
        help="mcxload executable used to convert mclInput before running MCL",
    )
    mcl_runner.add_argument(
        "--inflation",
        type=float,
        default=1.5,
        help="MCL inflation value",
    )
    mcl_runner.add_argument(
        "--threads",
        type=int,
        help="Optional MCL thread count",
    )
    mcl_runner.add_argument(
        "--scheme",
        type=int,
        help="Optional MCL pruning scheme, 1-7; lower is faster/leaner",
    )
    mcl_runner.add_argument(
        "--resource",
        type=int,
        help="Optional MCL resource cap passed as -resource",
    )

    mcl_groups = subparsers.add_parser(
        "mcl-to-groups",
        help="Convert MCL label-format output into OrthoMCL groups.txt format",
    )
    mcl_groups.add_argument("mcl_output", help="Path to MCL output in label format")
    mcl_groups.add_argument("prefix", help="Group ID prefix, for example OG000")
    mcl_groups.add_argument("start_id", type=int, help="Starting numeric suffix")
    mcl_groups.add_argument(
        "-o",
        "--output",
        default="groups.txt",
        help="Path to the generated groups file",
    )

    run_parser = subparsers.add_parser(
        "run",
        help="Run direct BLAST-to-binary parsing and indexed pairs, optionally run MCL, and write groups.txt",
    )
    run_parser.add_argument("--blast", required=True, help="BLAST output in m8 format")
    run_parser.add_argument(
        "--species-list",
        help="Optional file listing species names to resolve against a BLAST directory",
    )
    run_parser.add_argument(
        "--fasta-dir",
        required=True,
        help="Directory of compliant FASTA files named as taxon.fasta",
    )
    run_parser.add_argument("--out-dir", required=True, help="Output directory")
    run_parser.add_argument(
        "--percent-match-cutoff",
        type=float,
        required=True,
        help="Minimum percent match cutoff",
    )
    run_parser.add_argument(
        "--evalue-cutoff",
        "--evalue-exp-cutoff",
        type=float,
        required=True,
        help="Maximum allowed e-value, for example 1e-3 or 0.05",
    )
    run_parser.add_argument(
        "--run-mcl",
        action="store_true",
        help="Run the external mcl binary on the generated mclInput",
    )
    run_parser.add_argument(
        "--mcl-output",
        help="Optional MCL label-format output file to convert into groups.txt",
    )
    run_parser.add_argument(
        "--mcl-binary",
        default="mcl",
        help="MCL executable to run when --run-mcl is used",
    )
    run_parser.add_argument(
        "--mcxload-binary",
        default="mcxload",
        help="mcxload executable used to convert mclInput before --run-mcl",
    )
    run_parser.add_argument(
        "--inflation",
        type=float,
        default=1.5,
        help="MCL inflation value when --run-mcl is used",
    )
    run_parser.add_argument(
        "--mcl-threads",
        type=int,
        help="Optional MCL thread count when --run-mcl is used; defaults to --threads",
    )
    run_parser.add_argument(
        "--mcl-scheme",
        type=int,
        help="MCL pruning scheme, 1-7; lower is faster/leaner, default leaves MCL unchanged",
    )
    run_parser.add_argument(
        "--mcl-resource",
        type=int,
        help="MCL resource cap passed as -resource",
    )
    run_parser.add_argument(
        "--groups-prefix",
        default="OG",
        help="Group ID prefix for groups.txt generation",
    )
    run_parser.add_argument(
        "--start-group-id",
        type=int,
        default=1000,
        help="Starting numeric suffix for groups.txt generation",
    )
    run_parser.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of worker threads to use; values > 1 enable the threaded path where available",
    )

    compile_parser = subparsers.add_parser(
        "compile-similarities",
        help="Convert parsed similarities into integer-coded binary and index files",
    )
    compile_parser.add_argument("similar_sequences", help="Parsed similarity file")
    compile_parser.add_argument("out_dir", help="Output directory for compiled artifacts")

    parse_compiled = subparsers.add_parser(
        "parse-blast-compiled",
        help="Parse BLAST m8 directly into compiled binary and index files using the C parser",
    )
    parse_compiled.add_argument("blast_file", help="BLAST output in m8 format")
    parse_compiled.add_argument(
        "fasta_dir",
        help="Directory of compliant FASTA files named as taxon.fasta",
    )
    parse_compiled.add_argument("out_dir", help="Output directory for compiled artifacts")
    parse_compiled.add_argument(
        "--species-list",
        help="Optional file listing species names to resolve against a BLAST directory",
    )
    parse_compiled.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of parser workers to use when blast_file is a directory of per-species BLAST outputs",
    )

    indexed_orthologs = subparsers.add_parser(
        "indexed-orthologs",
        help="Run the first indexed C ortholog pass on compiled similarity binaries",
    )
    indexed_orthologs.add_argument("compiled_dir", help="Directory containing similarities.bin, proteins.tsv, and taxa.tsv")
    indexed_orthologs.add_argument("out_dir", help="Output directory for indexed ortholog artifacts")
    indexed_orthologs.add_argument(
        "--percent-match-cutoff",
        type=float,
        required=True,
        help="Minimum percent match cutoff",
    )
    indexed_orthologs.add_argument(
        "--evalue-cutoff",
        "--evalue-exp-cutoff",
        type=float,
        required=True,
        help="Maximum allowed e-value, for example 1e-3 or 0.05",
    )
    indexed_orthologs.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of worker threads to use; values > 1 enable OpenMP when available",
    )

    indexed_inparalogs = subparsers.add_parser(
        "indexed-inparalogs",
        help="Run the indexed C inparalog pass on compiled similarity binaries",
    )
    indexed_inparalogs.add_argument("compiled_dir", help="Directory containing similarities.bin, proteins.tsv, and taxa.tsv")
    indexed_inparalogs.add_argument("orthologs_file", help="Ortholog output file from the indexed ortholog stage")
    indexed_inparalogs.add_argument("out_dir", help="Output directory for indexed inparalog artifacts")
    indexed_inparalogs.add_argument(
        "--percent-match-cutoff",
        type=float,
        required=True,
        help="Minimum percent match cutoff",
    )
    indexed_inparalogs.add_argument(
        "--evalue-cutoff",
        "--evalue-exp-cutoff",
        type=float,
        required=True,
        help="Maximum allowed e-value, for example 1e-3 or 0.05",
    )
    indexed_inparalogs.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of worker threads to use; values > 1 enable OpenMP when available",
    )

    indexed_coorthologs = subparsers.add_parser(
        "indexed-coorthologs",
        help="Run the indexed C coortholog pass on compiled similarity binaries",
    )
    indexed_coorthologs.add_argument("compiled_dir", help="Directory containing similarities.bin, proteins.tsv, and taxa.tsv")
    indexed_coorthologs.add_argument("orthologs_file", help="Ortholog output file from the indexed ortholog stage")
    indexed_coorthologs.add_argument("inparalogs_file", help="Inparalog output file from the indexed inparalog stage")
    indexed_coorthologs.add_argument("out_dir", help="Output directory for indexed coortholog artifacts")
    indexed_coorthologs.add_argument(
        "--percent-match-cutoff",
        type=float,
        required=True,
        help="Minimum percent match cutoff",
    )
    indexed_coorthologs.add_argument(
        "--evalue-cutoff",
        "--evalue-exp-cutoff",
        type=float,
        required=True,
        help="Maximum allowed e-value, for example 1e-3 or 0.05",
    )
    indexed_coorthologs.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of worker threads to use; values > 1 enable OpenMP when available",
    )

    indexed_pairs = subparsers.add_parser(
        "indexed-pairs",
        help="Run the indexed multi-stage pairs workflow on compiled similarities",
    )
    indexed_pairs.add_argument("compiled_dir", help="Directory containing similarities.bin, proteins.tsv, and taxa.tsv")
    indexed_pairs.add_argument("out_dir", help="Output directory for final indexed pairs outputs")
    indexed_pairs.add_argument(
        "--percent-match-cutoff",
        type=float,
        required=True,
        help="Minimum percent match cutoff",
    )
    indexed_pairs.add_argument(
        "--evalue-cutoff",
        "--evalue-exp-cutoff",
        type=float,
        required=True,
        help="Maximum allowed e-value, for example 1e-3 or 0.05",
    )
    indexed_pairs.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of worker threads to use; values > 1 enable the threaded path where available",
    )
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command is None:
        if not any(
            value is not None
            for value in (
                args.input,
                args.blast,
                args.integrated_out_dir,
                args.integrated_percent_match_cutoff,
                args.integrated_evalue_exp_cutoff,
            )
        ):
            parser.print_help()
            return 0

        missing: List[str] = []
        if not args.input:
            missing.append("--input")
        if not args.blast:
            missing.append("--blast")
        if args.integrated_percent_match_cutoff is None:
            missing.append("--pcut")
        if args.integrated_evalue_exp_cutoff is None:
            missing.append("--ecut")
        if missing:
            parser.error("Integrated mode is missing required arguments: " + ", ".join(missing))

        out_dir = Path(args.integrated_out_dir) if args.integrated_out_dir else Path("orthomclx_out")
        if args.integrated_run_mcl and args.integrated_mcl_output:
            parser.error("Integrated mode cannot use --run-mcl together with --mcl-output")
        summary = run_integrated_pipeline(
            IntegratedRunConfig(
                blast_file=Path(args.blast),
                fasta_dir=Path(args.input),
                out_dir=out_dir,
                percent_match_cutoff=args.integrated_percent_match_cutoff,
                evalue_exp_cutoff=args.integrated_evalue_exp_cutoff,
                species_list=Path(args.integrated_species_list) if args.integrated_species_list else None,
                threads=args.integrated_threads,
                run_mcl=args.integrated_run_mcl,
                mcl_output=Path(args.integrated_mcl_output) if args.integrated_mcl_output else None,
                mcl_binary=args.integrated_mcl_binary,
                mcxload_binary=args.integrated_mcxload_binary,
                mcl_inflation=args.integrated_mcl_inflation,
                mcl_threads=args.integrated_mcl_threads,
                mcl_scheme=args.integrated_mcl_scheme,
                mcl_resource=args.integrated_mcl_resource,
                groups_prefix=args.integrated_groups_prefix,
                start_group_id=args.integrated_start_group_id,
            )
        )
        sys.stdout.write(
            f"integrated run complete: orthologs={summary.ortholog_count}, "
            f"inparalogs={summary.inparalog_count}, "
            f"coorthologs={summary.coortholog_count}, "
            f"rbh_1to1={summary.rbh_count}, "
            f"mcl={summary.mcl_count}\n"
        )
        return 0

    if args.command == "adjust-fasta":
        output_path = Path(args.output) if args.output else Path(f"{args.taxon_code}.fasta")
        output_path.parent.mkdir(parents=True, exist_ok=True)
        adjust_fasta(args.taxon_code, args.fasta_file, args.id_field, output_path)
        return 0

    if args.command == "filter-fasta":
        good_output = Path(args.good_output)
        poor_output = Path(args.poor_output)
        good_output.parent.mkdir(parents=True, exist_ok=True)
        poor_output.parent.mkdir(parents=True, exist_ok=True)
        reject_rates = filter_fasta_dir(
            args.input_dir,
            args.min_length,
            args.max_percent_stop,
            good_output,
            poor_output,
        )
        if reject_rates:
            sys.stdout.write("\nProteomes with > 10% poor proteins:\n")
            for file_name, reject_percent in reject_rates:
                sys.stdout.write(f"  {file_name}\t{int(reject_percent)}%\n")
        return 0

    if args.command == "mcl":
        output_path = Path(args.output)
        step_start = time.perf_counter()
        run_mcl(
            MclRunConfig(
                input_path=Path(args.mcl_input),
                output_path=output_path,
                inflation=args.inflation,
                threads=args.threads,
                binary=args.binary,
                mcxload_binary=args.mcxload_binary,
                scheme=args.scheme,
                resource=args.resource,
            )
        )
        sys.stdout.write(f"mcl output written to {output_path}\n")
        sys.stdout.write(f"elapsed: {format_duration(time.perf_counter() - step_start)}\n")
        return 0

    if args.command == "mcl-to-groups":
        output_path = Path(args.output)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        step_start = time.perf_counter()
        mcl_to_groups_file(args.mcl_output, output_path, args.prefix, args.start_id)
        sys.stdout.write(f"groups written to {output_path}\n")
        sys.stdout.write(f"elapsed: {format_duration(time.perf_counter() - step_start)}\n")
        return 0

    if args.command == "run":
        if args.run_mcl and args.mcl_output:
            parser.error("run cannot use --run-mcl together with --mcl-output")
        run_pipeline(
            RunConfig(
                blast_file=Path(args.blast),
                fasta_dir=Path(args.fasta_dir),
                out_dir=Path(args.out_dir),
                percent_match_cutoff=args.percent_match_cutoff,
                evalue_exp_cutoff=args.evalue_cutoff,
                species_list=Path(args.species_list) if args.species_list else None,
                run_mcl=args.run_mcl,
                mcl_output=Path(args.mcl_output) if args.mcl_output else None,
                mcl_binary=args.mcl_binary,
                mcxload_binary=args.mcxload_binary,
                mcl_inflation=args.inflation,
                mcl_threads=args.mcl_threads,
                mcl_scheme=args.mcl_scheme,
                mcl_resource=args.mcl_resource,
                groups_prefix=args.groups_prefix,
                start_group_id=args.start_group_id,
                threads=args.threads,
            )
        )
        return 0

    if args.command == "compile-similarities":
        step_start = time.perf_counter()
        summary = compile_similarities(args.similar_sequences, args.out_dir)
        sys.stdout.write(
            f"compiled {summary.record_count} records, "
            f"{summary.protein_count} proteins, "
            f"{summary.taxon_count} taxa\n"
        )
        sys.stdout.write(f"binary: {summary.binary_path}\n")
        sys.stdout.write(f"proteins: {summary.proteins_path}\n")
        sys.stdout.write(f"taxa: {summary.taxa_path}\n")
        sys.stdout.write(f"elapsed: {format_duration(time.perf_counter() - step_start)}\n")
        return 0

    if args.command == "parse-blast-compiled":
        step_start = time.perf_counter()
        summary = parse_blast_to_compiled(
            args.blast_file,
            args.fasta_dir,
            args.out_dir,
            threads=args.threads,
            species_list=args.species_list,
        )
        sys.stdout.write(
            f"compiled {summary.record_count} records, "
            f"{summary.protein_count} proteins, "
            f"{summary.taxon_count} taxa\n"
        )
        sys.stdout.write(f"binary: {summary.binary_path}\n")
        sys.stdout.write(f"proteins: {summary.proteins_path}\n")
        sys.stdout.write(f"taxa: {summary.taxa_path}\n")
        sys.stdout.write(f"elapsed: {format_duration(time.perf_counter() - step_start)}\n")
        return 0

    if args.command == "indexed-orthologs":
        root = Path(__file__).resolve().parents[2]
        binary = root / "build" / "indexed_orthologs"
        if not binary.exists():
            import subprocess

            subprocess.run(["make", "build-indexed-orthologs"], cwd=root, check=True)
        compiled_dir = Path(args.compiled_dir)
        output_path = Path(args.out_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        import subprocess
        cutoff_mant, cutoff_exp = parse_evalue_cutoff(args.evalue_cutoff)
        env = threaded_env(args.threads)
        step_start = time.perf_counter()
        subprocess.run(
            [
                str(binary),
                str(compiled_dir / "similarities.bin"),
                str(compiled_dir / "proteins.tsv"),
                str(compiled_dir / "taxa.tsv"),
                str(output_path),
                str(args.percent_match_cutoff),
                str(cutoff_mant),
                str(cutoff_exp),
            ],
            env=env,
            check=True,
        )
        sys.stdout.write(f"indexed ortholog outputs written to {output_path}\n")
        sys.stdout.write(f"elapsed: {format_duration(time.perf_counter() - step_start)}\n")
        return 0

    if args.command == "indexed-inparalogs":
        root = Path(__file__).resolve().parents[2]
        binary = root / "build" / "indexed_inparalogs"
        if not binary.exists():
            import subprocess

            subprocess.run(["make", "build-indexed-inparalogs"], cwd=root, check=True)
        compiled_dir = Path(args.compiled_dir)
        output_path = Path(args.out_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        import subprocess
        cutoff_mant, cutoff_exp = parse_evalue_cutoff(args.evalue_cutoff)
        env = threaded_env(args.threads)
        step_start = time.perf_counter()
        subprocess.run(
            [
                str(binary),
                str(compiled_dir / "similarities.bin"),
                str(compiled_dir / "proteins.tsv"),
                str(compiled_dir / "taxa.tsv"),
                str(args.orthologs_file),
                str(output_path),
                str(args.percent_match_cutoff),
                str(cutoff_mant),
                str(cutoff_exp),
            ],
            env=env,
            check=True,
        )
        sys.stdout.write(f"indexed inparalog outputs written to {output_path}\n")
        sys.stdout.write(f"elapsed: {format_duration(time.perf_counter() - step_start)}\n")
        return 0

    if args.command == "indexed-coorthologs":
        root = Path(__file__).resolve().parents[2]
        binary = root / "build" / "indexed_coorthologs"
        if not binary.exists():
            import subprocess

            subprocess.run(["make", "build-indexed-coorthologs"], cwd=root, check=True)
        compiled_dir = Path(args.compiled_dir)
        output_path = Path(args.out_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        import subprocess
        cutoff_mant, cutoff_exp = parse_evalue_cutoff(args.evalue_cutoff)
        env = threaded_env(args.threads)
        step_start = time.perf_counter()
        subprocess.run(
            [
                str(binary),
                str(compiled_dir / "similarities.bin"),
                str(compiled_dir / "proteins.tsv"),
                str(compiled_dir / "taxa.tsv"),
                str(args.orthologs_file),
                str(args.inparalogs_file),
                str(output_path),
                str(args.percent_match_cutoff),
                str(cutoff_mant),
                str(cutoff_exp),
            ],
            env=env,
            check=True,
        )
        sys.stdout.write(f"indexed coortholog outputs written to {output_path}\n")
        sys.stdout.write(f"elapsed: {format_duration(time.perf_counter() - step_start)}\n")
        return 0

    if args.command == "indexed-pairs":
        step_start = time.perf_counter()
        summary = run_indexed_pairs(
            args.compiled_dir,
            args.out_dir,
            args.percent_match_cutoff,
            args.evalue_cutoff,
            threads=args.threads,
        )
        sys.stdout.write(
            f"indexed pairs complete: orthologs={summary.ortholog_count}, "
            f"inparalogs={summary.inparalog_count}, "
            f"coorthologs={summary.coortholog_count}, "
            f"rbh_1to1={summary.rbh_count}, "
            f"mcl={summary.mcl_count}\n"
        )
        sys.stdout.write(f"elapsed: {format_duration(time.perf_counter() - step_start)}\n")
        return 0

    parser.error(f"Unknown command: {args.command}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
