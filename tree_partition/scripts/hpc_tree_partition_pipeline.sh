#!/usr/bin/env bash
set -euo pipefail

# Edit these paths for your HPC project.
# CODE_DIR: orthomclx source/build directory, containing build/orthomclx and tree_partition/.
# WORK_DIR: analysis directory, containing species.txt, compliantFasta/, BLAST tables, and receiving outputs.
CODE_DIR=${CODE_DIR:-"/ru-auth/local/home/jpeng/scratch/softwares/orthomclx/"}
WORK_DIR=${WORK_DIR:-"/ru-auth/local/home/jpeng/scratch/orthomclx/"}
TREE_PARTITION=${TREE_PARTITION:-"$CODE_DIR/tree_partition"}
ORTHOMCLX=${ORTHOMCLX:-"$CODE_DIR/build/orthomclx"}

SPECIES_FILE=${SPECIES_FILE:-"species2.txt"}
FASTA_DIR=${FASTA_DIR:-"../compliantFasta"}
BLAST_DIR=${BLAST_DIR:-${GLOBAL_BLAST:-"../mmseqs/"}}
MARKERS=${MARKERS:-"${TREE_PARTITION}/database/eukaryota_odb12/refseq_db.faa.gz"}
OUT=${OUT:-"./tree_partition_run"}
GLOBAL_COMPILED_DIR=${GLOBAL_COMPILED_DIR:-"$OUT/global_compiled"}

# Resource knobs. Defaults target one 48-thread node.
NODE_THREADS=${NODE_THREADS:-48}
COMPILE_THREADS=${COMPILE_THREADS:-$NODE_THREADS}
SPECIES_JOBS=${SPECIES_JOBS:-24}
MMSEQS_THREADS=${MMSEQS_THREADS:-1}
MARKER_MMSEQS_SENSITIVITY=${MARKER_MMSEQS_SENSITIVITY:-2.0}
MARKER_MMSEQS_MAX_SEQS=${MARKER_MMSEQS_MAX_SEQS:-3}
MAFFT_THREADS=${MAFFT_THREADS:-4}
FASTTREE_THREADS=${FASTTREE_THREADS:-4}
CLADE_THREADS=${CLADE_THREADS:-12}
CLADE_JOBS=${CLADE_JOBS:-2}
CLADE_MMSEQS_SENSITIVITY=${CLADE_MMSEQS_SENSITIVITY:-3}
CLADE_MMSEQS_MAX_SEQS=${CLADE_MMSEQS_MAX_SEQS:-5000}
CLADE_MMSEQS_SHARDS=${CLADE_MMSEQS_SHARDS:-200}
CLADE_MMSEQS_SHARD_JOBS=${CLADE_MMSEQS_SHARD_JOBS:-4}
CLADE_MMSEQS_THREADS_PER_JOB=${CLADE_MMSEQS_THREADS_PER_JOB:-6}
MERGE_JOBS=${MERGE_JOBS:-2}
MERGE_THREADS=${MERGE_THREADS:-24}
MCL_THREADS=${MCL_THREADS:-24}

# Biological/scaling knobs.
MIN_SPECIES=${MIN_SPECIES:-15}
MAX_SPECIES=${MAX_SPECIES:-30}
PCUT=${PCUT:-30}
ECUT=${ECUT:-1e-5}
REPS_PER_GROUP=${REPS_PER_GROUP:-3}
REP_ITERATIONS=${REP_ITERATIONS:-0}
REP_CANDIDATE_LIMIT=${REP_CANDIDATE_LIMIT:-200}
REP_MIN_DISTANCE=${REP_MIN_DISTANCE:-0.1}
MERGE_RECIPROCAL_BEST_RATIO=${MERGE_RECIPROCAL_BEST_RATIO:-0.90}
MERGE_EDGE_SOURCE=${MERGE_EDGE_SOURCE:-compiled_weighted}
COMPILED_SCORE_MODE=${COMPILED_SCORE_MODE:-reciprocal}
if [ -z "${MERGE_EDGE_PIDENT+x}" ]; then
  if [ "$MERGE_EDGE_SOURCE" = "blast_weighted" ]; then
    MERGE_EDGE_PIDENT=0
  else
    MERGE_EDGE_PIDENT=$PCUT
  fi
fi
PROTEIN_PAIRS_DIR=${PROTEIN_PAIRS_DIR:-}
ORTHOLOG_WEIGHT=${ORTHOLOG_WEIGHT:-1.0}
COORTHOLOG_WEIGHT=${COORTHOLOG_WEIGHT:-0.7}
INPARALOG_WEIGHT=${INPARALOG_WEIGHT:-0.4}
RBH_BONUS=${RBH_BONUS:-1.25}
SUPPORT_NORMALIZATION=${SUPPORT_NORMALIZATION:-sqrt_size}
MIN_GROUP_SUPPORT=${MIN_GROUP_SUPPORT:-0}
MERGE_MCL_INFLATION=${MERGE_MCL_INFLATION:-3.0}

export PYTHONPATH="$TREE_PARTITION/src${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONUNBUFFERED=1

mkdir -p "$OUT"

if [ ! -s "$SPECIES_FILE" ]; then
  echo "[hpc_tree_partition] missing or empty SPECIES_FILE: $SPECIES_FILE" >&2
  exit 1
fi
if [ ! -d "$FASTA_DIR" ]; then
  echo "[hpc_tree_partition] missing FASTA_DIR: $FASTA_DIR" >&2
  exit 1
fi
if [ -n "$BLAST_DIR" ] && [ ! -e "$BLAST_DIR" ]; then
  echo "[hpc_tree_partition] missing BLAST_DIR: $BLAST_DIR" >&2
  exit 1
fi
if [ "$MERGE_EDGE_SOURCE" = "blast_weighted" ] && [ -z "$BLAST_DIR" ]; then
  echo "[hpc_tree_partition] MERGE_EDGE_SOURCE=blast_weighted requires BLAST_DIR" >&2
  exit 1
fi
if [ "$MERGE_EDGE_SOURCE" = "compiled_weighted" ] && [ -z "$BLAST_DIR" ] && [ ! -s "$GLOBAL_COMPILED_DIR/similarities.bin" ]; then
  echo "[hpc_tree_partition] MERGE_EDGE_SOURCE=compiled_weighted requires BLAST_DIR or prebuilt GLOBAL_COMPILED_DIR" >&2
  exit 1
fi
if [ -n "$PROTEIN_PAIRS_DIR" ] && [ ! -d "$PROTEIN_PAIRS_DIR" ]; then
  echo "[hpc_tree_partition] missing PROTEIN_PAIRS_DIR: $PROTEIN_PAIRS_DIR" >&2
  exit 1
fi

if [ -z "$BLAST_DIR" ]; then
  CLADE_MMSEQS_CPUS=$((CLADE_JOBS * CLADE_MMSEQS_SHARD_JOBS * CLADE_MMSEQS_THREADS_PER_JOB))
  if [ "$CLADE_MMSEQS_CPUS" -gt "$NODE_THREADS" ]; then
    echo "[hpc_tree_partition] warning: clade MMseqs may oversubscribe CPUs: ${CLADE_MMSEQS_CPUS} requested vs NODE_THREADS=${NODE_THREADS}" >&2
  fi
fi

echo "[hpc_tree_partition] resources: NODE_THREADS=$NODE_THREADS CLADE_JOBS=$CLADE_JOBS CLADE_MMSEQS_SHARD_JOBS=$CLADE_MMSEQS_SHARD_JOBS CLADE_MMSEQS_THREADS_PER_JOB=$CLADE_MMSEQS_THREADS_PER_JOB"
echo "[hpc_tree_partition] compile: GLOBAL_COMPILED_DIR=$GLOBAL_COMPILED_DIR COMPILE_THREADS=$COMPILE_THREADS"
echo "[hpc_tree_partition] inputs: SPECIES_FILE=$SPECIES_FILE FASTA_DIR=$FASTA_DIR BLAST_DIR=${BLAST_DIR:-<within-clade-mmseqs>}"
echo "[hpc_tree_partition] merge: MERGE_EDGE_SOURCE=$MERGE_EDGE_SOURCE BLAST_DIR=${BLAST_DIR:-<none>} GLOBAL_COMPILED_DIR=$GLOBAL_COMPILED_DIR SUPPORT_NORMALIZATION=$SUPPORT_NORMALIZATION"

echo "[hpc_tree_partition] step 1/6: build/reuse global compiled similarity index"
if [ "$MERGE_EDGE_SOURCE" = "compiled_weighted" ]; then
  if [ -s "$GLOBAL_COMPILED_DIR/similarities.bin" ] \
    && [ -s "$GLOBAL_COMPILED_DIR/refs.query_evalue.bin" ] \
    && [ -s "$GLOBAL_COMPILED_DIR/groups.query_evalue.bin" ] \
    && [ -s "$GLOBAL_COMPILED_DIR/refs.query_subject.bin" ] \
    && [ -s "$GLOBAL_COMPILED_DIR/ranges.query_subject.bin" ]; then
    echo "[hpc_tree_partition] compiled global similarity index exists: $GLOBAL_COMPILED_DIR"
  else
    echo "[hpc_tree_partition] building compiled global similarity index from existing BLAST/MMseqs tables"
    "$ORTHOMCLX" parse-blast-compiled "$BLAST_DIR" "$FASTA_DIR" "$GLOBAL_COMPILED_DIR" \
      --species-list "$SPECIES_FILE" \
      --threads "$COMPILE_THREADS"
  fi
else
  echo "[hpc_tree_partition] global compiled index not needed for MERGE_EDGE_SOURCE=$MERGE_EDGE_SOURCE"
fi

if [ "$MERGE_EDGE_SOURCE" = "compiled_weighted" ] && [ "$COMPILED_SCORE_MODE" = "reciprocal" ]; then
  reciprocal_params="ecut=$ECUT pident=$MERGE_EDGE_PIDENT"
  reciprocal_params_file="$GLOBAL_COMPILED_DIR/reciprocal_edges.params"
  if [ -s "$GLOBAL_COMPILED_DIR/reciprocal_edges.bin" ] \
    && [ -s "$reciprocal_params_file" ] \
    && [ "$GLOBAL_COMPILED_DIR/reciprocal_edges.bin" -nt "$GLOBAL_COMPILED_DIR/similarities.bin" ] \
    && [ "$(cat "$reciprocal_params_file")" = "$reciprocal_params" ]; then
    echo "[hpc_tree_partition] cached reciprocal protein edges exist: $GLOBAL_COMPILED_DIR/reciprocal_edges.bin ($reciprocal_params)"
  else
    echo "[hpc_tree_partition] building cached reciprocal protein edges"
    if [ ! -x "$CODE_DIR/build/build_reciprocal_edges" ]; then
      echo "[hpc_tree_partition] missing $CODE_DIR/build/build_reciprocal_edges; run 'make build-reciprocal-edges' in CODE_DIR" >&2
      exit 1
    fi
    "$CODE_DIR/build/build_reciprocal_edges" \
      "$GLOBAL_COMPILED_DIR" \
      "$GLOBAL_COMPILED_DIR/reciprocal_edges.bin" \
      "$ECUT" \
      "$MERGE_EDGE_PIDENT" \
      "$COMPILE_THREADS"
    printf "%s\n" "$reciprocal_params" > "$reciprocal_params_file"
  fi
fi

echo "[hpc_tree_partition] step 2/6: build MMseqs marker guide tree"
python3 "$TREE_PARTITION/scripts/build_mmseqs_marker_tree.py" \
  --species "$SPECIES_FILE" \
  --fasta-dir "$FASTA_DIR" \
  --markers "$MARKERS" \
  --out "$OUT/marker_tree" \
  --marker-representatives 1 \
  --species-jobs "$SPECIES_JOBS" \
  --threads "$MMSEQS_THREADS" \
  --sensitivity "$MARKER_MMSEQS_SENSITIVITY" \
  --mmseqs-max-seqs "$MARKER_MMSEQS_MAX_SEQS" \
  --mafft-threads "$MAFFT_THREADS" \
  --fasttree-threads "$FASTTREE_THREADS" \
  --trim-gap-fraction 0.8

echo "[hpc_tree_partition] step 3/6: partition guide tree"
python3 -m tree_partition.cli partition-tree \
  --tree "$OUT/marker_tree/species_tree.nwk" \
  --out "$OUT/clades_min${MIN_SPECIES}_target${MAX_SPECIES}" \
  --min-species "$MIN_SPECIES" \
  --max-species "$MAX_SPECIES"

echo "[hpc_tree_partition] step 4/6: run orthomclx inside clades"
run_clades_args=(
  --clades "$OUT/clades_min${MIN_SPECIES}_target${MAX_SPECIES}"
  --input "$FASTA_DIR"
  --out "$OUT/orthomclx_clades"
  --orthomclx "$ORTHOMCLX"
  --pcut "$PCUT"
  --ecut "$ECUT"
  --threads "$CLADE_THREADS"
  --jobs "$CLADE_JOBS"
  --run-mcl
  --mcl-threads "$MCL_THREADS"
  --execute
)
if [ -n "$BLAST_DIR" ]; then
  echo "[hpc_tree_partition] using existing species-vs-all BLAST directory/file: $BLAST_DIR"
  run_clades_args+=(--blast "$BLAST_DIR")
else
  run_clades_args+=(
    --mmseqs-binary mmseqs
    --mmseqs-sensitivity "$CLADE_MMSEQS_SENSITIVITY"
    --mmseqs-evalue "$ECUT"
    --mmseqs-max-seqs "$CLADE_MMSEQS_MAX_SEQS"
    --mmseqs-num-shards "$CLADE_MMSEQS_SHARDS"
    --mmseqs-shard-jobs "$CLADE_MMSEQS_SHARD_JOBS"
    --mmseqs-threads-per-job "$CLADE_MMSEQS_THREADS_PER_JOB"
  )
fi
python3 -m tree_partition.cli run-clades "${run_clades_args[@]}"

echo "[hpc_tree_partition] step 5/6: dry-run hierarchical merge plan"
merge_clades_args=(
  --clades "$OUT/clades_min${MIN_SPECIES}_target${MAX_SPECIES}" \
  --clade-runs "$OUT/orthomclx_clades" \
  --input "$FASTA_DIR" \
  --out "$OUT/merged_clades" \
  --tree "$OUT/marker_tree/species_tree.nwk" \
  --merge-jobs "$MERGE_JOBS" \
  --reps-per-group "$REPS_PER_GROUP" \
  --rep-strategy kmer-diverse \
  --rep-iterations "$REP_ITERATIONS" \
  --rep-candidate-limit "$REP_CANDIDATE_LIMIT" \
  --rep-min-distance "$REP_MIN_DISTANCE" \
  --reciprocal-best-ratio "$MERGE_RECIPROCAL_BEST_RATIO" \
  --edge-source "$MERGE_EDGE_SOURCE" \
  --edge-pident "$MERGE_EDGE_PIDENT" \
  --compiled-score-mode "$COMPILED_SCORE_MODE" \
  --ortholog-weight "$ORTHOLOG_WEIGHT" \
  --coortholog-weight "$COORTHOLOG_WEIGHT" \
  --inparalog-weight "$INPARALOG_WEIGHT" \
  --rbh-bonus "$RBH_BONUS" \
  --support-normalization "$SUPPORT_NORMALIZATION" \
  --min-group-support "$MIN_GROUP_SUPPORT" \
  --threads "$MERGE_THREADS" \
  --run-mcl \
  --mcl-inflation "$MERGE_MCL_INFLATION" \
  --mcl-threads "$MCL_THREADS"
)
if [ -n "$BLAST_DIR" ]; then
  merge_clades_args+=(--blast "$BLAST_DIR")
fi
if [ "$MERGE_EDGE_SOURCE" = "compiled_weighted" ]; then
  merge_clades_args+=(--compiled "$GLOBAL_COMPILED_DIR")
fi
if [ -n "$PROTEIN_PAIRS_DIR" ]; then
  merge_clades_args+=(--protein-pairs "$PROTEIN_PAIRS_DIR")
fi
python3 -m tree_partition.cli merge-clades "${merge_clades_args[@]}" --dry-run

echo "[hpc_tree_partition] step 6/6: execute hierarchical merge"
python3 -m tree_partition.cli merge-clades "${merge_clades_args[@]}"

echo "[hpc_tree_partition] complete: $OUT/merged_clades/merged_groups.txt"
