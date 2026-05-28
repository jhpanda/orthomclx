#!/usr/bin/env bash
#SBATCH --job-name=tree_partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --time=24:00:00
#SBATCH --mem=0
#SBATCH --output=tree_partition_%j.out
#SBATCH --error=tree_partition_%j.err

set -euo pipefail

# Optional site-specific settings. Uncomment/edit if your cluster requires them.
##SBATCH --partition=standard
##SBATCH --account=your_account
# module load mmseqs2 mafft fasttree

# Source/build directory containing build/orthomclx and tree_partition/.
CODE_DIR=${CODE_DIR:-/ru-auth/local/home/jpeng/scratch/softwares/orthomclx/}

# Analysis working directory containing compliantFasta/ and tree_partition/database/.
WORK_DIR=${WORK_DIR:-/ru-auth/local/home/jpeng/scratch/orthomclx/}

export CODE_DIR
export WORK_DIR
export TREE_PARTITION="$CODE_DIR/tree_partition"
export ORTHOMCLX="$CODE_DIR/build/orthomclx"

export SPECIES_FILE=${SPECIES_FILE:-"species2.txt"}
export FASTA_DIR=${FASTA_DIR:-"../compliantFasta"}
export BLAST_DIR=${BLAST_DIR:-"../mmseqs/"}
export MARKERS=${MARKERS:-"${TREE_PARTITION}/database/eukaryota_odb12/refseq_db.faa.gz"}
export OUT=${OUT:-"./tree_partition_run"}
export ORTHOMCLX_TMP_ROOT="${SLURM_TMPDIR:-/tmp/${USER:-orthomclx}/orthomclx_${SLURM_JOB_ID:-manual}}"
mkdir -p "$ORTHOMCLX_TMP_ROOT"

# One knob for CPU layout. Keep this equal to --cpus-per-task above.
export TOTAL_THREADS=${TOTAL_THREADS:-48}
export NODE_THREADS="$TOTAL_THREADS"
export COMPILE_THREADS=${COMPILE_THREADS:-$TOTAL_THREADS}

# Derived CPU layout. MMseqs shard jobs use at most 4 threads each.
MMSEQS_MAX_THREADS_PER_JOB=4
export CLADE_JOBS=${CLADE_JOBS:-2}
export CLADE_MMSEQS_THREADS_PER_JOB=$MMSEQS_MAX_THREADS_PER_JOB
export CLADE_MMSEQS_SHARD_JOBS=$((TOTAL_THREADS / CLADE_JOBS / CLADE_MMSEQS_THREADS_PER_JOB))
if [ "$CLADE_MMSEQS_SHARD_JOBS" -lt 1 ]; then
  export CLADE_MMSEQS_SHARD_JOBS=1
fi
export CLADE_THREADS=$((TOTAL_THREADS / CLADE_JOBS))
export MERGE_THREADS=$((TOTAL_THREADS / 2))
export MCL_THREADS="$MERGE_THREADS"
export MERGE_JOBS=2

# Fast guide-tree stage.
export SPECIES_JOBS=$((TOTAL_THREADS / 2))
export MMSEQS_THREADS=1
export MARKER_MMSEQS_SENSITIVITY=2.0
export MARKER_MMSEQS_MAX_SEQS=3
export MAFFT_THREADS=4
export FASTTREE_THREADS=4

# Within-clade orthomclx/MMseqs stage.
# Active MMseqs threads = CLADE_JOBS * CLADE_MMSEQS_SHARD_JOBS * CLADE_MMSEQS_THREADS_PER_JOB.
export CLADE_MMSEQS_SENSITIVITY=3
export CLADE_MMSEQS_MAX_SEQS=5000
export CLADE_MMSEQS_SHARDS=200

# Biological thresholds.
export MIN_SPECIES=15
export MAX_SPECIES=30
export PCUT=30
export ECUT=1e-5
export REPS_PER_GROUP=3
export REP_ITERATIONS=2
export REP_MIN_DISTANCE=0.1
export MERGE_RECIPROCAL_BEST_RATIO=${MERGE_RECIPROCAL_BEST_RATIO:-0.95}
export MERGE_MCL_INFLATION=3.0

# Merge strategy. "compiled_weighted" builds/reuses one compiled index from existing
# species-vs-all BLAST/MMseqs tables, then accumulates indexed protein-level evidence.
export MERGE_EDGE_SOURCE=${MERGE_EDGE_SOURCE:-compiled_weighted}
export COMPILED_SCORE_MODE=${COMPILED_SCORE_MODE:-reciprocal}
export ORTHOLOG_WEIGHT=${ORTHOLOG_WEIGHT:-1.0}
export COORTHOLOG_WEIGHT=${COORTHOLOG_WEIGHT:-0.7}
export INPARALOG_WEIGHT=${INPARALOG_WEIGHT:-0.4}
export RBH_BONUS=${RBH_BONUS:-1.25}
export SUPPORT_NORMALIZATION=${SUPPORT_NORMALIZATION:-sqrt_size}
export MIN_GROUP_SUPPORT=${MIN_GROUP_SUPPORT:-0}

echo "[submit_tree_partition] job_id=${SLURM_JOB_ID:-manual}"
echo "[submit_tree_partition] node=${SLURMD_NODENAME:-unknown}"
echo "[submit_tree_partition] code=$CODE_DIR"
echo "[submit_tree_partition] work=$WORK_DIR"
echo "[submit_tree_partition] out=$OUT"
echo "[submit_tree_partition] tmp=$ORTHOMCLX_TMP_ROOT"
echo "[submit_tree_partition] total_threads=$TOTAL_THREADS"
echo "[submit_tree_partition] compile_threads=$COMPILE_THREADS"
echo "[submit_tree_partition] clade_jobs=$CLADE_JOBS shard_jobs=$CLADE_MMSEQS_SHARD_JOBS threads_per_shard=$CLADE_MMSEQS_THREADS_PER_JOB"
echo "[submit_tree_partition] merge_edge_source=$MERGE_EDGE_SOURCE"
echo "[submit_tree_partition] compiled_score_mode=$COMPILED_SCORE_MODE"
echo "[submit_tree_partition] merge_reciprocal_best_ratio=$MERGE_RECIPROCAL_BEST_RATIO"
echo "[submit_tree_partition] started $(date)"

bash "$TREE_PARTITION/scripts/hpc_tree_partition_pipeline.sh"

echo "[submit_tree_partition] finished $(date)"
