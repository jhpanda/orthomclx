#define _POSIX_C_SOURCE 200809L

#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <fcntl.h>
#include <unistd.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#define RECIP_BUCKET_COUNT 1024
#define COPY_BUFFER_BYTES 1048576

typedef struct {
  uint32_t query_id;
  uint32_t subject_id;
  uint32_t query_taxon_id;
  uint32_t subject_taxon_id;
  float evalue_mant;
  int32_t evalue_exp;
  float percent_identity;
  float percent_match;
} SimilarityRecordBin;

typedef struct {
  uint32_t protein_a;
  uint32_t protein_b;
  float score;
  float percent_match_min;
} ReciprocalEdgeBin;

typedef struct {
  uint32_t protein_a;
  uint32_t protein_b;
  uint64_t record_index;
  uint8_t direction;
  uint8_t padding[7];
} ReciprocalCandidateBin;

typedef struct {
  void *items;
  size_t len;
  size_t bytes;
} MappedVec;

static int32_t g_zero_evalue_score_exp = -300;

static void die(const char *message) {
  fprintf(stderr, "%s\n", message);
  exit(1);
}

static void *xmalloc(size_t size) {
  void *ptr = malloc(size);
  if (!ptr) die("Out of memory");
  return ptr;
}

static double now_seconds(void) {
  struct timeval tv;
  gettimeofday(&tv, NULL);
  return (double)tv.tv_sec + (double)tv.tv_usec / 1000000.0;
}

static void join_path(char *buffer, size_t size, const char *dir, const char *name) {
  int written = snprintf(buffer, size, "%s/%s", dir, name);
  if (written < 0 || (size_t)written >= size) die("Path too long");
}

static MappedVec map_file(const char *path, size_t item_size) {
  int fd = open(path, O_RDONLY);
  if (fd < 0) {
    fprintf(stderr, "Could not open %s: %s\n", path, strerror(errno));
    exit(1);
  }
  struct stat st;
  if (fstat(fd, &st) != 0) die("Could not stat binary file");
  if (st.st_size < 0 || ((size_t)st.st_size % item_size) != 0) die("Binary file has unexpected size");
  void *mapped = NULL;
  if (st.st_size > 0) {
    mapped = mmap(NULL, (size_t)st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
    if (mapped == MAP_FAILED) die("Could not mmap binary file");
  }
  close(fd);
  MappedVec vec;
  vec.items = mapped;
  vec.bytes = (size_t)st.st_size;
  vec.len = item_size ? vec.bytes / item_size : 0;
  return vec;
}

static void unmap_file(MappedVec *vec) {
  if (vec->items && vec->bytes) munmap(vec->items, vec->bytes);
}

static int parse_evalue(const char *text, float *mant, int32_t *exp) {
  double value = strtod(text, NULL);
  if (value == 0.0) {
    *mant = 0.0f;
    *exp = -200;
    return 1;
  }
  int exponent = (int)floor(log10(value));
  double m = value / pow(10.0, exponent);
  *mant = (float)m;
  *exp = (int32_t)exponent;
  return 1;
}

static int is_zero_evalue(const SimilarityRecordBin *record) {
  return record->evalue_mant == 0.0f && record->evalue_exp == 0;
}

static int passes_evalue(const SimilarityRecordBin *record, float cutoff_mant, int32_t cutoff_exp) {
  if (record->evalue_mant == 0.0f) return 1;
  if (record->evalue_exp != cutoff_exp) return record->evalue_exp < cutoff_exp;
  return record->evalue_mant <= cutoff_mant;
}

static int compare_evalue(const SimilarityRecordBin *left, const SimilarityRecordBin *right) {
  int left_zero = is_zero_evalue(left);
  int right_zero = is_zero_evalue(right);
  if (left_zero != right_zero) return left_zero ? -1 : 1;
  if (left->evalue_exp != right->evalue_exp) return left->evalue_exp < right->evalue_exp ? -1 : 1;
  if (left->evalue_mant < right->evalue_mant) return -1;
  if (left->evalue_mant > right->evalue_mant) return 1;
  if (left->percent_match != right->percent_match) return left->percent_match > right->percent_match ? -1 : 1;
  return 0;
}

static void set_zero_evalue_score(const SimilarityRecordBin *records, size_t record_count) {
  int32_t min_nonzero_exp = 0;
  int have_nonzero = 0;
  for (size_t i = 0; i < record_count; i++) {
    if (is_zero_evalue(&records[i])) continue;
    if (!have_nonzero || records[i].evalue_exp < min_nonzero_exp) {
      min_nonzero_exp = records[i].evalue_exp;
      have_nonzero = 1;
    }
  }
  g_zero_evalue_score_exp = have_nonzero ? min_nonzero_exp - 1 : -300;
}

static double score_from_records(const SimilarityRecordBin *left, const SimilarityRecordBin *right, double zero_cutoff) {
  if (left->evalue_mant < zero_cutoff || right->evalue_mant < zero_cutoff) {
    int32_t left_exp = is_zero_evalue(left) ? g_zero_evalue_score_exp : left->evalue_exp;
    int32_t right_exp = is_zero_evalue(right) ? g_zero_evalue_score_exp : right->evalue_exp;
    return ((double)left_exp + (double)right_exp) / -2.0;
  }
  return (log10((double)left->evalue_mant * (double)right->evalue_mant) +
          (double)left->evalue_exp + (double)right->evalue_exp) /
         -2.0;
}

static uint64_t mix_pair(uint32_t protein_a, uint32_t protein_b) {
  uint64_t value = ((uint64_t)protein_a << 32) | protein_b;
  value ^= value >> 33;
  value *= 0xff51afd7ed558ccdULL;
  value ^= value >> 33;
  value *= 0xc4ceb9fe1a85ec53ULL;
  value ^= value >> 33;
  return value;
}

static int compare_candidates(const void *left, const void *right) {
  const ReciprocalCandidateBin *a = (const ReciprocalCandidateBin *)left;
  const ReciprocalCandidateBin *b = (const ReciprocalCandidateBin *)right;
  if (a->protein_a != b->protein_a) return a->protein_a < b->protein_a ? -1 : 1;
  if (a->protein_b != b->protein_b) return a->protein_b < b->protein_b ? -1 : 1;
  if (a->direction != b->direction) return a->direction < b->direction ? -1 : 1;
  if (a->record_index != b->record_index) return a->record_index < b->record_index ? -1 : 1;
  return 0;
}

static size_t file_record_count(const char *path, size_t record_size) {
  struct stat st;
  if (stat(path, &st) != 0) return 0;
  if (st.st_size < 0 || ((size_t)st.st_size % record_size) != 0) die("Temporary bucket file has unexpected size");
  return (size_t)st.st_size / record_size;
}

static void append_file(FILE *out, const char *path) {
  FILE *in = fopen(path, "rb");
  if (!in) die("Could not open temporary reciprocal edge shard");
  unsigned char *buffer = (unsigned char *)xmalloc(COPY_BUFFER_BYTES);
  size_t n = 0;
  while ((n = fread(buffer, 1, COPY_BUFFER_BYTES, in)) > 0) {
    if (fwrite(buffer, 1, n, out) != n) die("Could not append reciprocal edge shard");
  }
  free(buffer);
  fclose(in);
}

int main(int argc, char **argv) {
  if (argc < 5) {
    fprintf(stderr, "Usage: %s COMPILED_DIR OUT_EDGES EVALUE PMATCH [THREADS]\n", argv[0]);
    return 2;
  }
  const char *compiled_dir = argv[1];
  const char *out_path = argv[2];
  float cutoff_mant = 0.0f;
  int32_t cutoff_exp = 0;
  parse_evalue(argv[3], &cutoff_mant, &cutoff_exp);
  double percent_match_cutoff = strtod(argv[4], NULL);
  int requested_threads = argc > 5 ? atoi(argv[5]) : 1;
  if (requested_threads < 1) requested_threads = 1;

#ifdef _OPENMP
  omp_set_num_threads(requested_threads);
#endif

  char similarities_path[4096];
  join_path(similarities_path, sizeof(similarities_path), compiled_dir, "similarities.bin");

  double start = now_seconds();
  MappedVec records_map = map_file(similarities_path, sizeof(SimilarityRecordBin));
  SimilarityRecordBin *records = (SimilarityRecordBin *)records_map.items;
  set_zero_evalue_score(records, records_map.len);

#ifdef _OPENMP
  int workers = omp_get_max_threads();
#else
  int workers = 1;
#endif
  fprintf(stderr, "[build_reciprocal_edges] bucketed mode workers=%d records=%zu cutoff=%s percent_match=%.6g buckets=%d\n",
          workers, records_map.len, argv[3], percent_match_cutoff, RECIP_BUCKET_COUNT);

  char **candidate_paths = (char **)xmalloc(RECIP_BUCKET_COUNT * sizeof(char *));
  char **edge_paths = (char **)xmalloc(RECIP_BUCKET_COUNT * sizeof(char *));
  FILE **candidate_handles = (FILE **)xmalloc(RECIP_BUCKET_COUNT * sizeof(FILE *));
  for (int bucket = 0; bucket < RECIP_BUCKET_COUNT; bucket++) {
    candidate_paths[bucket] = (char *)xmalloc(4096);
    edge_paths[bucket] = (char *)xmalloc(4096);
    snprintf(candidate_paths[bucket], 4096, "%s.candidates.%ld.%04d", out_path, (long)getpid(), bucket);
    snprintf(edge_paths[bucket], 4096, "%s.edges.%ld.%04d", out_path, (long)getpid(), bucket);
    candidate_handles[bucket] = fopen(candidate_paths[bucket], "wb");
    if (!candidate_handles[bucket]) die("Could not open reciprocal candidate bucket");
  }

  uint64_t candidates = 0;
  for (size_t i = 0; i < records_map.len; i++) {
    SimilarityRecordBin *record = &records[i];
    if (record->query_id == record->subject_id) continue;
    if (record->query_taxon_id == record->subject_taxon_id) continue;
    if (record->percent_match < percent_match_cutoff) continue;
    if (!passes_evalue(record, cutoff_mant, cutoff_exp)) continue;
    ReciprocalCandidateBin candidate;
    if (record->query_id < record->subject_id) {
      candidate.protein_a = record->query_id;
      candidate.protein_b = record->subject_id;
      candidate.direction = 0;
    } else {
      candidate.protein_a = record->subject_id;
      candidate.protein_b = record->query_id;
      candidate.direction = 1;
    }
    candidate.record_index = i;
    memset(candidate.padding, 0, sizeof(candidate.padding));
    int bucket = (int)(mix_pair(candidate.protein_a, candidate.protein_b) & (RECIP_BUCKET_COUNT - 1));
    if (fwrite(&candidate, sizeof(candidate), 1, candidate_handles[bucket]) != 1) die("Could not write reciprocal candidate");
    candidates++;
  }
  for (int bucket = 0; bucket < RECIP_BUCKET_COUNT; bucket++) fclose(candidate_handles[bucket]);
  free(candidate_handles);
  fprintf(stderr, "[build_reciprocal_edges] wrote %llu directional candidates in %.2fs\n",
          (unsigned long long)candidates, now_seconds() - start);

  uint64_t reciprocal_edges = 0;

#pragma omp parallel for schedule(dynamic, 1) reduction(+:reciprocal_edges)
  for (int bucket = 0; bucket < RECIP_BUCKET_COUNT; bucket++) {
    size_t count = file_record_count(candidate_paths[bucket], sizeof(ReciprocalCandidateBin));
    FILE *edge_out = fopen(edge_paths[bucket], "wb");
    if (!edge_out) die("Could not open reciprocal edge bucket");
    if (count == 0) {
      fclose(edge_out);
      continue;
    }
    ReciprocalCandidateBin *items = (ReciprocalCandidateBin *)xmalloc(count * sizeof(ReciprocalCandidateBin));
    FILE *candidate_in = fopen(candidate_paths[bucket], "rb");
    if (!candidate_in) die("Could not open reciprocal candidate bucket for reading");
    if (fread(items, sizeof(ReciprocalCandidateBin), count, candidate_in) != count) die("Could not read reciprocal candidate bucket");
    fclose(candidate_in);
    qsort(items, count, sizeof(ReciprocalCandidateBin), compare_candidates);

    size_t pos = 0;
    while (pos < count) {
      size_t end = pos + 1;
      while (end < count && items[end].protein_a == items[pos].protein_a && items[end].protein_b == items[pos].protein_b) end++;
      SimilarityRecordBin *best_forward = NULL;
      SimilarityRecordBin *best_reverse = NULL;
      for (size_t k = pos; k < end; k++) {
        SimilarityRecordBin *record = &records[items[k].record_index];
        if (items[k].direction == 0) {
          if (!best_forward || compare_evalue(record, best_forward) < 0) best_forward = record;
        } else {
          if (!best_reverse || compare_evalue(record, best_reverse) < 0) best_reverse = record;
        }
      }
      if (best_forward && best_reverse) {
        double score = score_from_records(best_forward, best_reverse, 0.01);
        if (score > 0.0) {
          ReciprocalEdgeBin edge;
          edge.protein_a = items[pos].protein_a;
          edge.protein_b = items[pos].protein_b;
          edge.score = (float)score;
          edge.percent_match_min = best_forward->percent_match < best_reverse->percent_match ? best_forward->percent_match : best_reverse->percent_match;
          if (fwrite(&edge, sizeof(edge), 1, edge_out) != 1) die("Could not write reciprocal edge bucket");
          reciprocal_edges++;
        }
      }
      pos = end;
    }
    free(items);
    fclose(edge_out);
  }

  FILE *out = fopen(out_path, "wb");
  if (!out) die("Could not open reciprocal edge output");
  for (int bucket = 0; bucket < RECIP_BUCKET_COUNT; bucket++) {
    append_file(out, edge_paths[bucket]);
    unlink(candidate_paths[bucket]);
    unlink(edge_paths[bucket]);
    free(candidate_paths[bucket]);
    free(edge_paths[bucket]);
  }
  fclose(out);
  free(candidate_paths);
  free(edge_paths);

  fprintf(stderr, "[build_reciprocal_edges] wrote=%llu output=%s elapsed=%.2fs\n",
          (unsigned long long)reciprocal_edges, out_path, now_seconds() - start);
  unmap_file(&records_map);
  return 0;
}
