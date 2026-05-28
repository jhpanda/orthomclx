#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define OUTPUT_BUFFER_SIZE (16 * 1024 * 1024)

#ifdef _OPENMP
#define COPY_BUFFER_SIZE 1048576
#endif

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
  uint64_t record_index;
} RecordRef;

typedef struct {
  uint64_t start;
  uint64_t end;
} QueryRangeBin;

typedef struct {
  uint32_t query_id;
  uint32_t subject_taxon_id;
  size_t start;
  size_t end;
  int32_t best_evalue_exp;
  float best_evalue_mant;
} QueryTaxonGroup;

typedef struct {
  uint32_t query_id;
  uint32_t subject_taxon_id;
  uint64_t start;
  uint64_t end;
  int32_t best_evalue_exp;
  float best_evalue_mant;
} QueryTaxonGroupBin;

typedef struct {
  uint32_t query_id;
  uint32_t query_taxon_id;
  uint32_t subject_taxon_id;
  uint32_t best_subject_id;
  int32_t best_evalue_exp;
  float best_evalue_mant;
  bool unique_best;
} BestHitGroup;

typedef struct {
  uint32_t seq_a;
  uint32_t seq_b;
  uint32_t taxon_a;
  uint32_t taxon_b;
  double unnormalized_score;
  double normalized_score;
} OrthologEdge;

typedef struct {
  uint32_t seq_a;
  uint32_t seq_b;
} PairEdgeBin;

typedef struct {
  SimilarityRecordBin *items;
  size_t len;
  size_t cap;
  bool mapped;
} RecordVec;

typedef struct {
  RecordRef *items;
  size_t len;
  size_t cap;
  bool mapped;
} RefVec;

typedef struct {
  size_t start;
  size_t end;
} QueryRange;

typedef struct {
  QueryTaxonGroup *items;
  size_t len;
  size_t cap;
  bool mapped;
} GroupVec;

typedef struct {
  BestHitGroup *items;
  size_t len;
  size_t cap;
} BestHitVec;

typedef struct {
  OrthologEdge *items;
  size_t len;
  size_t cap;
} EdgeVec;

typedef struct {
  EdgeVec edges;
  EdgeVec *parts;
  int part_count;
  size_t edge_count;
  bool partitioned;
} EdgeBuildResult;

typedef struct {
  uint32_t taxon_a;
  uint32_t taxon_b;
  double sum;
  uint32_t count;
} TaxonPairAgg;

typedef struct {
  TaxonPairAgg *items;
  size_t len;
  size_t cap;
} TaxonPairAggVec;

typedef struct {
  char **items;
  size_t len;
  size_t cap;
} StringVec;

static RecordVec g_records = {0};
static int32_t g_zero_evalue_score_exp = -300;

static void die(const char *message) {
  fprintf(stderr, "%s\n", message);
  exit(1);
}

#ifdef MADV_WILLNEED
static bool should_madvise_willneed(size_t size) {
  const char *enabled = getenv("ORTHOMCLX_MMAP_WILLNEED");
  const char *max_gb_value = getenv("ORTHOMCLX_MMAP_WILLNEED_MAX_GB");
  double max_gb = 8.0;
  char *end = NULL;
  if (!enabled || !*enabled || strcmp(enabled, "0") == 0) return false;
  if (max_gb_value && *max_gb_value) {
    max_gb = strtod(max_gb_value, &end);
    if (end == max_gb_value || max_gb <= 0.0) max_gb = 8.0;
  }
  return (double)size <= max_gb * 1024.0 * 1024.0 * 1024.0;
}
#endif

static void *map_readonly_file(const char *path, size_t *size_out, bool required) {
  int fd = open(path, O_RDONLY);
  struct stat st;
  void *mapped = NULL;
  if (fd < 0) {
    if (required) die("Could not open binary file for mmap");
    return NULL;
  }
  if (fstat(fd, &st) != 0) {
    close(fd);
    die("Could not stat binary file for mmap");
  }
  if (st.st_size < 0) {
    close(fd);
    die("Invalid binary file size");
  }
  *size_out = (size_t)st.st_size;
  if (*size_out == 0) {
    close(fd);
    return NULL;
  }
  mapped = mmap(NULL, *size_out, PROT_READ, MAP_SHARED, fd, 0);
  close(fd);
  if (mapped == MAP_FAILED) {
    if (required) die("Could not mmap binary file");
    return NULL;
  }
#ifdef MADV_WILLNEED
  if (should_madvise_willneed(*size_out)) {
    (void)madvise(mapped, *size_out, MADV_WILLNEED);
  }
#endif
  return mapped;
}

static void release_record_vec(RecordVec *records) {
  if (!records->items) return;
  if (records->mapped) {
    munmap(records->items, records->len * sizeof(SimilarityRecordBin));
  } else {
    free(records->items);
  }
  records->items = NULL;
  records->len = 0;
  records->cap = 0;
  records->mapped = false;
}

static void release_ref_vec(RefVec *refs) {
  if (!refs->items) return;
  if (refs->mapped) {
    munmap(refs->items, refs->len * sizeof(RecordRef));
  } else {
    free(refs->items);
  }
  refs->items = NULL;
  refs->len = 0;
  refs->cap = 0;
  refs->mapped = false;
}

static void release_group_vec(GroupVec *groups) {
  if (!groups->items) return;
  if (groups->mapped) {
    munmap(groups->items, groups->len * sizeof(QueryTaxonGroup));
  } else {
    free(groups->items);
  }
  groups->items = NULL;
  groups->len = 0;
  groups->cap = 0;
  groups->mapped = false;
}

static double now_seconds(void) {
  struct timespec ts;
  timespec_get(&ts, TIME_UTC);
  return (double)ts.tv_sec + (double)ts.tv_nsec / 1000000000.0;
}

static void log_memory_status(const char *stage) {
  FILE *handle = fopen("/proc/self/status", "r");
  char line[256];
  char rss[64] = "n/a";
  char hwm[64] = "n/a";
  char threads[64] = "n/a";
  if (!handle) return;
  while (fgets(line, sizeof(line), handle)) {
    if (strncmp(line, "VmRSS:", 6) == 0) {
      sscanf(line + 6, "%63[^\n]", rss);
    } else if (strncmp(line, "VmHWM:", 6) == 0) {
      sscanf(line + 6, "%63[^\n]", hwm);
    } else if (strncmp(line, "Threads:", 8) == 0) {
      sscanf(line + 8, "%63[^\n]", threads);
    }
  }
  fclose(handle);
  fprintf(stderr, "[indexed_orthologs] memory %s: used=%s, peak=%s, threads=%s\n", stage, rss, hwm, threads);
}

static void *xmalloc(size_t size) {
  void *ptr = malloc(size);
  if (!ptr) die("Out of memory");
  return ptr;
}

static void *xrealloc(void *ptr, size_t size) {
  void *out = realloc(ptr, size);
  if (!out) die("Out of memory");
  return out;
}

static char *xstrdup(const char *src) {
  size_t len = strlen(src);
  char *dst = (char *)xmalloc(len + 1);
  memcpy(dst, src, len + 1);
  return dst;
}

static int read_line_alloc(FILE *handle, char **buffer, size_t *capacity) {
  if (*buffer == NULL || *capacity == 0) {
    *capacity = 1024;
    *buffer = (char *)xmalloc(*capacity);
  }
  size_t length = 0;
  for (;;) {
    int ch = fgetc(handle);
    if (ch == EOF) {
      if (length == 0) return 0;
      break;
    }
    if (length + 1 >= *capacity) {
      *capacity *= 2;
      *buffer = (char *)xrealloc(*buffer, *capacity);
    }
    (*buffer)[length++] = (char)ch;
    if (ch == '\n') break;
  }
  (*buffer)[length] = '\0';
  return 1;
}

static void push_group(GroupVec *vec, QueryTaxonGroup item) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 256;
    vec->items = (QueryTaxonGroup *)xrealloc(vec->items, vec->cap * sizeof(QueryTaxonGroup));
  }
  vec->items[vec->len++] = item;
}

static void push_best_hit(BestHitVec *vec, BestHitGroup item) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 256;
    vec->items = (BestHitGroup *)xrealloc(vec->items, vec->cap * sizeof(BestHitGroup));
  }
  vec->items[vec->len++] = item;
}

static void push_edge(EdgeVec *vec, OrthologEdge item) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 256;
    vec->items = (OrthologEdge *)xrealloc(vec->items, vec->cap * sizeof(OrthologEdge));
  }
  vec->items[vec->len++] = item;
}

static void push_taxon_pair_agg(TaxonPairAggVec *vec, TaxonPairAgg item) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 32;
    vec->items = (TaxonPairAgg *)xrealloc(vec->items, vec->cap * sizeof(TaxonPairAgg));
  }
  vec->items[vec->len++] = item;
}

static bool load_ref_file(const char *path, size_t expected_count, RefVec *refs) {
  size_t size = 0;
  void *mapped = map_readonly_file(path, &size, false);
  if (!mapped && size == 0) return false;
  if (size != expected_count * sizeof(RecordRef)) {
    if (mapped) munmap(mapped, size);
    return false;
  }
  refs->len = expected_count;
  refs->cap = expected_count;
  refs->items = (RecordRef *)mapped;
  refs->mapped = true;
  return true;
}

static bool load_ref_file_any_count(const char *path, RefVec *refs) {
  size_t size = 0;
  void *mapped = map_readonly_file(path, &size, false);
  if (!mapped && size == 0) return false;
  if (size % sizeof(RecordRef) != 0) {
    if (mapped) munmap(mapped, size);
    return false;
  }
  refs->len = size / sizeof(RecordRef);
  refs->cap = refs->len;
  refs->items = (RecordRef *)mapped;
  refs->mapped = true;
  return true;
}

static void build_compiled_path(char *out, size_t out_size, const char *binary_path, const char *name) {
  const char *slash = strrchr(binary_path, '/');
  if (!slash) {
    if (snprintf(out, out_size, "%s", name) >= (int)out_size) {
      die("Compiled path too long");
    }
    return;
  }
  if (snprintf(out, out_size, "%.*s/%s", (int)(slash - binary_path), binary_path, name) >= (int)out_size) {
    die("Compiled path too long");
  }
}

static int get_requested_thread_count(void) {
  const char *value = getenv("ORTHOMCLX_THREADS");
  if (!value || !*value) return 1;
  int threads = atoi(value);
  return threads > 0 ? threads : 1;
}

#ifdef _OPENMP
static void configure_openmp_threads(int requested_threads) {
  omp_set_dynamic(0);
  if (requested_threads > 0) {
    omp_set_num_threads(requested_threads);
  }
}
#endif

static bool raw_only_mode(void) {
  const char *value = getenv("ORTHOMCLX_RAW_ONLY");
  return value && strcmp(value, "0") != 0;
}

static bool numeric_output_mode(void) {
  const char *value = getenv("ORTHOMCLX_NUMERIC_OUTPUT");
  return value && strcmp(value, "0") != 0;
}

static bool skip_rbh_output_mode(void) {
  const char *value = getenv("ORTHOMCLX_SKIP_RBH_OUTPUT");
  return value && strcmp(value, "0") != 0;
}

static int is_zero_evalue(const SimilarityRecordBin *record) {
  return record->evalue_mant == 0.0f && record->evalue_exp == 0;
}

static int compare_evalue(const SimilarityRecordBin *a, const SimilarityRecordBin *b) {
  int a_zero = is_zero_evalue(a);
  int b_zero = is_zero_evalue(b);
  if (a_zero != b_zero) return a_zero ? -1 : 1;
  if (a->evalue_exp != b->evalue_exp) return a->evalue_exp < b->evalue_exp ? -1 : 1;
  if (a->evalue_mant < b->evalue_mant) return -1;
  if (a->evalue_mant > b->evalue_mant) return 1;
  return 0;
}

static int cmp_ref_query_taxon_best(const void *left, const void *right) {
  const SimilarityRecordBin *a = &g_records.items[((const RecordRef *)left)->record_index];
  const SimilarityRecordBin *b = &g_records.items[((const RecordRef *)right)->record_index];
  if (a->query_id != b->query_id) return a->query_id < b->query_id ? -1 : 1;
  if (a->subject_taxon_id != b->subject_taxon_id) return a->subject_taxon_id < b->subject_taxon_id ? -1 : 1;
  {
    int cmp = compare_evalue(a, b);
    if (cmp != 0) return cmp;
  }
  if (a->subject_id != b->subject_id) return a->subject_id < b->subject_id ? -1 : 1;
  return 0;
}

static int cmp_ref_query_subject(const void *left, const void *right) {
  const SimilarityRecordBin *a = &g_records.items[((const RecordRef *)left)->record_index];
  const SimilarityRecordBin *b = &g_records.items[((const RecordRef *)right)->record_index];
  if (a->query_id != b->query_id) return a->query_id < b->query_id ? -1 : 1;
  if (a->subject_id != b->subject_id) return a->subject_id < b->subject_id ? -1 : 1;
  return 0;
}

static int cmp_best_hit_key(const void *left, const void *right) {
  const BestHitGroup *a = (const BestHitGroup *)left;
  const BestHitGroup *b = (const BestHitGroup *)right;
  if (a->query_id != b->query_id) return a->query_id < b->query_id ? -1 : 1;
  if (a->subject_taxon_id != b->subject_taxon_id) return a->subject_taxon_id < b->subject_taxon_id ? -1 : 1;
  return 0;
}

static int cmp_edge_output(const void *left, const void *right) {
  const OrthologEdge *a = (const OrthologEdge *)left;
  const OrthologEdge *b = (const OrthologEdge *)right;
  if (a->taxon_a != b->taxon_a) return a->taxon_a < b->taxon_a ? -1 : 1;
  if (a->taxon_b != b->taxon_b) return a->taxon_b < b->taxon_b ? -1 : 1;
  if (a->seq_a != b->seq_a) return a->seq_a < b->seq_a ? -1 : 1;
  if (a->seq_b != b->seq_b) return a->seq_b < b->seq_b ? -1 : 1;
  return 0;
}

static size_t ortholog_edge_bucket(const OrthologEdge *edge, size_t taxon_count) {
  return ((size_t)edge->taxon_a * taxon_count) + (size_t)edge->taxon_b;
}

static void sort_edges_bucketed(EdgeVec *edges, size_t taxon_count) {
  if (edges->len < 2) return;
  double stage_start = now_seconds();
  if (taxon_count == 0 || taxon_count > SIZE_MAX / taxon_count) die("Too many taxa for bucketed edge sort");
  size_t bucket_count = taxon_count * taxon_count;
  fprintf(stderr, "[indexed_orthologs] bucket-sorting %zu edges across %zu taxon-pair buckets\n", edges->len, bucket_count);
  size_t *counts = (size_t *)calloc(bucket_count, sizeof(size_t));
  size_t *offsets = (size_t *)calloc(bucket_count, sizeof(size_t));
  size_t *nexts = (size_t *)calloc(bucket_count, sizeof(size_t));
  if (!counts || !offsets || !nexts) die("Out of memory");

  for (size_t i = 0; i < edges->len; i++) {
    size_t bucket = ortholog_edge_bucket(&edges->items[i], taxon_count);
    if (bucket >= bucket_count) die("Invalid edge bucket");
    counts[bucket] += 1;
  }
  {
    size_t offset = 0;
    for (size_t bucket = 0; bucket < bucket_count; bucket++) {
      offsets[bucket] = offset;
      nexts[bucket] = offset;
      offset += counts[bucket];
    }
  }

  for (size_t bucket = 0; bucket < bucket_count; bucket++) {
    size_t end = offsets[bucket] + counts[bucket];
    size_t i = nexts[bucket];
    while (i < end) {
      size_t target = ortholog_edge_bucket(&edges->items[i], taxon_count);
      if (target == bucket) {
        i++;
        nexts[bucket] = i;
      } else {
        if (target >= bucket_count) die("Invalid bucketed edge partition");
        size_t target_end = offsets[target] + counts[target];
        if (nexts[target] >= target_end) die("Invalid bucketed edge partition");
        size_t swap_index = nexts[target]++;
        OrthologEdge tmp = edges->items[i];
        edges->items[i] = edges->items[swap_index];
        edges->items[swap_index] = tmp;
      }
    }
  }

#ifdef _OPENMP
  if (get_requested_thread_count() > 1) {
    configure_openmp_threads(get_requested_thread_count());
#pragma omp parallel for schedule(dynamic)
    for (long long bucket = 0; bucket < (long long)bucket_count; bucket++) {
      if (counts[(size_t)bucket] > 1) {
        qsort(edges->items + offsets[(size_t)bucket], counts[(size_t)bucket], sizeof(OrthologEdge), cmp_edge_output);
      }
    }
  } else
#endif
  {
    for (size_t bucket = 0; bucket < bucket_count; bucket++) {
      if (counts[bucket] > 1) {
        qsort(edges->items + offsets[bucket], counts[bucket], sizeof(OrthologEdge), cmp_edge_output);
      }
    }
  }

  free(counts);
  free(offsets);
  free(nexts);
  fprintf(stderr, "[indexed_orthologs] bucketed edge sort complete in %.2fs\n", now_seconds() - stage_start);
}

static void bucket_sort_edges_with_ranges(EdgeVec *edges, size_t taxon_count, size_t *counts, size_t *offsets) {
  if (taxon_count == 0 || taxon_count > SIZE_MAX / taxon_count) die("Too many taxa for bucketed edge sort");
  size_t bucket_count = taxon_count * taxon_count;
  size_t *nexts = (size_t *)calloc(bucket_count, sizeof(size_t));
  if (!nexts) die("Out of memory");
  for (size_t bucket = 0; bucket < bucket_count; bucket++) {
    counts[bucket] = 0;
    offsets[bucket] = 0;
  }
  for (size_t i = 0; i < edges->len; i++) {
    size_t bucket = ortholog_edge_bucket(&edges->items[i], taxon_count);
    if (bucket >= bucket_count) die("Invalid edge bucket");
    counts[bucket] += 1;
  }
  {
    size_t offset = 0;
    for (size_t bucket = 0; bucket < bucket_count; bucket++) {
      offsets[bucket] = offset;
      nexts[bucket] = offset;
      offset += counts[bucket];
    }
  }
  for (size_t bucket = 0; bucket < bucket_count; bucket++) {
    size_t end = offsets[bucket] + counts[bucket];
    size_t i = nexts[bucket];
    while (i < end) {
      size_t target = ortholog_edge_bucket(&edges->items[i], taxon_count);
      if (target == bucket) {
        i++;
        nexts[bucket] = i;
      } else {
        if (target >= bucket_count) die("Invalid bucketed edge partition");
        size_t target_end = offsets[target] + counts[target];
        if (nexts[target] >= target_end) die("Invalid bucketed edge partition");
        size_t swap_index = nexts[target]++;
        OrthologEdge tmp = edges->items[i];
        edges->items[i] = edges->items[swap_index];
        edges->items[swap_index] = tmp;
      }
    }
  }
  for (size_t bucket = 0; bucket < bucket_count; bucket++) {
    if (counts[bucket] > 1) {
      qsort(edges->items + offsets[bucket], counts[bucket], sizeof(OrthologEdge), cmp_edge_output);
    }
  }
  free(nexts);
}

static void free_edge_result(EdgeBuildResult *result) {
  if (result->partitioned) {
    for (int i = 0; i < result->part_count; i++) {
      free(result->parts[i].items);
    }
    free(result->parts);
  } else {
    free(result->edges.items);
  }
}

static bool passes_evalue_cutoff(const SimilarityRecordBin *record, float cutoff_mant, int32_t cutoff_exp) {
  if (record->evalue_mant == 0.0f) return true;
  if (record->evalue_exp != cutoff_exp) return record->evalue_exp < cutoff_exp;
  return record->evalue_mant <= cutoff_mant;
}

static bool passes_thresholds(const SimilarityRecordBin *record, float percent_match_cutoff, float cutoff_mant, int32_t cutoff_exp) {
  return record->percent_match >= percent_match_cutoff && passes_evalue_cutoff(record, cutoff_mant, cutoff_exp);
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

static bool load_similarity_stats(const char *binary_path, size_t record_count) {
  char path[4096];
  FILE *handle = NULL;
  char key[128];
  long long value = 0;
  bool have_record_count = false;
  bool have_zero_score = false;
  build_compiled_path(path, sizeof(path), binary_path, "similarity.stats.tsv");
  handle = fopen(path, "r");
  if (!handle) return false;
  while (fscanf(handle, "%127s\t%lld", key, &value) == 2) {
    if (strcmp(key, "record_count") == 0) {
      if ((size_t)value != record_count) {
        fclose(handle);
        return false;
      }
      have_record_count = true;
    } else if (strcmp(key, "zero_evalue_score_exp") == 0) {
      g_zero_evalue_score_exp = (int32_t)value;
      have_zero_score = true;
    }
  }
  fclose(handle);
  return have_record_count && have_zero_score;
}

static RecordVec read_binary_records(const char *path) {
  RecordVec records = {0};
  size_t size = 0;
  void *mapped = map_readonly_file(path, &size, true);
  int32_t min_nonzero_exp = INT32_MAX;
  bool has_zero_evalue = false;
  if (size % sizeof(SimilarityRecordBin) != 0) {
    if (mapped) munmap(mapped, size);
    die("similarities.bin size is not aligned to record size");
  }
  records.len = size / sizeof(SimilarityRecordBin);
  records.cap = records.len;
  records.items = (SimilarityRecordBin *)mapped;
  records.mapped = true;
  if (getenv("ORTHOMCLX_SKIP_SIMILARITY_SCAN") && load_similarity_stats(path, records.len)) {
    fprintf(stderr, "[indexed_orthologs] loaded similarity stats and skipped similarity scan: zero_evalue_score_exp=%d\n", g_zero_evalue_score_exp);
    return records;
  }
  for (size_t i = 0; i < records.len; i++) {
    SimilarityRecordBin *record = &records.items[i];
    if (record->evalue_mant != 0.0f && record->evalue_exp < min_nonzero_exp) {
      min_nonzero_exp = record->evalue_exp;
    } else if (is_zero_evalue(record)) {
      has_zero_evalue = true;
    }
  }
  if (has_zero_evalue && min_nonzero_exp != INT32_MAX) {
    g_zero_evalue_score_exp = min_nonzero_exp - 1;
  }
  return records;
}

static StringVec read_index_values(const char *path) {
  StringVec values = {0};
  FILE *handle = fopen(path, "r");
  if (!handle) die("Could not open index file");
  char *line = NULL;
  size_t cap = 0;
  while (read_line_alloc(handle, &line, &cap)) {
    char *tab = strchr(line, '\t');
    if (!tab) die("Invalid index file");
    char *value = tab + 1;
    char *newline = strchr(value, '\n');
    if (newline) *newline = '\0';
    if (values.len == values.cap) {
      values.cap = values.cap ? values.cap * 2 : 256;
      values.items = (char **)xrealloc(values.items, values.cap * sizeof(char *));
    }
    values.items[values.len++] = xstrdup(value);
  }
  free(line);
  fclose(handle);
  return values;
}

static size_t read_index_count(const char *path) {
  FILE *handle = fopen(path, "r");
  if (!handle) die("Could not open index file");
  size_t count = 0;
  char *line = NULL;
  size_t cap = 0;
  while (read_line_alloc(handle, &line, &cap)) count++;
  free(line);
  fclose(handle);
  return count;
}

static bool protein_id_less(StringVec *proteins, uint32_t left, uint32_t right) {
  if (proteins->items) return strcmp(proteins->items[left], proteins->items[right]) < 0;
  return left < right;
}

static RefVec build_sorted_refs(size_t record_count, int (*cmp)(const void *, const void *)) {
  RefVec refs = {0};
  refs.items = (RecordRef *)xmalloc(record_count * sizeof(RecordRef));
  refs.len = record_count;
  refs.cap = record_count;
  for (size_t i = 0; i < record_count; i++) refs.items[i].record_index = (uint64_t)i;
  qsort(refs.items, refs.len, sizeof(RecordRef), cmp);
  return refs;
}

static RefVec load_or_build_refs(const char *binary_path, size_t record_count, const char *file_name, int (*cmp)(const void *, const void *)) {
  char path[4096];
  RefVec refs = {0};
  build_compiled_path(path, sizeof(path), binary_path, file_name);
  if ((strcmp(file_name, "refs.query_taxon_best.bin") == 0 ||
       strcmp(file_name, "refs.query_taxon_best.query_subject.bin") == 0) &&
      load_ref_file_any_count(path, &refs)) {
    fprintf(stderr, "[indexed_orthologs] loaded prebuilt compact refs: %s (%zu refs)\n", file_name, refs.len);
    return refs;
  }
  if (load_ref_file(path, record_count, &refs)) {
    fprintf(stderr, "[indexed_orthologs] loaded prebuilt refs: %s\n", file_name);
    return refs;
  }
  fprintf(stderr, "[indexed_orthologs] building refs in-process: %s\n", file_name);
  return build_sorted_refs(record_count, cmp);
}

static QueryRange *build_query_ranges(RefVec *refs, size_t query_count) {
  QueryRange *ranges = (QueryRange *)xmalloc((query_count ? query_count : 1) * sizeof(QueryRange));
  for (size_t i = 0; i < query_count; i++) {
    ranges[i].start = refs->len;
    ranges[i].end = refs->len;
  }
  size_t i = 0;
  while (i < refs->len) {
    const SimilarityRecordBin *first = &g_records.items[refs->items[i].record_index];
    uint32_t query_id = first->query_id;
    size_t end = i + 1;
    while (end < refs->len) {
      const SimilarityRecordBin *record = &g_records.items[refs->items[end].record_index];
      if (record->query_id != query_id) break;
      end++;
    }
    if ((size_t)query_id < query_count) {
      ranges[query_id].start = i;
      ranges[query_id].end = end;
    }
    i = end;
  }
  return ranges;
}

static bool load_query_ranges_file(const char *path, size_t query_count, size_t ref_count, QueryRange **ranges_out) {
  size_t size = 0;
  QueryRangeBin *mapped = (QueryRangeBin *)map_readonly_file(path, &size, false);
  size_t range_count = 0;
  QueryRange *ranges = NULL;
  if (!mapped && size == 0) return false;
  if (size % sizeof(QueryRangeBin) != 0) {
    if (mapped) munmap(mapped, size);
    return false;
  }
  range_count = size / sizeof(QueryRangeBin);
  ranges = (QueryRange *)xmalloc((query_count ? query_count : 1) * sizeof(QueryRange));
  for (size_t i = 0; i < query_count; i++) {
    ranges[i].start = ref_count;
    ranges[i].end = ref_count;
  }
  for (size_t i = 0; i < query_count && i < range_count; i++) {
    if (mapped[i].start > (uint64_t)ref_count || mapped[i].end > (uint64_t)ref_count || mapped[i].start > mapped[i].end) {
      munmap(mapped, size);
      free(ranges);
      die("Invalid query range index");
    }
    ranges[i].start = (size_t)mapped[i].start;
    ranges[i].end = (size_t)mapped[i].end;
  }
  munmap(mapped, size);
  *ranges_out = ranges;
  return true;
}

static QueryRange *load_or_build_query_ranges_named(const char *binary_path, RefVec *refs, size_t query_count, const char *file_name) {
  char path[4096];
  QueryRange *ranges = NULL;
  build_compiled_path(path, sizeof(path), binary_path, file_name);
  if (load_query_ranges_file(path, query_count, refs->len, &ranges)) {
    fprintf(stderr, "[indexed_orthologs] loaded prebuilt ranges: %s\n", file_name);
    return ranges;
  }
  fprintf(stderr, "[indexed_orthologs] building query-subject ranges in-process\n");
  return build_query_ranges(refs, query_count);
}

static QueryRange *load_or_build_query_ranges(const char *binary_path, RefVec *refs, size_t query_count) {
  return load_or_build_query_ranges_named(binary_path, refs, query_count, "ranges.query_subject.bin");
}

static GroupVec build_query_taxon_groups(RefVec *sorted_refs) {
  GroupVec groups = {0};
  size_t i = 0;
  while (i < sorted_refs->len) {
    const SimilarityRecordBin *first = &g_records.items[sorted_refs->items[i].record_index];
    uint32_t query_id = first->query_id;
    uint32_t subject_taxon_id = first->subject_taxon_id;
    size_t start = i;
    size_t end = i;
    int32_t best_evalue_exp = 0;
    float best_evalue_mant = 0.0f;
    bool have_best = false;
    while (end < sorted_refs->len) {
      const SimilarityRecordBin *record = &g_records.items[sorted_refs->items[end].record_index];
      if (record->query_id != query_id || record->subject_taxon_id != subject_taxon_id) break;
      if (record->query_taxon_id != record->subject_taxon_id && !have_best) {
        best_evalue_exp = record->evalue_exp;
        best_evalue_mant = record->evalue_mant;
        have_best = true;
      }
      end++;
    }
    QueryTaxonGroup group;
    group.query_id = query_id;
    group.subject_taxon_id = subject_taxon_id;
    group.start = start;
    group.end = end;
    group.best_evalue_exp = have_best ? best_evalue_exp : INT32_MAX;
    group.best_evalue_mant = have_best ? best_evalue_mant : 0.0f;
    push_group(&groups, group);
    i = end;
  }
  return groups;
}

static bool load_query_taxon_groups_file(const char *path, size_t ref_count, GroupVec *groups) {
  size_t size = 0;
  void *mapped = map_readonly_file(path, &size, false);
  if (!mapped && size == 0) return false;
  if (sizeof(QueryTaxonGroup) != sizeof(QueryTaxonGroupBin) || size % sizeof(QueryTaxonGroupBin) != 0) {
    if (mapped) munmap(mapped, size);
    return false;
  }
  groups->len = size / sizeof(QueryTaxonGroupBin);
  groups->cap = groups->len;
  groups->items = (QueryTaxonGroup *)mapped;
  groups->mapped = true;
  for (size_t i = 0; i < groups->len; i++) {
    if (groups->items[i].start > groups->items[i].end || groups->items[i].end > ref_count) {
      release_group_vec(groups);
      die("Invalid query-taxon group index");
    }
  }
  return true;
}

static GroupVec load_or_build_query_taxon_groups(const char *binary_path, RefVec *sorted_refs) {
  char path[4096];
  GroupVec groups = {0};
  build_compiled_path(path, sizeof(path), binary_path, "groups.query_taxon_best.bin");
  if (load_query_taxon_groups_file(path, sorted_refs->len, &groups)) {
    fprintf(stderr, "[indexed_orthologs] loaded prebuilt groups: groups.query_taxon_best.bin\n");
    return groups;
  }
  fprintf(stderr, "[indexed_orthologs] building query-taxon groups in-process\n");
  return build_query_taxon_groups(sorted_refs);
}

static QueryTaxonGroup *find_group(GroupVec *groups, uint32_t query_id, uint32_t subject_taxon_id) {
  size_t left = 0;
  size_t right = groups->len;
  while (left < right) {
    size_t mid = left + (right - left) / 2;
    QueryTaxonGroup *group = &groups->items[mid];
    if (group->query_id < query_id || (group->query_id == query_id && group->subject_taxon_id < subject_taxon_id)) {
      left = mid + 1;
    } else {
      right = mid;
    }
  }
  if (left < groups->len &&
      groups->items[left].query_id == query_id &&
      groups->items[left].subject_taxon_id == subject_taxon_id) {
    return &groups->items[left];
  }
  return NULL;
}

static BestHitGroup *find_best_hit(BestHitVec *vec, uint32_t query_id, uint32_t subject_taxon_id) {
  size_t left = 0;
  size_t right = vec->len;
  while (left < right) {
    size_t mid = left + (right - left) / 2;
    BestHitGroup *group = &vec->items[mid];
    if (group->query_id < query_id ||
        (group->query_id == query_id && group->subject_taxon_id < subject_taxon_id)) {
      left = mid + 1;
    } else {
      right = mid;
    }
  }
  if (left < vec->len &&
      vec->items[left].query_id == query_id &&
      vec->items[left].subject_taxon_id == subject_taxon_id) {
    return &vec->items[left];
  }
  return NULL;
}

static SimilarityRecordBin *find_record_by_query_subject(RefVec *refs, QueryRange *query_ranges, size_t query_count, uint32_t query_id, uint32_t subject_id) {
  if ((size_t)query_id >= query_count) return NULL;
  size_t left = query_ranges[query_id].start;
  size_t right = query_ranges[query_id].end;
  if (left == right) return NULL;
  while (left < right) {
    size_t mid = left + (right - left) / 2;
    SimilarityRecordBin *record = &g_records.items[refs->items[mid].record_index];
    if (record->subject_id < subject_id) {
      left = mid + 1;
    } else {
      right = mid;
    }
  }
  if (left < refs->len) {
    SimilarityRecordBin *record = &g_records.items[refs->items[left].record_index];
    if (record->query_id == query_id && record->subject_id == subject_id) return record;
  }
  return NULL;
}

static bool qualifies_as_best_hit(const SimilarityRecordBin *record, const QueryTaxonGroup *group) {
  if (group->best_evalue_exp == INT32_MAX) return false;
  if (record->evalue_mant < 0.01f) return true;
  return record->evalue_exp == group->best_evalue_exp && record->evalue_mant == group->best_evalue_mant;
}

static bool build_strict_best_hit_for_group(
    QueryTaxonGroup *group,
    RefVec *by_query_taxon,
    float percent_match_cutoff,
    float cutoff_mant,
    int32_t cutoff_exp,
    BestHitGroup *out) {
  bool have_best = false;
  out->query_id = group->query_id;
  out->query_taxon_id = 0;
  out->subject_taxon_id = group->subject_taxon_id;
  out->best_subject_id = 0;
  out->best_evalue_exp = 0;
  out->best_evalue_mant = 0.0f;
  out->unique_best = false;

  for (size_t pos = group->start; pos < group->end; pos++) {
    SimilarityRecordBin *record = &g_records.items[by_query_taxon->items[pos].record_index];
    if (record->query_taxon_id == record->subject_taxon_id) continue;
    if (!passes_thresholds(record, percent_match_cutoff, cutoff_mant, cutoff_exp)) continue;
    if (!have_best) {
      out->query_taxon_id = record->query_taxon_id;
      out->best_subject_id = record->subject_id;
      out->best_evalue_exp = record->evalue_exp;
      out->best_evalue_mant = record->evalue_mant;
      out->unique_best = true;
      have_best = true;
    } else if (record->evalue_exp == out->best_evalue_exp &&
               record->evalue_mant == out->best_evalue_mant &&
               record->subject_id != out->best_subject_id) {
      out->unique_best = false;
    }
  }
  return have_best;
}

static BestHitVec build_strict_best_hits(GroupVec *groups, RefVec *by_query_taxon, float percent_match_cutoff, float cutoff_mant, int32_t cutoff_exp) {
  BestHitVec best_hits = {0};
#ifdef _OPENMP
  int requested_threads = get_requested_thread_count();
  if (requested_threads > 1) {
    configure_openmp_threads(requested_threads);
  }
  int thread_count = omp_get_max_threads();
  if (thread_count < 1) thread_count = 1;
  BestHitVec *thread_hits = (BestHitVec *)calloc((size_t)thread_count, sizeof(BestHitVec));
  if (!thread_hits) die("Out of memory");
#pragma omp parallel
  {
    int thread_id = omp_get_thread_num();
    BestHitVec *local_hits = &thread_hits[thread_id];
#pragma omp for schedule(dynamic, 2048)
    for (size_t i = 0; i < groups->len; i++) {
      BestHitGroup hit;
      if (build_strict_best_hit_for_group(&groups->items[i], by_query_taxon, percent_match_cutoff, cutoff_mant, cutoff_exp, &hit)) {
        push_best_hit(local_hits, hit);
      }
    }
  }
  size_t total_hits = 0;
  for (int i = 0; i < thread_count; i++) total_hits += thread_hits[i].len;
  best_hits.items = (BestHitGroup *)xmalloc((total_hits ? total_hits : 1) * sizeof(BestHitGroup));
  best_hits.len = total_hits;
  best_hits.cap = total_hits;
  size_t offset = 0;
  for (int i = 0; i < thread_count; i++) {
    if (thread_hits[i].len) {
      memcpy(best_hits.items + offset, thread_hits[i].items, thread_hits[i].len * sizeof(BestHitGroup));
      offset += thread_hits[i].len;
    }
    free(thread_hits[i].items);
  }
  free(thread_hits);
#else
  for (size_t i = 0; i < groups->len; i++) {
    BestHitGroup hit;
    if (build_strict_best_hit_for_group(&groups->items[i], by_query_taxon, percent_match_cutoff, cutoff_mant, cutoff_exp, &hit)) {
      push_best_hit(&best_hits, hit);
    }
  }
#endif
  qsort(best_hits.items, best_hits.len, sizeof(BestHitGroup), cmp_best_hit_key);
  return best_hits;
}

static int is_strict_rbh_pair(BestHitVec *best_hits, StringVec *proteins, BestHitGroup *left, uint32_t shard_index, uint32_t shard_count) {
  BestHitGroup *right = NULL;
  if (shard_count > 1 && (left->query_id % shard_count) != shard_index) return 0;
  if (!left->unique_best) return 0;
  right = find_best_hit(best_hits, left->best_subject_id, left->query_taxon_id);
  if (!right || !right->unique_best) return 0;
  if (right->best_subject_id != left->query_id) return 0;
  if (strcmp(proteins->items[left->query_id], proteins->items[left->best_subject_id]) >= 0) return 0;
  return 1;
}

static TaxonPairAgg *get_taxon_pair_agg(TaxonPairAggVec *aggs, uint32_t taxon_a, uint32_t taxon_b) {
  uint32_t first = taxon_a < taxon_b ? taxon_a : taxon_b;
  uint32_t second = taxon_a < taxon_b ? taxon_b : taxon_a;
  for (size_t i = 0; i < aggs->len; i++) {
    if (aggs->items[i].taxon_a == first && aggs->items[i].taxon_b == second) return &aggs->items[i];
  }
  TaxonPairAgg agg;
  agg.taxon_a = first;
  agg.taxon_b = second;
  agg.sum = 0.0;
  agg.count = 0;
  push_taxon_pair_agg(aggs, agg);
  return &aggs->items[aggs->len - 1];
}

#ifdef _OPENMP
static size_t taxon_pair_index(uint32_t taxon_a, uint32_t taxon_b, size_t taxon_count) {
  uint32_t first = taxon_a < taxon_b ? taxon_a : taxon_b;
  uint32_t second = taxon_a < taxon_b ? taxon_b : taxon_a;
  return (size_t)first * taxon_count + (size_t)second;
}
#endif

static uint64_t *build_ref_membership_bitset(RefVec *refs, size_t record_count) {
  size_t word_count = (record_count + 63) / 64;
  uint64_t *words = (uint64_t *)calloc((word_count ? word_count : 1), sizeof(uint64_t));
  if (!words) die("Out of memory");
  for (size_t i = 0; i < refs->len; i++) {
    uint64_t idx = refs->items[i].record_index;
    if (idx >= (uint64_t)record_count) die("Invalid compact ref index");
    words[idx >> 6] |= (uint64_t)1 << (idx & 63);
  }
  return words;
}

static bool ref_membership_contains(uint64_t *words, uint64_t record_index) {
  return (words[record_index >> 6] & ((uint64_t)1 << (record_index & 63))) != 0;
}

static EdgeBuildResult build_ortholog_edges(GroupVec *groups, RefVec *by_query_taxon, RefVec *by_query_subject, QueryRange *query_subject_ranges, StringVec *proteins, float percent_match_cutoff, float cutoff_mant, int32_t cutoff_exp, uint32_t shard_index, uint32_t shard_count, bool raw_only) {
  EdgeBuildResult result = {0};
  EdgeVec edges = {0};
  uint64_t *candidate_refs = groups ? NULL : build_ref_membership_bitset(by_query_taxon, g_records.len);
#ifdef _OPENMP
  int requested_threads = get_requested_thread_count();
  if (requested_threads > 1) {
    configure_openmp_threads(requested_threads);
  }
  int thread_count = omp_get_max_threads();
  if (thread_count < 1) thread_count = 1;
  fprintf(stderr, "[indexed_orthologs] using OpenMP threads=%d\n", thread_count);
  EdgeVec *thread_edges = (EdgeVec *)calloc((size_t)thread_count, sizeof(EdgeVec));
  if (!thread_edges) die("Out of memory");
  uint64_t processed_items = 0;
  size_t work_count = groups ? groups->len : by_query_taxon->len;
  fprintf(stderr, "[indexed_orthologs] building orthologs from %s (%zu items)\n",
          groups ? "query-taxon groups" : "compact candidate refs", work_count);

#pragma omp parallel
  {
    int thread_id = omp_get_thread_num();
    EdgeVec *local_edges = &thread_edges[thread_id];

#pragma omp for schedule(dynamic, 1024)
    for (size_t i = 0; i < work_count; i++) {
      uint64_t current_groups = 0;
#pragma omp atomic capture
      current_groups = ++processed_items;
      if (current_groups % 500000ULL == 0) {
#pragma omp critical
        fprintf(stderr, "[indexed_orthologs] threads=%d processed %llu/%zu %s, %zu orthologs in thread %d so far\n",
                thread_count,
                (unsigned long long)current_groups,
                work_count,
                groups ? "query-taxon groups" : "candidate refs",
                local_edges->len,
                thread_id);
      }
      size_t start = i;
      size_t end = i + 1;
      QueryTaxonGroup *group = NULL;
      if (groups) {
        group = &groups->items[i];
        if (shard_count > 1 && (group->query_id % shard_count) != shard_index) continue;
        if (group->best_evalue_exp == INT32_MAX) continue;
        start = group->start;
        end = group->end;
      }
      for (size_t pos = start; pos < end; pos++) {
        SimilarityRecordBin *left = &g_records.items[by_query_taxon->items[pos].record_index];
        uint64_t right_index = 0;
        if (!passes_thresholds(left, percent_match_cutoff, cutoff_mant, cutoff_exp)) continue;
        if (group && !qualifies_as_best_hit(left, group)) continue;
        if (shard_count > 1 && !groups && (left->query_id % shard_count) != shard_index) continue;
        if (!protein_id_less(proteins, left->query_id, left->subject_id)) continue;

        SimilarityRecordBin *right = find_record_by_query_subject(by_query_subject, query_subject_ranges, proteins->len, left->subject_id, left->query_id);
        if (!right) continue;
        if (right->query_taxon_id == right->subject_taxon_id) continue;
        if (!passes_thresholds(right, percent_match_cutoff, cutoff_mant, cutoff_exp)) continue;

        if (groups) {
          QueryTaxonGroup *reverse_group = find_group(groups, right->query_id, right->subject_taxon_id);
          if (!reverse_group) continue;
          if (!qualifies_as_best_hit(right, reverse_group)) continue;
        } else {
          right_index = (uint64_t)(right - g_records.items);
          if (!ref_membership_contains(candidate_refs, right_index)) continue;
        }

        OrthologEdge edge;
        if (protein_id_less(proteins, left->query_id, left->subject_id)) {
          edge.seq_a = left->query_id;
          edge.seq_b = left->subject_id;
          edge.taxon_a = left->query_taxon_id;
          edge.taxon_b = left->subject_taxon_id;
        } else {
          edge.seq_a = left->subject_id;
          edge.seq_b = left->query_id;
          edge.taxon_a = left->subject_taxon_id;
          edge.taxon_b = left->query_taxon_id;
        }
        edge.unnormalized_score = score_from_records(left, right, 0.01);
        edge.normalized_score = 0.0;
        push_edge(local_edges, edge);
      }
    }
  }

  size_t total_edges = 0;
  for (int i = 0; i < thread_count; i++) {
    total_edges += thread_edges[i].len;
  }
  result.parts = thread_edges;
  result.part_count = thread_count;
  result.edge_count = total_edges;
  result.partitioned = true;
#else
  if (get_requested_thread_count() > 1) {
    fprintf(stderr, "[indexed_orthologs] requested %d threads, but this binary was built without OpenMP; falling back to single-threaded execution\n",
            get_requested_thread_count());
  }
  size_t work_count = groups ? groups->len : by_query_taxon->len;
  fprintf(stderr, "[indexed_orthologs] building orthologs from %s (%zu items)\n",
          groups ? "query-taxon groups" : "compact candidate refs", work_count);
  for (size_t i = 0; i < work_count; i++) {
    if (i > 0 && i % 50000 == 0) {
      fprintf(stderr, "[indexed_orthologs] shard %u/%u processed %zu/%zu %s, %zu orthologs so far\n",
              shard_index + 1, shard_count, i, work_count, groups ? "query-taxon groups" : "candidate refs", edges.len);
    }
    size_t start = i;
    size_t end = i + 1;
    QueryTaxonGroup *group = NULL;
    if (groups) {
      group = &groups->items[i];
      if (shard_count > 1 && (group->query_id % shard_count) != shard_index) continue;
      if (group->best_evalue_exp == INT32_MAX) continue;
      start = group->start;
      end = group->end;
    }
    for (size_t pos = start; pos < end; pos++) {
      SimilarityRecordBin *left = &g_records.items[by_query_taxon->items[pos].record_index];
      uint64_t right_index = 0;
      if (!passes_thresholds(left, percent_match_cutoff, cutoff_mant, cutoff_exp)) continue;
      if (group && !qualifies_as_best_hit(left, group)) continue;
      if (shard_count > 1 && !groups && (left->query_id % shard_count) != shard_index) continue;
      if (!protein_id_less(proteins, left->query_id, left->subject_id)) continue;

      SimilarityRecordBin *right = find_record_by_query_subject(by_query_subject, query_subject_ranges, proteins->len, left->subject_id, left->query_id);
      if (!right) continue;
      if (right->query_taxon_id == right->subject_taxon_id) continue;
      if (!passes_thresholds(right, percent_match_cutoff, cutoff_mant, cutoff_exp)) continue;

      if (groups) {
        QueryTaxonGroup *reverse_group = find_group(groups, right->query_id, right->subject_taxon_id);
        if (!reverse_group) continue;
        if (!qualifies_as_best_hit(right, reverse_group)) continue;
      } else {
        right_index = (uint64_t)(right - g_records.items);
        if (!ref_membership_contains(candidate_refs, right_index)) continue;
      }

      OrthologEdge edge;
      if (protein_id_less(proteins, left->query_id, left->subject_id)) {
        edge.seq_a = left->query_id;
        edge.seq_b = left->subject_id;
        edge.taxon_a = left->query_taxon_id;
        edge.taxon_b = left->subject_taxon_id;
      } else {
        edge.seq_a = left->subject_id;
        edge.seq_b = left->query_id;
        edge.taxon_a = left->subject_taxon_id;
        edge.taxon_b = left->query_taxon_id;
      }
      edge.unnormalized_score = score_from_records(left, right, 0.01);
      edge.normalized_score = 0.0;
      push_edge(&edges, edge);
    }
  }
#endif
  free(candidate_refs);

  if (!raw_only) {
    uint32_t max_taxon = 0;
    if (result.partitioned) {
      for (int part = 0; part < result.part_count; part++) {
        for (size_t i = 0; i < result.parts[part].len; i++) {
          if (result.parts[part].items[i].taxon_a > max_taxon) max_taxon = result.parts[part].items[i].taxon_a;
          if (result.parts[part].items[i].taxon_b > max_taxon) max_taxon = result.parts[part].items[i].taxon_b;
        }
      }
    } else {
      for (size_t i = 0; i < edges.len; i++) {
        if (edges.items[i].taxon_a > max_taxon) max_taxon = edges.items[i].taxon_a;
        if (edges.items[i].taxon_b > max_taxon) max_taxon = edges.items[i].taxon_b;
      }
    }
#ifdef _OPENMP
    int requested_threads = get_requested_thread_count();
    if (requested_threads > 1 && result.partitioned && result.edge_count > 0) {
      configure_openmp_threads(requested_threads);
      {
        int thread_count = omp_get_max_threads();
        size_t taxon_count = (size_t)max_taxon + 1;
        size_t pair_count = taxon_count * taxon_count;
        double *local_sums = (double *)calloc((size_t)thread_count * pair_count, sizeof(double));
        uint64_t *local_counts = (uint64_t *)calloc((size_t)thread_count * pair_count, sizeof(uint64_t));
        double *global_sums = (double *)calloc(pair_count, sizeof(double));
        uint64_t *global_counts = (uint64_t *)calloc(pair_count, sizeof(uint64_t));
        if (!local_sums || !local_counts || !global_sums || !global_counts) die("Out of memory");
#pragma omp parallel
        {
          int thread_id = omp_get_thread_num();
          double *thread_sums = local_sums + ((size_t)thread_id * pair_count);
          uint64_t *thread_counts = local_counts + ((size_t)thread_id * pair_count);
#pragma omp for schedule(dynamic)
          for (int part = 0; part < result.part_count; part++) {
            EdgeVec *part_edges = &result.parts[part];
            for (size_t i = 0; i < part_edges->len; i++) {
              size_t idx = taxon_pair_index(part_edges->items[i].taxon_a, part_edges->items[i].taxon_b, taxon_count);
              thread_sums[idx] += part_edges->items[i].unnormalized_score;
              thread_counts[idx] += 1;
            }
          }
        }
        for (int thread_id = 0; thread_id < thread_count; thread_id++) {
          double *thread_sums = local_sums + ((size_t)thread_id * pair_count);
          uint64_t *thread_counts = local_counts + ((size_t)thread_id * pair_count);
          for (size_t idx = 0; idx < pair_count; idx++) {
            global_sums[idx] += thread_sums[idx];
            global_counts[idx] += thread_counts[idx];
          }
        }
#pragma omp parallel for schedule(dynamic)
        for (int part = 0; part < result.part_count; part++) {
          EdgeVec *part_edges = &result.parts[part];
          for (size_t i = 0; i < part_edges->len; i++) {
            size_t idx = taxon_pair_index(part_edges->items[i].taxon_a, part_edges->items[i].taxon_b, taxon_count);
            part_edges->items[i].normalized_score = part_edges->items[i].unnormalized_score / (global_sums[idx] / (double)global_counts[idx]);
          }
        }
        free(local_sums);
        free(local_counts);
        free(global_sums);
        free(global_counts);
      }
    } else if (requested_threads > 1 && edges.len > 0) {
      configure_openmp_threads(requested_threads);
      {
        int thread_count = omp_get_max_threads();
        size_t taxon_count = (size_t)max_taxon + 1;
        size_t pair_count = taxon_count * taxon_count;
        double *local_sums = (double *)calloc((size_t)thread_count * pair_count, sizeof(double));
        uint64_t *local_counts = (uint64_t *)calloc((size_t)thread_count * pair_count, sizeof(uint64_t));
        double *global_sums = (double *)calloc(pair_count, sizeof(double));
        uint64_t *global_counts = (uint64_t *)calloc(pair_count, sizeof(uint64_t));
        if (!local_sums || !local_counts || !global_sums || !global_counts) die("Out of memory");
#pragma omp parallel
        {
          int thread_id = omp_get_thread_num();
          double *thread_sums = local_sums + ((size_t)thread_id * pair_count);
          uint64_t *thread_counts = local_counts + ((size_t)thread_id * pair_count);
#pragma omp for schedule(static)
          for (size_t i = 0; i < edges.len; i++) {
            size_t idx = taxon_pair_index(edges.items[i].taxon_a, edges.items[i].taxon_b, taxon_count);
            thread_sums[idx] += edges.items[i].unnormalized_score;
            thread_counts[idx] += 1;
          }
        }
        for (int thread_id = 0; thread_id < thread_count; thread_id++) {
          double *thread_sums = local_sums + ((size_t)thread_id * pair_count);
          uint64_t *thread_counts = local_counts + ((size_t)thread_id * pair_count);
          for (size_t idx = 0; idx < pair_count; idx++) {
            global_sums[idx] += thread_sums[idx];
            global_counts[idx] += thread_counts[idx];
          }
        }
#pragma omp parallel for schedule(static)
        for (size_t i = 0; i < edges.len; i++) {
          size_t idx = taxon_pair_index(edges.items[i].taxon_a, edges.items[i].taxon_b, taxon_count);
          edges.items[i].normalized_score = edges.items[i].unnormalized_score / (global_sums[idx] / (double)global_counts[idx]);
        }
        free(local_sums);
        free(local_counts);
        free(global_sums);
        free(global_counts);
      }
    } else
#endif
    {
      TaxonPairAggVec aggs = {0};
      if (result.partitioned) {
        for (int part = 0; part < result.part_count; part++) {
          for (size_t i = 0; i < result.parts[part].len; i++) {
            TaxonPairAgg *agg = get_taxon_pair_agg(&aggs, result.parts[part].items[i].taxon_a, result.parts[part].items[i].taxon_b);
            agg->sum += result.parts[part].items[i].unnormalized_score;
            agg->count += 1;
          }
        }
        for (int part = 0; part < result.part_count; part++) {
          for (size_t i = 0; i < result.parts[part].len; i++) {
            TaxonPairAgg *agg = get_taxon_pair_agg(&aggs, result.parts[part].items[i].taxon_a, result.parts[part].items[i].taxon_b);
            result.parts[part].items[i].normalized_score = result.parts[part].items[i].unnormalized_score / (agg->sum / (double)agg->count);
          }
        }
      } else {
        for (size_t i = 0; i < edges.len; i++) {
          TaxonPairAgg *agg = get_taxon_pair_agg(&aggs, edges.items[i].taxon_a, edges.items[i].taxon_b);
          agg->sum += edges.items[i].unnormalized_score;
          agg->count += 1;
        }
        for (size_t i = 0; i < edges.len; i++) {
          TaxonPairAgg *agg = get_taxon_pair_agg(&aggs, edges.items[i].taxon_a, edges.items[i].taxon_b);
          edges.items[i].normalized_score = edges.items[i].unnormalized_score / (agg->sum / (double)agg->count);
        }
      }
      free(aggs.items);
    }
    if (!result.partitioned) {
      sort_edges_bucketed(&edges, (size_t)max_taxon + 1);
    }
  }
  if (!result.partitioned) {
    result.edges = edges;
    result.edge_count = edges.len;
  }
  return result;
}

static double round_score(double score) {
  return floor(score * 1000.0 + 0.5) / 1000.0;
}

static void make_dir(const char *path) {
  char command[4096];
  snprintf(command, sizeof(command), "mkdir -p \"%s\"", path);
  if (system(command) != 0) die("Could not create output directory");
}

static void write_orthologs(const char *path, EdgeVec *edges, StringVec *proteins) {
  FILE *handle = fopen(path, "w");
  if (!handle) die("Could not open ortholog output");
  setvbuf(handle, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
  if (numeric_output_mode()) {
    for (size_t i = 0; i < edges->len; i++) {
      fprintf(handle, "%u\t%u\t%.3f\n",
              edges->items[i].seq_a,
              edges->items[i].seq_b,
              round_score(edges->items[i].normalized_score));
    }
  } else {
    for (size_t i = 0; i < edges->len; i++) {
      fprintf(handle, "%s\t%s\t%.3f\n",
              proteins->items[edges->items[i].seq_a],
              proteins->items[edges->items[i].seq_b],
              round_score(edges->items[i].normalized_score));
    }
  }
  fclose(handle);
}

static size_t write_rbh_range(FILE *handle, BestHitVec *best_hits, StringVec *proteins, size_t start, size_t end, uint32_t shard_index, uint32_t shard_count) {
  size_t pair_count = 0;
  for (size_t i = start; i < end; i++) {
    BestHitGroup *left = &best_hits->items[i];
    if (!is_strict_rbh_pair(best_hits, proteins, left, shard_index, shard_count)) continue;
    fprintf(handle, "%s\t%s\n", proteins->items[left->query_id], proteins->items[left->best_subject_id]);
    pair_count++;
  }
  return pair_count;
}

#ifdef _OPENMP
static void rbh_part_path(char *out, size_t out_size, const char *path, int thread_id) {
  if (snprintf(out, out_size, "%s.part.%03d", path, thread_id) >= (int)out_size) {
    die("RBH temporary path too long");
  }
}

static void append_file(FILE *target, const char *source_path) {
  FILE *source = fopen(source_path, "rb");
  char *buffer = NULL;
  size_t bytes_read = 0;
  if (!source) die("Could not open RBH temporary part");
  buffer = (char *)xmalloc(COPY_BUFFER_SIZE);
  while ((bytes_read = fread(buffer, 1, COPY_BUFFER_SIZE, source)) > 0) {
    if (fwrite(buffer, 1, bytes_read, target) != bytes_read) {
      fclose(source);
      free(buffer);
      die("Could not append RBH temporary part");
    }
  }
  if (ferror(source)) {
    fclose(source);
    free(buffer);
    die("Could not read RBH temporary part");
  }
  fclose(source);
  free(buffer);
}
#endif

static size_t write_strict_rbh(const char *path, BestHitVec *best_hits, StringVec *proteins, uint32_t shard_index, uint32_t shard_count) {
  size_t pair_count = 0;
#ifdef _OPENMP
  int requested_threads = get_requested_thread_count();
  if (requested_threads > 1 && best_hits->len > 0) {
    configure_openmp_threads(requested_threads);
    int thread_count = omp_get_max_threads();
    size_t *part_counts = NULL;
    if (thread_count < 1) thread_count = 1;
    part_counts = (size_t *)calloc((size_t)thread_count, sizeof(size_t));
    if (!part_counts) die("Out of memory");
    fprintf(stderr, "[indexed_orthologs] writing strict RBH output with OpenMP threads=%d\n", thread_count);
#pragma omp parallel
    {
      int thread_id = omp_get_thread_num();
      size_t start = ((size_t)thread_id * best_hits->len) / (size_t)thread_count;
      size_t end = ((size_t)(thread_id + 1) * best_hits->len) / (size_t)thread_count;
      char part_path[4096];
      FILE *part = NULL;
      rbh_part_path(part_path, sizeof(part_path), path, thread_id);
      part = fopen(part_path, "w");
      if (!part) die("Could not open RBH temporary part");
      setvbuf(part, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
      part_counts[thread_id] = write_rbh_range(part, best_hits, proteins, start, end, shard_index, shard_count);
      fclose(part);
    }
    {
      FILE *handle = fopen(path, "wb");
      if (!handle) die("Could not open RBH output");
      setvbuf(handle, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
      for (int thread_id = 0; thread_id < thread_count; thread_id++) {
        char part_path[4096];
        rbh_part_path(part_path, sizeof(part_path), path, thread_id);
        append_file(handle, part_path);
        remove(part_path);
        pair_count += part_counts[thread_id];
      }
      fclose(handle);
    }
    free(part_counts);
    return pair_count;
  }
#endif
  {
    FILE *handle = fopen(path, "w");
    if (!handle) die("Could not open RBH output");
    setvbuf(handle, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
    pair_count = write_rbh_range(handle, best_hits, proteins, 0, best_hits->len, shard_index, shard_count);
    fclose(handle);
    return pair_count;
  }
}

static void write_orthologs_result(const char *path, EdgeBuildResult *result, StringVec *proteins) {
  if (!result->partitioned) {
    write_orthologs(path, &result->edges, proteins);
    return;
  }

  FILE *handle = fopen(path, "w");
  if (!handle) die("Could not open ortholog output");
  setvbuf(handle, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
  if (result->edge_count == 0) {
    fclose(handle);
    return;
  }

  uint32_t max_taxon = 0;
  for (int part = 0; part < result->part_count; part++) {
    for (size_t i = 0; i < result->parts[part].len; i++) {
      if (result->parts[part].items[i].taxon_a > max_taxon) max_taxon = result->parts[part].items[i].taxon_a;
      if (result->parts[part].items[i].taxon_b > max_taxon) max_taxon = result->parts[part].items[i].taxon_b;
    }
  }
  size_t taxon_count = (size_t)max_taxon + 1;
  if (taxon_count == 0 || taxon_count > SIZE_MAX / taxon_count) die("Too many taxa for bucketed edge write");
  size_t bucket_count = taxon_count * taxon_count;
  fprintf(stderr, "[indexed_orthologs] bucket-writing %zu edges across %zu taxon-pair buckets\n", result->edge_count, bucket_count);
  double stage_start = now_seconds();

  size_t *counts = (size_t *)xmalloc((size_t)result->part_count * bucket_count * sizeof(size_t));
  size_t *offsets = (size_t *)xmalloc((size_t)result->part_count * bucket_count * sizeof(size_t));
  for (int part = 0; part < result->part_count; part++) {
    bucket_sort_edges_with_ranges(
        &result->parts[part],
        taxon_count,
        counts + ((size_t)part * bucket_count),
        offsets + ((size_t)part * bucket_count));
  }

  size_t max_bucket_edges = 0;
  for (size_t bucket = 0; bucket < bucket_count; bucket++) {
    size_t bucket_edges = 0;
    for (int part = 0; part < result->part_count; part++) {
      bucket_edges += counts[((size_t)part * bucket_count) + bucket];
    }
    if (bucket_edges > max_bucket_edges) max_bucket_edges = bucket_edges;
  }

  OrthologEdge *bucket_edges = (OrthologEdge *)xmalloc((max_bucket_edges ? max_bucket_edges : 1) * sizeof(OrthologEdge));
  for (size_t bucket = 0; bucket < bucket_count; bucket++) {
    size_t out = 0;
    for (int part = 0; part < result->part_count; part++) {
      size_t idx = ((size_t)part * bucket_count) + bucket;
      size_t count = counts[idx];
      if (count == 0) continue;
      memcpy(bucket_edges + out, result->parts[part].items + offsets[idx], count * sizeof(OrthologEdge));
      out += count;
    }
    if (out == 0) continue;
    if (out > 1) qsort(bucket_edges, out, sizeof(OrthologEdge), cmp_edge_output);
    if (numeric_output_mode()) {
      for (size_t i = 0; i < out; i++) {
        fprintf(handle, "%u\t%u\t%.3f\n",
                bucket_edges[i].seq_a,
                bucket_edges[i].seq_b,
                round_score(bucket_edges[i].normalized_score));
      }
    } else {
      for (size_t i = 0; i < out; i++) {
        fprintf(handle, "%s\t%s\t%.3f\n",
                proteins->items[bucket_edges[i].seq_a],
                proteins->items[bucket_edges[i].seq_b],
                round_score(bucket_edges[i].normalized_score));
      }
    }
  }
  free(bucket_edges);
  free(counts);
  free(offsets);
  fclose(handle);
  fprintf(stderr, "[indexed_orthologs] bucketed edge write complete in %.2fs\n", now_seconds() - stage_start);
}

static void write_ortholog_graph_bin(const char *path, EdgeBuildResult *result) {
  FILE *handle = fopen(path, "wb");
  if (!handle) die("Could not open ortholog graph output");
  setvbuf(handle, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
  if (!result->partitioned) {
    for (size_t i = 0; i < result->edges.len; i++) {
      PairEdgeBin edge;
      edge.seq_a = result->edges.items[i].seq_a;
      edge.seq_b = result->edges.items[i].seq_b;
      if (fwrite(&edge, sizeof(edge), 1, handle) != 1) die("Could not write ortholog graph output");
    }
    fclose(handle);
    return;
  }
  for (int part = 0; part < result->part_count; part++) {
    EdgeVec *edges = &result->parts[part];
    for (size_t i = 0; i < edges->len; i++) {
      PairEdgeBin edge;
      edge.seq_a = edges->items[i].seq_a;
      edge.seq_b = edges->items[i].seq_b;
      if (fwrite(&edge, sizeof(edge), 1, handle) != 1) die("Could not write ortholog graph output");
    }
  }
  fclose(handle);
}

static void write_orthologs_raw(const char *path, EdgeVec *edges, StringVec *proteins, StringVec *taxa) {
  FILE *handle = fopen(path, "w");
  if (!handle) die("Could not open ortholog raw output");
  setvbuf(handle, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
  for (size_t i = 0; i < edges->len; i++) {
    fprintf(handle, "%s\t%s\t%s\t%s\t%.12f\n",
            proteins->items[edges->items[i].seq_a],
            proteins->items[edges->items[i].seq_b],
            taxa->items[edges->items[i].taxon_a],
            taxa->items[edges->items[i].taxon_b],
            edges->items[i].unnormalized_score);
  }
  fclose(handle);
}

static void write_orthologs_raw_result(const char *path, EdgeBuildResult *result, StringVec *proteins, StringVec *taxa) {
  if (!result->partitioned) {
    write_orthologs_raw(path, &result->edges, proteins, taxa);
    return;
  }
  FILE *handle = fopen(path, "w");
  if (!handle) die("Could not open ortholog raw output");
  setvbuf(handle, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
  for (int part = 0; part < result->part_count; part++) {
    EdgeVec *edges = &result->parts[part];
    for (size_t i = 0; i < edges->len; i++) {
      fprintf(handle, "%s\t%s\t%s\t%s\t%.12f\n",
              proteins->items[edges->items[i].seq_a],
              proteins->items[edges->items[i].seq_b],
              taxa->items[edges->items[i].taxon_a],
              taxa->items[edges->items[i].taxon_b],
              edges->items[i].unnormalized_score);
    }
  }
  fclose(handle);
}

static void write_summary(FILE *handle, size_t record_count, size_t group_count, size_t edge_count, size_t rbh_pair_count, size_t protein_count, size_t taxon_count) {
  fprintf(handle, "records\t%zu\n", record_count);
  fprintf(handle, "query_taxon_groups\t%zu\n", group_count);
  fprintf(handle, "ortholog_edges\t%zu\n", edge_count);
  fprintf(handle, "rbh_pairs\t%zu\n", rbh_pair_count);
  fprintf(handle, "proteins\t%zu\n", protein_count);
  fprintf(handle, "taxa\t%zu\n", taxon_count);
}

static void free_strings(StringVec *values) {
  if (!values->items) return;
  for (size_t i = 0; i < values->len; i++) free(values->items[i]);
  free(values->items);
}

static void usage(void) {
  fprintf(stderr, "usage: indexed_orthologs similarities.bin proteins.tsv taxa.tsv out_dir percent_match_cutoff evalue_cutoff_mant evalue_cutoff_exp [shard_index shard_count]\n");
}

int main(int argc, char **argv) {
  if (argc != 8 && argc != 10) {
    usage();
    return 1;
  }
  double total_start = now_seconds();
  double stage_start = 0.0;

  const char *binary_path = argv[1];
  const char *proteins_path = argv[2];
  const char *taxa_path = argv[3];
  const char *out_dir = argv[4];
  float percent_match_cutoff = (float)atof(argv[5]);
  float cutoff_mant = (float)atof(argv[6]);
  int32_t cutoff_exp = (int32_t)atoi(argv[7]);
  uint32_t shard_index = 0;
  uint32_t shard_count = 1;
  if (argc == 10) {
    shard_index = (uint32_t)atoi(argv[8]);
    shard_count = (uint32_t)atoi(argv[9]);
    if (shard_count == 0 || shard_index >= shard_count) die("Invalid shard arguments");
  }

  stage_start = now_seconds();
  g_records = read_binary_records(binary_path);
  fprintf(stderr, "[indexed_orthologs] loaded %zu similarity records in %.2fs\n", g_records.len, now_seconds() - stage_start);
  log_memory_status("after loading similarities");
  size_t record_count = g_records.len;
  stage_start = now_seconds();
  bool raw_only = raw_only_mode();
  bool skip_rbh_output = skip_rbh_output_mode();
  bool numeric_names_not_needed = numeric_output_mode() && skip_rbh_output && !raw_only;
  StringVec proteins = {0};
  StringVec taxa = {0};
  if (numeric_names_not_needed) {
    proteins.len = read_index_count(proteins_path);
    taxa.len = read_index_count(taxa_path);
  } else {
    proteins = read_index_values(proteins_path);
    taxa = read_index_values(taxa_path);
  }
  fprintf(stderr, "[indexed_orthologs] loaded %zu proteins and %zu taxa in %.2fs\n", proteins.len, taxa.len, now_seconds() - stage_start);
  size_t protein_count = proteins.len;
  size_t taxon_count = taxa.len;
  stage_start = now_seconds();
  RefVec by_query_taxon = load_or_build_refs(binary_path, g_records.len, "refs.query_taxon_best.bin", cmp_ref_query_taxon_best);
  RefVec by_query_subject = skip_rbh_output
      ? load_or_build_refs(binary_path, g_records.len, "refs.query_taxon_best.query_subject.bin", cmp_ref_query_subject)
      : load_or_build_refs(binary_path, g_records.len, "refs.query_subject.bin", cmp_ref_query_subject);
  fprintf(stderr, "[indexed_orthologs] loaded/built reference indexes in %.2fs\n", now_seconds() - stage_start);
  log_memory_status("after reference indexes");
  stage_start = now_seconds();
  QueryRange *query_subject_ranges = skip_rbh_output
      ? load_or_build_query_ranges_named(binary_path, &by_query_subject, proteins.len, "ranges.query_taxon_best.query_subject.bin")
      : load_or_build_query_ranges(binary_path, &by_query_subject, proteins.len);
  fprintf(stderr, "[indexed_orthologs] loaded/built query-subject lookup ranges in %.2fs\n", now_seconds() - stage_start);
  stage_start = now_seconds();
  GroupVec groups = {0};
  if (skip_rbh_output) {
    fprintf(stderr, "[indexed_orthologs] skipped query-taxon group load for compact streamed-MCL mode\n");
  } else {
    groups = load_or_build_query_taxon_groups(binary_path, &by_query_taxon);
    fprintf(stderr, "[indexed_orthologs] loaded/built %zu query-taxon groups in %.2fs\n", groups.len, now_seconds() - stage_start);
  }
  size_t group_count = groups.len;
  stage_start = now_seconds();
  EdgeBuildResult orthologs = build_ortholog_edges(skip_rbh_output ? NULL : &groups, &by_query_taxon, &by_query_subject, query_subject_ranges, &proteins, percent_match_cutoff, cutoff_mant, cutoff_exp, shard_index, shard_count, raw_only);
  fprintf(stderr, "[indexed_orthologs] built %zu ortholog edges in %.2fs\n", orthologs.edge_count, now_seconds() - stage_start);
  log_memory_status("after building ortholog edges");
  BestHitVec best_hits = {0};
  if (skip_rbh_output) {
    fprintf(stderr, "[indexed_orthologs] skipped strict best-hit/RBH build by request\n");
  } else {
    stage_start = now_seconds();
    best_hits = build_strict_best_hits(&groups, &by_query_taxon, percent_match_cutoff, cutoff_mant, cutoff_exp);
    fprintf(stderr, "[indexed_orthologs] built %zu strict best-hit buckets in %.2fs\n", best_hits.len, now_seconds() - stage_start);
  }
  release_group_vec(&groups);
  free(query_subject_ranges);
  release_ref_vec(&by_query_taxon);
  release_ref_vec(&by_query_subject);
  release_record_vec(&g_records);

  make_dir(out_dir);
  char orthologs_path[4096];
  char raw_path[4096];
  char rbh_path[4096];
  char graph_path[4096];
  char summary_path[4096];
  snprintf(orthologs_path, sizeof(orthologs_path), "%s/orthologs.indexed.txt", out_dir);
  snprintf(raw_path, sizeof(raw_path), "%s/orthologs.indexed.raw.tsv", out_dir);
  snprintf(rbh_path, sizeof(rbh_path), "%s/rbh_1to1.txt", out_dir);
  snprintf(graph_path, sizeof(graph_path), "%s/orthologs.indexed.graph.bin", out_dir);
  snprintf(summary_path, sizeof(summary_path), "%s/orthologs.indexed.summary.tsv", out_dir);
  stage_start = now_seconds();
  if (raw_only) {
    write_orthologs_raw_result(raw_path, &orthologs, &proteins, &taxa);
  } else {
    write_orthologs_result(orthologs_path, &orthologs, &proteins);
  }
  write_ortholog_graph_bin(graph_path, &orthologs);
  size_t rbh_pair_count = 0;
  if (skip_rbh_output) {
    fprintf(stderr, "[indexed_orthologs] skipped strict RBH output by request\n");
  } else {
    rbh_pair_count = write_strict_rbh(rbh_path, &best_hits, &proteins, shard_index, shard_count);
  }
  FILE *summary = fopen(summary_path, "w");
  if (!summary) die("Could not open summary output");
  write_summary(summary, record_count, group_count, orthologs.edge_count, rbh_pair_count, protein_count, taxon_count);
  fclose(summary);
  fprintf(stderr, "[indexed_orthologs] wrote outputs in %.2fs\n", now_seconds() - stage_start);
  log_memory_status("after writing outputs");

  free_edge_result(&orthologs);
  free(best_hits.items);
  free_strings(&proteins);
  free_strings(&taxa);
  fprintf(stderr, "[indexed_orthologs] complete in %.2fs\n", now_seconds() - total_start);
  return 0;
}
