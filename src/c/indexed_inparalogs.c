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
  size_t start;
  size_t end;
  uint64_t best_inter_record_index;
} QueryGroup;

typedef struct {
  uint32_t query_id;
  uint32_t reserved;
  uint64_t start;
  uint64_t end;
  uint64_t best_inter_record_index;
} QueryGroupBin;

typedef struct {
  uint32_t seq_a;
  uint32_t seq_b;
  uint32_t taxon_id;
  double unnormalized_score;
  double normalized_score;
} InparalogEdge;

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
  QueryGroup *items;
  size_t len;
  size_t cap;
  bool mapped;
} GroupVec;

typedef struct {
  InparalogEdge *items;
  size_t len;
  size_t cap;
} EdgeVec;

typedef struct {
  uint32_t taxon_id;
  double all_sum;
  uint32_t all_count;
  double orth_sum;
  uint32_t orth_count;
} TaxonAgg;

typedef struct {
  TaxonAgg *items;
  size_t len;
  size_t cap;
} TaxonAggVec;

typedef struct {
  char **items;
  size_t len;
  size_t cap;
} StringVec;

typedef struct {
  char *name;
  uint32_t index;
} NameIndex;

typedef struct {
  NameIndex *items;
  size_t len;
  size_t cap;
} NameIndexVec;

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
    munmap(groups->items, groups->len * sizeof(QueryGroup));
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

static void split_first_two_tab_fields(char *line, char **first, char **second) {
  char *tab = strchr(line, '\t');
  if (!tab) {
    *first = NULL;
    *second = NULL;
    return;
  }
  *tab = '\0';
  *first = line;
  *second = tab + 1;
  char *end = *second;
  while (*end && *end != '\t' && *end != '\n' && *end != '\r') {
    end++;
  }
  *end = '\0';
}

static void push_group(GroupVec *vec, QueryGroup item) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 256;
    vec->items = (QueryGroup *)xrealloc(vec->items, vec->cap * sizeof(QueryGroup));
  }
  vec->items[vec->len++] = item;
}

static void push_edge(EdgeVec *vec, InparalogEdge item) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 256;
    vec->items = (InparalogEdge *)xrealloc(vec->items, vec->cap * sizeof(InparalogEdge));
  }
  vec->items[vec->len++] = item;
}

static void push_taxon_agg(TaxonAggVec *vec, TaxonAgg item) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 16;
    vec->items = (TaxonAgg *)xrealloc(vec->items, vec->cap * sizeof(TaxonAgg));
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
  {
    int threads = atoi(value);
    return threads > 0 ? threads : 1;
  }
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

static int cmp_name_index(const void *left, const void *right) {
  const NameIndex *a = (const NameIndex *)left;
  const NameIndex *b = (const NameIndex *)right;
  return strcmp(a->name, b->name);
}

static int cmp_ref_query_evalue(const void *left, const void *right) {
  const SimilarityRecordBin *a = &g_records.items[((const RecordRef *)left)->record_index];
  const SimilarityRecordBin *b = &g_records.items[((const RecordRef *)right)->record_index];
  if (a->query_id != b->query_id) return a->query_id < b->query_id ? -1 : 1;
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

static int cmp_edge_output(const void *left, const void *right) {
  const InparalogEdge *a = (const InparalogEdge *)left;
  const InparalogEdge *b = (const InparalogEdge *)right;
  if (a->taxon_id != b->taxon_id) return a->taxon_id < b->taxon_id ? -1 : 1;
  if (a->seq_a != b->seq_a) return a->seq_a < b->seq_a ? -1 : 1;
  if (a->seq_b != b->seq_b) return a->seq_b < b->seq_b ? -1 : 1;
  return 0;
}

static size_t inparalog_edge_bucket(const InparalogEdge *edge, size_t taxon_count) {
  (void)taxon_count;
  return (size_t)edge->taxon_id;
}

static void sort_edges_bucketed(EdgeVec *edges, size_t taxon_count) {
  if (edges->len < 2) return;
  double stage_start = now_seconds();
  if (taxon_count == 0) die("Too few taxa for bucketed edge sort");
  fprintf(stderr, "[indexed_inparalogs] bucket-sorting %zu edges across %zu taxon buckets\n", edges->len, taxon_count);
  size_t *counts = (size_t *)calloc(taxon_count, sizeof(size_t));
  size_t *offsets = (size_t *)calloc(taxon_count, sizeof(size_t));
  size_t *nexts = (size_t *)calloc(taxon_count, sizeof(size_t));
  if (!counts || !offsets || !nexts) die("Out of memory");

  for (size_t i = 0; i < edges->len; i++) {
    size_t bucket = inparalog_edge_bucket(&edges->items[i], taxon_count);
    if (bucket >= taxon_count) die("Invalid edge bucket");
    counts[bucket] += 1;
  }
  {
    size_t offset = 0;
    for (size_t bucket = 0; bucket < taxon_count; bucket++) {
      offsets[bucket] = offset;
      nexts[bucket] = offset;
      offset += counts[bucket];
    }
  }

  for (size_t bucket = 0; bucket < taxon_count; bucket++) {
    size_t end = offsets[bucket] + counts[bucket];
    size_t i = nexts[bucket];
    while (i < end) {
      size_t target = inparalog_edge_bucket(&edges->items[i], taxon_count);
      if (target == bucket) {
        i++;
        nexts[bucket] = i;
      } else {
        if (target >= taxon_count) die("Invalid bucketed edge partition");
        size_t target_end = offsets[target] + counts[target];
        if (nexts[target] >= target_end) die("Invalid bucketed edge partition");
        size_t swap_index = nexts[target]++;
        InparalogEdge tmp = edges->items[i];
        edges->items[i] = edges->items[swap_index];
        edges->items[swap_index] = tmp;
      }
    }
  }

#ifdef _OPENMP
  if (get_requested_thread_count() > 1) {
    configure_openmp_threads(get_requested_thread_count());
#pragma omp parallel for schedule(dynamic)
    for (long long bucket = 0; bucket < (long long)taxon_count; bucket++) {
      if (counts[(size_t)bucket] > 1) {
        qsort(edges->items + offsets[(size_t)bucket], counts[(size_t)bucket], sizeof(InparalogEdge), cmp_edge_output);
      }
    }
  } else
#endif
  {
    for (size_t bucket = 0; bucket < taxon_count; bucket++) {
      if (counts[bucket] > 1) {
        qsort(edges->items + offsets[bucket], counts[bucket], sizeof(InparalogEdge), cmp_edge_output);
      }
    }
  }

  free(counts);
  free(offsets);
  free(nexts);
  fprintf(stderr, "[indexed_inparalogs] bucketed edge sort complete in %.2fs\n", now_seconds() - stage_start);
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
    fprintf(stderr, "[indexed_inparalogs] loaded similarity stats and skipped similarity scan: zero_evalue_score_exp=%d\n", g_zero_evalue_score_exp);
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

static NameIndexVec build_name_index(StringVec *proteins) {
  NameIndexVec map = {0};
  map.len = proteins->len;
  map.cap = proteins->len;
  map.items = (NameIndex *)xmalloc(map.len * sizeof(NameIndex));
  for (size_t i = 0; i < proteins->len; i++) {
    map.items[i].name = proteins->items[i];
    map.items[i].index = (uint32_t)i;
  }
  qsort(map.items, map.len, sizeof(NameIndex), cmp_name_index);
  return map;
}

static int name_index_lookup(NameIndexVec *map, const char *name) {
  size_t left = 0;
  size_t right = map->len;
  while (left < right) {
    size_t mid = left + (right - left) / 2;
    int cmp = strcmp(map->items[mid].name, name);
    if (cmp < 0) left = mid + 1;
    else right = mid;
  }
  if (left < map->len && strcmp(map->items[left].name, name) == 0) return (int)map->items[left].index;
  return -1;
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
  if (load_ref_file(path, record_count, &refs)) {
    fprintf(stderr, "[indexed_inparalogs] loaded prebuilt refs: %s\n", file_name);
    return refs;
  }
  fprintf(stderr, "[indexed_inparalogs] building refs in-process: %s\n", file_name);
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

static QueryRange *load_or_build_query_ranges(const char *binary_path, RefVec *refs, size_t query_count) {
  char path[4096];
  QueryRange *ranges = NULL;
  build_compiled_path(path, sizeof(path), binary_path, "ranges.query_subject.bin");
  if (load_query_ranges_file(path, query_count, refs->len, &ranges)) {
    fprintf(stderr, "[indexed_inparalogs] loaded prebuilt ranges: ranges.query_subject.bin\n");
    return ranges;
  }
  fprintf(stderr, "[indexed_inparalogs] building query-subject ranges in-process\n");
  return build_query_ranges(refs, query_count);
}

static GroupVec build_query_groups(RefVec *by_query_evalue) {
  GroupVec groups = {0};
  size_t i = 0;
  while (i < by_query_evalue->len) {
    const SimilarityRecordBin *first = &g_records.items[by_query_evalue->items[i].record_index];
    uint32_t query_id = first->query_id;
    size_t start = i;
    size_t end = i;
    uint64_t best_inter_record_index = UINT64_MAX;
    while (end < by_query_evalue->len) {
      const SimilarityRecordBin *record = &g_records.items[by_query_evalue->items[end].record_index];
      if (record->query_id != query_id) break;
      if (record->query_taxon_id != record->subject_taxon_id && best_inter_record_index == UINT64_MAX) {
        best_inter_record_index = by_query_evalue->items[end].record_index;
      }
      end++;
    }
    QueryGroup group;
    group.query_id = query_id;
    group.start = start;
    group.end = end;
    group.best_inter_record_index = best_inter_record_index;
    push_group(&groups, group);
    i = end;
  }
  return groups;
}

static bool load_query_groups_file(const char *path, size_t ref_count, GroupVec *groups) {
  size_t size = 0;
  void *mapped = map_readonly_file(path, &size, false);
  if (!mapped && size == 0) return false;
  if (sizeof(QueryGroup) != sizeof(QueryGroupBin) || size % sizeof(QueryGroupBin) != 0) {
    if (mapped) munmap(mapped, size);
    return false;
  }
  groups->len = size / sizeof(QueryGroupBin);
  groups->cap = groups->len;
  groups->items = (QueryGroup *)mapped;
  groups->mapped = true;
  for (size_t i = 0; i < groups->len; i++) {
    if (groups->items[i].start > groups->items[i].end ||
        groups->items[i].end > ref_count ||
        (groups->items[i].best_inter_record_index != UINT64_MAX && groups->items[i].best_inter_record_index >= ref_count)) {
      release_group_vec(groups);
      die("Invalid query group index");
    }
  }
  return true;
}

static GroupVec load_or_build_query_groups(const char *binary_path, RefVec *by_query_evalue) {
  char path[4096];
  GroupVec groups = {0};
  build_compiled_path(path, sizeof(path), binary_path, "groups.query_evalue.bin");
  if (load_query_groups_file(path, by_query_evalue->len, &groups)) {
    fprintf(stderr, "[indexed_inparalogs] loaded prebuilt groups: groups.query_evalue.bin\n");
    return groups;
  }
  fprintf(stderr, "[indexed_inparalogs] building query groups in-process\n");
  return build_query_groups(by_query_evalue);
}

static QueryGroup **build_query_group_lookup(GroupVec *groups, size_t query_count) {
  QueryGroup **lookup = (QueryGroup **)calloc(query_count ? query_count : 1, sizeof(QueryGroup *));
  if (!lookup) die("Out of memory");
  for (size_t i = 0; i < groups->len; i++) {
    if ((size_t)groups->items[i].query_id < query_count) {
      lookup[groups->items[i].query_id] = &groups->items[i];
    }
  }
  return lookup;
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

static bool keep_intra_record(const SimilarityRecordBin *record, QueryGroup *group, float percent_match_cutoff, float cutoff_mant, int32_t cutoff_exp) {
  if (record->query_taxon_id != record->subject_taxon_id) return false;
  if (record->query_id == record->subject_id) return false;
  if (!passes_thresholds(record, percent_match_cutoff, cutoff_mant, cutoff_exp)) return false;
  if (!group || group->best_inter_record_index == UINT64_MAX) return true;

  const SimilarityRecordBin *best_inter = &g_records.items[group->best_inter_record_index];
  if (record->evalue_mant < 0.001f) return true;
  if (compare_evalue(record, best_inter) <= 0) return true;
  return false;
}

static bool should_stop_intra_query_scan(const SimilarityRecordBin *record, QueryGroup *group, float cutoff_mant, int32_t cutoff_exp) {
  if (!group || group->best_inter_record_index == UINT64_MAX) {
    return !passes_evalue_cutoff(record, cutoff_mant, cutoff_exp);
  }
  if (record->evalue_mant < 0.001f) return false;
  if (!passes_evalue_cutoff(record, cutoff_mant, cutoff_exp)) return true;
  return compare_evalue(record, &g_records.items[group->best_inter_record_index]) > 0;
}

static TaxonAgg *get_taxon_agg(TaxonAggVec *aggs, uint32_t taxon_id) {
  for (size_t i = 0; i < aggs->len; i++) {
    if (aggs->items[i].taxon_id == taxon_id) return &aggs->items[i];
  }
  TaxonAgg agg;
  agg.taxon_id = taxon_id;
  agg.all_sum = 0.0;
  agg.all_count = 0;
  agg.orth_sum = 0.0;
  agg.orth_count = 0;
  push_taxon_agg(aggs, agg);
  return &aggs->items[aggs->len - 1];
}

static bool has_bin_suffix(const char *path) {
  size_t len = strlen(path);
  const char *suffix = ".bin";
  size_t suffix_len = strlen(suffix);
  return len >= suffix_len && strcmp(path + len - suffix_len, suffix) == 0;
}

static bool *load_ortholog_id_mask_bin(const char *orthologs_path, size_t protein_count) {
  bool *mask = (bool *)calloc(protein_count, sizeof(bool));
  size_t size = 0;
  PairEdgeBin *edges = NULL;
  if (!mask) die("Out of memory");
  edges = (PairEdgeBin *)map_readonly_file(orthologs_path, &size, true);
  if (size % sizeof(PairEdgeBin) != 0) die("Ortholog graph file size is not aligned to edge size");
  for (size_t i = 0; i < size / sizeof(PairEdgeBin); i++) {
    if ((size_t)edges[i].seq_a >= protein_count || (size_t)edges[i].seq_b >= protein_count) {
      die("Ortholog graph protein index is out of range");
    }
    mask[edges[i].seq_a] = true;
    mask[edges[i].seq_b] = true;
  }
  if (edges) munmap(edges, size);
  return mask;
}

static bool *load_ortholog_id_mask(const char *orthologs_path, NameIndexVec *protein_map, size_t protein_count) {
  bool *mask = (bool *)calloc(protein_count, sizeof(bool));
  if (!mask) die("Out of memory");
  if (has_bin_suffix(orthologs_path)) {
    free(mask);
    return load_ortholog_id_mask_bin(orthologs_path, protein_count);
  }
  FILE *handle = fopen(orthologs_path, "r");
  if (!handle) die("Could not open orthologs file");
  char *line = NULL;
  size_t cap = 0;
  while (read_line_alloc(handle, &line, &cap)) {
    char *seq_a = NULL;
    char *seq_b = NULL;
    split_first_two_tab_fields(line, &seq_a, &seq_b);
    if (!seq_a || !seq_b) die("Invalid ortholog file");
    int a = name_index_lookup(protein_map, seq_a);
    int b = name_index_lookup(protein_map, seq_b);
    if (a < 0 || b < 0) die("Ortholog protein not found in proteins.tsv");
    if ((size_t)a >= protein_count || (size_t)b >= protein_count) die("Invalid protein index");
    mask[a] = true;
    mask[b] = true;
  }
  free(line);
  fclose(handle);
  return mask;
}

static EdgeVec build_inparalog_edges(GroupVec *groups, RefVec *by_query_evalue, RefVec *by_query_subject, QueryRange *query_subject_ranges, StringVec *proteins, bool *ortholog_mask, float percent_match_cutoff, float cutoff_mant, int32_t cutoff_exp, uint32_t shard_index, uint32_t shard_count, bool raw_only) {
  EdgeVec edges = {0};
  QueryGroup **group_lookup = build_query_group_lookup(groups, proteins->len);
#ifdef _OPENMP
  int requested_threads = get_requested_thread_count();
  if (requested_threads > 1) {
    omp_set_num_threads(requested_threads);
  }
  {
    int thread_count = omp_get_max_threads();
    if (thread_count < 1) thread_count = 1;
    fprintf(stderr, "[indexed_inparalogs] using OpenMP threads=%d\n", thread_count);
    EdgeVec *thread_edges = (EdgeVec *)calloc((size_t)thread_count, sizeof(EdgeVec));
    if (!thread_edges) die("Out of memory");
    uint64_t processed_groups = 0;

#pragma omp parallel
    {
      int thread_id = omp_get_thread_num();
      EdgeVec *local_edges = &thread_edges[thread_id];

#pragma omp for schedule(dynamic, 256)
      for (size_t group_index = 0; group_index < groups->len; group_index++) {
        QueryGroup *left_group = &groups->items[group_index];
        if (shard_count > 1 && (left_group->query_id % shard_count) != shard_index) continue;
        uint64_t current_groups = 0;
#pragma omp atomic capture
        current_groups = ++processed_groups;
        if (current_groups % 50000ULL == 0) {
#pragma omp critical
          fprintf(stderr, "[indexed_inparalogs] threads=%d processed %llu/%zu query groups, %zu inparalogs in thread %d so far\n",
                    thread_count,
                    (unsigned long long)current_groups,
                    groups->len,
                    local_edges->len,
                    thread_id);
        }
        for (size_t pos = left_group->start; pos < left_group->end; pos++) {
          SimilarityRecordBin *left = &g_records.items[by_query_evalue->items[pos].record_index];
          if (should_stop_intra_query_scan(left, left_group, cutoff_mant, cutoff_exp)) break;
          if (!keep_intra_record(left, left_group, percent_match_cutoff, cutoff_mant, cutoff_exp)) continue;
          if (!protein_id_less(proteins, left->query_id, left->subject_id)) continue;

          SimilarityRecordBin *right = find_record_by_query_subject(by_query_subject, query_subject_ranges, proteins->len, left->subject_id, left->query_id);
          if (!right) continue;
          {
            QueryGroup *right_group = (right->query_id < proteins->len) ? group_lookup[right->query_id] : NULL;
            if (!keep_intra_record(right, right_group, percent_match_cutoff, cutoff_mant, cutoff_exp)) continue;
          }

          {
            InparalogEdge edge;
            if (protein_id_less(proteins, left->query_id, left->subject_id)) {
              edge.seq_a = left->query_id;
              edge.seq_b = left->subject_id;
            } else {
              edge.seq_a = left->subject_id;
              edge.seq_b = left->query_id;
            }
            edge.taxon_id = left->query_taxon_id;
            edge.unnormalized_score = score_from_records(left, right, 0.01);
            edge.normalized_score = 0.0;
            push_edge(local_edges, edge);
          }
        }
      }
    }

    {
      size_t total_edges = 0;
      int i = 0;
      size_t offset = 0;
      for (i = 0; i < thread_count; i++) {
        total_edges += thread_edges[i].len;
      }
      edges.items = (InparalogEdge *)xmalloc((total_edges ? total_edges : 1) * sizeof(InparalogEdge));
      edges.len = total_edges;
      edges.cap = total_edges;
      for (i = 0; i < thread_count; i++) {
        if (thread_edges[i].len) {
          memcpy(edges.items + offset, thread_edges[i].items, thread_edges[i].len * sizeof(InparalogEdge));
          offset += thread_edges[i].len;
        }
        free(thread_edges[i].items);
      }
      free(thread_edges);
    }
  }
#else
  if (get_requested_thread_count() > 1) {
    fprintf(stderr, "[indexed_inparalogs] requested %d threads, but this binary was built without OpenMP; falling back to single-threaded execution\n",
            get_requested_thread_count());
  }
  for (size_t group_index = 0; group_index < groups->len; group_index++) {
    QueryGroup *left_group = &groups->items[group_index];
    if (shard_count > 1 && (left_group->query_id % shard_count) != shard_index) continue;
    if (group_index > 0 && group_index % 50000 == 0) {
      fprintf(stderr, "[indexed_inparalogs] shard %u/%u processed %zu/%zu query groups, %zu inparalogs so far\n",
              shard_index + 1, shard_count, group_index, groups->len, edges.len);
    }
    for (size_t pos = left_group->start; pos < left_group->end; pos++) {
      SimilarityRecordBin *left = &g_records.items[by_query_evalue->items[pos].record_index];
      if (should_stop_intra_query_scan(left, left_group, cutoff_mant, cutoff_exp)) break;
      if (!keep_intra_record(left, left_group, percent_match_cutoff, cutoff_mant, cutoff_exp)) continue;
      if (!protein_id_less(proteins, left->query_id, left->subject_id)) continue;

      SimilarityRecordBin *right = find_record_by_query_subject(by_query_subject, query_subject_ranges, proteins->len, left->subject_id, left->query_id);
      if (!right) continue;
      QueryGroup *right_group = (right->query_id < proteins->len) ? group_lookup[right->query_id] : NULL;
      if (!keep_intra_record(right, right_group, percent_match_cutoff, cutoff_mant, cutoff_exp)) continue;

      InparalogEdge edge;
      if (protein_id_less(proteins, left->query_id, left->subject_id)) {
        edge.seq_a = left->query_id;
        edge.seq_b = left->subject_id;
      } else {
        edge.seq_a = left->subject_id;
        edge.seq_b = left->query_id;
      }
      edge.taxon_id = left->query_taxon_id;
      edge.unnormalized_score = score_from_records(left, right, 0.01);
      edge.normalized_score = 0.0;
      push_edge(&edges, edge);
    }
  }
#endif

  if (!raw_only) {
    uint32_t max_taxon = 0;
    for (size_t i = 0; i < edges.len; i++) {
      if (edges.items[i].taxon_id > max_taxon) max_taxon = edges.items[i].taxon_id;
    }
#ifdef _OPENMP
    int requested_threads = get_requested_thread_count();
    if (requested_threads > 1 && edges.len > 0) {
      configure_openmp_threads(requested_threads);
      {
        int thread_count = omp_get_max_threads();
        size_t taxon_count = (size_t)max_taxon + 1;
        double *local_all_sums = (double *)calloc((size_t)thread_count * taxon_count, sizeof(double));
        uint64_t *local_all_counts = (uint64_t *)calloc((size_t)thread_count * taxon_count, sizeof(uint64_t));
        double *local_orth_sums = (double *)calloc((size_t)thread_count * taxon_count, sizeof(double));
        uint64_t *local_orth_counts = (uint64_t *)calloc((size_t)thread_count * taxon_count, sizeof(uint64_t));
        double *global_all_sums = (double *)calloc(taxon_count, sizeof(double));
        uint64_t *global_all_counts = (uint64_t *)calloc(taxon_count, sizeof(uint64_t));
        double *global_orth_sums = (double *)calloc(taxon_count, sizeof(double));
        uint64_t *global_orth_counts = (uint64_t *)calloc(taxon_count, sizeof(uint64_t));
        if (!local_all_sums || !local_all_counts || !local_orth_sums || !local_orth_counts ||
            !global_all_sums || !global_all_counts || !global_orth_sums || !global_orth_counts) die("Out of memory");
#pragma omp parallel
        {
          int thread_id = omp_get_thread_num();
          double *thread_all_sums = local_all_sums + ((size_t)thread_id * taxon_count);
          uint64_t *thread_all_counts = local_all_counts + ((size_t)thread_id * taxon_count);
          double *thread_orth_sums = local_orth_sums + ((size_t)thread_id * taxon_count);
          uint64_t *thread_orth_counts = local_orth_counts + ((size_t)thread_id * taxon_count);
#pragma omp for schedule(static)
          for (size_t i = 0; i < edges.len; i++) {
            size_t idx = (size_t)edges.items[i].taxon_id;
            thread_all_sums[idx] += edges.items[i].unnormalized_score;
            thread_all_counts[idx] += 1;
            if (ortholog_mask[edges.items[i].seq_a] || ortholog_mask[edges.items[i].seq_b]) {
              thread_orth_sums[idx] += edges.items[i].unnormalized_score;
              thread_orth_counts[idx] += 1;
            }
          }
        }
        for (int thread_id = 0; thread_id < thread_count; thread_id++) {
          double *thread_all_sums = local_all_sums + ((size_t)thread_id * taxon_count);
          uint64_t *thread_all_counts = local_all_counts + ((size_t)thread_id * taxon_count);
          double *thread_orth_sums = local_orth_sums + ((size_t)thread_id * taxon_count);
          uint64_t *thread_orth_counts = local_orth_counts + ((size_t)thread_id * taxon_count);
          for (size_t idx = 0; idx < taxon_count; idx++) {
            global_all_sums[idx] += thread_all_sums[idx];
            global_all_counts[idx] += thread_all_counts[idx];
            global_orth_sums[idx] += thread_orth_sums[idx];
            global_orth_counts[idx] += thread_orth_counts[idx];
          }
        }
#pragma omp parallel for schedule(static)
        for (size_t i = 0; i < edges.len; i++) {
          size_t idx = (size_t)edges.items[i].taxon_id;
          double avg = global_orth_counts[idx] ? (global_orth_sums[idx] / (double)global_orth_counts[idx]) :
                                                 (global_all_sums[idx] / (double)global_all_counts[idx]);
          edges.items[i].normalized_score = edges.items[i].unnormalized_score / avg;
        }
        free(local_all_sums);
        free(local_all_counts);
        free(local_orth_sums);
        free(local_orth_counts);
        free(global_all_sums);
        free(global_all_counts);
        free(global_orth_sums);
        free(global_orth_counts);
      }
    } else
#endif
    {
      TaxonAggVec aggs = {0};
      for (size_t i = 0; i < edges.len; i++) {
        TaxonAgg *agg = get_taxon_agg(&aggs, edges.items[i].taxon_id);
        agg->all_sum += edges.items[i].unnormalized_score;
        agg->all_count += 1;
        if (ortholog_mask[edges.items[i].seq_a] || ortholog_mask[edges.items[i].seq_b]) {
          agg->orth_sum += edges.items[i].unnormalized_score;
          agg->orth_count += 1;
        }
      }
      for (size_t i = 0; i < edges.len; i++) {
        TaxonAgg *agg = get_taxon_agg(&aggs, edges.items[i].taxon_id);
        double avg = agg->orth_count ? (agg->orth_sum / (double)agg->orth_count) : (agg->all_sum / (double)agg->all_count);
        edges.items[i].normalized_score = edges.items[i].unnormalized_score / avg;
      }
      free(aggs.items);
    }
    sort_edges_bucketed(&edges, (size_t)max_taxon + 1);
  }
  free(group_lookup);
  return edges;
}

static double round_score(double score) {
  return floor(score * 1000.0 + 0.5) / 1000.0;
}

static void make_dir(const char *path) {
  char command[4096];
  snprintf(command, sizeof(command), "mkdir -p \"%s\"", path);
  if (system(command) != 0) die("Could not create output directory");
}

static void write_inparalogs(const char *path, EdgeVec *edges, StringVec *proteins) {
  FILE *handle = fopen(path, "w");
  if (!handle) die("Could not open inparalog output");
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

static void write_inparalogs_graph_bin(const char *path, EdgeVec *edges) {
  FILE *handle = fopen(path, "wb");
  if (!handle) die("Could not open inparalog graph output");
  setvbuf(handle, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
  for (size_t i = 0; i < edges->len; i++) {
    PairEdgeBin edge;
    edge.seq_a = edges->items[i].seq_a;
    edge.seq_b = edges->items[i].seq_b;
    if (fwrite(&edge, sizeof(edge), 1, handle) != 1) die("Could not write inparalog graph output");
  }
  fclose(handle);
}

static void write_inparalogs_raw(const char *path, EdgeVec *edges, StringVec *proteins, StringVec *taxa) {
  FILE *handle = fopen(path, "w");
  if (!handle) die("Could not open inparalog raw output");
  setvbuf(handle, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
  for (size_t i = 0; i < edges->len; i++) {
    fprintf(handle, "%s\t%s\t%s\t%.12f\n",
            proteins->items[edges->items[i].seq_a],
            proteins->items[edges->items[i].seq_b],
            taxa->items[edges->items[i].taxon_id],
            edges->items[i].unnormalized_score);
  }
  fclose(handle);
}

static void write_summary(FILE *handle, size_t record_count, size_t query_group_count, size_t edge_count, size_t protein_count, size_t taxon_count) {
  fprintf(handle, "records\t%zu\n", record_count);
  fprintf(handle, "query_groups\t%zu\n", query_group_count);
  fprintf(handle, "inparalog_edges\t%zu\n", edge_count);
  fprintf(handle, "proteins\t%zu\n", protein_count);
  fprintf(handle, "taxa\t%zu\n", taxon_count);
}

static void free_strings(StringVec *values) {
  if (!values->items) return;
  for (size_t i = 0; i < values->len; i++) free(values->items[i]);
  free(values->items);
}

static void usage(void) {
  fprintf(stderr, "usage: indexed_inparalogs similarities.bin proteins.tsv taxa.tsv orthologs.txt out_dir percent_match_cutoff evalue_cutoff_mant evalue_cutoff_exp [shard_index shard_count]\n");
}

int main(int argc, char **argv) {
  if (argc != 9 && argc != 11) {
    usage();
    return 1;
  }
  double total_start = now_seconds();
  double stage_start = 0.0;

  const char *binary_path = argv[1];
  const char *proteins_path = argv[2];
  const char *taxa_path = argv[3];
  const char *orthologs_path = argv[4];
  const char *out_dir = argv[5];
  float percent_match_cutoff = (float)atof(argv[6]);
  float cutoff_mant = (float)atof(argv[7]);
  int32_t cutoff_exp = (int32_t)atoi(argv[8]);
  uint32_t shard_index = 0;
  uint32_t shard_count = 1;
  if (argc == 11) {
    shard_index = (uint32_t)atoi(argv[9]);
    shard_count = (uint32_t)atoi(argv[10]);
    if (shard_count == 0 || shard_index >= shard_count) die("Invalid shard arguments");
  }

  stage_start = now_seconds();
  g_records = read_binary_records(binary_path);
  fprintf(stderr, "[indexed_inparalogs] loaded %zu similarity records in %.2fs\n", g_records.len, now_seconds() - stage_start);
  size_t record_count = g_records.len;
  stage_start = now_seconds();
  bool raw_only = raw_only_mode();
  bool numeric_names_not_needed = numeric_output_mode() && !raw_only;
  StringVec proteins = {0};
  StringVec taxa = {0};
  if (numeric_names_not_needed) {
    proteins.len = read_index_count(proteins_path);
    taxa.len = read_index_count(taxa_path);
  } else {
    proteins = read_index_values(proteins_path);
    taxa = read_index_values(taxa_path);
  }
  fprintf(stderr, "[indexed_inparalogs] loaded %zu proteins and %zu taxa in %.2fs\n", proteins.len, taxa.len, now_seconds() - stage_start);
  size_t protein_count = proteins.len;
  size_t taxon_count = taxa.len;
  stage_start = now_seconds();
  RefVec by_query_evalue = load_or_build_refs(binary_path, g_records.len, "refs.query_evalue.bin", cmp_ref_query_evalue);
  fprintf(stderr, "[indexed_inparalogs] loaded/built query-evalue reference index in %.2fs\n", now_seconds() - stage_start);
  stage_start = now_seconds();
  GroupVec groups = load_or_build_query_groups(binary_path, &by_query_evalue);
  bool need_ortholog_name_index = !has_bin_suffix(orthologs_path);
  NameIndexVec protein_map = {0};
  if (need_ortholog_name_index) {
    protein_map = build_name_index(&proteins);
  }
  bool *ortholog_mask = load_ortholog_id_mask(orthologs_path, &protein_map, proteins.len);
  fprintf(stderr, "[indexed_inparalogs] built %zu query groups and ortholog mask in %.2fs\n", groups.len, now_seconds() - stage_start);
  size_t group_count = groups.len;
  stage_start = now_seconds();
  RefVec by_query_subject = load_or_build_refs(binary_path, g_records.len, "refs.query_subject.bin", cmp_ref_query_subject);
  fprintf(stderr, "[indexed_inparalogs] loaded/built query-subject reference index in %.2fs\n", now_seconds() - stage_start);
  stage_start = now_seconds();
  QueryRange *query_subject_ranges = load_or_build_query_ranges(binary_path, &by_query_subject, proteins.len);
  fprintf(stderr, "[indexed_inparalogs] loaded/built query-subject lookup ranges in %.2fs\n", now_seconds() - stage_start);
  stage_start = now_seconds();
  EdgeVec edges = build_inparalog_edges(&groups, &by_query_evalue, &by_query_subject, query_subject_ranges, &proteins, ortholog_mask, percent_match_cutoff, cutoff_mant, cutoff_exp, shard_index, shard_count, raw_only);
  fprintf(stderr, "[indexed_inparalogs] built %zu inparalog edges in %.2fs\n", edges.len, now_seconds() - stage_start);
  free(ortholog_mask);
  free(protein_map.items);
  release_group_vec(&groups);
  free(query_subject_ranges);
  release_ref_vec(&by_query_evalue);
  release_ref_vec(&by_query_subject);
  release_record_vec(&g_records);

  make_dir(out_dir);
  char out_path[4096];
  char raw_path[4096];
  char graph_path[4096];
  char summary_path[4096];
  snprintf(out_path, sizeof(out_path), "%s/inparalogs.indexed.txt", out_dir);
  snprintf(raw_path, sizeof(raw_path), "%s/inparalogs.indexed.raw.tsv", out_dir);
  snprintf(graph_path, sizeof(graph_path), "%s/inparalogs.indexed.graph.bin", out_dir);
  snprintf(summary_path, sizeof(summary_path), "%s/inparalogs.indexed.summary.tsv", out_dir);
  stage_start = now_seconds();
  if (raw_only) {
    write_inparalogs_raw(raw_path, &edges, &proteins, &taxa);
  } else {
    write_inparalogs(out_path, &edges, &proteins);
  }
  write_inparalogs_graph_bin(graph_path, &edges);
  FILE *summary = fopen(summary_path, "w");
  if (!summary) die("Could not open summary output");
  write_summary(summary, record_count, group_count, edges.len, protein_count, taxon_count);
  fclose(summary);
  fprintf(stderr, "[indexed_inparalogs] wrote outputs in %.2fs\n", now_seconds() - stage_start);

  free(edges.items);
  free_strings(&proteins);
  free_strings(&taxa);
  fprintf(stderr, "[indexed_inparalogs] complete in %.2fs\n", now_seconds() - total_start);
  return 0;
}
