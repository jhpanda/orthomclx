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
  uint32_t seq_a;
  uint32_t seq_b;
  uint32_t taxon_a;
  uint32_t taxon_b;
  double unnormalized_score;
  double normalized_score;
} CoorthologEdge;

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
  CoorthologEdge *items;
  size_t len;
  size_t cap;
} EdgeVec;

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

typedef struct {
  char *name;
  uint32_t index;
} NameIndex;

typedef struct {
  NameIndex *items;
  size_t len;
  size_t cap;
} NameIndexVec;

typedef struct {
  uint32_t *items;
  size_t len;
  size_t cap;
} UIntVec;

typedef struct {
  UIntVec *items;
  size_t len;
} NeighborGraph;

typedef struct {
  uint64_t *items;
  size_t len;
  size_t cap;
} PairSet;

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

static void push_edge(EdgeVec *vec, CoorthologEdge item) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 256;
    vec->items = (CoorthologEdge *)xrealloc(vec->items, vec->cap * sizeof(CoorthologEdge));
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

static void push_uint(UIntVec *vec, uint32_t value) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 8;
    vec->items = (uint32_t *)xrealloc(vec->items, vec->cap * sizeof(uint32_t));
  }
  vec->items[vec->len++] = value;
}

static uint64_t pair_key(uint32_t seq_a, uint32_t seq_b) {
  uint32_t first = seq_a < seq_b ? seq_a : seq_b;
  uint32_t second = seq_a < seq_b ? seq_b : seq_a;
  return ((uint64_t)first << 32) | (uint64_t)second;
}

static size_t next_power_of_two(size_t value) {
  size_t size = 1;
  while (size < value) size <<= 1;
  return size;
}

static void pair_set_init(PairSet *set, size_t expected_items) {
  set->cap = next_power_of_two(expected_items ? expected_items * 4 : 1024);
  set->len = 0;
  set->items = (uint64_t *)calloc(set->cap, sizeof(uint64_t));
  if (!set->items) die("Out of memory");
}

static bool pair_set_contains(const PairSet *set, uint64_t key) {
  size_t mask = set->cap - 1;
  size_t slot = (size_t)((key * 11400714819323198485ull) & mask);
  while (set->items[slot] != 0) {
    if (set->items[slot] == key) return true;
    slot = (slot + 1) & mask;
  }
  return false;
}

static void pair_set_grow(PairSet *set) {
  PairSet grown = {0};
  pair_set_init(&grown, set->cap);
  for (size_t i = 0; i < set->cap; i++) {
    uint64_t key = set->items[i];
    if (!key) continue;
    size_t mask = grown.cap - 1;
    size_t slot = (size_t)((key * 11400714819323198485ull) & mask);
    while (grown.items[slot] != 0) slot = (slot + 1) & mask;
    grown.items[slot] = key;
    grown.len += 1;
  }
  free(set->items);
  *set = grown;
}

static void pair_set_add(PairSet *set, uint64_t key) {
  if ((set->len + 1) * 10 >= set->cap * 7) pair_set_grow(set);
  size_t mask = set->cap - 1;
  size_t slot = (size_t)((key * 11400714819323198485ull) & mask);
  while (set->items[slot] != 0) {
    if (set->items[slot] == key) return;
    slot = (slot + 1) & mask;
  }
  set->items[slot] = key;
  set->len += 1;
}

static int cmp_name_index(const void *left, const void *right) {
  const NameIndex *a = (const NameIndex *)left;
  const NameIndex *b = (const NameIndex *)right;
  return strcmp(a->name, b->name);
}

static int cmp_ref_query_subject(const void *left, const void *right) {
  const SimilarityRecordBin *a = &g_records.items[((const RecordRef *)left)->record_index];
  const SimilarityRecordBin *b = &g_records.items[((const RecordRef *)right)->record_index];
  if (a->query_id != b->query_id) return a->query_id < b->query_id ? -1 : 1;
  if (a->subject_id != b->subject_id) return a->subject_id < b->subject_id ? -1 : 1;
  return 0;
}

static int cmp_edge_output(const void *left, const void *right) {
  const CoorthologEdge *a = (const CoorthologEdge *)left;
  const CoorthologEdge *b = (const CoorthologEdge *)right;
  if (a->taxon_a != b->taxon_a) return a->taxon_a < b->taxon_a ? -1 : 1;
  if (a->taxon_b != b->taxon_b) return a->taxon_b < b->taxon_b ? -1 : 1;
  if (a->seq_a != b->seq_a) return a->seq_a < b->seq_a ? -1 : 1;
  if (a->seq_b != b->seq_b) return a->seq_b < b->seq_b ? -1 : 1;
  return 0;
}

static size_t coortholog_edge_bucket(const CoorthologEdge *edge, size_t taxon_count) {
  return ((size_t)edge->taxon_a * taxon_count) + (size_t)edge->taxon_b;
}

static void sort_edges_bucketed(EdgeVec *edges, size_t taxon_count) {
  if (edges->len < 2) return;
  double stage_start = now_seconds();
  if (taxon_count == 0 || taxon_count > SIZE_MAX / taxon_count) die("Too many taxa for bucketed edge sort");
  size_t bucket_count = taxon_count * taxon_count;
  fprintf(stderr, "[indexed_coorthologs] bucket-sorting %zu edges across %zu taxon-pair buckets\n", edges->len, bucket_count);
  size_t *counts = (size_t *)calloc(bucket_count, sizeof(size_t));
  size_t *offsets = (size_t *)calloc(bucket_count, sizeof(size_t));
  size_t *nexts = (size_t *)calloc(bucket_count, sizeof(size_t));
  if (!counts || !offsets || !nexts) die("Out of memory");

  for (size_t i = 0; i < edges->len; i++) {
    size_t bucket = coortholog_edge_bucket(&edges->items[i], taxon_count);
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
      size_t target = coortholog_edge_bucket(&edges->items[i], taxon_count);
      if (target == bucket) {
        i++;
        nexts[bucket] = i;
      } else {
        if (target >= bucket_count) die("Invalid bucketed edge partition");
        size_t target_end = offsets[target] + counts[target];
        if (nexts[target] >= target_end) die("Invalid bucketed edge partition");
        size_t swap_index = nexts[target]++;
        CoorthologEdge tmp = edges->items[i];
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
        qsort(edges->items + offsets[(size_t)bucket], counts[(size_t)bucket], sizeof(CoorthologEdge), cmp_edge_output);
      }
    }
  } else
#endif
  {
    for (size_t bucket = 0; bucket < bucket_count; bucket++) {
      if (counts[bucket] > 1) {
        qsort(edges->items + offsets[bucket], counts[bucket], sizeof(CoorthologEdge), cmp_edge_output);
      }
    }
  }

  free(counts);
  free(offsets);
  free(nexts);
  fprintf(stderr, "[indexed_coorthologs] bucketed edge sort complete in %.2fs\n", now_seconds() - stage_start);
}

static int cmp_uint32(const void *left, const void *right) {
  uint32_t a = *(const uint32_t *)left;
  uint32_t b = *(const uint32_t *)right;
  if (a < b) return -1;
  if (a > b) return 1;
  return 0;
}

static void dedupe_sorted_edges(EdgeVec *edges) {
  if (edges->len == 0) return;
  size_t out = 1;
  for (size_t i = 1; i < edges->len; i++) {
    CoorthologEdge *prev = &edges->items[out - 1];
    CoorthologEdge *cur = &edges->items[i];
    if (prev->seq_a == cur->seq_a &&
        prev->seq_b == cur->seq_b &&
        prev->taxon_a == cur->taxon_a &&
        prev->taxon_b == cur->taxon_b) {
      continue;
    }
    edges->items[out++] = *cur;
  }
  edges->len = out;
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
    fprintf(stderr, "[indexed_coorthologs] loaded similarity stats and skipped similarity scan: zero_evalue_score_exp=%d\n", g_zero_evalue_score_exp);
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

static uint32_t *build_name_ranks_from_index(NameIndexVec *map, size_t protein_count) {
  uint32_t *ranks = (uint32_t *)xmalloc((protein_count ? protein_count : 1) * sizeof(uint32_t));
  for (size_t i = 0; i < map->len; i++) {
    if ((size_t)map->items[i].index >= protein_count) die("Invalid protein name index");
    ranks[map->items[i].index] = (uint32_t)i;
  }
  return ranks;
}

static RefVec build_sorted_refs(size_t record_count) {
  RefVec refs = {0};
  refs.items = (RecordRef *)xmalloc(record_count * sizeof(RecordRef));
  refs.len = record_count;
  refs.cap = record_count;
  for (size_t i = 0; i < record_count; i++) refs.items[i].record_index = (uint64_t)i;
  qsort(refs.items, refs.len, sizeof(RecordRef), cmp_ref_query_subject);
  return refs;
}

static RefVec load_or_build_refs(const char *binary_path, size_t record_count) {
  char path[4096];
  RefVec refs = {0};
  build_compiled_path(path, sizeof(path), binary_path, "refs.query_subject.bin");
  if (load_ref_file(path, record_count, &refs)) {
    fprintf(stderr, "[indexed_coorthologs] loaded prebuilt refs: refs.query_subject.bin\n");
    return refs;
  }
  fprintf(stderr, "[indexed_coorthologs] building refs in-process: refs.query_subject.bin\n");
  return build_sorted_refs(record_count);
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
    fprintf(stderr, "[indexed_coorthologs] loaded prebuilt ranges: ranges.query_subject.bin\n");
    return ranges;
  }
  fprintf(stderr, "[indexed_coorthologs] building query-subject ranges in-process\n");
  return build_query_ranges(refs, query_count);
}

static SimilarityRecordBin *find_record(RefVec *refs, QueryRange *query_ranges, size_t query_count, uint32_t query_id, uint32_t subject_id) {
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

static NeighborGraph init_neighbor_graph(size_t node_count) {
  NeighborGraph graph = {0};
  graph.items = (UIntVec *)calloc(node_count, sizeof(UIntVec));
  if (!graph.items) die("Out of memory");
  graph.len = node_count;
  return graph;
}

static void add_neighbor(NeighborGraph *graph, uint32_t node, uint32_t neighbor) {
  UIntVec *entry = &graph->items[node];
  for (size_t i = 0; i < entry->len; i++) {
    if (entry->items[i] == neighbor) return;
  }
  push_uint(entry, neighbor);
}

static UIntVec *find_neighbors(NeighborGraph *graph, uint32_t node) {
  if (node >= graph->len) return NULL;
  return &graph->items[node];
}

static bool has_bin_suffix(const char *path) {
  size_t len = strlen(path);
  const char *suffix = ".bin";
  size_t suffix_len = strlen(suffix);
  return len >= suffix_len && strcmp(path + len - suffix_len, suffix) == 0;
}

static void load_pair_graph_bin(const char *path, NeighborGraph *graph) {
  size_t size = 0;
  PairEdgeBin *edges = (PairEdgeBin *)map_readonly_file(path, &size, true);
  size_t edge_count = 0;
  size_t *write_offsets = NULL;
  if (size % sizeof(PairEdgeBin) != 0) die("Pair graph file size is not aligned to edge size");
  edge_count = size / sizeof(PairEdgeBin);
  for (size_t i = 0; i < edge_count; i++) {
    if ((size_t)edges[i].seq_a >= graph->len || (size_t)edges[i].seq_b >= graph->len) {
      die("Pair graph protein index is out of range");
    }
    graph->items[edges[i].seq_a].cap += 1;
    graph->items[edges[i].seq_b].cap += 1;
  }
  write_offsets = (size_t *)calloc((graph->len ? graph->len : 1), sizeof(size_t));
  if (!write_offsets) die("Out of memory");
  for (size_t node = 0; node < graph->len; node++) {
    UIntVec *neighbors = &graph->items[node];
    if (neighbors->cap == 0) continue;
    neighbors->items = (uint32_t *)xmalloc(neighbors->cap * sizeof(uint32_t));
  }
  for (size_t i = 0; i < edge_count; i++) {
    UIntVec *left = &graph->items[edges[i].seq_a];
    UIntVec *right = &graph->items[edges[i].seq_b];
    left->items[write_offsets[edges[i].seq_a]++] = edges[i].seq_b;
    right->items[write_offsets[edges[i].seq_b]++] = edges[i].seq_a;
  }
  for (size_t node = 0; node < graph->len; node++) {
    graph->items[node].len = write_offsets[node];
  }
  free(write_offsets);
  if (edges) munmap(edges, size);
}

static void load_pair_graph(const char *path, NameIndexVec *protein_map, NeighborGraph *graph) {
  if (has_bin_suffix(path)) {
    load_pair_graph_bin(path, graph);
    return;
  }
  if (!protein_map) die("Text pair graph loading requires protein name index");
  FILE *handle = fopen(path, "r");
  if (!handle) die("Could not open edge file");
  char *line = NULL;
  size_t cap = 0;
  while (read_line_alloc(handle, &line, &cap)) {
    char *seq_a = NULL;
    char *seq_b = NULL;
    split_first_two_tab_fields(line, &seq_a, &seq_b);
    if (!seq_a || !seq_b) die("Invalid edge file");
    int a = name_index_lookup(protein_map, seq_a);
    int b = name_index_lookup(protein_map, seq_b);
    if (a < 0 || b < 0) die("Protein from edge file not found in proteins.tsv");
    add_neighbor(graph, (uint32_t)a, (uint32_t)b);
    add_neighbor(graph, (uint32_t)b, (uint32_t)a);
  }
  free(line);
  fclose(handle);
}

static void sort_graph_neighbors(NeighborGraph *graph) {
#ifdef _OPENMP
  int requested_threads = get_requested_thread_count();
  if (requested_threads > 1) {
    configure_openmp_threads(requested_threads);
  }
#pragma omp parallel for schedule(dynamic, 1024)
#endif
  for (size_t node = 0; node < graph->len; node++) {
    UIntVec *neighbors = &graph->items[node];
    if (neighbors->len < 2) continue;
    qsort(neighbors->items, neighbors->len, sizeof(uint32_t), cmp_uint32);
    size_t out = 1;
    for (size_t i = 1; i < neighbors->len; i++) {
      if (neighbors->items[i] != neighbors->items[out - 1]) {
        neighbors->items[out++] = neighbors->items[i];
      }
    }
    neighbors->len = out;
  }
}

static bool edge_in_graph(NeighborGraph *graph, uint32_t seq_a, uint32_t seq_b) {
  UIntVec *neighbors = find_neighbors(graph, seq_a);
  if (!neighbors) return false;
  size_t left = 0;
  size_t right = neighbors->len;
  while (left < right) {
    size_t mid = left + (right - left) / 2;
    if (neighbors->items[mid] < seq_b) {
      left = mid + 1;
    } else {
      right = mid;
    }
  }
  return left < neighbors->len && neighbors->items[left] == seq_b;
}

static void maybe_add_coortholog(
    EdgeVec *edges,
    PairSet *seen_pairs,
    NeighborGraph *orth_graph,
    RefVec *by_query_subject,
    QueryRange *query_subject_ranges,
    StringVec *proteins,
    uint32_t *name_ranks,
    uint32_t seq_a,
    uint32_t seq_b,
    float percent_match_cutoff,
    float cutoff_mant,
    int32_t cutoff_exp
) {
  uint32_t first = seq_a;
  uint32_t second = seq_b;
  if (name_ranks[first] > name_ranks[second]) {
    first = seq_b;
    second = seq_a;
  }
  if (first == second) return;
  if (edge_in_graph(orth_graph, first, second)) return;
  uint64_t key = pair_key(first, second);
  if (pair_set_contains(seen_pairs, key)) return;

  SimilarityRecordBin *left = find_record(by_query_subject, query_subject_ranges, proteins->len, first, second);
  SimilarityRecordBin *right = find_record(by_query_subject, query_subject_ranges, proteins->len, second, first);
  if (!left || !right) return;
  if (!passes_thresholds(left, percent_match_cutoff, cutoff_mant, cutoff_exp)) return;
  if (!passes_thresholds(right, percent_match_cutoff, cutoff_mant, cutoff_exp)) return;

  CoorthologEdge edge;
  edge.seq_a = first;
  edge.seq_b = second;
  edge.taxon_a = left->query_taxon_id;
  edge.taxon_b = left->subject_taxon_id;
  edge.unnormalized_score = score_from_records(left, right, 0.00001);
  edge.normalized_score = 0.0;
  pair_set_add(seen_pairs, key);
  push_edge(edges, edge);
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

static EdgeVec build_coortholog_edges(
    NeighborGraph *orth_graph,
    NeighborGraph *in_graph,
    RefVec *by_query_subject,
    QueryRange *query_subject_ranges,
    StringVec *proteins,
    uint32_t *name_ranks,
    float percent_match_cutoff,
    float cutoff_mant,
    int32_t cutoff_exp,
    uint32_t shard_index,
    uint32_t shard_count,
    bool raw_only
) {
  EdgeVec edges = {0};
#ifdef _OPENMP
  int requested_threads = get_requested_thread_count();
  if (requested_threads > 1) {
    omp_set_num_threads(requested_threads);
  }
  {
    int thread_count = omp_get_max_threads();
    if (thread_count < 1) thread_count = 1;
    fprintf(stderr, "[indexed_coorthologs] using OpenMP threads=%d\n", thread_count);
    EdgeVec *thread_edges = (EdgeVec *)calloc((size_t)thread_count, sizeof(EdgeVec));
    PairSet *thread_seen = (PairSet *)calloc((size_t)thread_count, sizeof(PairSet));
    uint64_t processed_sources = 0;
    if (!thread_edges || !thread_seen) die("Out of memory");
    for (int i = 0; i < thread_count; i++) {
      pair_set_init(&thread_seen[i], 65536);
    }

#pragma omp parallel
    {
      int thread_id = omp_get_thread_num();
      EdgeVec *local_edges = &thread_edges[thread_id];
      PairSet *local_seen = &thread_seen[thread_id];
      uint32_t *target_marks = (uint32_t *)calloc(in_graph->len, sizeof(uint32_t));
      UIntVec target_nodes = {0};
      uint32_t mark_generation = 1;
      if (!target_marks) die("Out of memory");

#pragma omp for schedule(dynamic, 256)
      for (uint32_t source = 0; source < in_graph->len; source++) {
        if (shard_count > 1 && (source % shard_count) != shard_index) continue;
        {
          uint64_t current_sources = 0;
#pragma omp atomic capture
          current_sources = ++processed_sources;
          if (current_sources % 10000ULL == 0) {
#pragma omp critical
            fprintf(stderr, "[indexed_coorthologs] threads=%d processed %llu/%zu source proteins, %zu coorthologs in thread %d so far\n",
                    thread_count,
                    (unsigned long long)current_sources,
                    in_graph->len,
                    local_edges->len,
                    thread_id);
          }
        }

        {
          UIntVec *in_neighbors = &in_graph->items[source];
          UIntVec *orth_neighbors = NULL;
          if (in_neighbors->len == 0) continue;
          orth_neighbors = find_neighbors(orth_graph, source);
          if (!orth_neighbors || orth_neighbors->len == 0) continue;

          if (mark_generation == UINT32_MAX) {
            memset(target_marks, 0, in_graph->len * sizeof(uint32_t));
            mark_generation = 1;
          }
          target_nodes.len = 0;

          for (size_t b = 0; b < orth_neighbors->len; b++) {
            uint32_t orth_neighbor = orth_neighbors->items[b];
            if (target_marks[orth_neighbor] != mark_generation) {
              target_marks[orth_neighbor] = mark_generation;
              push_uint(&target_nodes, orth_neighbor);
            }
            {
              UIntVec *right_in = find_neighbors(in_graph, orth_neighbor);
              if (!right_in || right_in->len == 0) continue;
              for (size_t c = 0; c < right_in->len; c++) {
                uint32_t candidate = right_in->items[c];
                if (target_marks[candidate] != mark_generation) {
                  target_marks[candidate] = mark_generation;
                  push_uint(&target_nodes, candidate);
                }
              }
            }
          }
          mark_generation += 1;

          for (size_t a = 0; a < in_neighbors->len; a++) {
            for (size_t t = 0; t < target_nodes.len; t++) {
              maybe_add_coortholog(
                  local_edges, local_seen, orth_graph, by_query_subject, query_subject_ranges, proteins, name_ranks,
                  in_neighbors->items[a], target_nodes.items[t],
                  percent_match_cutoff, cutoff_mant, cutoff_exp);
            }
          }
        }
      }

      free(target_marks);
      free(target_nodes.items);
    }

    {
      size_t total_edges = 0;
      size_t offset = 0;
      int i = 0;
      for (i = 0; i < thread_count; i++) {
        total_edges += thread_edges[i].len;
      }
      edges.items = (CoorthologEdge *)xmalloc((total_edges ? total_edges : 1) * sizeof(CoorthologEdge));
      edges.len = total_edges;
      edges.cap = total_edges;
      for (i = 0; i < thread_count; i++) {
        if (thread_edges[i].len) {
          memcpy(edges.items + offset, thread_edges[i].items, thread_edges[i].len * sizeof(CoorthologEdge));
          offset += thread_edges[i].len;
        }
        free(thread_edges[i].items);
        free(thread_seen[i].items);
      }
      free(thread_edges);
      free(thread_seen);
    }
  }
#else
  if (get_requested_thread_count() > 1) {
    fprintf(stderr, "[indexed_coorthologs] requested %d threads, but this binary was built without OpenMP; falling back to single-threaded execution\n",
            get_requested_thread_count());
  }
  PairSet seen_pairs = {0};
  pair_set_init(&seen_pairs, 262144);
  uint32_t *target_marks = (uint32_t *)calloc(in_graph->len, sizeof(uint32_t));
  if (!target_marks) die("Out of memory");
  uint32_t mark_generation = 1;
  UIntVec target_nodes = {0};
  uint32_t processed_sources = 0;

  for (uint32_t source = 0; source < in_graph->len; source++) {
    if (shard_count > 1 && (source % shard_count) != shard_index) continue;
    processed_sources += 1;
    if (processed_sources % 10000 == 0) {
      fprintf(stderr, "[indexed_coorthologs] shard %u/%u processed %u source proteins, %zu coorthologs so far\n",
              shard_index + 1, shard_count, processed_sources, edges.len);
    }
    UIntVec *in_neighbors = &in_graph->items[source];
    if (in_neighbors->len == 0) continue;
    UIntVec *orth_neighbors = find_neighbors(orth_graph, source);
    if (!orth_neighbors || orth_neighbors->len == 0) continue;

    if (mark_generation == UINT32_MAX) {
      memset(target_marks, 0, in_graph->len * sizeof(uint32_t));
      mark_generation = 1;
    }
    target_nodes.len = 0;

    for (size_t b = 0; b < orth_neighbors->len; b++) {
      uint32_t orth_neighbor = orth_neighbors->items[b];
      if (target_marks[orth_neighbor] != mark_generation) {
        target_marks[orth_neighbor] = mark_generation;
        push_uint(&target_nodes, orth_neighbor);
      }
      UIntVec *right_in = find_neighbors(in_graph, orth_neighbor);
      if (!right_in || right_in->len == 0) continue;
      for (size_t c = 0; c < right_in->len; c++) {
        uint32_t candidate = right_in->items[c];
        if (target_marks[candidate] != mark_generation) {
          target_marks[candidate] = mark_generation;
          push_uint(&target_nodes, candidate);
        }
      }
    }
    mark_generation += 1;

    for (size_t a = 0; a < in_neighbors->len; a++) {
      for (size_t t = 0; t < target_nodes.len; t++) {
        maybe_add_coortholog(
            &edges, &seen_pairs, orth_graph, by_query_subject, query_subject_ranges, proteins, name_ranks,
            in_neighbors->items[a], target_nodes.items[t],
            percent_match_cutoff, cutoff_mant, cutoff_exp);
      }
    }
  }

  free(seen_pairs.items);
  free(target_marks);
  free(target_nodes.items);
#endif

  if (!raw_only) {
    uint32_t max_taxon = 0;
    for (size_t i = 0; i < edges.len; i++) {
      if (edges.items[i].taxon_a > max_taxon) max_taxon = edges.items[i].taxon_a;
      if (edges.items[i].taxon_b > max_taxon) max_taxon = edges.items[i].taxon_b;
    }
    sort_edges_bucketed(&edges, (size_t)max_taxon + 1);
    dedupe_sorted_edges(&edges);
#ifdef _OPENMP
    int requested_threads = get_requested_thread_count();
    if (requested_threads > 1 && edges.len > 0) {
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
      for (size_t i = 0; i < edges.len; i++) {
        TaxonPairAgg *agg = get_taxon_pair_agg(&aggs, edges.items[i].taxon_a, edges.items[i].taxon_b);
        agg->sum += edges.items[i].unnormalized_score;
        agg->count += 1;
      }
      for (size_t i = 0; i < edges.len; i++) {
        TaxonPairAgg *agg = get_taxon_pair_agg(&aggs, edges.items[i].taxon_a, edges.items[i].taxon_b);
        edges.items[i].normalized_score = edges.items[i].unnormalized_score / (agg->sum / (double)agg->count);
      }
      free(aggs.items);
    }
  }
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

static void write_coorthologs(const char *path, EdgeVec *edges, StringVec *proteins) {
  FILE *handle = fopen(path, "w");
  if (!handle) die("Could not open coortholog output");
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

static void write_coorthologs_raw(const char *path, EdgeVec *edges, StringVec *proteins, StringVec *taxa) {
  FILE *handle = fopen(path, "w");
  if (!handle) die("Could not open coortholog raw output");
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

static void write_summary(FILE *handle, size_t record_count, size_t orth_nodes, size_t in_nodes, size_t edge_count, size_t protein_count, size_t taxon_count) {
  fprintf(handle, "records\t%zu\n", record_count);
  fprintf(handle, "ortholog_nodes\t%zu\n", orth_nodes);
  fprintf(handle, "inparalog_nodes\t%zu\n", in_nodes);
  fprintf(handle, "coortholog_edges\t%zu\n", edge_count);
  fprintf(handle, "proteins\t%zu\n", protein_count);
  fprintf(handle, "taxa\t%zu\n", taxon_count);
}

static void free_strings(StringVec *values) {
  if (!values->items) return;
  for (size_t i = 0; i < values->len; i++) free(values->items[i]);
  free(values->items);
}

static void free_graph(NeighborGraph *graph) {
  for (size_t i = 0; i < graph->len; i++) {
    free(graph->items[i].items);
  }
  free(graph->items);
}

static void usage(void) {
  fprintf(stderr, "usage: indexed_coorthologs similarities.bin proteins.tsv taxa.tsv orthologs.txt inparalogs.txt out_dir percent_match_cutoff evalue_cutoff_mant evalue_cutoff_exp [shard_index shard_count]\n");
}

int main(int argc, char **argv) {
  if (argc != 10 && argc != 12) {
    usage();
    return 1;
  }
  double total_start = now_seconds();
  double stage_start = 0.0;

  const char *binary_path = argv[1];
  const char *proteins_path = argv[2];
  const char *taxa_path = argv[3];
  const char *orthologs_path = argv[4];
  const char *inparalogs_path = argv[5];
  const char *out_dir = argv[6];
  float percent_match_cutoff = (float)atof(argv[7]);
  float cutoff_mant = (float)atof(argv[8]);
  int32_t cutoff_exp = (int32_t)atoi(argv[9]);
  uint32_t shard_index = 0;
  uint32_t shard_count = 1;
  if (argc == 12) {
    shard_index = (uint32_t)atoi(argv[10]);
    shard_count = (uint32_t)atoi(argv[11]);
    if (shard_count == 0 || shard_index >= shard_count) die("Invalid shard arguments");
  }

  stage_start = now_seconds();
  g_records = read_binary_records(binary_path);
  fprintf(stderr, "[indexed_coorthologs] loaded %zu similarity records in %.2fs\n", g_records.len, now_seconds() - stage_start);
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
  fprintf(stderr, "[indexed_coorthologs] loaded %zu proteins and %zu taxa in %.2fs\n", proteins.len, taxa.len, now_seconds() - stage_start);
  size_t protein_count = proteins.len;
  size_t taxon_count = taxa.len;
  stage_start = now_seconds();
  bool need_protein_map = !has_bin_suffix(orthologs_path) || !has_bin_suffix(inparalogs_path);
  NameIndexVec protein_map = {0};
  uint32_t *name_ranks = NULL;
  if (numeric_names_not_needed) {
    name_ranks = (uint32_t *)xmalloc((proteins.len ? proteins.len : 1) * sizeof(uint32_t));
    for (size_t i = 0; i < proteins.len; i++) name_ranks[i] = (uint32_t)i;
  } else if (need_protein_map) {
    protein_map = build_name_index(&proteins);
    name_ranks = build_name_ranks_from_index(&protein_map, proteins.len);
  } else {
    NameIndexVec rank_map = build_name_index(&proteins);
    name_ranks = build_name_ranks_from_index(&rank_map, proteins.len);
    free(rank_map.items);
  }
  RefVec by_query_subject = load_or_build_refs(binary_path, g_records.len);
  fprintf(stderr, "[indexed_coorthologs] prepared graph loader/name ranks and loaded/built reference index in %.2fs\n", now_seconds() - stage_start);
  stage_start = now_seconds();
  QueryRange *query_subject_ranges = load_or_build_query_ranges(binary_path, &by_query_subject, proteins.len);
  fprintf(stderr, "[indexed_coorthologs] loaded/built query-subject lookup ranges in %.2fs\n", now_seconds() - stage_start);
  stage_start = now_seconds();
  NeighborGraph orth_graph = init_neighbor_graph(proteins.len);
  NeighborGraph in_graph = init_neighbor_graph(proteins.len);
  load_pair_graph(orthologs_path, need_protein_map ? &protein_map : NULL, &orth_graph);
  load_pair_graph(inparalogs_path, need_protein_map ? &protein_map : NULL, &in_graph);
  sort_graph_neighbors(&orth_graph);
  sort_graph_neighbors(&in_graph);
  fprintf(stderr, "[indexed_coorthologs] loaded ortholog/inparalog graphs in %.2fs\n", now_seconds() - stage_start);
  stage_start = now_seconds();
  EdgeVec edges = build_coortholog_edges(&orth_graph, &in_graph, &by_query_subject, query_subject_ranges, &proteins, name_ranks, percent_match_cutoff, cutoff_mant, cutoff_exp, shard_index, shard_count, raw_only);
  fprintf(stderr, "[indexed_coorthologs] built %zu coortholog edges in %.2fs\n", edges.len, now_seconds() - stage_start);
  size_t orth_node_count = orth_graph.len;
  size_t in_node_count = in_graph.len;
  free_graph(&orth_graph);
  free_graph(&in_graph);
  free(protein_map.items);
  free(name_ranks);
  free(query_subject_ranges);
  release_ref_vec(&by_query_subject);
  release_record_vec(&g_records);

  make_dir(out_dir);
  char out_path[4096];
  char raw_path[4096];
  char summary_path[4096];
  snprintf(out_path, sizeof(out_path), "%s/coorthologs.indexed.txt", out_dir);
  snprintf(raw_path, sizeof(raw_path), "%s/coorthologs.indexed.raw.tsv", out_dir);
  snprintf(summary_path, sizeof(summary_path), "%s/coorthologs.indexed.summary.tsv", out_dir);
  stage_start = now_seconds();
  if (raw_only) {
    write_coorthologs_raw(raw_path, &edges, &proteins, &taxa);
  } else {
    write_coorthologs(out_path, &edges, &proteins);
  }
  FILE *summary = fopen(summary_path, "w");
  if (!summary) die("Could not open summary output");
  write_summary(summary, record_count, orth_node_count, in_node_count, edges.len, protein_count, taxon_count);
  fclose(summary);
  fprintf(stderr, "[indexed_coorthologs] wrote outputs in %.2fs\n", now_seconds() - stage_start);

  free(edges.items);
  free_strings(&proteins);
  free_strings(&taxa);
  fprintf(stderr, "[indexed_coorthologs] complete in %.2fs\n", now_seconds() - total_start);
  return 0;
}
