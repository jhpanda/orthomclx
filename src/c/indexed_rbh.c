#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>
#ifdef _OPENMP
#include <omp.h>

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
  char **items;
  size_t len;
  size_t cap;
} StringVec;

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
  uint32_t query_id;
  uint32_t query_taxon_id;
  uint32_t subject_taxon_id;
  uint32_t best_subject_id;
  int32_t best_evalue_exp;
  float best_evalue_mant;
  bool unique_best;
} BestHitGroup;

typedef struct {
  BestHitGroup *items;
  size_t len;
  size_t cap;
} BestHitVec;

#ifdef _OPENMP
typedef struct {
  size_t start;
  size_t end;
} GroupRange;

typedef struct {
  GroupRange *items;
  size_t len;
  size_t cap;
} GroupRangeVec;
#endif

static RecordVec g_records = {0};

static void die(const char *message) {
  fprintf(stderr, "%s\n", message);
  exit(1);
}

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

static void push_best_hit(BestHitVec *vec, BestHitGroup item) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 256;
    vec->items = (BestHitGroup *)xrealloc(vec->items, vec->cap * sizeof(BestHitGroup));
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

#ifdef _OPENMP
static void push_group_range(GroupRangeVec *vec, GroupRange item) {
  if (vec->len == vec->cap) {
    vec->cap = vec->cap ? vec->cap * 2 : 256;
    vec->items = (GroupRange *)xrealloc(vec->items, vec->cap * sizeof(GroupRange));
  }
  vec->items[vec->len++] = item;
}
#endif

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

static int cmp_best_hit_key(const void *left, const void *right) {
  const BestHitGroup *a = (const BestHitGroup *)left;
  const BestHitGroup *b = (const BestHitGroup *)right;
  if (a->query_id != b->query_id) return a->query_id < b->query_id ? -1 : 1;
  if (a->subject_taxon_id != b->subject_taxon_id) return a->subject_taxon_id < b->subject_taxon_id ? -1 : 1;
  return 0;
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

static RecordVec read_binary_records(const char *path) {
  RecordVec records = {0};
  size_t size = 0;
  void *mapped = map_readonly_file(path, &size, true);
  if (size % sizeof(SimilarityRecordBin) != 0) {
    if (mapped) munmap(mapped, size);
    die("similarities.bin size is not aligned to record size");
  }
  records.len = size / sizeof(SimilarityRecordBin);
  records.cap = records.len;
  records.items = (SimilarityRecordBin *)mapped;
  records.mapped = true;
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

static RefVec build_sorted_refs(size_t record_count) {
  RefVec refs = {0};
  refs.items = (RecordRef *)xmalloc(record_count * sizeof(RecordRef));
  refs.len = record_count;
  refs.cap = record_count;
  for (size_t i = 0; i < record_count; i++) refs.items[i].record_index = (uint64_t)i;
  qsort(refs.items, refs.len, sizeof(RecordRef), cmp_ref_query_taxon_best);
  return refs;
}

static RefVec load_or_build_refs(const char *binary_path, size_t record_count) {
  char path[4096];
  RefVec refs = {0};
  build_compiled_path(path, sizeof(path), binary_path, "refs.query_taxon_best.bin");
  if (load_ref_file(path, record_count, &refs)) {
    fprintf(stderr, "[indexed_rbh] loaded prebuilt refs: refs.query_taxon_best.bin\n");
    return refs;
  }
  fprintf(stderr, "[indexed_rbh] building refs in-process: refs.query_taxon_best.bin\n");
  return build_sorted_refs(record_count);
}

static bool passes_evalue_cutoff(const SimilarityRecordBin *record, float cutoff_mant, int32_t cutoff_exp) {
  if (record->evalue_mant == 0.0f) return true;
  if (record->evalue_exp != cutoff_exp) return record->evalue_exp < cutoff_exp;
  return record->evalue_mant <= cutoff_mant;
}

#ifdef _OPENMP
static GroupRangeVec build_group_ranges(RefVec *sorted_refs) {
  GroupRangeVec ranges = {0};
  size_t i = 0;
  while (i < sorted_refs->len) {
    const SimilarityRecordBin *first = &g_records.items[sorted_refs->items[i].record_index];
    uint32_t query_id = first->query_id;
    uint32_t subject_taxon_id = first->subject_taxon_id;
    size_t end = i;
    while (end < sorted_refs->len) {
      const SimilarityRecordBin *record = &g_records.items[sorted_refs->items[end].record_index];
      if (record->query_id != query_id || record->subject_taxon_id != subject_taxon_id) break;
      end++;
    }
    GroupRange range;
    range.start = i;
    range.end = end;
    push_group_range(&ranges, range);
    i = end;
  }
  return ranges;
}
#endif

static BestHitVec build_best_hits(RefVec *sorted_refs, float percent_match_cutoff, float cutoff_mant, int32_t cutoff_exp) {
  BestHitVec groups = {0};
#ifdef _OPENMP
  int requested_threads = get_requested_thread_count();
  if (requested_threads > 1) {
    configure_openmp_threads(requested_threads);
  }
  int thread_count = omp_get_max_threads();
  if (thread_count < 1) thread_count = 1;
  fprintf(stderr, "[indexed_rbh] using OpenMP threads=%d\n", thread_count);
  BestHitVec *thread_groups = (BestHitVec *)calloc((size_t)thread_count, sizeof(BestHitVec));
  if (!thread_groups) die("Out of memory");
  GroupRangeVec ranges = build_group_ranges(sorted_refs);
  uint64_t processed_groups = 0;

#pragma omp parallel
  {
    int thread_id = omp_get_thread_num();
    BestHitVec *local_groups = &thread_groups[thread_id];

#pragma omp for schedule(dynamic, 1024)
    for (size_t range_index = 0; range_index < ranges.len; range_index++) {
      size_t start = ranges.items[range_index].start;
      size_t end = ranges.items[range_index].end;
      const SimilarityRecordBin *first = &g_records.items[sorted_refs->items[start].record_index];
      uint32_t query_id = first->query_id;
      uint32_t query_taxon_id = first->query_taxon_id;
      uint32_t subject_taxon_id = first->subject_taxon_id;

      BestHitGroup group;
      group.query_id = query_id;
      group.query_taxon_id = query_taxon_id;
      group.subject_taxon_id = subject_taxon_id;
      group.best_subject_id = 0;
      group.best_evalue_exp = 0;
      group.best_evalue_mant = 0.0f;
      group.unique_best = false;
      bool have_best = false;

      for (size_t pos = start; pos < end; pos++) {
        const SimilarityRecordBin *record = &g_records.items[sorted_refs->items[pos].record_index];
        if (record->query_taxon_id != record->subject_taxon_id &&
            record->percent_match >= percent_match_cutoff &&
            passes_evalue_cutoff(record, cutoff_mant, cutoff_exp)) {
          if (!have_best) {
            group.best_subject_id = record->subject_id;
            group.best_evalue_exp = record->evalue_exp;
            group.best_evalue_mant = record->evalue_mant;
            group.unique_best = true;
            have_best = true;
          } else if (record->evalue_exp == group.best_evalue_exp &&
                     record->evalue_mant == group.best_evalue_mant &&
                     record->subject_id != group.best_subject_id) {
            group.unique_best = false;
          }
        }
      }

      if (have_best) push_best_hit(local_groups, group);
      uint64_t current_groups = 0;
#pragma omp atomic capture
      current_groups = ++processed_groups;
      if (current_groups % 100000ULL == 0) {
#pragma omp critical
        fprintf(stderr, "[indexed_rbh] threads=%d processed %llu/%zu best-hit groups\n",
                thread_count,
                (unsigned long long)current_groups,
                ranges.len);
      }
    }
  }

  size_t total_groups = 0;
  for (int i = 0; i < thread_count; i++) {
    total_groups += thread_groups[i].len;
  }
  groups.items = (BestHitGroup *)xmalloc((total_groups ? total_groups : 1) * sizeof(BestHitGroup));
  groups.len = total_groups;
  groups.cap = total_groups;
  size_t offset = 0;
  for (int i = 0; i < thread_count; i++) {
    if (thread_groups[i].len) {
      memcpy(groups.items + offset, thread_groups[i].items, thread_groups[i].len * sizeof(BestHitGroup));
      offset += thread_groups[i].len;
    }
    free(thread_groups[i].items);
  }
  free(thread_groups);
  free(ranges.items);
#else
  if (get_requested_thread_count() > 1) {
    fprintf(stderr, "[indexed_rbh] requested %d threads, but this binary was built without OpenMP; falling back to single-threaded execution\n",
            get_requested_thread_count());
  }
  size_t i = 0;
  while (i < sorted_refs->len) {
    if (i > 0 && i % 1000000 == 0) {
      fprintf(stderr, "[indexed_rbh] processed %zu/%zu sorted similarity references, %zu best-hit buckets so far\n",
              i, sorted_refs->len, groups.len);
    }
    const SimilarityRecordBin *first = &g_records.items[sorted_refs->items[i].record_index];
    uint32_t query_id = first->query_id;
    uint32_t query_taxon_id = first->query_taxon_id;
    uint32_t subject_taxon_id = first->subject_taxon_id;
    size_t end = i;
    BestHitGroup group;
    group.query_id = query_id;
    group.query_taxon_id = query_taxon_id;
    group.subject_taxon_id = subject_taxon_id;
    group.best_subject_id = 0;
    group.best_evalue_exp = 0;
    group.best_evalue_mant = 0.0f;
    group.unique_best = false;
    bool have_best = false;

    while (end < sorted_refs->len) {
      const SimilarityRecordBin *record = &g_records.items[sorted_refs->items[end].record_index];
      if (record->query_id != query_id || record->subject_taxon_id != subject_taxon_id) break;
      if (record->query_taxon_id != record->subject_taxon_id &&
          record->percent_match >= percent_match_cutoff &&
          passes_evalue_cutoff(record, cutoff_mant, cutoff_exp)) {
        if (!have_best) {
          group.best_subject_id = record->subject_id;
          group.best_evalue_exp = record->evalue_exp;
          group.best_evalue_mant = record->evalue_mant;
          group.unique_best = true;
          have_best = true;
        } else if (record->evalue_exp == group.best_evalue_exp &&
                   record->evalue_mant == group.best_evalue_mant &&
                   record->subject_id != group.best_subject_id) {
          group.unique_best = false;
        }
      }
      end++;
    }

    if (have_best) push_best_hit(&groups, group);
    i = end;
  }
#endif
  qsort(groups.items, groups.len, sizeof(BestHitGroup), cmp_best_hit_key);
  return groups;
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

static void make_dir(const char *path) {
  char command[4096];
  snprintf(command, sizeof(command), "mkdir -p \"%s\"", path);
  if (system(command) != 0) die("Could not create output directory");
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

static size_t write_rbh(const char *path, BestHitVec *best_hits, StringVec *proteins, uint32_t shard_index, uint32_t shard_count) {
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
    fprintf(stderr, "[indexed_rbh] writing RBH output with OpenMP threads=%d\n", thread_count);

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
      part_counts[thread_id] = write_rbh_range(part, best_hits, proteins, start, end, shard_index, shard_count);
      fclose(part);
    }

    {
      FILE *handle = fopen(path, "wb");
      if (!handle) die("Could not open RBH output");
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
    pair_count = write_rbh_range(handle, best_hits, proteins, 0, best_hits->len, shard_index, shard_count);
    fclose(handle);
    return pair_count;
  }
}

static void write_summary(FILE *handle, size_t record_count, size_t best_hit_count, size_t pair_count, size_t protein_count, size_t taxon_count) {
  fprintf(handle, "records\t%zu\n", record_count);
  fprintf(handle, "best_hit_buckets\t%zu\n", best_hit_count);
  fprintf(handle, "rbh_pairs\t%zu\n", pair_count);
  fprintf(handle, "proteins\t%zu\n", protein_count);
  fprintf(handle, "taxa\t%zu\n", taxon_count);
}

static void free_strings(StringVec *values) {
  for (size_t i = 0; i < values->len; i++) free(values->items[i]);
  free(values->items);
}

static void usage(void) {
  fprintf(stderr, "usage: indexed_rbh similarities.bin proteins.tsv taxa.tsv out_dir percent_match_cutoff evalue_cutoff_mant evalue_cutoff_exp [shard_index shard_count]\n");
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
  fprintf(stderr, "[indexed_rbh] loaded %zu similarity records in %.2fs\n", g_records.len, now_seconds() - stage_start);
  size_t record_count = g_records.len;
  stage_start = now_seconds();
  StringVec proteins = read_index_values(proteins_path);
  StringVec taxa = read_index_values(taxa_path);
  fprintf(stderr, "[indexed_rbh] loaded %zu proteins and %zu taxa in %.2fs\n", proteins.len, taxa.len, now_seconds() - stage_start);
  size_t protein_count = proteins.len;
  size_t taxon_count = taxa.len;
  stage_start = now_seconds();
  RefVec refs = load_or_build_refs(binary_path, g_records.len);
  fprintf(stderr, "[indexed_rbh] loaded/built reference index in %.2fs\n", now_seconds() - stage_start);
  stage_start = now_seconds();
  BestHitVec best_hits = build_best_hits(&refs, percent_match_cutoff, cutoff_mant, cutoff_exp);
  fprintf(stderr, "[indexed_rbh] built %zu best-hit buckets in %.2fs\n", best_hits.len, now_seconds() - stage_start);
  release_ref_vec(&refs);
  release_record_vec(&g_records);

  make_dir(out_dir);
  char out_path[4096];
  char summary_path[4096];
  snprintf(out_path, sizeof(out_path), "%s/rbh_1to1.txt", out_dir);
  snprintf(summary_path, sizeof(summary_path), "%s/rbh_1to1.summary.tsv", out_dir);
  stage_start = now_seconds();
  size_t pair_count = write_rbh(out_path, &best_hits, &proteins, shard_index, shard_count);
  FILE *summary = fopen(summary_path, "w");
  if (!summary) die("Could not open summary output");
  write_summary(summary, record_count, best_hits.len, pair_count, protein_count, taxon_count);
  fclose(summary);
  fprintf(stderr, "[indexed_rbh] wrote outputs in %.2fs\n", now_seconds() - stage_start);

  free(best_hits.items);
  free_strings(&proteins);
  free_strings(&taxa);
  fprintf(stderr, "[indexed_rbh] complete in %.2fs\n", now_seconds() - total_start);
  return 0;
}
