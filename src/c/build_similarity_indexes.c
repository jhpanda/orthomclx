#include <errno.h>
#include <limits.h>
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
#endif

#define INDEX_BUCKET_COUNT 256
#define COPY_BUFFER_SIZE (16 * 1024 * 1024)
#define BUCKET_BUFFER_REFS 4096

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
  uint64_t record_index;
  uint32_t query_id;
  uint32_t subject_id;
  uint32_t query_taxon_id;
  uint32_t subject_taxon_id;
  float evalue_mant;
  int32_t evalue_exp;
} QueryTaxonRef;

typedef struct {
  uint64_t start;
  uint64_t end;
} QueryRangeBin;

typedef struct {
  uint32_t query_id;
  uint32_t reserved;
  uint64_t start;
  uint64_t end;
} QueryRangeEntryBin;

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
  uint32_t reserved;
  uint64_t start;
  uint64_t end;
  uint64_t best_inter_record_index;
} QueryGroupBin;

typedef struct {
  SimilarityRecordBin *items;
  size_t len;
  size_t cap;
  size_t mapped_size;
} RecordVec;

typedef struct {
  uint32_t max_query_id;
  int32_t min_nonzero_evalue_exp;
  int32_t zero_evalue_score_exp;
  int has_zero_evalue;
} SimilarityStats;

typedef struct {
  FILE *handle;
  RecordRef *buffer;
  size_t len;
} BucketWriter;

typedef struct {
  FILE *handle;
  QueryTaxonRef *buffer;
  size_t len;
} QueryTaxonBucketWriter;

typedef struct {
  FILE *handle;
  int active;
  uint32_t query_id;
  uint32_t subject_taxon_id;
  uint64_t start;
  uint64_t end;
  int have_best;
  int32_t best_evalue_exp;
  float best_evalue_mant;
  size_t count;
} QueryTaxonGroupWriter;

typedef struct {
  FILE *handle;
  int active;
  uint32_t query_id;
  uint64_t start;
  uint64_t end;
  uint64_t best_inter_record_index;
  size_t count;
} QueryGroupWriter;

static RecordVec g_records = {0};
static int g_requested_threads = 0;

static void die(const char *message) {
  fprintf(stderr, "%s\n", message);
  exit(1);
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
  fprintf(stderr, "[build_similarity_indexes] memory %s: used=%s, peak=%s, threads=%s\n", stage, rss, hwm, threads);
}

static void *xmalloc(size_t size) {
  void *ptr = malloc(size);
  if (!ptr) die("Out of memory");
  return ptr;
}

static int get_requested_thread_count(void) {
  const char *value = getenv("ORTHOMCLX_THREADS");
  char *end = NULL;
  long threads = 1;
  if (g_requested_threads > 0) return g_requested_threads;
  if (!value || !*value) value = getenv("OMP_NUM_THREADS");
  if (!value || !*value) return 1;
  threads = strtol(value, &end, 10);
  if (end == value || threads < 1) return 1;
  if (threads > INDEX_BUCKET_COUNT) return INDEX_BUCKET_COUNT;
  return (int)threads;
}

static int choose_sort_workers(void) {
  int requested_threads = get_requested_thread_count();

#ifndef _OPENMP
  if (requested_threads > 1) {
    fprintf(stderr, "[build_similarity_indexes] requested %d workers, but this binary was built without OpenMP; using workers=1\n", requested_threads);
  }
  return 1;
#else
  int workers = requested_threads;
  if (workers > omp_get_max_threads()) workers = omp_get_max_threads();
  if (workers < 1) workers = 1;
  if (workers > INDEX_BUCKET_COUNT) workers = INDEX_BUCKET_COUNT;
  return workers < 1 ? 1 : workers;
#endif
}

static int read_worker_cap_env(const char *name, int fallback) {
  const char *value = getenv(name);
  char *end = NULL;
  long parsed = 0;
  if (!value || !*value) return fallback;
  parsed = strtol(value, &end, 10);
  if (end == value || parsed < 1) return fallback;
  if (parsed > INDEX_BUCKET_COUNT) parsed = INDEX_BUCKET_COUNT;
  return (int)parsed;
}

static int choose_capped_sort_workers(const char *stage_name, int default_cap) {
  int workers = choose_sort_workers();
  int cap = read_worker_cap_env("ORTHOMCLX_INDEX_COMPACT_SORT_THREADS", default_cap);
  if (workers > cap) workers = cap;
  if (workers < 1) workers = 1;
  fprintf(stderr,
          "[build_similarity_indexes] %s compact sort worker cap=%d (requested=%d, using=%d)\n",
          stage_name,
          cap,
          get_requested_thread_count(),
          workers);
  return workers;
}

static void make_dir_if_needed(const char *path) {
  if (mkdir(path, 0777) != 0) {
    if (errno != EEXIST) die("Could not create temporary index directory");
  }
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

static RecordVec read_binary_records(const char *path) {
  RecordVec records = {0};
  int fd = open(path, O_RDONLY);
  struct stat st;
  if (fd < 0) die("Could not open similarities.bin");
  if (fstat(fd, &st) != 0) {
    close(fd);
    die("Could not stat similarities.bin");
  }
  if (st.st_size < 0 || (size_t)st.st_size % sizeof(SimilarityRecordBin) != 0) {
    close(fd);
    die("similarities.bin size is not aligned to record size");
  }
  records.mapped_size = (size_t)st.st_size;
  records.len = records.mapped_size / sizeof(SimilarityRecordBin);
  records.cap = records.len;
  if (records.mapped_size) {
    void *mapped = mmap(NULL, records.mapped_size, PROT_READ, MAP_SHARED, fd, 0);
    close(fd);
    if (mapped == MAP_FAILED) die("Could not mmap similarities.bin");
    records.items = (SimilarityRecordBin *)mapped;
  } else {
    close(fd);
  }
  return records;
}

static void release_records(RecordVec *records) {
  if (records->items && records->mapped_size) munmap(records->items, records->mapped_size);
  records->items = NULL;
  records->len = 0;
  records->cap = 0;
  records->mapped_size = 0;
}

static SimilarityStats compute_similarity_stats(void) {
  SimilarityStats stats;
  stats.max_query_id = 0;
  stats.min_nonzero_evalue_exp = INT32_MAX;
  stats.zero_evalue_score_exp = -300;
  stats.has_zero_evalue = 0;
  for (size_t i = 0; i < g_records.len; i++) {
    SimilarityRecordBin *record = &g_records.items[i];
    if (record->query_id > stats.max_query_id) stats.max_query_id = record->query_id;
    if (record->evalue_mant != 0.0f && record->evalue_exp < stats.min_nonzero_evalue_exp) {
      stats.min_nonzero_evalue_exp = record->evalue_exp;
    } else if (is_zero_evalue(record)) {
      stats.has_zero_evalue = 1;
    }
  }
  if (stats.has_zero_evalue && stats.min_nonzero_evalue_exp != INT32_MAX) {
    stats.zero_evalue_score_exp = stats.min_nonzero_evalue_exp - 1;
  }
  return stats;
}

static void write_similarity_stats(const char *out_dir, const SimilarityStats *stats, size_t record_count) {
  char path[4096];
  FILE *out = NULL;
  if (snprintf(path, sizeof(path), "%s/%s", out_dir, "similarity.stats.tsv") >= (int)sizeof(path)) {
    die("Output path too long");
  }
  out = fopen(path, "w");
  if (!out) die("Could not open similarity stats output");
  fprintf(out, "record_count\t%zu\n", record_count);
  fprintf(out, "max_query_id\t%u\n", stats->max_query_id);
  fprintf(out, "has_zero_evalue\t%d\n", stats->has_zero_evalue);
  fprintf(out, "min_nonzero_evalue_exp\t%d\n", stats->min_nonzero_evalue_exp);
  fprintf(out, "zero_evalue_score_exp\t%d\n", stats->zero_evalue_score_exp);
  fclose(out);
}

static int cmp_ref_query_subject(const void *left, const void *right) {
  const SimilarityRecordBin *a = &g_records.items[((const RecordRef *)left)->record_index];
  const SimilarityRecordBin *b = &g_records.items[((const RecordRef *)right)->record_index];
  if (a->query_id != b->query_id) return a->query_id < b->query_id ? -1 : 1;
  if (a->subject_id != b->subject_id) return a->subject_id < b->subject_id ? -1 : 1;
  return 0;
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

static void join_path(char *out, size_t out_size, const char *dir, const char *name) {
  if (snprintf(out, out_size, "%s/%s", dir, name) >= (int)out_size) {
    die("Output path too long");
  }
}

static size_t bucket_for_query(uint32_t query_id, uint32_t max_query) {
  uint64_t numerator = (uint64_t)query_id * INDEX_BUCKET_COUNT;
  uint64_t denominator = (uint64_t)max_query + 1;
  size_t bucket = denominator ? (size_t)(numerator / denominator) : 0;
  return bucket < INDEX_BUCKET_COUNT ? bucket : INDEX_BUCKET_COUNT - 1;
}

static void bucket_path(char *out, size_t out_size, const char *tmp_dir, const char *label, size_t bucket) {
  if (snprintf(out, out_size, "%s/%s.%04zu.bin", tmp_dir, label, bucket) >= (int)out_size) {
    die("Temporary bucket path too long");
  }
}

static void query_range_entry_path(char *out, size_t out_size, const char *tmp_dir, const char *label, size_t bucket) {
  if (snprintf(out, out_size, "%s/%s.%04zu.ranges.bin", tmp_dir, label, bucket) >= (int)out_size) {
    die("Temporary query range path too long");
  }
}

static size_t ref_file_count(FILE *handle) {
  long file_size = 0;
  if (fseek(handle, 0, SEEK_END) != 0) die("Could not seek temporary ref bucket");
  file_size = ftell(handle);
  if (file_size < 0) die("Could not determine temporary ref bucket size");
  if ((size_t)file_size % sizeof(RecordRef) != 0) {
    die("Temporary ref bucket size is not aligned to record size");
  }
  rewind(handle);
  return (size_t)file_size / sizeof(RecordRef);
}

static void flush_bucket_writer(BucketWriter *writer) {
  if (writer->len == 0) return;
  if (fwrite(writer->buffer, sizeof(RecordRef), writer->len, writer->handle) != writer->len) {
    die("Could not write temporary ref bucket");
  }
  writer->len = 0;
}

static void write_bucket_ref(BucketWriter *writer, RecordRef ref) {
  writer->buffer[writer->len++] = ref;
  if (writer->len == BUCKET_BUFFER_REFS) flush_bucket_writer(writer);
}

static void flush_query_taxon_bucket_writer(QueryTaxonBucketWriter *writer) {
  if (writer->len == 0) return;
  if (fwrite(writer->buffer, sizeof(QueryTaxonRef), writer->len, writer->handle) != writer->len) {
    die("Could not write temporary query-taxon bucket");
  }
  writer->len = 0;
}

static void write_query_taxon_bucket_ref(QueryTaxonBucketWriter *writer, QueryTaxonRef ref) {
  writer->buffer[writer->len++] = ref;
  if (writer->len == BUCKET_BUFFER_REFS) flush_query_taxon_bucket_writer(writer);
}

static size_t query_taxon_ref_file_count(FILE *handle) {
  long file_size = 0;
  if (fseek(handle, 0, SEEK_END) != 0) die("Could not seek temporary query-taxon bucket");
  file_size = ftell(handle);
  if (file_size < 0) die("Could not determine temporary query-taxon bucket size");
  if ((size_t)file_size % sizeof(QueryTaxonRef) != 0) {
    die("Temporary query-taxon bucket size is not aligned to record size");
  }
  rewind(handle);
  return (size_t)file_size / sizeof(QueryTaxonRef);
}

static int cmp_query_taxon_ref_best(const void *left, const void *right) {
  const QueryTaxonRef *a = (const QueryTaxonRef *)left;
  const QueryTaxonRef *b = (const QueryTaxonRef *)right;
  if (a->query_id != b->query_id) return a->query_id < b->query_id ? -1 : 1;
  if (a->subject_taxon_id != b->subject_taxon_id) return a->subject_taxon_id < b->subject_taxon_id ? -1 : 1;
  {
    SimilarityRecordBin ar;
    SimilarityRecordBin br;
    ar.evalue_mant = a->evalue_mant;
    ar.evalue_exp = a->evalue_exp;
    br.evalue_mant = b->evalue_mant;
    br.evalue_exp = b->evalue_exp;
    {
      int cmp = compare_evalue(&ar, &br);
      if (cmp != 0) return cmp;
    }
  }
  if (a->subject_id != b->subject_id) return a->subject_id < b->subject_id ? -1 : 1;
  if (a->record_index != b->record_index) return a->record_index < b->record_index ? -1 : 1;
  return 0;
}

static int cmp_query_taxon_ref_query_subject(const void *left, const void *right) {
  const QueryTaxonRef *a = (const QueryTaxonRef *)left;
  const QueryTaxonRef *b = (const QueryTaxonRef *)right;
  if (a->query_id != b->query_id) return a->query_id < b->query_id ? -1 : 1;
  if (a->subject_id != b->subject_id) return a->subject_id < b->subject_id ? -1 : 1;
  if (a->record_index != b->record_index) return a->record_index < b->record_index ? -1 : 1;
  return 0;
}

static int same_best_evalue(const QueryTaxonRef *ref, int32_t best_exp, float best_mant) {
  return ref->evalue_exp == best_exp && ref->evalue_mant == best_mant;
}

static int is_query_taxon_candidate(const QueryTaxonRef *ref, int32_t best_exp, float best_mant) {
  if (ref->query_taxon_id == ref->subject_taxon_id) return 0;
  if (ref->evalue_mant < 0.01f) return 1;
  return same_best_evalue(ref, best_exp, best_mant);
}

static void write_query_subject_range_entries(
    const char *tmp_dir,
    const char *range_label,
    size_t bucket,
    const RecordRef *refs,
    size_t ref_count,
    size_t bucket_offset) {
  char path[4096];
  FILE *out = NULL;
  int active = 0;
  uint32_t query_id = 0;
  uint64_t start = 0;

  if (!range_label) return;
  query_range_entry_path(path, sizeof(path), tmp_dir, range_label, bucket);
  out = fopen(path, "wb");
  if (!out) die("Could not open temporary query range bucket for writing");
  for (size_t i = 0; i < ref_count; i++) {
    uint32_t current_query = g_records.items[refs[i].record_index].query_id;
    uint64_t position = (uint64_t)(bucket_offset + i);
    if (!active || current_query != query_id) {
      if (active) {
        QueryRangeEntryBin entry;
        entry.query_id = query_id;
        entry.reserved = 0;
        entry.start = start;
        entry.end = position;
        if (fwrite(&entry, sizeof(entry), 1, out) != 1) die("Could not write temporary query range entry");
      }
      active = 1;
      query_id = current_query;
      start = position;
    }
  }
  if (active) {
    QueryRangeEntryBin entry;
    entry.query_id = query_id;
    entry.reserved = 0;
    entry.start = start;
    entry.end = (uint64_t)(bucket_offset + ref_count);
    if (fwrite(&entry, sizeof(entry), 1, out) != 1) die("Could not write temporary query range entry");
  }
  fclose(out);
}

static void write_query_evalue_group_entries(
    const char *tmp_dir,
    const char *group_label,
    size_t bucket,
    const RecordRef *refs,
    size_t ref_count,
    size_t bucket_offset) {
  char path[4096];
  FILE *out = NULL;
  QueryGroupBin group;
  int active = 0;

  if (!group_label) return;
  bucket_path(path, sizeof(path), tmp_dir, group_label, bucket);
  out = fopen(path, "wb");
  if (!out) die("Could not open temporary query group bucket for writing");
  memset(&group, 0, sizeof(group));
  group.best_inter_record_index = UINT64_MAX;
  for (size_t i = 0; i < ref_count; i++) {
    SimilarityRecordBin *record = &g_records.items[refs[i].record_index];
    uint64_t position = (uint64_t)(bucket_offset + i);
    if (!active || record->query_id != group.query_id) {
      if (active) {
        group.end = position;
        if (fwrite(&group, sizeof(group), 1, out) != 1) die("Could not write temporary query group entry");
      }
      active = 1;
      group.query_id = record->query_id;
      group.reserved = 0;
      group.start = position;
      group.end = position;
      group.best_inter_record_index = UINT64_MAX;
    }
    if (record->query_taxon_id != record->subject_taxon_id && group.best_inter_record_index == UINT64_MAX) {
      group.best_inter_record_index = refs[i].record_index;
    }
  }
  if (active) {
    group.end = (uint64_t)(bucket_offset + ref_count);
    if (fwrite(&group, sizeof(group), 1, out) != 1) die("Could not write temporary query group entry");
  }
  fclose(out);
}

static void sort_bucket_file(
    const char *tmp_dir,
    const char *source_label,
    const char *sorted_label,
    size_t bucket,
    size_t expected_count,
    int (*cmp)(const void *, const void *),
    const char *range_label,
    const char *group_label,
    size_t bucket_offset) {
  char source_path[4096];
  char sorted_path[4096];
  FILE *in = NULL;
  RecordRef *refs = NULL;
  size_t ref_count = 0;

  bucket_path(source_path, sizeof(source_path), tmp_dir, source_label, bucket);
  in = fopen(source_path, "rb");
  if (!in) die("Could not open temporary ref bucket for reading");
  ref_count = ref_file_count(in);
  if (ref_count != expected_count) die("Temporary ref bucket count mismatch");
  if (ref_count) {
    refs = (RecordRef *)xmalloc(ref_count * sizeof(RecordRef));
    if (fread(refs, sizeof(RecordRef), ref_count, in) != ref_count) {
      fclose(in);
      die("Could not read temporary ref bucket");
    }
  }
  fclose(in);

  if (ref_count) qsort(refs, ref_count, sizeof(RecordRef), cmp);
  write_query_subject_range_entries(tmp_dir, range_label, bucket, refs, ref_count, bucket_offset);
  write_query_evalue_group_entries(tmp_dir, group_label, bucket, refs, ref_count, bucket_offset);

  bucket_path(sorted_path, sizeof(sorted_path), tmp_dir, sorted_label, bucket);
  in = fopen(sorted_path, "wb");
  if (!in) die("Could not open temporary ref bucket for writing sorted refs");
  if (ref_count && fwrite(refs, sizeof(RecordRef), ref_count, in) != ref_count) {
    fclose(in);
    die("Could not write sorted temporary ref bucket");
  }
  fclose(in);
  free(refs);
}

static void append_bucket_to_output(FILE *out, const char *tmp_dir, const char *label, size_t bucket) {
  char path[4096];
  char *buffer = (char *)xmalloc(COPY_BUFFER_SIZE);
  FILE *in = NULL;
  size_t bytes_read = 0;

  bucket_path(path, sizeof(path), tmp_dir, label, bucket);
  in = fopen(path, "rb");
  if (!in) die("Could not open sorted temporary ref bucket");
  while ((bytes_read = fread(buffer, 1, COPY_BUFFER_SIZE, in)) > 0) {
    if (fwrite(buffer, 1, bytes_read, out) != bytes_read) {
      fclose(in);
      free(buffer);
      die("Could not append sorted ref bucket");
    }
  }
  if (ferror(in)) {
    fclose(in);
    free(buffer);
    die("Could not read sorted temporary ref bucket");
  }
  fclose(in);
  free(buffer);
  remove(path);
}

static void flush_query_taxon_group(QueryTaxonGroupWriter *writer) {
  if (!writer || !writer->active) return;
  QueryTaxonGroupBin group;
  group.query_id = writer->query_id;
  group.subject_taxon_id = writer->subject_taxon_id;
  group.start = writer->start;
  group.end = writer->end;
  group.best_evalue_exp = writer->have_best ? writer->best_evalue_exp : INT32_MAX;
  group.best_evalue_mant = writer->have_best ? writer->best_evalue_mant : 0.0f;
  if (fwrite(&group, sizeof(group), 1, writer->handle) != 1) {
    die("Could not write query-taxon group index");
  }
  writer->count++;
}

static void update_query_taxon_group(QueryTaxonGroupWriter *writer, const SimilarityRecordBin *record, uint64_t position) {
  if (!writer) return;
  if (!writer->active || record->query_id != writer->query_id || record->subject_taxon_id != writer->subject_taxon_id) {
    flush_query_taxon_group(writer);
    writer->active = 1;
    writer->query_id = record->query_id;
    writer->subject_taxon_id = record->subject_taxon_id;
    writer->start = position;
    writer->end = position;
    writer->have_best = 0;
    writer->best_evalue_exp = 0;
    writer->best_evalue_mant = 0.0f;
  }
  if (record->query_taxon_id != record->subject_taxon_id && !writer->have_best) {
    writer->best_evalue_exp = record->evalue_exp;
    writer->best_evalue_mant = record->evalue_mant;
    writer->have_best = 1;
  }
  writer->end = position + 1;
}

static void flush_query_group(QueryGroupWriter *writer) {
  if (!writer || !writer->active) return;
  QueryGroupBin group;
  group.query_id = writer->query_id;
  group.reserved = 0;
  group.start = writer->start;
  group.end = writer->end;
  group.best_inter_record_index = writer->best_inter_record_index;
  if (fwrite(&group, sizeof(group), 1, writer->handle) != 1) {
    die("Could not write query group index");
  }
  writer->count++;
}

static void update_query_group(QueryGroupWriter *writer, const SimilarityRecordBin *record, uint64_t record_index, uint64_t position) {
  if (!writer) return;
  if (!writer->active || record->query_id != writer->query_id) {
    flush_query_group(writer);
    writer->active = 1;
    writer->query_id = record->query_id;
    writer->start = position;
    writer->end = position;
    writer->best_inter_record_index = UINT64_MAX;
  }
  if (record->query_taxon_id != record->subject_taxon_id && writer->best_inter_record_index == UINT64_MAX) {
    writer->best_inter_record_index = record_index;
  }
  writer->end = position + 1;
}

static void append_bucket_to_output_with_ranges(
    FILE *out,
    const char *tmp_dir,
    const char *label,
    size_t bucket,
    QueryRangeBin *ranges,
    size_t range_count,
    size_t *global_offset,
    QueryTaxonGroupWriter *taxon_group_writer,
    QueryGroupWriter *query_group_writer) {
  char path[4096];
  RecordRef *buffer = (RecordRef *)xmalloc(COPY_BUFFER_SIZE);
  FILE *in = NULL;
  size_t refs_read = 0;
  size_t refs_per_chunk = COPY_BUFFER_SIZE / sizeof(RecordRef);
  if (refs_per_chunk == 0) refs_per_chunk = 1;

  bucket_path(path, sizeof(path), tmp_dir, label, bucket);
  in = fopen(path, "rb");
  if (!in) die("Could not open sorted temporary ref bucket");
  while ((refs_read = fread(buffer, sizeof(RecordRef), refs_per_chunk, in)) > 0) {
    if (fwrite(buffer, sizeof(RecordRef), refs_read, out) != refs_read) {
      fclose(in);
      free(buffer);
      die("Could not append sorted ref bucket");
    }
    for (size_t i = 0; i < refs_read; i++) {
      SimilarityRecordBin *record = &g_records.items[buffer[i].record_index];
      uint32_t query_id = record->query_id;
      uint64_t position = (uint64_t)(*global_offset + i);
      if (ranges && (size_t)query_id < range_count) {
        if (ranges[query_id].start == UINT64_MAX) ranges[query_id].start = position;
        ranges[query_id].end = position + 1;
      }
      update_query_taxon_group(taxon_group_writer, record, position);
      update_query_group(query_group_writer, record, buffer[i].record_index, position);
    }
    *global_offset += refs_read;
  }
  if (ferror(in)) {
    fclose(in);
    free(buffer);
    die("Could not read sorted temporary ref bucket");
  }
  fclose(in);
  free(buffer);
  remove(path);
}

static void report_append_progress(const char *label, size_t bucket, size_t bucket_count, size_t global_offset, double stage_start) {
  if (bucket == 0 || bucket + 1 == bucket_count || (bucket + 1) % 8 == 0) {
    fprintf(stderr,
            "[build_similarity_indexes] appending %s refs: bucket %zu/%zu, %zu refs written, %.2fs elapsed\n",
            label,
            bucket + 1,
            bucket_count,
            global_offset,
            now_seconds() - stage_start);
  }
}

static void remove_bucket_files(const char *tmp_dir, const char *label) {
  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    char path[4096];
    bucket_path(path, sizeof(path), tmp_dir, label, bucket);
    remove(path);
  }
}

static size_t max_bucket_count(const size_t *bucket_counts) {
  size_t max_count = 0;
  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    if (bucket_counts[bucket] > max_count) max_count = bucket_counts[bucket];
  }
  return max_count;
}

static size_t sum_bucket_count(const size_t *bucket_counts) {
  size_t total = 0;
  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    total += bucket_counts[bucket];
  }
  return total;
}

static void compute_bucket_offsets(const size_t *bucket_counts, size_t *bucket_offsets) {
  size_t offset = 0;
  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    bucket_offsets[bucket] = offset;
    offset += bucket_counts[bucket];
  }
}

static void write_ranges_from_entry_buckets(
    const char *range_path,
    const char *tmp_dir,
    const char *range_label,
    size_t range_count,
    size_t total_refs) {
  QueryRangeBin *ranges = (QueryRangeBin *)xmalloc((range_count ? range_count : 1) * sizeof(QueryRangeBin));
  FILE *out = NULL;

  for (size_t i = 0; i < range_count; i++) {
    ranges[i].start = UINT64_MAX;
    ranges[i].end = UINT64_MAX;
  }

  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    char path[4096];
    FILE *in = NULL;
    QueryRangeEntryBin entry;
    query_range_entry_path(path, sizeof(path), tmp_dir, range_label, bucket);
    in = fopen(path, "rb");
    if (!in) die("Could not open temporary query range bucket for reading");
    while (fread(&entry, sizeof(entry), 1, in) == 1) {
      if ((size_t)entry.query_id < range_count) {
        ranges[entry.query_id].start = entry.start;
        ranges[entry.query_id].end = entry.end;
      }
    }
    if (ferror(in)) {
      fclose(in);
      die("Could not read temporary query range bucket");
    }
    fclose(in);
    remove(path);
  }

  for (size_t i = 0; i < range_count; i++) {
    if (ranges[i].start == UINT64_MAX) {
      ranges[i].start = total_refs;
      ranges[i].end = total_refs;
    }
  }

  out = fopen(range_path, "wb");
  if (!out) die("Could not open output query range index file");
  if (range_count && fwrite(ranges, sizeof(QueryRangeBin), range_count, out) != range_count) {
    fclose(out);
    die("Could not write query range index file");
  }
  fclose(out);
  free(ranges);
}

static size_t write_query_groups_from_entry_buckets(
    const char *group_path,
    const char *tmp_dir,
    const char *group_label) {
  FILE *out = fopen(group_path, "wb");
  char *buffer = (char *)xmalloc(COPY_BUFFER_SIZE);
  size_t group_count = 0;
  if (!out) die("Could not open query group index file");

  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    char path[4096];
    FILE *in = NULL;
    size_t bytes_read = 0;
    bucket_path(path, sizeof(path), tmp_dir, group_label, bucket);
    in = fopen(path, "rb");
    if (!in) die("Could not open temporary query group bucket for reading");
    while ((bytes_read = fread(buffer, 1, COPY_BUFFER_SIZE, in)) > 0) {
      if (bytes_read % sizeof(QueryGroupBin) != 0) {
        fclose(in);
        fclose(out);
        free(buffer);
        die("Temporary query group bucket is not aligned to group size");
      }
      if (fwrite(buffer, 1, bytes_read, out) != bytes_read) {
        fclose(in);
        fclose(out);
        free(buffer);
        die("Could not write query group index file");
      }
      group_count += bytes_read / sizeof(QueryGroupBin);
    }
    if (ferror(in)) {
      fclose(in);
      fclose(out);
      free(buffer);
      die("Could not read temporary query group bucket");
    }
    fclose(in);
    remove(path);
  }

  fclose(out);
  free(buffer);
  return group_count;
}

static void build_query_ref_buckets(
    const char *tmp_dir,
    const char *label,
    uint32_t max_query,
    size_t *bucket_counts) {
  double stage_start = now_seconds();
  BucketWriter bucket_writers[INDEX_BUCKET_COUNT];
  RecordRef *bucket_buffers = NULL;

  memset(bucket_counts, 0, INDEX_BUCKET_COUNT * sizeof(size_t));
  bucket_buffers = (RecordRef *)xmalloc((size_t)INDEX_BUCKET_COUNT * BUCKET_BUFFER_REFS * sizeof(RecordRef));

  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    char path[4096];
    bucket_path(path, sizeof(path), tmp_dir, label, bucket);
    bucket_writers[bucket].handle = fopen(path, "wb");
    bucket_writers[bucket].buffer = bucket_buffers + (bucket * BUCKET_BUFFER_REFS);
    bucket_writers[bucket].len = 0;
    if (!bucket_writers[bucket].handle) die("Could not open temporary ref bucket for writing");
  }
  for (size_t i = 0; i < g_records.len; i++) {
    size_t bucket = bucket_for_query(g_records.items[i].query_id, max_query);
    RecordRef ref = {(uint64_t)i};
    write_bucket_ref(&bucket_writers[bucket], ref);
    bucket_counts[bucket]++;
  }
  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    flush_bucket_writer(&bucket_writers[bucket]);
    fclose(bucket_writers[bucket].handle);
  }
  free(bucket_buffers);
  fprintf(stderr, "[build_similarity_indexes] bucketed shared query refs into %d files in %.2fs\n", INDEX_BUCKET_COUNT, now_seconds() - stage_start);
}

static void build_query_taxon_key_buckets(
    const char *tmp_dir,
    const char *label,
    uint32_t max_query,
    size_t *bucket_counts) {
  double stage_start = now_seconds();
  QueryTaxonBucketWriter bucket_writers[INDEX_BUCKET_COUNT];
  QueryTaxonRef *bucket_buffers = NULL;

  memset(bucket_counts, 0, INDEX_BUCKET_COUNT * sizeof(size_t));
  bucket_buffers = (QueryTaxonRef *)xmalloc((size_t)INDEX_BUCKET_COUNT * BUCKET_BUFFER_REFS * sizeof(QueryTaxonRef));

  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    char path[4096];
    bucket_path(path, sizeof(path), tmp_dir, label, bucket);
    bucket_writers[bucket].handle = fopen(path, "wb");
    bucket_writers[bucket].buffer = bucket_buffers + (bucket * BUCKET_BUFFER_REFS);
    bucket_writers[bucket].len = 0;
    if (!bucket_writers[bucket].handle) die("Could not open temporary query-taxon bucket for writing");
  }
  for (size_t i = 0; i < g_records.len; i++) {
    SimilarityRecordBin *record = &g_records.items[i];
    size_t bucket = bucket_for_query(record->query_id, max_query);
    QueryTaxonRef ref;
    ref.record_index = (uint64_t)i;
    ref.query_id = record->query_id;
    ref.subject_id = record->subject_id;
    ref.query_taxon_id = record->query_taxon_id;
    ref.subject_taxon_id = record->subject_taxon_id;
    ref.evalue_mant = record->evalue_mant;
    ref.evalue_exp = record->evalue_exp;
    write_query_taxon_bucket_ref(&bucket_writers[bucket], ref);
    bucket_counts[bucket]++;
  }
  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    flush_query_taxon_bucket_writer(&bucket_writers[bucket]);
    fclose(bucket_writers[bucket].handle);
  }
  free(bucket_buffers);
  fprintf(stderr, "[build_similarity_indexes] bucketed query-taxon sort keys into %d files in %.2fs\n", INDEX_BUCKET_COUNT, now_seconds() - stage_start);
}

static void sort_query_taxon_key_bucket(
    const char *tmp_dir,
    const char *source_label,
    const char *sorted_label,
    size_t bucket,
    size_t expected_count) {
  char source_path[4096];
  char sorted_path[4096];
  FILE *in = NULL;
  QueryTaxonRef *refs = NULL;
  size_t ref_count = 0;

  bucket_path(source_path, sizeof(source_path), tmp_dir, source_label, bucket);
  in = fopen(source_path, "rb");
  if (!in) die("Could not open temporary query-taxon bucket for reading");
  ref_count = query_taxon_ref_file_count(in);
  if (ref_count != expected_count) die("Temporary query-taxon bucket count mismatch");
  if (ref_count) {
    refs = (QueryTaxonRef *)xmalloc(ref_count * sizeof(QueryTaxonRef));
    if (fread(refs, sizeof(QueryTaxonRef), ref_count, in) != ref_count) {
      fclose(in);
      die("Could not read temporary query-taxon bucket");
    }
  }
  fclose(in);

  if (ref_count) qsort(refs, ref_count, sizeof(QueryTaxonRef), cmp_query_taxon_ref_best);

  bucket_path(sorted_path, sizeof(sorted_path), tmp_dir, sorted_label, bucket);
  in = fopen(sorted_path, "wb");
  if (!in) die("Could not open temporary query-taxon bucket for writing sorted refs");
  if (ref_count && fwrite(refs, sizeof(QueryTaxonRef), ref_count, in) != ref_count) {
    fclose(in);
    die("Could not write sorted temporary query-taxon bucket");
  }
  fclose(in);
  free(refs);
}

static void append_query_taxon_candidates(
    FILE *refs_out,
    FILE *groups_out,
    const char *tmp_dir,
    const char *label,
    size_t bucket,
    uint64_t *global_offset,
    size_t *group_count,
    size_t *candidate_count,
    QueryTaxonBucketWriter *candidate_writers,
    size_t *candidate_bucket_counts,
    uint32_t max_query) {
  char path[4096];
  QueryTaxonRef *buffer = (QueryTaxonRef *)xmalloc(COPY_BUFFER_SIZE);
  QueryTaxonRef *group_refs = NULL;
  FILE *in = NULL;
  size_t refs_read = 0;
  size_t refs_per_chunk = COPY_BUFFER_SIZE / sizeof(QueryTaxonRef);
  size_t group_len = 0;
  size_t group_cap = 0;
  int active = 0;
  uint32_t group_query = 0;
  uint32_t group_taxon = 0;

  if (refs_per_chunk == 0) refs_per_chunk = 1;
  bucket_path(path, sizeof(path), tmp_dir, label, bucket);
  in = fopen(path, "rb");
  if (!in) die("Could not open sorted temporary query-taxon bucket");

  while ((refs_read = fread(buffer, sizeof(QueryTaxonRef), refs_per_chunk, in)) > 0) {
    for (size_t i = 0; i < refs_read; i++) {
      QueryTaxonRef *ref = &buffer[i];
      if (!active || ref->query_id != group_query || ref->subject_taxon_id != group_taxon) {
        if (active && group_len) {
          int32_t best_exp = group_refs[0].evalue_exp;
          float best_mant = group_refs[0].evalue_mant;
          uint64_t start = *global_offset;
          uint64_t end = start;
          for (size_t j = 0; j < group_len; j++) {
            if (is_query_taxon_candidate(&group_refs[j], best_exp, best_mant)) {
              RecordRef out_ref;
              size_t candidate_bucket = bucket_for_query(group_refs[j].query_id, max_query);
              out_ref.record_index = group_refs[j].record_index;
              if (fwrite(&out_ref, sizeof(out_ref), 1, refs_out) != 1) die("Could not write compact query-taxon refs");
              write_query_taxon_bucket_ref(&candidate_writers[candidate_bucket], group_refs[j]);
              candidate_bucket_counts[candidate_bucket]++;
              end++;
            }
          }
          if (end > start) {
            QueryTaxonGroupBin group;
            group.query_id = group_query;
            group.subject_taxon_id = group_taxon;
            group.start = start;
            group.end = end;
            group.best_evalue_exp = best_exp;
            group.best_evalue_mant = best_mant;
            if (fwrite(&group, sizeof(group), 1, groups_out) != 1) die("Could not write compact query-taxon groups");
            (*group_count)++;
            *candidate_count += (size_t)(end - start);
            *global_offset = end;
          }
        }
        active = 1;
        group_query = ref->query_id;
        group_taxon = ref->subject_taxon_id;
        group_len = 0;
      }
      if (ref->query_taxon_id == ref->subject_taxon_id) continue;
      if (group_len == group_cap) {
        group_cap = group_cap ? group_cap * 2 : 16;
        group_refs = (QueryTaxonRef *)realloc(group_refs, group_cap * sizeof(QueryTaxonRef));
        if (!group_refs) die("Out of memory");
      }
      group_refs[group_len++] = *ref;
    }
  }
  if (ferror(in)) {
    fclose(in);
    free(buffer);
    free(group_refs);
    die("Could not read sorted temporary query-taxon bucket");
  }
  if (active && group_len) {
    int32_t best_exp = group_refs[0].evalue_exp;
    float best_mant = group_refs[0].evalue_mant;
    uint64_t start = *global_offset;
    uint64_t end = start;
    for (size_t j = 0; j < group_len; j++) {
      if (is_query_taxon_candidate(&group_refs[j], best_exp, best_mant)) {
        RecordRef out_ref;
        size_t candidate_bucket = bucket_for_query(group_refs[j].query_id, max_query);
        out_ref.record_index = group_refs[j].record_index;
        if (fwrite(&out_ref, sizeof(out_ref), 1, refs_out) != 1) die("Could not write compact query-taxon refs");
        write_query_taxon_bucket_ref(&candidate_writers[candidate_bucket], group_refs[j]);
        candidate_bucket_counts[candidate_bucket]++;
        end++;
      }
    }
    if (end > start) {
      QueryTaxonGroupBin group;
      group.query_id = group_query;
      group.subject_taxon_id = group_taxon;
      group.start = start;
      group.end = end;
      group.best_evalue_exp = best_exp;
      group.best_evalue_mant = best_mant;
      if (fwrite(&group, sizeof(group), 1, groups_out) != 1) die("Could not write compact query-taxon groups");
      (*group_count)++;
      *candidate_count += (size_t)(end - start);
      *global_offset = end;
    }
  }
  fclose(in);
  free(buffer);
  free(group_refs);
  remove(path);
}

static void build_and_write_compact_query_taxon_refs(
    const char *out_path,
    const char *tmp_dir,
    const char *source_label,
    const char *label,
    const size_t *bucket_counts,
    const char *query_taxon_group_path,
    const char *candidate_source_label,
    size_t *candidate_bucket_counts,
    uint32_t max_query) {
  double start = now_seconds();
  double stage_start = 0.0;
  int sort_workers = choose_capped_sort_workers(label, 16);
  FILE *refs_out = NULL;
  FILE *groups_out = NULL;
  uint64_t global_offset = 0;
  size_t group_count = 0;
  size_t candidate_count = 0;
  QueryTaxonBucketWriter candidate_writers[INDEX_BUCKET_COUNT];
  QueryTaxonRef *candidate_buffers = NULL;

  fprintf(
      stderr,
      "[build_similarity_indexes] sorting %s keys (%zu records, compact candidate output, workers=%d, largest_bucket=%zu refs)\n",
      label,
      g_records.len,
      sort_workers,
      max_bucket_count(bucket_counts));
  stage_start = now_seconds();
#ifdef _OPENMP
  if (sort_workers > 1) {
    omp_set_dynamic(0);
    omp_set_num_threads(sort_workers);
#pragma omp parallel for schedule(dynamic)
    for (int bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
      sort_query_taxon_key_bucket(tmp_dir, source_label, label, (size_t)bucket, bucket_counts[bucket]);
    }
  } else
#endif
  {
    for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
      sort_query_taxon_key_bucket(tmp_dir, source_label, label, bucket, bucket_counts[bucket]);
    }
  }
  fprintf(stderr, "[build_similarity_indexes] sorted compact %s bucket files in %.2fs\n", label, now_seconds() - stage_start);

  stage_start = now_seconds();
  refs_out = fopen(out_path, "wb");
  if (!refs_out) die("Could not open compact query-taxon ref output");
  groups_out = fopen(query_taxon_group_path, "wb");
  if (!groups_out) die("Could not open compact query-taxon group output");
  memset(candidate_bucket_counts, 0, INDEX_BUCKET_COUNT * sizeof(size_t));
  candidate_buffers = (QueryTaxonRef *)xmalloc((size_t)INDEX_BUCKET_COUNT * BUCKET_BUFFER_REFS * sizeof(QueryTaxonRef));
  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    char path[4096];
    bucket_path(path, sizeof(path), tmp_dir, candidate_source_label, bucket);
    candidate_writers[bucket].handle = fopen(path, "wb");
    candidate_writers[bucket].buffer = candidate_buffers + (bucket * BUCKET_BUFFER_REFS);
    candidate_writers[bucket].len = 0;
    if (!candidate_writers[bucket].handle) die("Could not open temporary candidate query-subject bucket");
  }
  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    append_query_taxon_candidates(refs_out, groups_out, tmp_dir, label, bucket, &global_offset, &group_count, &candidate_count, candidate_writers, candidate_bucket_counts, max_query);
  }
  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    flush_query_taxon_bucket_writer(&candidate_writers[bucket]);
    fclose(candidate_writers[bucket].handle);
  }
  free(candidate_buffers);
  fclose(groups_out);
  fclose(refs_out);
  fprintf(stderr, "[build_similarity_indexes] wrote compact query-taxon refs: %zu candidate refs across %zu groups in %.2fs\n",
          candidate_count, group_count, now_seconds() - stage_start);
  fprintf(stderr, "[build_similarity_indexes] completed compact %s refs in %.2fs total\n", label, now_seconds() - start);
}

static void sort_candidate_query_subject_bucket(
    const char *tmp_dir,
    const char *source_label,
    const char *sorted_label,
    size_t bucket,
    size_t expected_count) {
  char source_path[4096];
  char sorted_path[4096];
  FILE *in = NULL;
  QueryTaxonRef *refs = NULL;
  size_t ref_count = 0;

  bucket_path(source_path, sizeof(source_path), tmp_dir, source_label, bucket);
  in = fopen(source_path, "rb");
  if (!in) die("Could not open temporary candidate query-subject bucket for reading");
  ref_count = query_taxon_ref_file_count(in);
  if (ref_count != expected_count) die("Temporary candidate query-subject bucket count mismatch");
  if (ref_count) {
    refs = (QueryTaxonRef *)xmalloc(ref_count * sizeof(QueryTaxonRef));
    if (fread(refs, sizeof(QueryTaxonRef), ref_count, in) != ref_count) {
      fclose(in);
      die("Could not read temporary candidate query-subject bucket");
    }
  }
  fclose(in);

  if (ref_count) qsort(refs, ref_count, sizeof(QueryTaxonRef), cmp_query_taxon_ref_query_subject);

  bucket_path(sorted_path, sizeof(sorted_path), tmp_dir, sorted_label, bucket);
  in = fopen(sorted_path, "wb");
  if (!in) die("Could not open temporary candidate query-subject bucket for writing");
  if (ref_count && fwrite(refs, sizeof(QueryTaxonRef), ref_count, in) != ref_count) {
    fclose(in);
    die("Could not write sorted candidate query-subject bucket");
  }
  fclose(in);
  free(refs);
}

static void append_candidate_query_subject_bucket(
    FILE *out,
    const char *tmp_dir,
    const char *label,
    size_t bucket,
    QueryRangeBin *ranges,
    size_t range_count,
    size_t *global_offset) {
  char path[4096];
  QueryTaxonRef *buffer = (QueryTaxonRef *)xmalloc(COPY_BUFFER_SIZE);
  FILE *in = NULL;
  size_t refs_read = 0;
  size_t refs_per_chunk = COPY_BUFFER_SIZE / sizeof(QueryTaxonRef);
  if (refs_per_chunk == 0) refs_per_chunk = 1;

  bucket_path(path, sizeof(path), tmp_dir, label, bucket);
  in = fopen(path, "rb");
  if (!in) die("Could not open sorted candidate query-subject bucket");
  while ((refs_read = fread(buffer, sizeof(QueryTaxonRef), refs_per_chunk, in)) > 0) {
    for (size_t i = 0; i < refs_read; i++) {
      RecordRef out_ref;
      uint32_t query_id = buffer[i].query_id;
      uint64_t position = (uint64_t)(*global_offset + i);
      out_ref.record_index = buffer[i].record_index;
      if (fwrite(&out_ref, sizeof(out_ref), 1, out) != 1) die("Could not write candidate query-subject refs");
      if ((size_t)query_id < range_count) {
        if (ranges[query_id].start == UINT64_MAX) ranges[query_id].start = position;
        ranges[query_id].end = position + 1;
      }
    }
    *global_offset += refs_read;
  }
  if (ferror(in)) {
    fclose(in);
    free(buffer);
    die("Could not read sorted candidate query-subject bucket");
  }
  fclose(in);
  free(buffer);
  remove(path);
}

static void build_and_write_candidate_query_subject_refs(
    const char *out_path,
    const char *range_path,
    const char *tmp_dir,
    const char *source_label,
    const char *sorted_label,
    const size_t *bucket_counts,
    size_t range_count) {
  double start = now_seconds();
  double stage_start = 0.0;
  int sort_workers = choose_capped_sort_workers("compact candidate query_subject", 16);
  FILE *out = NULL;
  QueryRangeBin *ranges = NULL;
  size_t global_offset = 0;
  fprintf(stderr, "[build_similarity_indexes] sorting compact candidate query_subject refs (%zu records, workers=%d, largest_bucket=%zu refs)\n",
          sum_bucket_count(bucket_counts), sort_workers, max_bucket_count(bucket_counts));
  stage_start = now_seconds();
#ifdef _OPENMP
  if (sort_workers > 1) {
    omp_set_dynamic(0);
    omp_set_num_threads(sort_workers);
#pragma omp parallel for schedule(dynamic)
    for (int bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
      sort_candidate_query_subject_bucket(tmp_dir, source_label, sorted_label, (size_t)bucket, bucket_counts[bucket]);
    }
  } else
#endif
  {
    for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
      sort_candidate_query_subject_bucket(tmp_dir, source_label, sorted_label, bucket, bucket_counts[bucket]);
    }
  }
  fprintf(stderr, "[build_similarity_indexes] sorted compact candidate query_subject bucket files in %.2fs\n", now_seconds() - stage_start);

  stage_start = now_seconds();
  out = fopen(out_path, "wb");
  if (!out) die("Could not open compact candidate query-subject ref output");
  ranges = (QueryRangeBin *)xmalloc((range_count ? range_count : 1) * sizeof(QueryRangeBin));
  for (size_t i = 0; i < range_count; i++) {
    ranges[i].start = UINT64_MAX;
    ranges[i].end = UINT64_MAX;
  }
  for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
    append_candidate_query_subject_bucket(out, tmp_dir, sorted_label, bucket, ranges, range_count, &global_offset);
  }
  fclose(out);
  for (size_t i = 0; i < range_count; i++) {
    if (ranges[i].start == UINT64_MAX) {
      ranges[i].start = global_offset;
      ranges[i].end = global_offset;
    }
  }
  out = fopen(range_path, "wb");
  if (!out) die("Could not open compact candidate query-subject range output");
  if (range_count && fwrite(ranges, sizeof(QueryRangeBin), range_count, out) != range_count) {
    fclose(out);
    die("Could not write compact candidate query-subject ranges");
  }
  fclose(out);
  free(ranges);
  fprintf(stderr, "[build_similarity_indexes] wrote compact candidate query_subject refs (%zu refs) in %.2fs\n",
          global_offset, now_seconds() - stage_start);
  fprintf(stderr, "[build_similarity_indexes] completed compact candidate query_subject refs in %.2fs total\n", now_seconds() - start);
}

static void build_and_write_bucketed_refs(
    const char *out_path,
    const char *tmp_dir,
    const char *source_label,
    const char *label,
    int (*cmp)(const void *, const void *),
    const size_t *bucket_counts,
    const char *range_path,
    size_t range_count,
    const char *query_taxon_group_path,
    const char *query_group_path) {
  double start = now_seconds();
  double stage_start = 0.0;
  int sort_workers = 1;
  size_t bucket_offsets[INDEX_BUCKET_COUNT] = {0};
  size_t total_refs = sum_bucket_count(bucket_counts);
  const char *query_subject_range_label = (range_path && !query_taxon_group_path && !query_group_path) ? "query_subject_range_entries" : NULL;
  const char *query_evalue_group_label = (!range_path && !query_taxon_group_path && query_group_path) ? "query_evalue_group_entries" : NULL;
  size_t query_group_count = 0;

  stage_start = now_seconds();
  sort_workers = choose_sort_workers();
  compute_bucket_offsets(bucket_counts, bucket_offsets);
  fprintf(
      stderr,
      "[build_similarity_indexes] sorting %s refs (%zu records, bucketed, workers=%d, largest_bucket=%zu refs)\n",
      label,
      total_refs,
      sort_workers,
      max_bucket_count(bucket_counts));
#ifdef _OPENMP
  if (sort_workers > 1) {
    omp_set_dynamic(0);
    omp_set_num_threads(sort_workers);
#pragma omp parallel for schedule(dynamic)
    for (int bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
      sort_bucket_file(
          tmp_dir,
          source_label,
          label,
          (size_t)bucket,
          bucket_counts[bucket],
          cmp,
          query_subject_range_label,
          query_evalue_group_label,
          bucket_offsets[bucket]);
    }
  } else
#endif
  {
    for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
      sort_bucket_file(
          tmp_dir,
          source_label,
          label,
          bucket,
          bucket_counts[bucket],
          cmp,
          query_subject_range_label,
          query_evalue_group_label,
          bucket_offsets[bucket]);
    }
  }
  fprintf(stderr, "[build_similarity_indexes] sorted %s bucket files in %.2fs\n", label, now_seconds() - stage_start);

  stage_start = now_seconds();
  fprintf(stderr, "[build_similarity_indexes] appending %s bucket files into final index\n", label);
  FILE *out = fopen(out_path, "wb");
  QueryTaxonGroupWriter taxon_group_writer = {0};
  QueryGroupWriter query_group_writer = {0};
  if (!out) die("Could not open output ref index file");
  if (query_taxon_group_path) {
    taxon_group_writer.handle = fopen(query_taxon_group_path, "wb");
    if (!taxon_group_writer.handle) die("Could not open query-taxon group index file");
  }
  if (query_group_path && !query_evalue_group_label) {
    query_group_writer.handle = fopen(query_group_path, "wb");
    if (!query_group_writer.handle) die("Could not open query group index file");
  }
  if (query_subject_range_label || query_evalue_group_label) {
    size_t global_offset = 0;
    for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
      append_bucket_to_output(out, tmp_dir, label, bucket);
      global_offset += bucket_counts[bucket];
      report_append_progress(label, bucket, INDEX_BUCKET_COUNT, global_offset, stage_start);
    }
    if (query_subject_range_label) {
      write_ranges_from_entry_buckets(range_path, tmp_dir, query_subject_range_label, range_count, total_refs);
      fprintf(stderr, "[build_similarity_indexes] wrote query-subject ranges (%zu queries)\n", range_count);
    }
    if (query_evalue_group_label) {
      query_group_count = write_query_groups_from_entry_buckets(query_group_path, tmp_dir, query_evalue_group_label);
    }
  } else if (range_path || query_taxon_group_path || query_group_path) {
    QueryRangeBin *ranges = (QueryRangeBin *)xmalloc((range_count ? range_count : 1) * sizeof(QueryRangeBin));
    size_t global_offset = 0;
    if (range_path) {
      for (size_t i = 0; i < range_count; i++) {
        ranges[i].start = UINT64_MAX;
        ranges[i].end = UINT64_MAX;
      }
    }
    for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
      append_bucket_to_output_with_ranges(out, tmp_dir, label, bucket, range_path ? ranges : NULL, range_count, &global_offset, query_taxon_group_path ? &taxon_group_writer : NULL, query_group_path ? &query_group_writer : NULL);
      report_append_progress(label, bucket, INDEX_BUCKET_COUNT, global_offset, stage_start);
    }
    flush_query_taxon_group(&taxon_group_writer);
    flush_query_group(&query_group_writer);
    if (range_path) {
      for (size_t i = 0; i < range_count; i++) {
        if (ranges[i].start == UINT64_MAX) {
          ranges[i].start = g_records.len;
          ranges[i].end = g_records.len;
        }
      }
      FILE *ranges_out = fopen(range_path, "wb");
      if (!ranges_out) die("Could not open output query range index file");
      if (range_count && fwrite(ranges, sizeof(QueryRangeBin), range_count, ranges_out) != range_count) {
        fclose(ranges_out);
        die("Could not write query range index file");
      }
      fclose(ranges_out);
      fprintf(stderr, "[build_similarity_indexes] wrote query-subject ranges (%zu queries)\n", range_count);
    }
    free(ranges);
  } else {
    for (size_t bucket = 0; bucket < INDEX_BUCKET_COUNT; bucket++) {
      append_bucket_to_output(out, tmp_dir, label, bucket);
      if (bucket == 0 || bucket + 1 == INDEX_BUCKET_COUNT || (bucket + 1) % 8 == 0) {
        fprintf(stderr,
                "[build_similarity_indexes] appending %s refs: bucket %zu/%d, %.2fs elapsed\n",
                label,
                bucket + 1,
                INDEX_BUCKET_COUNT,
                now_seconds() - stage_start);
      }
    }
  }
  if (taxon_group_writer.handle) fclose(taxon_group_writer.handle);
  if (query_group_writer.handle) fclose(query_group_writer.handle);
  fclose(out);
  if (query_taxon_group_path) {
    fprintf(stderr, "[build_similarity_indexes] wrote query-taxon groups (%zu groups)\n", taxon_group_writer.count);
  }
  if (query_group_path) {
    fprintf(stderr, "[build_similarity_indexes] wrote query-evalue groups (%zu groups)\n",
            query_evalue_group_label ? query_group_count : query_group_writer.count);
  }
  fprintf(stderr, "[build_similarity_indexes] wrote %s refs in %.2fs\n", label, now_seconds() - stage_start);
  fprintf(stderr, "[build_similarity_indexes] completed %s refs in %.2fs total\n", label, now_seconds() - start);
}

int main(int argc, char **argv) {
  if (argc != 3 && argc != 4 && argc != 5) {
    fprintf(stderr, "usage: build_similarity_indexes similarities.bin out_dir [threads] [mode]\n");
    fprintf(stderr, "mode: full (default), ortholog, or stats\n");
    return 1;
  }

  const char *binary_path = argv[1];
  const char *out_dir = argv[2];
  const char *mode = argc == 5 ? argv[4] : "full";
  int stats_only = strcmp(mode, "stats") == 0;
  int ortholog_only = strcmp(mode, "ortholog") == 0;
  if (!stats_only && !ortholog_only && strcmp(mode, "full") != 0) die("Invalid index build mode");
  if (argc == 4) {
    char *end = NULL;
    long parsed_threads = strtol(argv[3], &end, 10);
    if (end == argv[3] || parsed_threads < 1) {
      die("Invalid thread count");
    }
    if (parsed_threads > INDEX_BUCKET_COUNT) parsed_threads = INDEX_BUCKET_COUNT;
    g_requested_threads = (int)parsed_threads;
  }
#ifdef _OPENMP
  fprintf(stderr, "[build_similarity_indexes] OpenMP enabled; requested_workers=%d, max_threads=%d\n",
          get_requested_thread_count(), omp_get_max_threads());
#else
  fprintf(stderr, "[build_similarity_indexes] OpenMP not enabled in this binary\n");
#endif
  double total_start = now_seconds();
  double stage_start = 0.0;
  char query_taxon_path[4096];
  char candidate_query_subject_path[4096];
  char query_subject_path[4096];
  char query_evalue_path[4096];
  char candidate_query_subject_ranges_path[4096];
  char query_subject_ranges_path[4096];
  char query_taxon_groups_path[4096];
  char query_evalue_groups_path[4096];
  char tmp_dir[4096];
  size_t bucket_counts[INDEX_BUCKET_COUNT] = {0};
  size_t query_taxon_bucket_counts[INDEX_BUCKET_COUNT] = {0};
  size_t candidate_query_subject_bucket_counts[INDEX_BUCKET_COUNT] = {0};
  SimilarityStats stats;
  uint32_t max_query = 0;

  stage_start = now_seconds();
  g_records = read_binary_records(binary_path);
  fprintf(stderr, "[build_similarity_indexes] loaded %zu similarity records in %.2fs\n", g_records.len, now_seconds() - stage_start);
  log_memory_status("after loading similarities");
  stats = compute_similarity_stats();
  max_query = stats.max_query_id;
  write_similarity_stats(out_dir, &stats, g_records.len);
  fprintf(stderr,
          "[build_similarity_indexes] wrote similarity stats: max_query=%u, zero_evalue_score_exp=%d\n",
          stats.max_query_id,
          stats.zero_evalue_score_exp);
  if (stats_only) {
    release_records(&g_records);
    fprintf(stderr, "[build_similarity_indexes] wrote similarity stats in %.2fs total\n", now_seconds() - total_start);
    return 0;
  }

  join_path(query_taxon_path, sizeof(query_taxon_path), out_dir, "refs.query_taxon_best.bin");
  join_path(candidate_query_subject_path, sizeof(candidate_query_subject_path), out_dir, "refs.query_taxon_best.query_subject.bin");
  join_path(query_subject_path, sizeof(query_subject_path), out_dir, "refs.query_subject.bin");
  join_path(query_evalue_path, sizeof(query_evalue_path), out_dir, "refs.query_evalue.bin");
  join_path(candidate_query_subject_ranges_path, sizeof(candidate_query_subject_ranges_path), out_dir, "ranges.query_taxon_best.query_subject.bin");
  join_path(query_subject_ranges_path, sizeof(query_subject_ranges_path), out_dir, "ranges.query_subject.bin");
  join_path(query_taxon_groups_path, sizeof(query_taxon_groups_path), out_dir, "groups.query_taxon_best.bin");
  join_path(query_evalue_groups_path, sizeof(query_evalue_groups_path), out_dir, "groups.query_evalue.bin");

  if (snprintf(tmp_dir, sizeof(tmp_dir), "%s/.orthomclx_query_buckets", out_dir) >= (int)sizeof(tmp_dir)) {
    die("Temporary bucket directory path too long");
  }
  make_dir_if_needed(tmp_dir);

  build_query_taxon_key_buckets(tmp_dir, "query_taxon_keys", max_query, query_taxon_bucket_counts);
  log_memory_status("after query-taxon key buckets");
  build_and_write_compact_query_taxon_refs(query_taxon_path, tmp_dir, "query_taxon_keys", "query_taxon_best", query_taxon_bucket_counts, query_taxon_groups_path, "query_taxon_candidate_query_subject", candidate_query_subject_bucket_counts, max_query);
  log_memory_status("after compact query-taxon refs");
  remove_bucket_files(tmp_dir, "query_taxon_keys");
  build_and_write_candidate_query_subject_refs(candidate_query_subject_path, candidate_query_subject_ranges_path, tmp_dir, "query_taxon_candidate_query_subject", "query_taxon_candidate_query_subject_sorted", candidate_query_subject_bucket_counts, (size_t)max_query + 1);
  log_memory_status("after compact candidate query-subject refs");
  remove_bucket_files(tmp_dir, "query_taxon_candidate_query_subject");

  if (ortholog_only) {
    rmdir(tmp_dir);
    release_records(&g_records);
    fprintf(stderr, "[build_similarity_indexes] wrote ortholog-only reusable reference indexes in %.2fs total\n", now_seconds() - total_start);
    return 0;
  }

  build_query_ref_buckets(tmp_dir, "query", max_query, bucket_counts);
  log_memory_status("after shared query buckets");
  build_and_write_bucketed_refs(query_subject_path, tmp_dir, "query", "query_subject", cmp_ref_query_subject, bucket_counts, query_subject_ranges_path, (size_t)max_query + 1, NULL, NULL);
  log_memory_status("after full query-subject refs");
  build_and_write_bucketed_refs(query_evalue_path, tmp_dir, "query", "query_evalue", cmp_ref_query_evalue, bucket_counts, NULL, 0, NULL, query_evalue_groups_path);
  log_memory_status("after full query-evalue refs");
  remove_bucket_files(tmp_dir, "query");
  rmdir(tmp_dir);

  release_records(&g_records);
  fprintf(stderr, "[build_similarity_indexes] wrote reusable reference indexes in %.2fs total\n", now_seconds() - total_start);
  return 0;
}
