#include <ctype.h>
#include <dirent.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>

typedef struct {
  char *key;
  uint32_t value;
  int in_use;
} HashEntry;

typedef struct {
  HashEntry *entries;
  size_t capacity;
  size_t size;
} HashMap;

typedef struct {
  char *gene_id;
  char *taxon;
  uint32_t protein_idx;
  uint32_t taxon_idx;
  int length;
} GeneRecord;

typedef struct {
  GeneRecord *records;
  size_t capacity;
  size_t size;
  HashMap by_gene;
} GeneTable;

typedef struct {
  char **items;
  size_t size;
  size_t capacity;
  HashMap index;
} StringIndex;

typedef struct {
  int start;
  int end;
} Span;

typedef struct {
  Span *items;
  size_t size;
  size_t capacity;
} SpanVec;

typedef struct {
  char **items;
  size_t size;
  size_t capacity;
} StringVec;

typedef struct {
  char *query_id;
  char *subject_id;
  uint32_t query_idx;
  uint32_t subject_idx;
  uint32_t query_taxon_idx;
  uint32_t subject_taxon_idx;
  int query_length;
  int subject_length;
  int query_shorter;
  float evalue_mant;
  int32_t evalue_exp;
  double total_identities;
  int total_length;
  SpanVec spans;
  int active;
} SubjectAccumulator;

#define IO_BUFFER_BYTES (8U * 1024U * 1024U)

#pragma pack(push, 1)
typedef struct {
  uint32_t query_idx;
  uint32_t subject_idx;
  uint32_t query_taxon_idx;
  uint32_t subject_taxon_idx;
  float evalue_mant;
  int32_t evalue_exp;
  float percent_identity;
  float percent_match;
} SimilarityRecordPacked;
#pragma pack(pop)

typedef struct {
  uint64_t record_count;
} ShardMetadata;

static void die(const char *message) {
  fprintf(stderr, "%s\n", message);
  exit(1);
}

static void die_missing_blast_protein(
  const char *blast_path,
  uint64_t line_number,
  const char *role,
  const char *protein_id
) {
  fprintf(
    stderr,
    "[parse_blast_compiled] BLAST protein not found in FASTA catalog: file=%s line=%llu role=%s id=%s\n",
    blast_path,
    (unsigned long long)line_number,
    role,
    protein_id
  );
  exit(1);
}

static double now_seconds(void) {
  struct timespec ts;
  timespec_get(&ts, TIME_UTC);
  return (double)ts.tv_sec + (double)ts.tv_nsec / 1000000000.0;
}

static void report_parser_progress(uint64_t line_number, uint64_t record_count, size_t protein_count, size_t taxon_count) {
  if (taxon_count > 0) {
    fprintf(stderr,
            "[parse_blast_compiled] processed %llu BLAST lines, wrote %llu similarity records, catalog has %zu proteins across %zu taxa\n",
            (unsigned long long) line_number,
            (unsigned long long) record_count,
            protein_count,
            taxon_count);
  } else {
    fprintf(stderr,
            "[parse_blast_compiled] processed %llu BLAST lines, wrote %llu similarity records, catalog has %zu proteins\n",
            (unsigned long long) line_number,
            (unsigned long long) record_count,
            protein_count);
  }
}

static int is_split_space(char ch) {
  return ch == ' ' || ch == '\t';
}

static int split_whitespace_fields(char *line, char **fields, int max_fields) {
  int count = 0;
  char *cursor = line;
  while (*cursor) {
    while (*cursor && is_split_space(*cursor)) {
      cursor++;
    }
    if (!*cursor) {
      break;
    }
    if (count >= max_fields) {
      return max_fields + 1;
    }
    fields[count++] = cursor;
    while (*cursor && !is_split_space(*cursor)) {
      cursor++;
    }
    if (*cursor) {
      *cursor = '\0';
      cursor++;
    }
  }
  return count;
}

static void *xmalloc(size_t size) {
  void *ptr = malloc(size);
  if (ptr == NULL) {
    die("Out of memory");
  }
  return ptr;
}

static void *xcalloc(size_t count, size_t size) {
  void *ptr = calloc(count, size);
  if (ptr == NULL) {
    die("Out of memory");
  }
  return ptr;
}

static void *xrealloc(void *ptr, size_t size) {
  void *result = realloc(ptr, size);
  if (result == NULL) {
    die("Out of memory");
  }
  return result;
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
      if (length == 0) {
        return 0;
      }
      break;
    }
    if (length + 1 >= *capacity) {
      *capacity *= 2;
      *buffer = (char *)xrealloc(*buffer, *capacity);
    }
    (*buffer)[length++] = (char)ch;
    if (ch == '\n') {
      break;
    }
  }
  (*buffer)[length] = '\0';
  return 1;
}

static char *xstrdup(const char *value) {
  size_t length = strlen(value);
  char *copy = (char *) xmalloc(length + 1);
  memcpy(copy, value, length + 1);
  return copy;
}

static uint64_t hash_string(const char *value) {
  uint64_t hash = 1469598103934665603ULL;
  while (*value) {
    hash ^= (unsigned char) *value++;
    hash *= 1099511628211ULL;
  }
  return hash;
}

static void hashmap_init(HashMap *map, size_t capacity) {
  map->capacity = capacity;
  map->size = 0;
  map->entries = (HashEntry *) xcalloc(capacity, sizeof(HashEntry));
}

static void hashmap_free(HashMap *map) {
  free(map->entries);
  map->entries = NULL;
  map->capacity = 0;
  map->size = 0;
}

static void hashmap_grow(HashMap *map) {
  HashEntry *old_entries = map->entries;
  size_t old_capacity = map->capacity;
  hashmap_init(map, old_capacity * 2);
  for (size_t i = 0; i < old_capacity; i++) {
    if (!old_entries[i].in_use) {
      continue;
    }
    uint64_t hash = hash_string(old_entries[i].key);
    size_t index = (size_t) (hash % map->capacity);
    while (map->entries[index].in_use) {
      index = (index + 1) % map->capacity;
    }
    map->entries[index] = old_entries[i];
    map->size++;
  }
  free(old_entries);
}

static int hashmap_get(const HashMap *map, const char *key, uint32_t *value) {
  if (map->capacity == 0) {
    return 0;
  }
  uint64_t hash = hash_string(key);
  size_t index = (size_t) (hash % map->capacity);
  for (;;) {
    HashEntry *entry = &map->entries[index];
    if (!entry->in_use) {
      return 0;
    }
    if (strcmp(entry->key, key) == 0) {
      if (value) {
        *value = entry->value;
      }
      return 1;
    }
    index = (index + 1) % map->capacity;
  }
}

static void hashmap_put(HashMap *map, char *key_owned, uint32_t value) {
  if ((map->size + 1) * 10 >= map->capacity * 7) {
    hashmap_grow(map);
  }
  uint64_t hash = hash_string(key_owned);
  size_t index = (size_t) (hash % map->capacity);
  while (map->entries[index].in_use) {
    if (strcmp(map->entries[index].key, key_owned) == 0) {
      map->entries[index].value = value;
      free(key_owned);
      return;
    }
    index = (index + 1) % map->capacity;
  }
  map->entries[index].key = key_owned;
  map->entries[index].value = value;
  map->entries[index].in_use = 1;
  map->size++;
}

static void string_index_init(StringIndex *index) {
  index->items = NULL;
  index->size = 0;
  index->capacity = 0;
  hashmap_init(&index->index, 1024);
}

static int cmp_cstring_ptr(const void *left, const void *right) {
  const char *const *a = (const char *const *)left;
  const char *const *b = (const char *const *)right;
  return strcmp(*a, *b);
}

static void string_vec_init(StringVec *vec) {
  vec->items = NULL;
  vec->size = 0;
  vec->capacity = 0;
}

static void string_vec_push(StringVec *vec, const char *value) {
  if (vec->size == vec->capacity) {
    vec->capacity = vec->capacity == 0 ? 16 : vec->capacity * 2;
    vec->items = (char **)xrealloc(vec->items, vec->capacity * sizeof(char *));
  }
  vec->items[vec->size++] = xstrdup(value);
}

static void string_vec_sort(StringVec *vec) {
  qsort(vec->items, vec->size, sizeof(char *), cmp_cstring_ptr);
}

static void string_vec_free(StringVec *vec) {
  size_t i = 0;
  for (i = 0; i < vec->size; i++) {
    free(vec->items[i]);
  }
  free(vec->items);
  vec->items = NULL;
  vec->size = 0;
  vec->capacity = 0;
}

static void string_index_free(StringIndex *index) {
  for (size_t i = 0; i < index->size; i++) {
    free(index->items[i]);
  }
  free(index->items);
  hashmap_free(&index->index);
}

static uint32_t string_index_get_or_add(StringIndex *index, const char *value) {
  uint32_t existing = 0;
  if (hashmap_get(&index->index, value, &existing)) {
    return existing;
  }
  if (index->size == index->capacity) {
    index->capacity = index->capacity == 0 ? 64 : index->capacity * 2;
    index->items = (char **) xrealloc(index->items, index->capacity * sizeof(char *));
  }
  uint32_t new_index = (uint32_t) index->size;
  char *copy = xstrdup(value);
  index->items[index->size++] = copy;
  hashmap_put(&index->index, xstrdup(value), new_index);
  return new_index;
}

static int string_index_contains(const StringIndex *index, const char *value) {
  return hashmap_get(&index->index, value, NULL);
}

static void gene_table_init(GeneTable *table) {
  table->records = NULL;
  table->size = 0;
  table->capacity = 0;
  hashmap_init(&table->by_gene, 2048);
}

static void gene_table_free(GeneTable *table) {
  for (size_t i = 0; i < table->size; i++) {
    free(table->records[i].gene_id);
    free(table->records[i].taxon);
  }
  free(table->records);
  hashmap_free(&table->by_gene);
}

static void gene_table_init_capacity(GeneTable *table, size_t capacity) {
  table->records = (GeneRecord *)xcalloc(capacity ? capacity : 1, sizeof(GeneRecord));
  table->size = 0;
  table->capacity = capacity ? capacity : 1;
  hashmap_init(&table->by_gene, 2048);
}

static void gene_table_add(
  GeneTable *table,
  const char *gene_id,
  const char *taxon,
  uint32_t protein_idx,
  uint32_t taxon_idx,
  int length
) {
  uint32_t existing = 0;
  if (hashmap_get(&table->by_gene, gene_id, &existing)) {
    fprintf(stderr, "Duplicate: %s\n", gene_id);
    die("Duplicate gene ID found in FASTA input");
  }
  if (table->size == table->capacity) {
    table->capacity = table->capacity == 0 ? 1024 : table->capacity * 2;
    table->records = (GeneRecord *) xrealloc(table->records, table->capacity * sizeof(GeneRecord));
  }
  uint32_t index = (uint32_t) table->size;
  table->records[index].gene_id = xstrdup(gene_id);
  table->records[index].taxon = xstrdup(taxon);
  table->records[index].protein_idx = protein_idx;
  table->records[index].taxon_idx = taxon_idx;
  table->records[index].length = length;
  table->size++;
  hashmap_put(&table->by_gene, xstrdup(gene_id), index);
}

static void gene_table_add_owned(
  GeneTable *table,
  char *gene_id,
  char *taxon,
  uint32_t protein_idx,
  uint32_t taxon_idx,
  int length
) {
  uint32_t existing = 0;
  if (hashmap_get(&table->by_gene, gene_id, &existing)) {
    fprintf(stderr, "Duplicate: %s\n", gene_id);
    die("Duplicate gene ID found in FASTA catalog");
  }
  if (table->size == table->capacity) {
    table->capacity = table->capacity == 0 ? 1024 : table->capacity * 2;
    table->records = (GeneRecord *) xrealloc(table->records, table->capacity * sizeof(GeneRecord));
  }
  uint32_t index = (uint32_t) table->size;
  table->records[index].gene_id = gene_id;
  table->records[index].taxon = taxon;
  table->records[index].protein_idx = protein_idx;
  table->records[index].taxon_idx = taxon_idx;
  table->records[index].length = length;
  table->size++;
  hashmap_put(&table->by_gene, xstrdup(gene_id), index);
}

static const GeneRecord *gene_table_get(const GeneTable *table, const char *gene_id) {
  uint32_t index = 0;
  if (!hashmap_get(&table->by_gene, gene_id, &index)) {
    return NULL;
  }
  return &table->records[index];
}

static void span_vec_init(SpanVec *vec) {
  vec->items = NULL;
  vec->size = 0;
  vec->capacity = 0;
}

static void span_vec_free(SpanVec *vec) {
  free(vec->items);
  vec->items = NULL;
  vec->size = 0;
  vec->capacity = 0;
}

static void span_vec_clear(SpanVec *vec) {
  vec->size = 0;
}

static void span_vec_push(SpanVec *vec, int start, int end) {
  if (vec->size == vec->capacity) {
    vec->capacity = vec->capacity == 0 ? 16 : vec->capacity * 2;
    vec->items = (Span *) xrealloc(vec->items, vec->capacity * sizeof(Span));
  }
  vec->items[vec->size].start = start;
  vec->items[vec->size].end = end;
  vec->size++;
}

static int span_compare(const void *left, const void *right) {
  const Span *a = (const Span *) left;
  const Span *b = (const Span *) right;
  int a_start = a->start < a->end ? a->start : a->end;
  int b_start = b->start < b->end ? b->start : b->end;
  if (a_start < b_start) return -1;
  if (a_start > b_start) return 1;
  return 0;
}

static int compute_non_overlapping_match_length(SpanVec *vec) {
  if (vec->size == 0) {
    return 0;
  }
  qsort(vec->items, vec->size, sizeof(Span), span_compare);
  int start = vec->items[0].start < vec->items[0].end ? vec->items[0].start : vec->items[0].end;
  int end = vec->items[0].start < vec->items[0].end ? vec->items[0].end : vec->items[0].start;
  int length = 0;
  for (size_t i = 1; i < vec->size; i++) {
    int hsp_start = vec->items[i].start < vec->items[i].end ? vec->items[i].start : vec->items[i].end;
    int hsp_end = vec->items[i].start < vec->items[i].end ? vec->items[i].end : vec->items[i].start;
    if (hsp_end <= end) {
      continue;
    }
    if (hsp_start <= end) {
      end = hsp_end;
    } else {
      length += end - start + 1;
      start = hsp_start;
      end = hsp_end;
    }
  }
  length += end - start + 1;
  return length;
}

static void ensure_parent_dir(const char *path) {
  char buffer[4096];
  size_t length = strlen(path);
  if (length >= sizeof(buffer)) {
    die("Path too long");
  }
  memcpy(buffer, path, length + 1);
  for (size_t i = 1; i < length; i++) {
    if (buffer[i] == '/') {
      buffer[i] = '\0';
      mkdir(buffer, 0777);
      buffer[i] = '/';
    }
  }
  mkdir(buffer, 0777);
}

static char *trim_line(char *line) {
  size_t length = strlen(line);
  while (length > 0 && (line[length - 1] == '\n' || line[length - 1] == '\r')) {
    line[--length] = '\0';
  }
  return line;
}

static int has_suffix(const char *value, const char *suffix) {
  size_t value_len = strlen(value);
  size_t suffix_len = strlen(suffix);
  if (value_len < suffix_len) {
    return 0;
  }
  return strcmp(value + value_len - suffix_len, suffix) == 0;
}

static size_t fasta_stem_length(const char *name) {
  if (has_suffix(name, ".fasta")) {
    return strlen(name) - strlen(".fasta");
  }
  if (has_suffix(name, ".faa")) {
    return strlen(name) - strlen(".faa");
  }
  if (has_suffix(name, ".fa")) {
    return strlen(name) - strlen(".fa");
  }
  return 0;
}

static void read_species_filter(const char *path, StringIndex *species_filter) {
  FILE *handle = fopen(path, "r");
  if (handle == NULL) {
    die("Could not open species list");
  }
  char *line = NULL;
  size_t cap = 0;
  while (read_line_alloc(handle, &line, &cap)) {
    trim_line(line);
    char *cursor = line;
    while (*cursor && isspace((unsigned char)*cursor)) cursor++;
    if (*cursor == '\0' || *cursor == '#') {
      continue;
    }
    char *end = cursor;
    while (*end && !isspace((unsigned char)*end)) end++;
    *end = '\0';
    string_index_get_or_add(species_filter, cursor);
  }
  free(line);
  fclose(handle);
  if (species_filter->size == 0) {
    die("Species list is empty");
  }
}

static void read_fasta_lengths(
  const char *fasta_dir,
  GeneTable *genes,
  StringIndex *proteins,
  StringIndex *taxa,
  const StringIndex *species_filter
) {
  DIR *directory = opendir(fasta_dir);
  if (directory == NULL) {
    die("Could not open FASTA directory");
  }
  struct dirent *entry = NULL;
  StringVec fasta_files;
  string_vec_init(&fasta_files);
  while ((entry = readdir(directory)) != NULL) {
    const char *name = entry->d_name;
    if (name[0] == '.') {
      continue;
    }
    if (fasta_stem_length(name) != 0) {
      string_vec_push(&fasta_files, name);
    }
  }
  closedir(directory);
  string_vec_sort(&fasta_files);

  for (size_t file_index = 0; file_index < fasta_files.size; file_index++) {
    const char *name = fasta_files.items[file_index];
    size_t stem_len = fasta_stem_length(name);
    char path[4096];
    snprintf(path, sizeof(path), "%s/%s", fasta_dir, name);
    FILE *handle = fopen(path, "r");
    if (handle == NULL) {
      string_vec_free(&fasta_files);
      die("Could not open FASTA file");
    }
    char taxon[256];
    if (stem_len >= sizeof(taxon)) {
      fclose(handle);
      string_vec_free(&fasta_files);
      die("Taxon name too long");
    }
    memcpy(taxon, name, stem_len);
    taxon[stem_len] = '\0';
    if (species_filter != NULL && !string_index_contains(species_filter, taxon)) {
      fclose(handle);
      continue;
    }
    {
      uint32_t taxon_idx = string_index_get_or_add(taxa, taxon);

      char *line = NULL;
      size_t line_capacity = 0;
      char *gene_id = NULL;
      uint32_t gene_idx = 0;
      int gene_length = 0;
      while (read_line_alloc(handle, &line, &line_capacity)) {
        trim_line(line);
        if (line[0] == '\0') {
          continue;
        }
        if (line[0] == '>') {
          if (gene_id != NULL) {
            gene_table_add(genes, gene_id, taxon, gene_idx, taxon_idx, gene_length);
            free(gene_id);
          }
          char *cursor = line + 1;
          while (*cursor && isspace((unsigned char) *cursor)) cursor++;
          char *end = cursor;
          while (*end && !isspace((unsigned char) *end)) end++;
          char saved = *end;
          *end = '\0';
          gene_id = xstrdup(cursor);
          gene_idx = string_index_get_or_add(proteins, cursor);
          *end = saved;
          gene_length = 0;
        } else {
          gene_length += (int) strlen(line);
        }
      }
      if (gene_id != NULL) {
        gene_table_add(genes, gene_id, taxon, gene_idx, taxon_idx, gene_length);
        free(gene_id);
      }
      free(line);
      fclose(handle);
    }
  }
  string_vec_free(&fasta_files);
}

static void format_evalue(const char *evalue_text, float *mant_out, int32_t *exp_out) {
  char normalized[128];
  if (evalue_text[0] == 'e' || evalue_text[0] == 'E') {
    snprintf(normalized, sizeof(normalized), "1%s", evalue_text);
  } else {
    snprintf(normalized, sizeof(normalized), "%s", evalue_text);
  }
  double value = strtod(normalized, NULL);
  char scientific[128];
  snprintf(scientific, sizeof(scientific), "%.3e", value);
  char *e_ptr = strchr(scientific, 'e');
  if (e_ptr == NULL) {
    die("Could not parse e-value");
  }
  *e_ptr = '\0';
  double mantissa = strtod(scientific, NULL);
  int exponent = (int) strtol(e_ptr + 1, NULL, 10);
  mantissa = floor(mantissa * 100.0 + 0.5) / 100.0;
  *mant_out = (float) mantissa;
  *exp_out = exponent;
}

static float round_tenth(double value) {
  return (float) (floor(value * 10.0 + 0.5) / 10.0);
}

static void accumulator_init(SubjectAccumulator *acc) {
  memset(acc, 0, sizeof(*acc));
  span_vec_init(&acc->spans);
}

static void accumulator_reset(SubjectAccumulator *acc) {
  free(acc->query_id);
  free(acc->subject_id);
  acc->query_id = NULL;
  acc->subject_id = NULL;
  acc->active = 0;
  span_vec_clear(&acc->spans);
  acc->total_identities = 0.0;
  acc->total_length = 0;
}

static void accumulator_free(SubjectAccumulator *acc) {
  accumulator_reset(acc);
  span_vec_free(&acc->spans);
}

static void accumulator_start(
  SubjectAccumulator *acc,
  const char *query_id,
  const char *subject_id,
  uint32_t query_idx,
  uint32_t subject_idx,
  uint32_t query_taxon_idx,
  uint32_t subject_taxon_idx,
  const GeneRecord *query_gene,
  const GeneRecord *subject_gene,
  const char *evalue_text
) {
  accumulator_reset(acc);
  acc->query_id = xstrdup(query_id);
  acc->subject_id = xstrdup(subject_id);
  acc->query_idx = query_idx;
  acc->subject_idx = subject_idx;
  acc->query_taxon_idx = query_taxon_idx;
  acc->subject_taxon_idx = subject_taxon_idx;
  acc->query_length = query_gene->length;
  acc->subject_length = subject_gene->length;
  acc->query_shorter = query_gene->length < subject_gene->length;
  format_evalue(evalue_text, &acc->evalue_mant, &acc->evalue_exp);
  acc->active = 1;
}

static void write_accumulator_record(
  SubjectAccumulator *acc,
  FILE *binary_handle,
  uint64_t *record_count,
  uint64_t *zero_evalue_count
) {
  if (!acc->active) {
    return;
  }
  int non_overlap = compute_non_overlapping_match_length(&acc->spans);
  int shorter_length = acc->query_shorter ? acc->query_length : acc->subject_length;
  SimilarityRecordPacked record;
  record.query_idx = acc->query_idx;
  record.subject_idx = acc->subject_idx;
  record.query_taxon_idx = acc->query_taxon_idx;
  record.subject_taxon_idx = acc->subject_taxon_idx;
  record.evalue_mant = acc->evalue_mant;
  record.evalue_exp = acc->evalue_exp;
  record.percent_identity = round_tenth(acc->total_identities / (double) acc->total_length);
  record.percent_match = round_tenth(non_overlap * 100.0 / (double) shorter_length);
  if (record.evalue_mant == 0.0f && record.evalue_exp == 0) {
    (*zero_evalue_count)++;
  }
  if (fwrite(&record, sizeof(record), 1, binary_handle) != 1) {
    die("Could not write compiled similarity record");
  }
  (*record_count)++;
}

static ShardMetadata scan_binary_metadata(const char *binary_path) {
  FILE *handle = fopen(binary_path, "rb");
  ShardMetadata metadata;
  SimilarityRecordPacked record;
  metadata.record_count = 0;
  if (handle == NULL) {
    die("Could not open binary file while scanning shard metadata");
  }
  while (fread(&record, sizeof(record), 1, handle) == 1) {
    metadata.record_count++;
  }
  if (ferror(handle)) {
    fclose(handle);
    die("Could not read binary file while scanning shard metadata");
  }
  fclose(handle);
  return metadata;
}

static void write_shard_metadata(const char *path, const ShardMetadata *metadata) {
  FILE *handle = fopen(path, "w");
  if (handle == NULL) {
    die("Could not write compiled BLAST shard metadata");
  }
  fprintf(handle, "records\t%llu\n", (unsigned long long)metadata->record_count);
  fclose(handle);
}

static int read_shard_metadata(const char *path, ShardMetadata *metadata) {
  FILE *handle = fopen(path, "r");
  char key[128];
  char value[128];
  metadata->record_count = 0;
  if (handle == NULL) {
    return 0;
  }
  while (fscanf(handle, "%127[^\t]\t%127[^\n]\n", key, value) == 2) {
    if (strcmp(key, "records") == 0) {
      metadata->record_count = (uint64_t)strtoull(value, NULL, 10);
    }
  }
  fclose(handle);
  return 1;
}

static uint64_t copy_file_binary(const char *source_path, const char *target_path) {
  FILE *source = fopen(source_path, "rb");
  FILE *target = NULL;
  unsigned char *buffer = NULL;
  uint64_t bytes_written = 0;
  if (source == NULL) {
    die("Could not open source file for binary copy");
  }
  setvbuf(source, NULL, _IOFBF, IO_BUFFER_BYTES);
  target = fopen(target_path, "wb");
  if (target == NULL) {
    fclose(source);
    die("Could not open target file for binary copy");
  }
  setvbuf(target, NULL, _IOFBF, IO_BUFFER_BYTES);
  buffer = (unsigned char *)xmalloc(IO_BUFFER_BYTES);
  for (;;) {
    size_t bytes_read = fread(buffer, 1, IO_BUFFER_BYTES, source);
    if (bytes_read > 0) {
      if (fwrite(buffer, 1, bytes_read, target) != bytes_read) {
        free(buffer);
        fclose(source);
        fclose(target);
        die("Could not write target file during binary copy");
      }
      bytes_written += (uint64_t)bytes_read;
    }
    if (bytes_read < IO_BUFFER_BYTES) {
      if (ferror(source)) {
        free(buffer);
        fclose(source);
        fclose(target);
        die("Could not read source file during binary copy");
      }
      break;
    }
  }
  free(buffer);
  fclose(source);
  fclose(target);
  return bytes_written;
}

static int skip_missing_blast_proteins(void) {
  const char *value = getenv("ORTHOMCLX_SKIP_MISSING_BLAST_PROTEINS");
  return value && strcmp(value, "0") != 0;
}

static void write_index_tsv(const char *path, const StringIndex *index) {
  FILE *handle = fopen(path, "w");
  if (handle == NULL) {
    die("Could not open TSV index file");
  }
  for (size_t i = 0; i < index->size; i++) {
    fprintf(handle, "%zu\t%s\n", i, index->items[i]);
  }
  fclose(handle);
}

static void write_fasta_catalog_binary(const char *path, const GeneTable *genes) {
  FILE *handle = fopen(path, "wb");
  if (handle == NULL) {
    die("Could not open FASTA catalog output");
  }
  uint32_t count = (uint32_t)genes->size;
  if (fwrite(&count, sizeof(count), 1, handle) != 1) {
    die("Could not write FASTA catalog header");
  }
  for (size_t i = 0; i < genes->size; i++) {
    const GeneRecord *gene = &genes->records[i];
    uint32_t gene_len = (uint32_t)strlen(gene->gene_id);
    uint32_t taxon_len = (uint32_t)strlen(gene->taxon);
    if (fwrite(&gene->protein_idx, sizeof(gene->protein_idx), 1, handle) != 1 ||
        fwrite(&gene->taxon_idx, sizeof(gene->taxon_idx), 1, handle) != 1 ||
        fwrite(&gene->length, sizeof(gene->length), 1, handle) != 1 ||
        fwrite(&gene_len, sizeof(gene_len), 1, handle) != 1 ||
        fwrite(gene->gene_id, 1, gene_len, handle) != gene_len ||
        fwrite(&taxon_len, sizeof(taxon_len), 1, handle) != 1 ||
        fwrite(gene->taxon, 1, taxon_len, handle) != taxon_len) {
      die("Could not write FASTA catalog record");
    }
  }
  fclose(handle);
}

static char *read_catalog_string(FILE *handle, uint32_t length) {
  char *value = (char *)xmalloc((size_t)length + 1);
  if (length > 0 && fread(value, 1, length, handle) != length) {
    free(value);
    die("Could not read FASTA catalog string");
  }
  value[length] = '\0';
  return value;
}

static void read_fasta_catalog_binary(const char *path, GeneTable *genes) {
  FILE *handle = fopen(path, "rb");
  if (handle == NULL) {
    die("Could not open FASTA catalog");
  }
  uint32_t count = 0;
  if (fread(&count, sizeof(count), 1, handle) != 1) {
    die("Could not read FASTA catalog header");
  }
  gene_table_init_capacity(genes, count);
  for (uint32_t i = 0; i < count; i++) {
    uint32_t protein_idx = 0;
    uint32_t taxon_idx = 0;
    int length = 0;
    uint32_t gene_len = 0;
    uint32_t taxon_len = 0;
    char *gene_id = NULL;
    char *taxon = NULL;
    if (fread(&protein_idx, sizeof(protein_idx), 1, handle) != 1 ||
        fread(&taxon_idx, sizeof(taxon_idx), 1, handle) != 1 ||
        fread(&length, sizeof(length), 1, handle) != 1 ||
        fread(&gene_len, sizeof(gene_len), 1, handle) != 1) {
      die("Could not read FASTA catalog record");
    }
    gene_id = read_catalog_string(handle, gene_len);
    if (fread(&taxon_len, sizeof(taxon_len), 1, handle) != 1) {
      free(gene_id);
      die("Could not read FASTA catalog taxon length");
    }
    taxon = read_catalog_string(handle, taxon_len);
    gene_table_add_owned(genes, gene_id, taxon, protein_idx, taxon_idx, length);
  }
  fclose(handle);
}

static void build_fasta_catalog(const char *fasta_dir, const char *out_dir, const char *species_list_path) {
  double fasta_start = now_seconds();
  GeneTable genes;
  gene_table_init(&genes);

  StringIndex proteins;
  StringIndex taxa;
  string_index_init(&proteins);
  string_index_init(&taxa);
  StringIndex species_filter;
  StringIndex *species_filter_ptr = NULL;
  if (species_list_path != NULL) {
    string_index_init(&species_filter);
    read_species_filter(species_list_path, &species_filter);
    species_filter_ptr = &species_filter;
    fprintf(stderr, "[parse_blast_compiled] limiting FASTA catalog to %zu species from %s\n", species_filter.size, species_list_path);
  }
  fprintf(stderr, "[parse_blast_compiled] indexing proteins and taxa from FASTA: %s\n", fasta_dir);
  read_fasta_lengths(fasta_dir, &genes, &proteins, &taxa, species_filter_ptr);
  fprintf(
    stderr,
    "[parse_blast_compiled] FASTA indexing complete in %.2fs (%zu proteins, %zu taxa)\n",
    now_seconds() - fasta_start,
    proteins.size,
    taxa.size
  );

  ensure_parent_dir(out_dir);
  mkdir(out_dir, 0777);
  char proteins_path[4096];
  char taxa_path[4096];
  char catalog_path[4096];
  snprintf(proteins_path, sizeof(proteins_path), "%s/proteins.tsv", out_dir);
  snprintf(taxa_path, sizeof(taxa_path), "%s/taxa.tsv", out_dir);
  snprintf(catalog_path, sizeof(catalog_path), "%s/fasta_catalog.bin", out_dir);
  write_index_tsv(proteins_path, &proteins);
  write_index_tsv(taxa_path, &taxa);
  write_fasta_catalog_binary(catalog_path, &genes);

  string_index_free(&proteins);
  string_index_free(&taxa);
  if (species_filter_ptr != NULL) {
    string_index_free(&species_filter);
  }
  gene_table_free(&genes);
}

static void parse_blast_to_compiled(const char *blast_path, const char *catalog_dir, const char *out_dir) {
  double catalog_start = now_seconds();
  GeneTable genes;
  char catalog_path[4096];
  char source_proteins_path[4096];
  char source_taxa_path[4096];
  snprintf(catalog_path, sizeof(catalog_path), "%s/fasta_catalog.bin", catalog_dir);
  snprintf(source_proteins_path, sizeof(source_proteins_path), "%s/proteins.tsv", catalog_dir);
  snprintf(source_taxa_path, sizeof(source_taxa_path), "%s/taxa.tsv", catalog_dir);
  fprintf(stderr, "[parse_blast_compiled] loading FASTA catalog: %s\n", catalog_path);
  read_fasta_catalog_binary(catalog_path, &genes);
  fprintf(
    stderr,
    "[parse_blast_compiled] FASTA catalog loaded in %.2fs (%zu proteins)\n",
    now_seconds() - catalog_start,
    genes.size
  );

  ensure_parent_dir(out_dir);
  mkdir(out_dir, 0777);

  char binary_path[4096];
  char proteins_path[4096];
  char taxa_path[4096];
  char metadata_path[4096];
  snprintf(binary_path, sizeof(binary_path), "%s/similarities.bin", out_dir);
  snprintf(proteins_path, sizeof(proteins_path), "%s/proteins.tsv", out_dir);
  snprintf(taxa_path, sizeof(taxa_path), "%s/taxa.tsv", out_dir);
  snprintf(metadata_path, sizeof(metadata_path), "%s/parse_blast_compiled.summary.tsv", out_dir);

  FILE *blast_handle = fopen(blast_path, "r");
  if (blast_handle == NULL) {
    die("Could not open BLAST file");
  }
  setvbuf(blast_handle, NULL, _IOFBF, IO_BUFFER_BYTES);
  FILE *binary_handle = fopen(binary_path, "wb");
  if (binary_handle == NULL) {
    fclose(blast_handle);
    die("Could not open compiled binary output");
  }
  setvbuf(binary_handle, NULL, _IOFBF, IO_BUFFER_BYTES);
  fprintf(stderr, "[parse_blast_compiled] parsing BLAST file: %s\n", blast_path);
  {
    double blast_start = now_seconds();

    SubjectAccumulator acc;
    accumulator_init(&acc);
    uint64_t record_count = 0;
    uint64_t zero_evalue_count = 0;
    uint64_t skipped_missing_count = 0;
    int skip_missing = skip_missing_blast_proteins();

    char *line = NULL;
    size_t line_capacity = 0;
    uint64_t line_number = 0;
    while (read_line_alloc(blast_handle, &line, &line_capacity)) {
      line_number++;
      trim_line(line);
      if (line[0] == '\0') {
        continue;
      }

      char *fields[12];
      int field_count = 0;
      field_count = split_whitespace_fields(line, fields, 12);
      if (field_count != 12) {
        fprintf(stderr, "BLAST line %llu does not have 12 columns\n", (unsigned long long) line_number);
        exit(1);
      }

      const char *query_id = fields[0];
      const char *subject_id = fields[1];
      const char *percent_identity = fields[2];
      const char *length_text = fields[3];
      const char *query_start = fields[6];
      const char *query_end = fields[7];
      const char *subject_start = fields[8];
      const char *subject_end = fields[9];
      const char *evalue_text = fields[10];

      const GeneRecord *query_gene = gene_table_get(&genes, query_id);
      const GeneRecord *subject_gene = gene_table_get(&genes, subject_id);
      if (query_gene == NULL) {
        if (skip_missing) {
          skipped_missing_count++;
          continue;
        }
        die_missing_blast_protein(blast_path, line_number, "query", query_id);
      }
      if (subject_gene == NULL) {
        if (skip_missing) {
          skipped_missing_count++;
          continue;
        }
        die_missing_blast_protein(blast_path, line_number, "subject", subject_id);
      }

      uint32_t query_idx = query_gene->protein_idx;
      uint32_t subject_idx = subject_gene->protein_idx;
      uint32_t query_taxon_idx = query_gene->taxon_idx;
      uint32_t subject_taxon_idx = subject_gene->taxon_idx;

      if (!acc.active || strcmp(query_id, acc.query_id) != 0 || strcmp(subject_id, acc.subject_id) != 0) {
        write_accumulator_record(&acc, binary_handle, &record_count, &zero_evalue_count);
        accumulator_start(
          &acc,
          query_id,
          subject_id,
          query_idx,
          subject_idx,
          query_taxon_idx,
          subject_taxon_idx,
          query_gene,
          subject_gene,
          evalue_text
        );
      }

      {
        int start = acc.query_shorter ? atoi(query_start) : atoi(subject_start);
        int end = acc.query_shorter ? atoi(query_end) : atoi(subject_end);
        span_vec_push(&acc.spans, start, end);
        acc.total_identities += atof(percent_identity) * atoi(length_text);
        acc.total_length += atoi(length_text);
      }

      if (line_number % 1000000ULL == 0) {
        report_parser_progress(line_number, record_count, genes.size, 0);
      }
    }

    write_accumulator_record(&acc, binary_handle, &record_count, &zero_evalue_count);
    free(line);
    accumulator_free(&acc);
    fclose(binary_handle);
    fclose(blast_handle);

    {
      ShardMetadata metadata;
      size_t protein_count = 0;
      size_t taxon_count = 0;
      FILE *source_proteins = fopen(source_proteins_path, "r");
      FILE *source_taxa = fopen(source_taxa_path, "r");
      char *copy_line = NULL;
      size_t copy_cap = 0;
      if (source_proteins == NULL || source_taxa == NULL) {
        die("Could not open FASTA catalog index files");
      }
      {
        FILE *target = fopen(proteins_path, "w");
        if (target == NULL) die("Could not write protein index");
        while (read_line_alloc(source_proteins, &copy_line, &copy_cap)) {
          fputs(copy_line, target);
          protein_count++;
        }
        fclose(target);
      }
      free(copy_line);
      copy_line = NULL;
      copy_cap = 0;
      {
        FILE *target = fopen(taxa_path, "w");
        if (target == NULL) die("Could not write taxon index");
        while (read_line_alloc(source_taxa, &copy_line, &copy_cap)) {
          fputs(copy_line, target);
          taxon_count++;
        }
        fclose(target);
      }
      free(copy_line);
      fclose(source_proteins);
      fclose(source_taxa);
      gene_table_free(&genes);

      metadata.record_count = record_count;
      write_shard_metadata(metadata_path, &metadata);

      fprintf(
        stderr,
        "[parse_blast_compiled] BLAST parsing complete in %.2fs (%llu records)\n",
        now_seconds() - blast_start,
        (unsigned long long)record_count
      );
      if (zero_evalue_count > 0) {
        fprintf(
          stderr,
          "[parse_blast_compiled] kept %llu zero e-values unchanged\n",
          (unsigned long long)zero_evalue_count
        );
      }
      if (skipped_missing_count > 0) {
        fprintf(
          stderr,
          "[parse_blast_compiled] skipped %llu BLAST rows outside the selected FASTA catalog\n",
          (unsigned long long)skipped_missing_count
        );
      }
      fprintf(stdout, "compiled %llu records, %zu proteins, %zu taxa\n",
        (unsigned long long) record_count, protein_count, taxon_count);
    }
  }
}

static void merge_compiled_shards(const char *catalog_dir, const char *out_dir, int shard_count, char **shard_dirs) {
  double merge_start = now_seconds();
  char binary_path[4096];
  char proteins_path[4096];
  char taxa_path[4096];
  char source_proteins_path[4096];
  char source_taxa_path[4096];
  FILE *out_handle = NULL;
  SimilarityRecordPacked *buffer = NULL;
  size_t buffer_records = IO_BUFFER_BYTES / sizeof(SimilarityRecordPacked);
  uint64_t total_records = 0;
  uint64_t expected_records = 0;

  if (shard_count <= 0) {
    die("No compiled BLAST shards were provided for merge");
  }

  ensure_parent_dir(out_dir);
  mkdir(out_dir, 0777);

  snprintf(binary_path, sizeof(binary_path), "%s/similarities.bin", out_dir);
  snprintf(proteins_path, sizeof(proteins_path), "%s/proteins.tsv", out_dir);
  snprintf(taxa_path, sizeof(taxa_path), "%s/taxa.tsv", out_dir);
  snprintf(source_proteins_path, sizeof(source_proteins_path), "%s/proteins.tsv", catalog_dir);
  snprintf(source_taxa_path, sizeof(source_taxa_path), "%s/taxa.tsv", catalog_dir);

  for (int i = 0; i < shard_count; i++) {
    char shard_binary_path[4096];
    char shard_metadata_path[4096];
    ShardMetadata metadata;
    snprintf(shard_binary_path, sizeof(shard_binary_path), "%s/similarities.bin", shard_dirs[i]);
    snprintf(shard_metadata_path, sizeof(shard_metadata_path), "%s/parse_blast_compiled.summary.tsv", shard_dirs[i]);
    if (!read_shard_metadata(shard_metadata_path, &metadata)) {
      fprintf(
        stderr,
        "[parse_blast_compiled] shard metadata missing for %s; scanning shard once for compatibility\n",
        shard_dirs[i]
      );
      metadata = scan_binary_metadata(shard_binary_path);
    }
    expected_records += metadata.record_count;
  }

  out_handle = fopen(binary_path, "wb");
  if (out_handle == NULL) {
    die("Could not open merged similarities output");
  }
  setvbuf(out_handle, NULL, _IOFBF, IO_BUFFER_BYTES);
  if (buffer_records == 0) {
    buffer_records = 1;
  }
  buffer = (SimilarityRecordPacked *)xmalloc(buffer_records * sizeof(SimilarityRecordPacked));

  for (int i = 0; i < shard_count; i++) {
    char shard_binary_path[4096];
    FILE *in_handle = NULL;
    snprintf(shard_binary_path, sizeof(shard_binary_path), "%s/similarities.bin", shard_dirs[i]);
    in_handle = fopen(shard_binary_path, "rb");
    if (in_handle == NULL) {
      free(buffer);
      fclose(out_handle);
      die("Could not open compiled BLAST shard for merge");
    }
    setvbuf(in_handle, NULL, _IOFBF, IO_BUFFER_BYTES);
    for (;;) {
      size_t records_read = fread(buffer, sizeof(SimilarityRecordPacked), buffer_records, in_handle);
      if (records_read > 0) {
        if (fwrite(buffer, sizeof(SimilarityRecordPacked), records_read, out_handle) != records_read) {
          free(buffer);
          fclose(in_handle);
          fclose(out_handle);
          die("Could not write merged similarities output");
        }
        total_records += (uint64_t)records_read;
      }
      if (records_read < buffer_records) {
        if (ferror(in_handle)) {
          free(buffer);
          fclose(in_handle);
          fclose(out_handle);
          die("Could not read compiled BLAST shard during merge");
        }
        break;
      }
    }
    fclose(in_handle);
  }

  free(buffer);
  fclose(out_handle);

  if (total_records != expected_records) {
    die("Merged similarity record count does not match shard metadata");
  }

  copy_file_binary(source_proteins_path, proteins_path);
  copy_file_binary(source_taxa_path, taxa_path);

  fprintf(
    stderr,
    "[parse_blast_compiled] merged %d compiled BLAST shards in %.2fs (%llu records, zero e-values kept unchanged)\n",
    shard_count,
    now_seconds() - merge_start,
    (unsigned long long)total_records
  );
}

int main(int argc, char **argv) {
  if ((argc == 4 || argc == 5) && strcmp(argv[1], "--build-fasta-catalog") == 0) {
    build_fasta_catalog(argv[2], argv[3], argc == 5 ? argv[4] : NULL);
    return 0;
  }
  if (argc >= 5 && strcmp(argv[1], "--merge-shards") == 0) {
    merge_compiled_shards(argv[2], argv[3], argc - 4, &argv[4]);
    return 0;
  }
  if (argc != 4) {
    fprintf(stderr, "Usage: %s <blast.tsv> <catalog_dir> <out_dir>\n", argv[0]);
    fprintf(stderr, "       %s --build-fasta-catalog <fasta_dir> <catalog_dir> [species_list]\n", argv[0]);
    fprintf(stderr, "       %s --merge-shards <catalog_dir> <out_dir> <shard_dir> [shard_dir ...]\n", argv[0]);
    return 1;
  }
  parse_blast_to_compiled(argv[1], argv[2], argv[3]);
  return 0;
}
