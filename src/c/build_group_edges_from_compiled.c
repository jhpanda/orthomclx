#define _POSIX_C_SOURCE 200809L

#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

#ifdef _OPENMP
#include <omp.h>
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
  uint32_t protein_a;
  uint32_t protein_b;
  float score;
  float percent_match_min;
} ReciprocalEdgeBin;

typedef struct {
  uint32_t query_id;
  uint32_t subject_taxon_id;
  uint64_t start;
  uint64_t end;
  int32_t best_evalue_exp;
  float best_evalue_mant;
} QueryTaxonGroupBin;

typedef struct {
  void *items;
  size_t len;
  size_t bytes;
} MappedVec;

static int32_t g_zero_evalue_score_exp = -300;

typedef struct {
  char *key;
  uint32_t value;
  int used;
} StringEntry;

typedef struct {
  StringEntry *entries;
  size_t cap;
  size_t size;
} StringMap;

typedef struct {
  uint64_t key;
  double sum;
  uint64_t count;
  double min_weight;
  double max_weight;
  int used;
} EdgeEntry;

typedef struct {
  EdgeEntry *entries;
  size_t cap;
  size_t size;
} EdgeMap;

static void die(const char *message) {
  fprintf(stderr, "%s\n", message);
  exit(1);
}

static void *xcalloc(size_t count, size_t size) {
  void *ptr = calloc(count, size);
  if (!ptr) die("Out of memory");
  return ptr;
}

static char *xstrdup(const char *value) {
  char *copy = strdup(value);
  if (!copy) die("Out of memory");
  return copy;
}

static uint64_t hash_bytes(const char *text) {
  uint64_t hash = 1469598103934665603ULL;
  while (*text) {
    hash ^= (unsigned char)*text++;
    hash *= 1099511628211ULL;
  }
  return hash ? hash : 1;
}

static uint64_t mix64(uint64_t value) {
  value ^= value >> 33;
  value *= 0xff51afd7ed558ccdULL;
  value ^= value >> 33;
  value *= 0xc4ceb9fe1a85ec53ULL;
  value ^= value >> 33;
  return value ? value : 1;
}

static void string_map_init(StringMap *map, size_t cap) {
  size_t power = 1;
  while (power < cap) power <<= 1;
  map->cap = power < 16 ? 16 : power;
  map->size = 0;
  map->entries = (StringEntry *)xcalloc(map->cap, sizeof(StringEntry));
}

static void string_map_free(StringMap *map) {
  for (size_t i = 0; i < map->cap; i++) {
    free(map->entries[i].key);
  }
  free(map->entries);
}

static void string_map_rehash(StringMap *map) {
  StringEntry *old = map->entries;
  size_t old_cap = map->cap;
  string_map_init(map, old_cap * 2);
  for (size_t i = 0; i < old_cap; i++) {
    if (!old[i].used) continue;
    uint64_t index = hash_bytes(old[i].key) & (map->cap - 1);
    while (map->entries[index].used) index = (index + 1) & (map->cap - 1);
    map->entries[index] = old[i];
    map->size++;
  }
  free(old);
}

static void string_map_put_owned(StringMap *map, char *key, uint32_t value) {
  if ((map->size + 1) * 10 >= map->cap * 7) string_map_rehash(map);
  uint64_t index = hash_bytes(key) & (map->cap - 1);
  while (map->entries[index].used) {
    if (strcmp(map->entries[index].key, key) == 0) {
      map->entries[index].value = value;
      free(key);
      return;
    }
    index = (index + 1) & (map->cap - 1);
  }
  map->entries[index].key = key;
  map->entries[index].value = value;
  map->entries[index].used = 1;
  map->size++;
}

static int string_map_get(const StringMap *map, const char *key, uint32_t *value) {
  uint64_t index = hash_bytes(key) & (map->cap - 1);
  while (map->entries[index].used) {
    if (strcmp(map->entries[index].key, key) == 0) {
      *value = map->entries[index].value;
      return 1;
    }
    index = (index + 1) & (map->cap - 1);
  }
  return 0;
}

static void edge_map_init(EdgeMap *map, size_t cap) {
  size_t power = 1;
  while (power < cap) power <<= 1;
  map->cap = power < 1024 ? 1024 : power;
  map->size = 0;
  map->entries = (EdgeEntry *)xcalloc(map->cap, sizeof(EdgeEntry));
}

static void edge_map_free(EdgeMap *map) {
  free(map->entries);
}

static void edge_map_rehash(EdgeMap *map) {
  EdgeEntry *old = map->entries;
  size_t old_cap = map->cap;
  edge_map_init(map, old_cap * 2);
  for (size_t i = 0; i < old_cap; i++) {
    if (!old[i].used) continue;
    uint64_t index = mix64(old[i].key) & (map->cap - 1);
    while (map->entries[index].used) index = (index + 1) & (map->cap - 1);
    map->entries[index] = old[i];
    map->size++;
  }
  free(old);
}

static void edge_map_add(EdgeMap *map, uint32_t left, uint32_t right, double weight) {
  if (left == right) return;
  if (left > right) {
    uint32_t tmp = left;
    left = right;
    right = tmp;
  }
  if ((map->size + 1) * 10 >= map->cap * 7) edge_map_rehash(map);
  uint64_t key = ((uint64_t)left << 32) | (uint64_t)right;
  uint64_t index = mix64(key) & (map->cap - 1);
  while (map->entries[index].used) {
    if (map->entries[index].key == key) {
      EdgeEntry *entry = &map->entries[index];
      entry->sum += weight;
      entry->count++;
      if (weight < entry->min_weight) entry->min_weight = weight;
      if (weight > entry->max_weight) entry->max_weight = weight;
      return;
    }
    index = (index + 1) & (map->cap - 1);
  }
  map->entries[index].key = key;
  map->entries[index].sum = weight;
  map->entries[index].count = 1;
  map->entries[index].min_weight = weight;
  map->entries[index].max_weight = weight;
  map->entries[index].used = 1;
  map->size++;
}

static void edge_map_merge(EdgeMap *target, const EdgeMap *source) {
  for (size_t i = 0; i < source->cap; i++) {
    if (!source->entries[i].used) continue;
    uint32_t left = (uint32_t)(source->entries[i].key >> 32);
    uint32_t right = (uint32_t)source->entries[i].key;
    EdgeEntry entry = source->entries[i];
    if ((target->size + 1) * 10 >= target->cap * 7) edge_map_rehash(target);
    uint64_t index = mix64(entry.key) & (target->cap - 1);
    while (target->entries[index].used) {
      if (target->entries[index].key == entry.key) {
        target->entries[index].sum += entry.sum;
        target->entries[index].count += entry.count;
        if (entry.min_weight < target->entries[index].min_weight) target->entries[index].min_weight = entry.min_weight;
        if (entry.max_weight > target->entries[index].max_weight) target->entries[index].max_weight = entry.max_weight;
        goto merged;
      }
      index = (index + 1) & (target->cap - 1);
    }
    (void)left;
    (void)right;
    target->entries[index] = entry;
    target->entries[index].used = 1;
    target->size++;
  merged:
    ;
  }
}

static void join_path(char *buffer, size_t size, const char *dir, const char *name) {
  int written = snprintf(buffer, size, "%s/%s", dir, name);
  if (written < 0 || (size_t)written >= size) die("Path too long");
}

static int file_exists(const char *path) {
  struct stat st;
  return stat(path, &st) == 0 && st.st_size > 0;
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

static void trim_newline(char *line) {
  size_t len = strlen(line);
  while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) {
    line[--len] = '\0';
  }
}

static uint32_t load_protein_index(const char *path, StringMap *protein_map) {
  FILE *handle = fopen(path, "r");
  if (!handle) {
    fprintf(stderr, "Could not open proteins.tsv: %s\n", path);
    exit(1);
  }
  string_map_init(protein_map, 1 << 20);
  char *line = NULL;
  size_t cap = 0;
  uint32_t max_id = 0;
  while (getline(&line, &cap, handle) != -1) {
    trim_newline(line);
    char *tab = strchr(line, '\t');
    if (!tab) continue;
    *tab = '\0';
    char *end = NULL;
    unsigned long id = strtoul(line, &end, 10);
    if (end == line || id > UINT32_MAX) continue;
    string_map_put_owned(protein_map, xstrdup(tab + 1), (uint32_t)id);
    if (strchr(tab + 1, '|')) {
      char *short_id = strrchr(tab + 1, '|') + 1;
      string_map_put_owned(protein_map, xstrdup(short_id), (uint32_t)id);
    }
    if ((uint32_t)id > max_id) max_id = (uint32_t)id;
  }
  free(line);
  fclose(handle);
  return max_id + 1;
}

static uint32_t load_string_index(const char *path, StringMap *map) {
  FILE *handle = fopen(path, "r");
  if (!handle) {
    fprintf(stderr, "Could not open TSV index: %s\n", path);
    exit(1);
  }
  string_map_init(map, 1024);
  char *line = NULL;
  size_t cap = 0;
  uint32_t max_id = 0;
  while (getline(&line, &cap, handle) != -1) {
    trim_newline(line);
    char *tab = strchr(line, '\t');
    if (!tab) continue;
    *tab = '\0';
    char *end = NULL;
    unsigned long id = strtoul(line, &end, 10);
    if (end == line || id > UINT32_MAX) continue;
    string_map_put_owned(map, xstrdup(tab + 1), (uint32_t)id);
    if ((uint32_t)id > max_id) max_id = (uint32_t)id;
  }
  free(line);
  fclose(handle);
  return max_id + 1;
}

static void protein_species_prefix(const char *protein, char *buffer, size_t size) {
  const char *sep = strchr(protein, '|');
  size_t len = sep ? (size_t)(sep - protein) : strlen(protein);
  if (len >= size) len = size - 1;
  memcpy(buffer, protein, len);
  buffer[len] = '\0';
}

static uint32_t branch_id_for_clade(const char *clade, StringMap *branch_map, uint32_t *branch_count) {
  uint32_t branch_id = 0;
  if (string_map_get(branch_map, clade, &branch_id)) return branch_id;
  branch_id = (*branch_count)++;
  string_map_put_owned(branch_map, xstrdup(clade), branch_id);
  return branch_id;
}

static uint32_t load_groups(
  const char *path,
  const StringMap *protein_map,
  const StringMap *taxon_map,
  int32_t *protein_group,
  int32_t *protein_branch,
  int32_t *protein_taxon,
  int32_t *taxon_branch,
  char ***group_keys_out,
  char ***group_clades_out,
  uint32_t **group_branch_out,
  uint32_t **group_sizes_out,
  uint32_t **active_proteins_out,
  size_t *active_count_out,
  uint32_t **active_taxa_out,
  size_t *active_taxa_count_out,
  uint32_t *branch_count_out
) {
  FILE *handle = fopen(path, "r");
  if (!handle) {
    fprintf(stderr, "Could not open group input: %s\n", path);
    exit(1);
  }
  size_t group_cap = 1024;
  uint32_t group_count = 0;
  char **group_keys = (char **)xcalloc(group_cap, sizeof(char *));
  char **group_clades = (char **)xcalloc(group_cap, sizeof(char *));
  uint32_t *group_branch = (uint32_t *)xcalloc(group_cap, sizeof(uint32_t));
  uint32_t *group_sizes = (uint32_t *)xcalloc(group_cap, sizeof(uint32_t));
  size_t active_cap = 1024;
  size_t active_count = 0;
  uint32_t *active_proteins = (uint32_t *)xcalloc(active_cap, sizeof(uint32_t));
  size_t active_taxa_cap = 256;
  size_t active_taxa_count = 0;
  uint32_t *active_taxa = (uint32_t *)xcalloc(active_taxa_cap, sizeof(uint32_t));
  StringMap branch_map;
  uint32_t branch_count = 0;
  string_map_init(&branch_map, 64);

  char *line = NULL;
  size_t cap = 0;
  uint64_t mapped = 0;
  uint64_t unmapped = 0;
  uint64_t unmapped_taxa = 0;
  while (getline(&line, &cap, handle) != -1) {
    trim_newline(line);
    if (!*line) continue;
    char *save = NULL;
    char *key = strtok_r(line, "\t", &save);
    char *clade = strtok_r(NULL, "\t", &save);
    if (!key || !clade) continue;
    if (group_count == group_cap) {
      group_cap *= 2;
      group_keys = (char **)realloc(group_keys, group_cap * sizeof(char *));
      group_clades = (char **)realloc(group_clades, group_cap * sizeof(char *));
      group_branch = (uint32_t *)realloc(group_branch, group_cap * sizeof(uint32_t));
      group_sizes = (uint32_t *)realloc(group_sizes, group_cap * sizeof(uint32_t));
      if (!group_keys || !group_clades || !group_branch || !group_sizes) die("Out of memory");
    }
    uint32_t group_id = group_count++;
    uint32_t branch_id = branch_id_for_clade(clade, &branch_map, &branch_count);
    group_keys[group_id] = xstrdup(key);
    group_clades[group_id] = xstrdup(clade);
    group_branch[group_id] = branch_id;
    char *protein = NULL;
    while ((protein = strtok_r(NULL, "\t", &save)) != NULL) {
      uint32_t protein_id = 0;
      uint32_t taxon_id = 0;
      char species[1024];
      group_sizes[group_id]++;
      if (string_map_get(protein_map, protein, &protein_id)) {
        protein_species_prefix(protein, species, sizeof(species));
        if (string_map_get(taxon_map, species, &taxon_id)) {
          protein_taxon[protein_id] = (int32_t)taxon_id;
          protein_branch[protein_id] = (int32_t)branch_id;
          if (taxon_branch[taxon_id] < 0) {
            if (active_taxa_count == active_taxa_cap) {
              active_taxa_cap *= 2;
              active_taxa = (uint32_t *)realloc(active_taxa, active_taxa_cap * sizeof(uint32_t));
              if (!active_taxa) die("Out of memory");
            }
            active_taxa[active_taxa_count++] = taxon_id;
            taxon_branch[taxon_id] = (int32_t)branch_id;
          }
        } else {
          unmapped_taxa++;
        }
        if (protein_group[protein_id] < 0) {
          if (active_count == active_cap) {
            active_cap *= 2;
            active_proteins = (uint32_t *)realloc(active_proteins, active_cap * sizeof(uint32_t));
            if (!active_proteins) die("Out of memory");
          }
          active_proteins[active_count++] = protein_id;
        }
        protein_group[protein_id] = (int32_t)group_id;
        mapped++;
      } else {
        unmapped++;
      }
    }
  }
  free(line);
  fclose(handle);
  string_map_free(&branch_map);
  fprintf(stderr, "[build_group_edges_from_compiled] groups=%u branches=%u active_proteins=%zu active_taxa=%zu mapped=%llu unmapped=%llu unmapped_taxa=%llu\n",
          group_count, branch_count, active_count, active_taxa_count,
          (unsigned long long)mapped, (unsigned long long)unmapped, (unsigned long long)unmapped_taxa);
  *group_keys_out = group_keys;
  *group_clades_out = group_clades;
  *group_branch_out = group_branch;
  *group_sizes_out = group_sizes;
  *active_proteins_out = active_proteins;
  *active_count_out = active_count;
  *active_taxa_out = active_taxa;
  *active_taxa_count_out = active_taxa_count;
  *branch_count_out = branch_count;
  return group_count;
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

static int passes_evalue(const SimilarityRecordBin *record, float cutoff_mant, int32_t cutoff_exp) {
  if (record->evalue_mant == 0.0f) return 1;
  if (record->evalue_exp != cutoff_exp) return record->evalue_exp < cutoff_exp;
  return record->evalue_mant <= cutoff_mant;
}

static int is_zero_evalue(const SimilarityRecordBin *record) {
  return record->evalue_mant == 0.0f && record->evalue_exp == 0;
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

static double score_from_directional_record(const SimilarityRecordBin *record) {
  double ev = 200.0;
  if (!is_zero_evalue(record) && record->evalue_mant > 0.0f) {
    ev = -log10((double)record->evalue_mant) - (double)record->evalue_exp;
  } else if (is_zero_evalue(record)) {
    ev = -(double)g_zero_evalue_score_exp;
  }
  if (ev < 0.0) ev = 0.0;
  double coverage = (double)record->percent_match / 100.0;
  if (coverage < 0.0) coverage = 0.0;
  if (coverage > 1.0) coverage = 1.0;
  return ev * coverage;
}

static QueryRangeBin *build_query_taxon_group_ranges(
  QueryTaxonGroupBin *groups,
  size_t group_count,
  size_t query_count
) {
  QueryRangeBin *ranges = (QueryRangeBin *)xcalloc(query_count ? query_count : 1, sizeof(QueryRangeBin));
  for (size_t i = 0; i < group_count; i++) {
    uint32_t query_id = groups[i].query_id;
    if ((size_t)query_id >= query_count) continue;
    if (ranges[query_id].start == 0 && ranges[query_id].end == 0) ranges[query_id].start = i;
    ranges[query_id].end = i + 1;
  }
  return ranges;
}

static SimilarityRecordBin *find_record_by_query_subject(
  SimilarityRecordBin *records,
  RecordRef *refs,
  QueryRangeBin *ranges,
  size_t ref_count,
  size_t query_count,
  uint32_t query_id,
  uint32_t subject_id
) {
  if ((size_t)query_id >= query_count) return NULL;
  size_t left = (size_t)ranges[query_id].start;
  size_t right = (size_t)ranges[query_id].end;
  if (left == right) return NULL;
  while (left < right) {
    size_t mid = left + (right - left) / 2;
    if (mid >= ref_count) return NULL;
    SimilarityRecordBin *record = &records[refs[mid].record_index];
    if (record->subject_id < subject_id) {
      left = mid + 1;
    } else {
      right = mid;
    }
  }
  if (left < ref_count) {
    SimilarityRecordBin *record = &records[refs[left].record_index];
    if (record->query_id == query_id && record->subject_id == subject_id) return record;
  }
  return NULL;
}

static double normalize_support(double value, const char *mode, uint32_t left_size, uint32_t right_size, uint64_t observed) {
  if (strcmp(mode, "none") == 0) return value;
  if (strcmp(mode, "min_size") == 0) {
    uint32_t denom = left_size < right_size ? left_size : right_size;
    return denom ? value / (double)denom : value;
  }
  if (strcmp(mode, "density") == 0) {
    double possible = (double)left_size * (double)right_size;
    return possible > 0.0 ? (value * ((double)observed / possible)) : value;
  }
  double denom = sqrt((double)left_size * (double)right_size);
  return denom > 0.0 ? value / denom : value;
}

static int compare_edges_for_output(const void *left, const void *right) {
  const EdgeEntry *a = (const EdgeEntry *)left;
  const EdgeEntry *b = (const EdgeEntry *)right;
  uint32_t al = (uint32_t)(a->key >> 32);
  uint32_t ar = (uint32_t)a->key;
  uint32_t bl = (uint32_t)(b->key >> 32);
  uint32_t br = (uint32_t)b->key;
  if (al != bl) return al < bl ? -1 : 1;
  if (ar != br) return ar < br ? -1 : 1;
  return 0;
}

static void write_edges(
  const char *out_path,
  const char *diag_path,
  const EdgeMap *edges,
  char **group_keys,
  uint32_t *group_sizes,
  uint32_t group_count,
  const char *normalization,
  double min_support,
  double reciprocal_best_ratio,
  uint64_t min_edge_count
) {
  EdgeEntry *items = (EdgeEntry *)xcalloc(edges->size ? edges->size : 1, sizeof(EdgeEntry));
  double *supports = (double *)xcalloc(edges->size ? edges->size : 1, sizeof(double));
  double *best_support = (double *)xcalloc(group_count ? group_count : 1, sizeof(double));
  size_t count = 0;
  for (size_t i = 0; i < edges->cap; i++) {
    if (edges->entries[i].used) items[count++] = edges->entries[i];
  }
  for (size_t i = 0; i < count; i++) {
    uint32_t left = (uint32_t)(items[i].key >> 32);
    uint32_t right = (uint32_t)items[i].key;
    double support = normalize_support(items[i].sum, normalization, group_sizes[left], group_sizes[right], items[i].count);
    supports[i] = support;
    if (support > best_support[left]) best_support[left] = support;
    if (support > best_support[right]) best_support[right] = support;
  }
  qsort(items, count, sizeof(EdgeEntry), compare_edges_for_output);
  for (size_t i = 0; i < count; i++) {
    uint32_t left = (uint32_t)(items[i].key >> 32);
    uint32_t right = (uint32_t)items[i].key;
    supports[i] = normalize_support(items[i].sum, normalization, group_sizes[left], group_sizes[right], items[i].count);
  }
  FILE *out = fopen(out_path, "w");
  if (!out) die("Could not open output edge file");
  FILE *diag = NULL;
  if (diag_path && *diag_path) {
    diag = fopen(diag_path, "w");
    if (!diag) die("Could not open diagnostics file");
    fprintf(diag, "group_a\tgroup_b\tsupport\tprotein_edges\tmean_weight\tmin_weight\tmax_weight\n");
  }
  size_t written = 0;
  for (size_t i = 0; i < count; i++) {
    uint32_t left = (uint32_t)(items[i].key >> 32);
    uint32_t right = (uint32_t)items[i].key;
    double support = supports[i];
    if (items[i].count < min_edge_count) continue;
    if (support < min_support) continue;
    if (reciprocal_best_ratio > 0.0) {
      if (best_support[left] > 0.0 && support < best_support[left] * reciprocal_best_ratio) continue;
      if (best_support[right] > 0.0 && support < best_support[right] * reciprocal_best_ratio) continue;
    }
    fprintf(out, "%s\t%s\t%.8g\n", group_keys[left], group_keys[right], support);
    if (diag) {
      fprintf(diag, "%s\t%s\t%.8g\t%llu\t%.8g\t%.8g\t%.8g\n",
              group_keys[left], group_keys[right], support,
              (unsigned long long)items[i].count, items[i].sum / (double)items[i].count,
              items[i].min_weight, items[i].max_weight);
    }
    written++;
  }
  fclose(out);
  if (diag) fclose(diag);
  fprintf(stderr, "[build_group_edges_from_compiled] wrote %zu group edges to %s\n", written, out_path);
  free(best_support);
  free(supports);
  free(items);
}

int main(int argc, char **argv) {
  if (argc < 11) {
    fprintf(stderr, "Usage: %s GROUP_INPUT COMPILED_DIR OUT_EDGES EVALUE PMATCH NORMALIZATION MIN_SUPPORT SCORE_MODE RECIPROCAL_BEST_RATIO MIN_EDGE_COUNT [DIAGNOSTICS]\n", argv[0]);
    return 2;
  }
  const char *group_input = argv[1];
  const char *compiled_dir = argv[2];
  const char *out_edges = argv[3];
  float cutoff_mant = 0.0f;
  int32_t cutoff_exp = 0;
  parse_evalue(argv[4], &cutoff_mant, &cutoff_exp);
  double percent_match_cutoff = strtod(argv[5], NULL);
  const char *normalization = argv[6];
  double min_support = strtod(argv[7], NULL);
  const char *score_mode = argv[8];
  double reciprocal_best_ratio = strtod(argv[9], NULL);
  uint64_t min_edge_count = (uint64_t)strtoull(argv[10], NULL, 10);
  const char *diag_path = argc > 11 ? argv[11] : NULL;
  int reciprocal_score = 0;
  if (strcmp(score_mode, "reciprocal") == 0) {
    reciprocal_score = 1;
  } else if (strcmp(score_mode, "directional") == 0) {
    reciprocal_score = 0;
  } else {
    fprintf(stderr, "Unknown SCORE_MODE '%s'; expected reciprocal or directional\n", score_mode);
    return 2;
  }

  char similarities_path[4096];
  char query_taxon_refs_path[4096];
  char query_taxon_groups_path[4096];
  char query_subject_refs_path[4096];
  char query_subject_ranges_path[4096];
  char reciprocal_edges_path[4096];
  char proteins_path[4096];
  char taxa_path[4096];
  join_path(similarities_path, sizeof(similarities_path), compiled_dir, "similarities.bin");
  join_path(query_taxon_refs_path, sizeof(query_taxon_refs_path), compiled_dir, "refs.query_taxon_best.bin");
  join_path(query_taxon_groups_path, sizeof(query_taxon_groups_path), compiled_dir, "groups.query_taxon_best.bin");
  join_path(query_subject_refs_path, sizeof(query_subject_refs_path), compiled_dir, "refs.query_subject.bin");
  join_path(query_subject_ranges_path, sizeof(query_subject_ranges_path), compiled_dir, "ranges.query_subject.bin");
  join_path(reciprocal_edges_path, sizeof(reciprocal_edges_path), compiled_dir, "reciprocal_edges.bin");
  join_path(proteins_path, sizeof(proteins_path), compiled_dir, "proteins.tsv");
  join_path(taxa_path, sizeof(taxa_path), compiled_dir, "taxa.tsv");

  StringMap protein_map;
  uint32_t protein_count = load_protein_index(proteins_path, &protein_map);
  StringMap taxon_map;
  uint32_t taxon_count = load_string_index(taxa_path, &taxon_map);
  int32_t *protein_group = (int32_t *)xcalloc(protein_count ? protein_count : 1, sizeof(int32_t));
  for (uint32_t i = 0; i < protein_count; i++) protein_group[i] = -1;
  int32_t *protein_branch = (int32_t *)xcalloc(protein_count ? protein_count : 1, sizeof(int32_t));
  int32_t *protein_taxon = (int32_t *)xcalloc(protein_count ? protein_count : 1, sizeof(int32_t));
  for (uint32_t i = 0; i < protein_count; i++) {
    protein_branch[i] = -1;
    protein_taxon[i] = -1;
  }
  int32_t *taxon_branch = (int32_t *)xcalloc(taxon_count ? taxon_count : 1, sizeof(int32_t));
  for (uint32_t i = 0; i < taxon_count; i++) taxon_branch[i] = -1;

  char **group_keys = NULL;
  char **group_clades = NULL;
  uint32_t *group_branch = NULL;
  uint32_t *group_sizes = NULL;
  uint32_t *active_proteins = NULL;
  size_t active_count = 0;
  uint32_t *active_taxa = NULL;
  size_t active_taxa_count = 0;
  uint32_t branch_count = 0;
  uint32_t group_count = load_groups(
    group_input,
    &protein_map,
    &taxon_map,
    protein_group,
    protein_branch,
    protein_taxon,
    taxon_branch,
    &group_keys,
    &group_clades,
    &group_branch,
    &group_sizes,
    &active_proteins,
    &active_count,
    &active_taxa,
    &active_taxa_count,
    &branch_count
  );
  string_map_free(&protein_map);
  string_map_free(&taxon_map);

  if (reciprocal_score && file_exists(reciprocal_edges_path)) {
    MappedVec reciprocal_map = map_file(reciprocal_edges_path, sizeof(ReciprocalEdgeBin));
    ReciprocalEdgeBin *reciprocal_edges = (ReciprocalEdgeBin *)reciprocal_map.items;
    fprintf(stderr, "[build_group_edges_from_compiled] using cached reciprocal protein edges: %s records=%zu\n",
            reciprocal_edges_path, reciprocal_map.len);
    fprintf(stderr, "[build_group_edges_from_compiled] reciprocal_best_ratio=%.6g min_edge_count=%llu normalization=%s min_support=%.6g\n",
            reciprocal_best_ratio, (unsigned long long)min_edge_count, normalization, min_support);

    EdgeMap global_edges;
    edge_map_init(&global_edges, active_count * 4 + 1024);
    uint64_t scanned = 0;
    uint64_t accepted = 0;

#ifdef _OPENMP
    int max_threads = omp_get_max_threads();
#else
    int max_threads = 1;
#endif
    fprintf(stderr, "[build_group_edges_from_compiled] workers=%d\n", max_threads);
    EdgeMap *locals = (EdgeMap *)xcalloc((size_t)max_threads, sizeof(EdgeMap));
    for (int i = 0; i < max_threads; i++) edge_map_init(&locals[i], 1024);

#pragma omp parallel for schedule(static) reduction(+:scanned,accepted)
    for (size_t i = 0; i < reciprocal_map.len; i++) {
#ifdef _OPENMP
      int tid = omp_get_thread_num();
#else
      int tid = 0;
#endif
      ReciprocalEdgeBin *edge = &reciprocal_edges[i];
      scanned++;
      if (edge->protein_a >= protein_count || edge->protein_b >= protein_count) continue;
      if (edge->percent_match_min < percent_match_cutoff) continue;
      int32_t group_a = protein_group[edge->protein_a];
      int32_t group_b = protein_group[edge->protein_b];
      if (group_a < 0 || group_b < 0 || group_a == group_b) continue;
      if (group_branch[group_a] == group_branch[group_b]) continue;
      if (edge->score <= 0.0f) continue;
      edge_map_add(&locals[tid], (uint32_t)group_a, (uint32_t)group_b, (double)edge->score);
      accepted++;
    }

    for (int i = 0; i < max_threads; i++) {
      edge_map_merge(&global_edges, &locals[i]);
      edge_map_free(&locals[i]);
    }
    free(locals);

    fprintf(stderr, "[build_group_edges_from_compiled] cached reciprocal edges scanned=%llu accepted=%llu raw_group_edges=%zu\n",
            (unsigned long long)scanned, (unsigned long long)accepted, global_edges.size);
    write_edges(
      out_edges,
      diag_path,
      &global_edges,
      group_keys,
      group_sizes,
      group_count,
      normalization,
      min_support,
      reciprocal_best_ratio,
      min_edge_count
    );

    for (uint32_t i = 0; i < group_count; i++) {
      free(group_keys[i]);
      free(group_clades[i]);
    }
    free(group_keys);
    free(group_clades);
    free(group_branch);
    free(group_sizes);
    free(active_proteins);
    free(active_taxa);
    free(protein_group);
    free(protein_branch);
    free(protein_taxon);
    free(taxon_branch);
    edge_map_free(&global_edges);
    unmap_file(&reciprocal_map);
    return 0;
  }

  MappedVec records_map = map_file(similarities_path, sizeof(SimilarityRecordBin));
  MappedVec query_taxon_refs_map = map_file(query_taxon_refs_path, sizeof(RecordRef));
  MappedVec query_taxon_groups_map = map_file(query_taxon_groups_path, sizeof(QueryTaxonGroupBin));
  MappedVec query_subject_refs_map = {0};
  MappedVec query_subject_ranges_map = {0};
  SimilarityRecordBin *records = (SimilarityRecordBin *)records_map.items;
  RecordRef *query_taxon_refs = (RecordRef *)query_taxon_refs_map.items;
  RecordRef *query_subject_refs = NULL;
  QueryTaxonGroupBin *query_taxon_groups = (QueryTaxonGroupBin *)query_taxon_groups_map.items;
  QueryRangeBin *query_taxon_group_ranges = build_query_taxon_group_ranges(
    query_taxon_groups,
    query_taxon_groups_map.len,
    protein_count
  );
  QueryRangeBin *query_subject_ranges = NULL;
  if (reciprocal_score) {
    query_subject_refs_map = map_file(query_subject_refs_path, sizeof(RecordRef));
    query_subject_ranges_map = map_file(query_subject_ranges_path, sizeof(QueryRangeBin));
    query_subject_refs = (RecordRef *)query_subject_refs_map.items;
    query_subject_ranges = (QueryRangeBin *)query_subject_ranges_map.items;
  }
  set_zero_evalue_score(records, records_map.len);
  fprintf(stderr, "[build_group_edges_from_compiled] score_mode=%s\n", score_mode);
  fprintf(stderr, "[build_group_edges_from_compiled] reciprocal_best_ratio=%.6g min_edge_count=%llu normalization=%s min_support=%.6g\n",
          reciprocal_best_ratio, (unsigned long long)min_edge_count, normalization, min_support);
  fprintf(stderr, "[build_group_edges_from_compiled] taxon-restricted scan enabled: active_taxa=%zu branches=%u query_taxon_groups=%zu\n",
          active_taxa_count, branch_count, query_taxon_groups_map.len);

  EdgeMap global_edges;
  edge_map_init(&global_edges, active_count * 4 + 1024);
  uint64_t scanned = 0;
  uint64_t taxon_ranges = 0;
  uint64_t taxon_ranges_missing = 0;
  uint64_t accepted = 0;

#ifdef _OPENMP
  int max_threads = omp_get_max_threads();
#else
  int max_threads = 1;
#endif
  fprintf(stderr, "[build_group_edges_from_compiled] workers=%d\n", max_threads);
  EdgeMap *locals = (EdgeMap *)xcalloc((size_t)max_threads, sizeof(EdgeMap));
  for (int i = 0; i < max_threads; i++) edge_map_init(&locals[i], 1024);

#pragma omp parallel for schedule(dynamic, 64) reduction(+:scanned,accepted,taxon_ranges,taxon_ranges_missing)
  for (size_t idx = 0; idx < active_count; idx++) {
#ifdef _OPENMP
    int tid = omp_get_thread_num();
#else
    int tid = 0;
#endif
    uint32_t query_id = active_proteins[idx];
    int32_t query_group_id = protein_group[query_id];
    if (query_group_id < 0) continue;
    int32_t query_branch = protein_branch[query_id];
    if (query_branch < 0) continue;
    if ((size_t)query_id >= protein_count) continue;
    uint64_t group_start = query_taxon_group_ranges[query_id].start;
    uint64_t group_end = query_taxon_group_ranges[query_id].end;
    if (group_start == group_end) {
      taxon_ranges_missing++;
      continue;
    }
    for (uint64_t group_pos = group_start; group_pos < group_end; group_pos++) {
      if (group_pos >= query_taxon_groups_map.len) break;
      QueryTaxonGroupBin *range = &query_taxon_groups[group_pos];
      if (range->query_id != query_id) continue;
      uint32_t target_taxon = range->subject_taxon_id;
      if ((size_t)target_taxon >= taxon_count) continue;
      if (taxon_branch[target_taxon] < 0 || taxon_branch[target_taxon] == query_branch) continue;
      taxon_ranges++;
      for (uint64_t pos = range->start; pos < range->end; pos++) {
        if (pos >= query_taxon_refs_map.len) break;
        uint64_t record_index = query_taxon_refs[pos].record_index;
        if (record_index >= records_map.len) continue;
        SimilarityRecordBin *record = &records[record_index];
        scanned++;
        if (record->query_id != query_id || record->subject_taxon_id != target_taxon) continue;
        if (!passes_evalue(record, cutoff_mant, cutoff_exp)) break;
        if (record->subject_id >= protein_count) continue;
        if (query_id > record->subject_id) continue;
        int32_t subject_group_id = protein_group[record->subject_id];
        if (subject_group_id < 0 || subject_group_id == query_group_id) continue;
        if (group_branch[subject_group_id] == (uint32_t)query_branch) continue;
        if (record->percent_match < percent_match_cutoff) continue;
        double weight = 0.0;
        if (reciprocal_score) {
          SimilarityRecordBin *reverse = find_record_by_query_subject(
            records,
            query_subject_refs,
            query_subject_ranges,
            query_subject_refs_map.len,
            query_subject_ranges_map.len,
            record->subject_id,
            record->query_id
          );
          if (!reverse) continue;
          if (reverse->percent_match < percent_match_cutoff) continue;
          if (!passes_evalue(reverse, cutoff_mant, cutoff_exp)) continue;
          weight = score_from_records(record, reverse, 0.01);
        } else {
          weight = score_from_directional_record(record);
        }
        if (weight <= 0.0) continue;
        edge_map_add(&locals[tid], (uint32_t)query_group_id, (uint32_t)subject_group_id, weight);
        accepted++;
      }
    }
  }

  for (int i = 0; i < max_threads; i++) {
    edge_map_merge(&global_edges, &locals[i]);
    edge_map_free(&locals[i]);
  }
  free(locals);

  fprintf(stderr, "[build_group_edges_from_compiled] taxon_ranges=%llu missing_taxon_ranges=%llu indexed records scanned=%llu accepted=%llu raw_group_edges=%zu\n",
          (unsigned long long)taxon_ranges, (unsigned long long)taxon_ranges_missing,
          (unsigned long long)scanned, (unsigned long long)accepted, global_edges.size);
  write_edges(
    out_edges,
    diag_path,
    &global_edges,
    group_keys,
    group_sizes,
    group_count,
    normalization,
    min_support,
    reciprocal_best_ratio,
    min_edge_count
  );

  for (uint32_t i = 0; i < group_count; i++) {
    free(group_keys[i]);
    free(group_clades[i]);
  }
  free(group_keys);
  free(group_clades);
  free(group_branch);
  free(group_sizes);
  free(active_proteins);
  free(active_taxa);
  free(protein_group);
  free(protein_branch);
  free(protein_taxon);
  free(taxon_branch);
  free(query_taxon_group_ranges);
  edge_map_free(&global_edges);
  unmap_file(&records_map);
  unmap_file(&query_taxon_refs_map);
  unmap_file(&query_taxon_groups_map);
  unmap_file(&query_subject_refs_map);
  unmap_file(&query_subject_ranges_map);
  return 0;
}
