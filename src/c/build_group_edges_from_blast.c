#include <ctype.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct {
  char *key;
  int value;
  int in_use;
} HashEntry;

typedef struct {
  HashEntry *entries;
  size_t capacity;
  size_t size;
} HashMap;

typedef struct {
  uint64_t key;
  double score;
  int support;
  int in_use;
} EdgeEntry;

typedef struct {
  EdgeEntry *entries;
  size_t capacity;
  size_t size;
} EdgeMap;

typedef struct {
  char *key;
  char *clade;
  uint32_t size;
} Group;

typedef struct {
  uint64_t records;
  uint64_t accepted;
} ScanStats;

static void die(const char *message) {
  fprintf(stderr, "%s\n", message);
  exit(1);
}

static void *xcalloc(size_t count, size_t size) {
  void *ptr = calloc(count ? count : 1, size ? size : 1);
  if (!ptr) die("Out of memory");
  return ptr;
}

static void *xrealloc(void *ptr, size_t size) {
  void *out = realloc(ptr, size ? size : 1);
  if (!out) die("Out of memory");
  return out;
}

static char *xstrdup(const char *value) {
  size_t len = strlen(value);
  char *out = (char *)malloc(len + 1);
  if (!out) die("Out of memory");
  memcpy(out, value, len + 1);
  return out;
}

static void trim(char *line) {
  size_t len = strlen(line);
  while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r' || isspace((unsigned char)line[len - 1]))) {
    line[--len] = '\0';
  }
  char *start = line;
  while (*start && isspace((unsigned char)*start)) start++;
  if (start != line) memmove(line, start, strlen(start) + 1);
}

static uint64_t hash_string(const char *s) {
  uint64_t h = 1469598103934665603ULL;
  while (*s) {
    h ^= (unsigned char)*s++;
    h *= 1099511628211ULL;
  }
  return h;
}

static void hashmap_init(HashMap *map, size_t capacity) {
  size_t cap = 16;
  while (cap < capacity * 2) cap *= 2;
  map->entries = (HashEntry *)xcalloc(cap, sizeof(HashEntry));
  map->capacity = cap;
  map->size = 0;
}

static int hashmap_get(HashMap *map, const char *key) {
  if (map->capacity == 0) return -1;
  uint64_t h = hash_string(key);
  size_t mask = map->capacity - 1;
  for (size_t step = 0; step < map->capacity; step++) {
    size_t pos = (h + step) & mask;
    if (!map->entries[pos].in_use) return -1;
    if (strcmp(map->entries[pos].key, key) == 0) return map->entries[pos].value;
  }
  return -1;
}

static void hashmap_rehash(HashMap *map);

static void hashmap_put_owned(HashMap *map, char *key, int value) {
  if ((map->size + 1) * 10 > map->capacity * 7) hashmap_rehash(map);
  uint64_t h = hash_string(key);
  size_t mask = map->capacity - 1;
  for (size_t step = 0;; step++) {
    size_t pos = (h + step) & mask;
    if (!map->entries[pos].in_use) {
      map->entries[pos].key = key;
      map->entries[pos].value = value;
      map->entries[pos].in_use = 1;
      map->size++;
      return;
    }
    if (strcmp(map->entries[pos].key, key) == 0) {
      free(key);
      map->entries[pos].value = value;
      return;
    }
  }
}

static void hashmap_rehash(HashMap *map) {
  HashEntry *old = map->entries;
  size_t old_cap = map->capacity;
  hashmap_init(map, old_cap * 2);
  for (size_t i = 0; i < old_cap; i++) {
    if (old[i].in_use) hashmap_put_owned(map, old[i].key, old[i].value);
  }
  free(old);
}

static const char *short_protein_id(const char *protein_id) {
  const char *bar = strrchr(protein_id, '|');
  return bar ? bar + 1 : protein_id;
}

static void put_unique_or_ambiguous(HashMap *map, const char *key, int value) {
  int existing = hashmap_get(map, key);
  if (existing < 0) {
    hashmap_put_owned(map, xstrdup(key), value);
  } else if (existing != value) {
    hashmap_put_owned(map, xstrdup(key), -2);
  }
}

static int lookup_protein(HashMap *protein_to_group, HashMap *short_to_group, const char *protein_id) {
  int group = hashmap_get(protein_to_group, protein_id);
  if (group >= 0) return group;
  const char *short_id = short_protein_id(protein_id);
  if (short_id != protein_id) {
    group = hashmap_get(protein_to_group, short_id);
    if (group >= 0) return group;
  }
  group = hashmap_get(short_to_group, short_id);
  return group >= 0 ? group : -1;
}

static int lookup_protein_with_species(HashMap *protein_to_group, HashMap *short_to_group, const char *species, const char *protein_id) {
  int group = lookup_protein(protein_to_group, short_to_group, protein_id);
  if (group >= 0 || species == NULL || species[0] == '\0' || strchr(protein_id, '|')) return group;
  size_t len = strlen(species) + strlen(protein_id) + 2;
  char *prefixed = (char *)malloc(len);
  if (!prefixed) die("Out of memory");
  snprintf(prefixed, len, "%s|%s", species, protein_id);
  group = lookup_protein(protein_to_group, short_to_group, prefixed);
  free(prefixed);
  return group;
}

static char *species_from_blast_path(const char *path) {
  const char *base = strrchr(path, '/');
  base = base ? base + 1 : path;
  char *species = xstrdup(base);
  char *dot = strchr(species, '.');
  if (dot) *dot = '\0';
  return species;
}

static uint64_t edge_hash(uint64_t key) {
  key ^= key >> 33;
  key *= 0xff51afd7ed558ccdULL;
  key ^= key >> 33;
  key *= 0xc4ceb9fe1a85ec53ULL;
  key ^= key >> 33;
  return key;
}

static void edgemap_init(EdgeMap *map, size_t capacity) {
  size_t cap = 16;
  while (cap < capacity * 2) cap *= 2;
  map->entries = (EdgeEntry *)xcalloc(cap, sizeof(EdgeEntry));
  map->capacity = cap;
  map->size = 0;
}

static void edgemap_free(EdgeMap *map) {
  free(map->entries);
  map->entries = NULL;
  map->capacity = 0;
  map->size = 0;
}

static void edgemap_rehash(EdgeMap *map) {
  EdgeEntry *old = map->entries;
  size_t old_cap = map->capacity;
  edgemap_init(map, old_cap * 2);
  for (size_t i = 0; i < old_cap; i++) {
    if (!old[i].in_use) continue;
    uint64_t h = edge_hash(old[i].key);
    size_t mask = map->capacity - 1;
    for (size_t step = 0;; step++) {
      size_t pos = (h + step) & mask;
      if (!map->entries[pos].in_use) {
        map->entries[pos] = old[i];
        map->size++;
        break;
      }
    }
  }
  free(old);
}

static EdgeEntry *edgemap_get_or_add(EdgeMap *map, uint64_t key) {
  if ((map->size + 1) * 10 > map->capacity * 7) edgemap_rehash(map);
  uint64_t h = edge_hash(key);
  size_t mask = map->capacity - 1;
  for (size_t step = 0;; step++) {
    size_t pos = (h + step) & mask;
    if (!map->entries[pos].in_use) {
      map->entries[pos].key = key;
      map->entries[pos].score = 0.0;
      map->entries[pos].support = 0;
      map->entries[pos].in_use = 1;
      map->size++;
      return &map->entries[pos];
    }
    if (map->entries[pos].key == key) return &map->entries[pos];
  }
}

static void edgemap_merge(EdgeMap *dest, EdgeMap *src) {
  for (size_t i = 0; i < src->capacity; i++) {
    EdgeEntry *source = &src->entries[i];
    if (!source->in_use) continue;
    EdgeEntry *target = edgemap_get_or_add(dest, source->key);
    if (source->score > target->score) target->score = source->score;
    target->support += source->support;
  }
}

static void merge_best_scores(double *dest, const double *src, int group_count) {
  for (int i = 0; i < group_count; i++) {
    if (src[i] > dest[i]) dest[i] = src[i];
  }
}

static int read_line(FILE *handle, char **line, size_t *cap) {
  if (*line == NULL || *cap == 0) {
    *cap = 4096;
    *line = (char *)malloc(*cap);
    if (!*line) die("Out of memory");
  }
  size_t len = 0;
  int c;
  while ((c = fgetc(handle)) != EOF) {
    if (len + 1 >= *cap) {
      *cap *= 2;
      *line = (char *)xrealloc(*line, *cap);
    }
    (*line)[len++] = (char)c;
    if (c == '\n') break;
  }
  if (len == 0 && c == EOF) return 0;
  (*line)[len] = '\0';
  return 1;
}

static Group *load_groups(const char *path, int *group_count, HashMap *protein_to_group, HashMap *short_to_group) {
  FILE *handle = fopen(path, "r");
  if (!handle) die("Could not open group edge input");
  int cap = 1024;
  Group *groups = (Group *)xcalloc((size_t)cap, sizeof(Group));
  char *line = NULL;
  size_t line_cap = 0;
  while (read_line(handle, &line, &line_cap)) {
    trim(line);
    if (!line[0]) continue;
    if (*group_count == cap) {
      cap *= 2;
      groups = (Group *)xrealloc(groups, (size_t)cap * sizeof(Group));
    }
    char *saveptr = NULL;
    char *key = strtok_r(line, "\t", &saveptr);
    char *clade = strtok_r(NULL, "\t", &saveptr);
    if (!key || !clade) die("Expected group input format: key<TAB>clade<TAB>protein...");
    int gid = (*group_count)++;
    groups[gid].key = xstrdup(key);
    groups[gid].clade = xstrdup(clade);
    groups[gid].size = 0;
    char *protein = strtok_r(NULL, "\t", &saveptr);
    while (protein) {
      hashmap_put_owned(protein_to_group, xstrdup(protein), gid);
      put_unique_or_ambiguous(short_to_group, short_protein_id(protein), gid);
      groups[gid].size++;
      protein = strtok_r(NULL, "\t", &saveptr);
    }
  }
  free(line);
  fclose(handle);
  return groups;
}

static double parse_evalue(const char *value) {
  char *end = NULL;
  double parsed = strtod(value, &end);
  if (end == value) return INFINITY;
  return parsed;
}

static void process_blast_file(
  const char *path,
  Group *groups,
  HashMap *protein_to_group,
  HashMap *short_to_group,
  EdgeMap *directed,
  double *best_by_group,
  double min_bits,
  double max_evalue,
  double min_pident,
  ScanStats *stats
) {
  FILE *handle = fopen(path, "r");
  if (!handle) die("Could not open BLAST table");
  char *query_species = species_from_blast_path(path);
  char *line = NULL;
  size_t line_cap = 0;
  uint64_t file_records = 0, file_accepted = 0, query_unmapped = 0, subject_unmapped = 0;
  uint64_t same_group = 0, same_clade = 0, pident_reject = 0, evalue_reject = 0, bits_reject = 0;
  while (read_line(handle, &line, &line_cap)) {
    trim(line);
    if (!line[0] || line[0] == '#') continue;
    stats->records++;
    file_records++;
    char *fields[12];
    int count = 0;
    char *saveptr = NULL;
    char *tok = strtok_r(line, "\t ", &saveptr);
    while (tok && count < 12) {
      fields[count++] = tok;
      tok = strtok_r(NULL, "\t ", &saveptr);
    }
    if (count < 12) continue;
    int qg = lookup_protein_with_species(protein_to_group, short_to_group, query_species, fields[0]);
    int sg = lookup_protein(protein_to_group, short_to_group, fields[1]);
    if (qg < 0) {
      query_unmapped++;
      continue;
    }
    if (sg < 0) {
      subject_unmapped++;
      continue;
    }
    if (qg == sg) {
      same_group++;
      continue;
    }
    if (strcmp(groups[qg].clade, groups[sg].clade) == 0) {
      same_clade++;
      continue;
    }
    double pident = atof(fields[2]);
    double evalue = parse_evalue(fields[10]);
    double bits = atof(fields[11]);
    if (pident < min_pident) {
      pident_reject++;
      continue;
    }
    if (evalue > max_evalue) {
      evalue_reject++;
      continue;
    }
    if (bits < min_bits) {
      bits_reject++;
      continue;
    }
    uint32_t left = (uint32_t)(qg < sg ? qg : sg);
    uint32_t right = (uint32_t)(qg < sg ? sg : qg);
    uint64_t key = ((uint64_t)left << 32) | right;
    EdgeEntry *edge = edgemap_get_or_add(directed, key);
    double coverage_proxy = pident / 100.0;
    double weight = bits * coverage_proxy;
    edge->score += weight;
    edge->support++;
    if (weight > best_by_group[qg]) best_by_group[qg] = weight;
    stats->accepted++;
    file_accepted++;
  }
  free(line);
  fclose(handle);
  fprintf(
    stderr,
    "[build_group_edges_from_blast] file %s: records=%llu accepted=%llu query_unmapped=%llu subject_unmapped=%llu same_group=%llu same_clade=%llu pident_reject=%llu evalue_reject=%llu bits_reject=%llu\n",
    path,
    (unsigned long long)file_records,
    (unsigned long long)file_accepted,
    (unsigned long long)query_unmapped,
    (unsigned long long)subject_unmapped,
    (unsigned long long)same_group,
    (unsigned long long)same_clade,
    (unsigned long long)pident_reject,
    (unsigned long long)evalue_reject,
    (unsigned long long)bits_reject
  );
  free(query_species);
}

int main(int argc, char **argv) {
  if (argc < 9) {
    fprintf(stderr, "usage: %s groups.tsv edges.abc reciprocal_best_ratio min_support min_bits max_evalue min_pident blast_table...\n", argv[0]);
    return 2;
  }
  const char *groups_path = argv[1];
  const char *edges_path = argv[2];
  double ratio = atof(argv[3]);
  int min_support = atoi(argv[4]);
  double min_bits = atof(argv[5]);
  double max_evalue = parse_evalue(argv[6]);
  double min_pident = atof(argv[7]);
  if (ratio < 0.0) ratio = 0.0;
  if (ratio > 1.0) ratio = 1.0;
  (void)ratio;
  if (min_support < 1) min_support = 1;

  HashMap protein_to_group, short_to_group;
  hashmap_init(&protein_to_group, 1024);
  hashmap_init(&short_to_group, 1024);
  int group_count = 0;
  Group *groups = load_groups(groups_path, &group_count, &protein_to_group, &short_to_group);
  double *best_by_group = (double *)xcalloc((size_t)group_count, sizeof(double));
  EdgeMap directed;
  edgemap_init(&directed, 1024 * 1024);
  fprintf(stderr, "[build_group_edges_from_blast] loaded %d groups\n", group_count);

  ScanStats total = {0, 0};
  int file_count = argc - 8;
#ifdef _OPENMP
  fprintf(stderr, "[build_group_edges_from_blast] OpenMP threads=%d files=%d\n", omp_get_max_threads(), file_count);
#endif
#pragma omp parallel
  {
    ScanStats local_stats = {0, 0};
    EdgeMap local_directed;
    edgemap_init(&local_directed, 65536);
    double *local_best = (double *)xcalloc((size_t)group_count, sizeof(double));

#pragma omp for schedule(dynamic)
    for (int file_index = 0; file_index < file_count; file_index++) {
      process_blast_file(
        argv[8 + file_index],
        groups,
        &protein_to_group,
        &short_to_group,
        &local_directed,
        local_best,
        min_bits,
        max_evalue,
        min_pident,
        &local_stats
      );
    }

#pragma omp critical
    {
      total.records += local_stats.records;
      total.accepted += local_stats.accepted;
      merge_best_scores(best_by_group, local_best, group_count);
      edgemap_merge(&directed, &local_directed);
    }

    free(local_best);
    edgemap_free(&local_directed);
  }

  FILE *out = fopen(edges_path, "w");
  if (!out) die("Could not open edge output");
  uint64_t written = 0;
  for (size_t i = 0; i < directed.capacity; i++) {
    EdgeEntry *edge = &directed.entries[i];
    if (!edge->in_use) continue;
    uint32_t left = (uint32_t)(edge->key >> 32);
    uint32_t right = (uint32_t)(edge->key & 0xffffffffu);
    if (edge->support < min_support) continue;
    double left_size = groups[left].size ? groups[left].size : 1.0;
    double right_size = groups[right].size ? groups[right].size : 1.0;
    double score = edge->score / sqrt(left_size * right_size);
    fprintf(out, "%s\t%s\t%.6g\n", groups[left].key, groups[right].key, score);
    written++;
  }
  fclose(out);
  fprintf(
    stderr,
    "[build_group_edges_from_blast] scanned %llu records, accepted %llu protein hits, wrote %llu weighted group edges to %s\n",
    (unsigned long long)total.records,
    (unsigned long long)total.accepted,
    (unsigned long long)written,
    edges_path
  );
  return 0;
}
