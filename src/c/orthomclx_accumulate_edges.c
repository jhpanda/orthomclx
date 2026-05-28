#include <ctype.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef enum {
  NORM_NONE = 0,
  NORM_MIN_SIZE = 1,
  NORM_SQRT_SIZE = 2,
  NORM_DENSITY = 3
} NormalizationMode;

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
  double support_sum;
  double min_weight;
  double max_weight;
  uint64_t edge_count;
  int in_use;
} GroupEdgeEntry;

typedef struct {
  GroupEdgeEntry *entries;
  size_t capacity;
  size_t size;
} GroupEdgeMap;

typedef struct {
  char **keys;
  char **clades;
  uint32_t *sizes;
  uint32_t count;
  uint32_t capacity;
} GroupTable;

typedef struct {
  uint64_t seen;
  uint64_t malformed;
  uint64_t unmapped;
  uint64_t same_group;
  uint64_t accepted;
} EdgeStats;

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

static uint64_t hash_u64(uint64_t key) {
  key ^= key >> 33;
  key *= 0xff51afd7ed558ccdULL;
  key ^= key >> 33;
  key *= 0xc4ceb9fe1a85ec53ULL;
  key ^= key >> 33;
  return key;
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

static int lookup_protein(HashMap *protein_to_group, HashMap *short_to_group, const char *protein) {
  int group = hashmap_get(protein_to_group, protein);
  if (group >= 0) return group;
  return hashmap_get(short_to_group, short_protein_id(protein));
}

static void group_edge_map_init(GroupEdgeMap *map, size_t capacity) {
  size_t cap = 16;
  while (cap < capacity * 2) cap *= 2;
  map->entries = (GroupEdgeEntry *)xcalloc(cap, sizeof(GroupEdgeEntry));
  map->capacity = cap;
  map->size = 0;
}

static void group_edge_map_free(GroupEdgeMap *map) {
  free(map->entries);
  map->entries = NULL;
  map->capacity = 0;
  map->size = 0;
}

static void group_edge_map_rehash(GroupEdgeMap *map);

static GroupEdgeEntry *group_edge_get_or_add(GroupEdgeMap *map, uint64_t key) {
  if ((map->size + 1) * 10 > map->capacity * 7) group_edge_map_rehash(map);
  uint64_t h = hash_u64(key);
  size_t mask = map->capacity - 1;
  for (size_t step = 0;; step++) {
    size_t pos = (h + step) & mask;
    if (!map->entries[pos].in_use) {
      map->entries[pos].key = key;
      map->entries[pos].support_sum = 0.0;
      map->entries[pos].min_weight = INFINITY;
      map->entries[pos].max_weight = 0.0;
      map->entries[pos].edge_count = 0;
      map->entries[pos].in_use = 1;
      map->size++;
      return &map->entries[pos];
    }
    if (map->entries[pos].key == key) return &map->entries[pos];
  }
}

static void group_edge_map_rehash(GroupEdgeMap *map) {
  GroupEdgeEntry *old = map->entries;
  size_t old_cap = map->capacity;
  group_edge_map_init(map, old_cap * 2);
  for (size_t i = 0; i < old_cap; i++) {
    if (!old[i].in_use) continue;
    GroupEdgeEntry *target = group_edge_get_or_add(map, old[i].key);
    *target = old[i];
  }
  free(old);
}

static void accumulate_group_edge(GroupEdgeMap *map, uint32_t a, uint32_t b, double weight) {
  if (a == b || weight <= 0.0 || !isfinite(weight)) return;
  uint32_t left = a < b ? a : b;
  uint32_t right = a < b ? b : a;
  uint64_t key = ((uint64_t)left << 32) | right;
  GroupEdgeEntry *edge = group_edge_get_or_add(map, key);
  edge->support_sum += weight;
  if (weight < edge->min_weight) edge->min_weight = weight;
  if (weight > edge->max_weight) edge->max_weight = weight;
  edge->edge_count++;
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

static uint32_t group_table_add(GroupTable *table, const char *key, uint32_t size) {
  if (table->count == table->capacity) {
    table->capacity = table->capacity ? table->capacity * 2 : 1024;
    table->keys = (char **)xrealloc(table->keys, (size_t)table->capacity * sizeof(char *));
    table->clades = (char **)xrealloc(table->clades, (size_t)table->capacity * sizeof(char *));
    table->sizes = (uint32_t *)xrealloc(table->sizes, (size_t)table->capacity * sizeof(uint32_t));
  }
  uint32_t id = table->count++;
  table->keys[id] = xstrdup(key);
  table->clades[id] = xstrdup("");
  table->sizes[id] = size;
  return id;
}

static GroupTable load_protein_to_group(const char *path, HashMap *protein_to_group, HashMap *short_to_group) {
  FILE *handle = fopen(path, "r");
  if (!handle) die("Could not open protein-to-group file");
  GroupTable groups = {0};
  HashMap group_index;
  hashmap_init(&group_index, 1024);
  char *line = NULL;
  size_t cap = 0;
  while (read_line(handle, &line, &cap)) {
    trim(line);
    if (!line[0] || line[0] == '#') continue;
    char *protein = strtok(line, "\t ");
    char *group = strtok(NULL, "\t ");
    if (!protein || !group) continue;
    int gid = hashmap_get(&group_index, group);
    if (gid < 0) {
      gid = (int)group_table_add(&groups, group, 0);
      hashmap_put_owned(&group_index, xstrdup(group), gid);
    }
    groups.sizes[gid]++;
    hashmap_put_owned(protein_to_group, xstrdup(protein), gid);
    put_unique_or_ambiguous(short_to_group, short_protein_id(protein), gid);
  }
  free(line);
  fclose(handle);
  fprintf(stderr, "[orthomclx_accumulate_edges] loaded %u groups from %s\n", groups.count, path);
  return groups;
}

static void load_group_sizes(const char *path, GroupTable *groups) {
  if (!path || strcmp(path, "-") == 0) return;
  FILE *handle = fopen(path, "r");
  if (!handle) die("Could not open group sizes file");
  HashMap group_index;
  hashmap_init(&group_index, groups->count);
  for (uint32_t i = 0; i < groups->count; i++) hashmap_put_owned(&group_index, xstrdup(groups->keys[i]), (int)i);
  char *line = NULL;
  size_t cap = 0;
  while (read_line(handle, &line, &cap)) {
    trim(line);
    if (!line[0] || line[0] == '#') continue;
    char *group = strtok(line, "\t ");
    char *size_text = strtok(NULL, "\t ");
    char *clade = strtok(NULL, "\t ");
    if (!group || !size_text) continue;
    int gid = hashmap_get(&group_index, group);
    if (gid >= 0) {
      groups->sizes[gid] = (uint32_t)strtoul(size_text, NULL, 10);
      if (clade) {
        free(groups->clades[gid]);
        groups->clades[gid] = xstrdup(clade);
      }
    }
  }
  free(line);
  fclose(handle);
}

static void load_rbh_pairs(const char *path, HashMap *rbh_pairs) {
  if (!path || strcmp(path, "-") == 0) return;
  FILE *handle = fopen(path, "r");
  if (!handle) die("Could not open RBH file");
  char *line = NULL;
  size_t cap = 0;
  uint64_t count = 0;
  while (read_line(handle, &line, &cap)) {
    trim(line);
    if (!line[0] || line[0] == '#') continue;
    char *a = strtok(line, "\t ");
    char *b = strtok(NULL, "\t ");
    if (!a || !b) continue;
    const char *left = strcmp(a, b) <= 0 ? a : b;
    const char *right = strcmp(a, b) <= 0 ? b : a;
    size_t len = strlen(left) + strlen(right) + 2;
    char *key = (char *)malloc(len);
    if (!key) die("Out of memory");
    snprintf(key, len, "%s\t%s", left, right);
    hashmap_put_owned(rbh_pairs, key, 1);
    count++;
  }
  free(line);
  fclose(handle);
  fprintf(stderr, "[orthomclx_accumulate_edges] loaded %llu RBH pairs from %s\n", (unsigned long long)count, path);
}

static int is_rbh_pair(HashMap *rbh_pairs, const char *a, const char *b) {
  if (rbh_pairs->capacity == 0) return 0;
  const char *left = strcmp(a, b) <= 0 ? a : b;
  const char *right = strcmp(a, b) <= 0 ? b : a;
  size_t len = strlen(left) + strlen(right) + 2;
  char *key = (char *)malloc(len);
  if (!key) die("Out of memory");
  snprintf(key, len, "%s\t%s", left, right);
  int found = hashmap_get(rbh_pairs, key) >= 0;
  free(key);
  return found;
}

static void process_edge_file(
  const char *path,
  double type_weight,
  double rbh_bonus,
  HashMap *protein_to_group,
  HashMap *short_to_group,
  HashMap *rbh_pairs,
  GroupTable *groups,
  GroupEdgeMap *edges,
  EdgeStats *stats
) {
  if (!path || strcmp(path, "-") == 0) return;
  FILE *handle = fopen(path, "r");
  if (!handle) die("Could not open protein edge file");
  char *line = NULL;
  size_t cap = 0;
  while (read_line(handle, &line, &cap)) {
    trim(line);
    if (!line[0] || line[0] == '#') continue;
    stats->seen++;
    char *a = strtok(line, "\t ");
    char *b = strtok(NULL, "\t ");
    char *score_text = strtok(NULL, "\t ");
    char *qcov_text = strtok(NULL, "\t ");
    char *tcov_text = strtok(NULL, "\t ");
    if (!a || !b || !score_text) {
      stats->malformed++;
      continue;
    }
    int ga = lookup_protein(protein_to_group, short_to_group, a);
    int gb = lookup_protein(protein_to_group, short_to_group, b);
    if (ga < 0 || gb < 0) {
      stats->unmapped++;
      continue;
    }
    if (ga == gb) {
      stats->same_group++;
      continue;
    }
    if (groups->clades[ga][0] && groups->clades[gb][0] && strcmp(groups->clades[ga], groups->clades[gb]) == 0) {
      stats->same_group++;
      continue;
    }
    double normalized_score = atof(score_text);
    double coverage = 1.0;
    if (qcov_text && tcov_text) {
      double qcov = atof(qcov_text);
      double tcov = atof(tcov_text);
      coverage = qcov < tcov ? qcov : tcov;
      if (coverage > 1.0) coverage /= 100.0;
      if (coverage < 0.0) coverage = 0.0;
      if (coverage > 1.0) coverage = 1.0;
    }
    double rbh = is_rbh_pair(rbh_pairs, a, b) ? rbh_bonus : 1.0;
    double weight = normalized_score * type_weight * coverage * rbh;
    accumulate_group_edge(edges, (uint32_t)ga, (uint32_t)gb, weight);
    stats->accepted++;
  }
  free(line);
  fclose(handle);
  fprintf(
    stderr,
    "[orthomclx_accumulate_edges] %s seen=%llu accepted=%llu unmapped=%llu same_group=%llu malformed=%llu\n",
    path,
    (unsigned long long)stats->seen,
    (unsigned long long)stats->accepted,
    (unsigned long long)stats->unmapped,
    (unsigned long long)stats->same_group,
    (unsigned long long)stats->malformed
  );
}

static double normalization_denominator(NormalizationMode mode, GroupTable *groups, uint32_t a, uint32_t b) {
  double as = groups->sizes[a] ? groups->sizes[a] : 1;
  double bs = groups->sizes[b] ? groups->sizes[b] : 1;
  if (mode == NORM_MIN_SIZE) return as < bs ? as : bs;
  if (mode == NORM_SQRT_SIZE) return sqrt(as * bs);
  if (mode == NORM_DENSITY) return as * bs;
  return 1.0;
}

static int compare_edge_entries(const void *left_ptr, const void *right_ptr) {
  const GroupEdgeEntry *left = (const GroupEdgeEntry *)left_ptr;
  const GroupEdgeEntry *right = (const GroupEdgeEntry *)right_ptr;
  if (left->key < right->key) return -1;
  if (left->key > right->key) return 1;
  return 0;
}

static void write_outputs(const char *out_path, const char *diag_path, GroupTable *groups, GroupEdgeMap *edge_map, NormalizationMode norm_mode, double min_support) {
  GroupEdgeEntry *edges = (GroupEdgeEntry *)xcalloc(edge_map->size, sizeof(GroupEdgeEntry));
  size_t count = 0;
  for (size_t i = 0; i < edge_map->capacity; i++) {
    if (edge_map->entries[i].in_use) edges[count++] = edge_map->entries[i];
  }
  qsort(edges, count, sizeof(GroupEdgeEntry), compare_edge_entries);

  FILE *out = fopen(out_path, "w");
  if (!out) die("Could not open group edge output");
  FILE *diag = NULL;
  if (diag_path && strcmp(diag_path, "-") != 0) {
    diag = fopen(diag_path, "w");
    if (!diag) die("Could not open diagnostics output");
    fprintf(diag, "group_a\tgroup_b\tsupport_score\traw_support\tedge_count\tmean_weight\tmin_weight\tmax_weight\tsize_a\tsize_b\n");
  }
  uint64_t written = 0;
  for (size_t i = 0; i < count; i++) {
    uint32_t a = (uint32_t)(edges[i].key >> 32);
    uint32_t b = (uint32_t)(edges[i].key & 0xffffffffu);
    double raw = edges[i].support_sum;
    double score = raw / normalization_denominator(norm_mode, groups, a, b);
    if (score < min_support) continue;
    fprintf(out, "%s\t%s\t%.6g\n", groups->keys[a], groups->keys[b], score);
    if (diag) {
      double mean = edges[i].edge_count ? raw / (double)edges[i].edge_count : 0.0;
      fprintf(
        diag,
        "%s\t%s\t%.12g\t%.12g\t%llu\t%.12g\t%.12g\t%.12g\t%u\t%u\n",
        groups->keys[a],
        groups->keys[b],
        score,
        raw,
        (unsigned long long)edges[i].edge_count,
        mean,
        edges[i].min_weight == INFINITY ? 0.0 : edges[i].min_weight,
        edges[i].max_weight,
        groups->sizes[a],
        groups->sizes[b]
      );
    }
    written++;
  }
  fclose(out);
  if (diag) fclose(diag);
  fprintf(stderr, "[orthomclx_accumulate_edges] wrote %llu group edges to %s\n", (unsigned long long)written, out_path);
  free(edges);
}

static NormalizationMode parse_norm(const char *value) {
  if (strcmp(value, "none") == 0) return NORM_NONE;
  if (strcmp(value, "min_size") == 0) return NORM_MIN_SIZE;
  if (strcmp(value, "sqrt_size") == 0) return NORM_SQRT_SIZE;
  if (strcmp(value, "density") == 0) return NORM_DENSITY;
  die("Unknown normalization mode");
  return NORM_NONE;
}

int main(int argc, char **argv) {
  const char *protein_to_group_path = NULL;
  const char *group_sizes_path = "-";
  const char *orthologs_path = "-";
  const char *coorthologs_path = "-";
  const char *inparalogs_path = "-";
  const char *rbh_path = "-";
  const char *out_path = NULL;
  const char *diag_path = "-";
  double ortholog_weight = 1.0;
  double coortholog_weight = 0.7;
  double inparalog_weight = 0.4;
  double rbh_bonus = 1.25;
  double min_support = 0.0;
  NormalizationMode norm = NORM_SQRT_SIZE;

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--protein-to-group") == 0 && i + 1 < argc) protein_to_group_path = argv[++i];
    else if (strcmp(argv[i], "--group-sizes") == 0 && i + 1 < argc) group_sizes_path = argv[++i];
    else if (strcmp(argv[i], "--orthologs") == 0 && i + 1 < argc) orthologs_path = argv[++i];
    else if (strcmp(argv[i], "--coorthologs") == 0 && i + 1 < argc) coorthologs_path = argv[++i];
    else if (strcmp(argv[i], "--inparalogs") == 0 && i + 1 < argc) inparalogs_path = argv[++i];
    else if (strcmp(argv[i], "--rbh") == 0 && i + 1 < argc) rbh_path = argv[++i];
    else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) out_path = argv[++i];
    else if (strcmp(argv[i], "--diagnostics") == 0 && i + 1 < argc) diag_path = argv[++i];
    else if (strcmp(argv[i], "--ortholog-weight") == 0 && i + 1 < argc) ortholog_weight = atof(argv[++i]);
    else if (strcmp(argv[i], "--coortholog-weight") == 0 && i + 1 < argc) coortholog_weight = atof(argv[++i]);
    else if (strcmp(argv[i], "--inparalog-weight") == 0 && i + 1 < argc) inparalog_weight = atof(argv[++i]);
    else if (strcmp(argv[i], "--rbh-bonus") == 0 && i + 1 < argc) rbh_bonus = atof(argv[++i]);
    else if (strcmp(argv[i], "--normalization") == 0 && i + 1 < argc) norm = parse_norm(argv[++i]);
    else if (strcmp(argv[i], "--min-support") == 0 && i + 1 < argc) min_support = atof(argv[++i]);
    else {
      fprintf(stderr, "unknown or incomplete argument: %s\n", argv[i]);
      return 2;
    }
  }
  if (!protein_to_group_path || !out_path) {
    fprintf(stderr, "usage: orthomclx_accumulate_edges --protein-to-group protein_to_group.tsv --out group_edges.tsv [--orthologs file] [--coorthologs file] [--inparalogs file] [--rbh file] [--group-sizes file] [--diagnostics file] [--normalization none|min_size|sqrt_size|density]\n");
    return 2;
  }

  HashMap protein_to_group, short_to_group, rbh_pairs;
  hashmap_init(&protein_to_group, 1024);
  hashmap_init(&short_to_group, 1024);
  hashmap_init(&rbh_pairs, 1024);
  GroupTable groups = load_protein_to_group(protein_to_group_path, &protein_to_group, &short_to_group);
  load_group_sizes(group_sizes_path, &groups);
  load_rbh_pairs(rbh_path, &rbh_pairs);

  GroupEdgeMap edge_map;
  group_edge_map_init(&edge_map, 1024 * 1024);
  EdgeStats orth_stats = {0}, co_stats = {0}, in_stats = {0};
  process_edge_file(orthologs_path, ortholog_weight, rbh_bonus, &protein_to_group, &short_to_group, &rbh_pairs, &groups, &edge_map, &orth_stats);
  process_edge_file(coorthologs_path, coortholog_weight, rbh_bonus, &protein_to_group, &short_to_group, &rbh_pairs, &groups, &edge_map, &co_stats);
  process_edge_file(inparalogs_path, inparalog_weight, rbh_bonus, &protein_to_group, &short_to_group, &rbh_pairs, &groups, &edge_map, &in_stats);
  write_outputs(out_path, diag_path, &groups, &edge_map, norm, min_support);
  group_edge_map_free(&edge_map);
  return 0;
}
