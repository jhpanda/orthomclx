#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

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
  char *name;
  int group;
  char *sequence;
  int length;
  int candidate_id;
  int candidate_local;
  int selected;
} Protein;

typedef struct {
  char *name;
  int *proteins;
  int protein_count;
  int protein_capacity;
  int *candidates;
  int candidate_count;
  int candidate_capacity;
} Group;

typedef struct {
  int target;
  float distance;
} Neighbor;

typedef struct {
  int protein;
  int group;
  int local;
  Neighbor *neighbors;
  int neighbor_count;
  int neighbor_capacity;
} Candidate;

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

static void die(const char *message) {
  fprintf(stderr, "%s\n", message);
  exit(1);
}

static void *xmalloc(size_t size) {
  void *ptr = malloc(size ? size : 1);
  if (!ptr) die("Out of memory");
  return ptr;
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
  char *out = (char *)xmalloc(len + 1);
  memcpy(out, value, len + 1);
  return out;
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

static void hashmap_free(HashMap *map) {
  free(map->entries);
  map->entries = NULL;
  map->capacity = 0;
  map->size = 0;
}

static void hashmap_rehash(HashMap *map) {
  HashEntry *old = map->entries;
  size_t old_cap = map->capacity;
  hashmap_init(map, old_cap * 2);
  for (size_t i = 0; i < old_cap; i++) {
    if (!old[i].in_use) continue;
    uint64_t h = hash_string(old[i].key);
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

static void hashmap_put(HashMap *map, char *key, int value) {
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
      map->entries[pos].value = value;
      return;
    }
  }
}

static const char *short_protein_id(const char *protein_id) {
  const char *bar = strrchr(protein_id, '|');
  return bar ? bar + 1 : protein_id;
}

static void hashmap_put_unique_or_ambiguous(HashMap *map, const char *key, int value) {
  int existing = hashmap_get(map, key);
  if (existing < 0) {
    hashmap_put(map, xstrdup(key), value);
  } else if (existing != value) {
    hashmap_put(map, xstrdup(key), -2);
  }
}

static int read_line(FILE *handle, char **buffer, size_t *capacity) {
  if (*buffer == NULL) {
    *capacity = 1024;
    *buffer = (char *)xmalloc(*capacity);
  }
  size_t len = 0;
  for (;;) {
    int ch = fgetc(handle);
    if (ch == EOF) return len > 0;
    if (len + 1 >= *capacity) {
      *capacity *= 2;
      *buffer = (char *)xrealloc(*buffer, *capacity);
    }
    (*buffer)[len++] = (char)ch;
    if (ch == '\n') break;
  }
  (*buffer)[len] = '\0';
  return 1;
}

static void trim(char *line) {
  size_t len = strlen(line);
  while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r' || isspace((unsigned char)line[len - 1]))) {
    line[--len] = '\0';
  }
}

static void group_add_protein(Group *group, int protein) {
  if (group->protein_count == group->protein_capacity) {
    group->protein_capacity = group->protein_capacity ? group->protein_capacity * 2 : 8;
    group->proteins = (int *)xrealloc(group->proteins, (size_t)group->protein_capacity * sizeof(int));
  }
  group->proteins[group->protein_count++] = protein;
}

static void group_add_candidate(Group *group, int candidate) {
  if (group->candidate_count == group->candidate_capacity) {
    group->candidate_capacity = group->candidate_capacity ? group->candidate_capacity * 2 : 8;
    group->candidates = (int *)xrealloc(group->candidates, (size_t)group->candidate_capacity * sizeof(int));
  }
  group->candidates[group->candidate_count++] = candidate;
}

static int add_protein(Protein **proteins, int *count, int *capacity, HashMap *index, const char *name, int group_id) {
  int existing = hashmap_get(index, name);
  if (existing >= 0) return existing;
  if (*count == *capacity) {
    *capacity = *capacity ? *capacity * 2 : 1024;
    *proteins = (Protein *)xrealloc(*proteins, (size_t)*capacity * sizeof(Protein));
  }
  int id = (*count)++;
  (*proteins)[id].name = xstrdup(name);
  (*proteins)[id].group = group_id;
  (*proteins)[id].sequence = NULL;
  (*proteins)[id].length = 0;
  (*proteins)[id].candidate_id = -1;
  (*proteins)[id].candidate_local = -1;
  (*proteins)[id].selected = 0;
  hashmap_put(index, (*proteins)[id].name, id);
  return id;
}

static void load_groups(const char *path, Group **groups, int *group_count, Protein **proteins, int *protein_count, HashMap *protein_index) {
  FILE *handle = fopen(path, "r");
  if (!handle) die("Could not open groups file");
  int group_capacity = 0;
  int protein_capacity = 0;
  char *line = NULL;
  size_t cap = 0;
  while (read_line(handle, &line, &cap)) {
    trim(line);
    if (!line[0]) continue;
    char *colon = strchr(line, ':');
    if (!colon) die("Expected GROUP: proteins format");
    *colon = '\0';
    char *members = colon + 1;
    if (*group_count == group_capacity) {
      group_capacity = group_capacity ? group_capacity * 2 : 1024;
      *groups = (Group *)xrealloc(*groups, (size_t)group_capacity * sizeof(Group));
    }
    int gid = (*group_count)++;
    (*groups)[gid].name = xstrdup(line);
    (*groups)[gid].proteins = NULL;
    (*groups)[gid].protein_count = 0;
    (*groups)[gid].protein_capacity = 0;
    (*groups)[gid].candidates = NULL;
    (*groups)[gid].candidate_count = 0;
    (*groups)[gid].candidate_capacity = 0;
    char *token = strtok(members, " \t");
    while (token) {
      int pid = add_protein(proteins, protein_count, &protein_capacity, protein_index, token, gid);
      group_add_protein(&(*groups)[gid], pid);
      token = strtok(NULL, " \t");
    }
  }
  free(line);
  fclose(handle);
}

static void build_short_protein_index(Protein *proteins, int protein_count, HashMap *short_index) {
  hashmap_init(short_index, (size_t)protein_count);
  for (int i = 0; i < protein_count; i++) {
    const char *short_id = short_protein_id(proteins[i].name);
    if (short_id[0] == '\0') continue;
    hashmap_put_unique_or_ambiguous(short_index, short_id, i);
  }
}

static int lookup_protein_id(HashMap *protein_index, HashMap *short_index, const char *protein_id) {
  int pid = hashmap_get(protein_index, protein_id);
  if (pid >= 0) return pid;

  const char *short_id = short_protein_id(protein_id);
  if (short_id != protein_id) {
    pid = hashmap_get(protein_index, short_id);
    if (pid >= 0) return pid;
  }
  pid = hashmap_get(short_index, short_id);
  return pid >= 0 ? pid : -1;
}

static char *path_join(const char *a, const char *b) {
  size_t la = strlen(a), lb = strlen(b);
  int slash = la > 0 && a[la - 1] == '/';
  char *out = (char *)xmalloc(la + lb + (slash ? 1 : 2));
  sprintf(out, "%s%s%s", a, slash ? "" : "/", b);
  return out;
}

static int file_exists(const char *path) {
  struct stat st;
  return stat(path, &st) == 0 && S_ISREG(st.st_mode);
}

static void fasta_path_for_species(const char *fasta_dir, const char *species, char *out, size_t out_size) {
  const char *suffixes[] = {".faa", ".fa", ".fasta", ".fna", ".pep"};
  snprintf(out, out_size, "%s/%s", fasta_dir, species);
  if (file_exists(out)) return;
  for (size_t i = 0; i < sizeof(suffixes) / sizeof(suffixes[0]); i++) {
    snprintf(out, out_size, "%s/%s%s", fasta_dir, species, suffixes[i]);
    if (file_exists(out)) return;
  }
  out[0] = '\0';
}

static char *species_from_protein(const char *protein) {
  const char *bar = strchr(protein, '|');
  if (!bar) return xstrdup(protein);
  size_t len = (size_t)(bar - protein);
  char *out = (char *)xmalloc(len + 1);
  memcpy(out, protein, len);
  out[len] = '\0';
  return out;
}

static void load_fasta_sequences(const char *fasta_dir, Protein *proteins, int protein_count, HashMap *protein_index) {
  HashMap species_seen;
  hashmap_init(&species_seen, (size_t)protein_count);
  int unresolved = protein_count;
  for (int i = 0; i < protein_count; i++) {
    char *species = species_from_protein(proteins[i].name);
    if (hashmap_get(&species_seen, species) >= 0) {
      free(species);
      continue;
    }
    hashmap_put(&species_seen, species, i);
    char fasta_path[4096];
    fasta_path_for_species(fasta_dir, species, fasta_path, sizeof(fasta_path));
    if (!fasta_path[0]) die("Could not resolve species FASTA");
    FILE *handle = fopen(fasta_path, "r");
    if (!handle) die("Could not open species FASTA");
    char *line = NULL, *header = NULL, *seq = NULL;
    size_t cap = 0, seq_cap = 0, seq_len = 0;
    while (read_line(handle, &line, &cap)) {
      trim(line);
      if (line[0] == '>') {
        if (header && seq) {
          char token[4096];
          sscanf(header, "%4095s", token);
          int pid = hashmap_get(protein_index, token);
          char prefixed[8192];
          if (pid < 0) {
            const char *short_id = strchr(token, '|') ? strrchr(token, '|') + 1 : token;
            snprintf(prefixed, sizeof(prefixed), "%s|%s", species, short_id);
            pid = hashmap_get(protein_index, prefixed);
          }
          if (pid >= 0 && proteins[pid].sequence == NULL) {
            proteins[pid].sequence = seq;
            proteins[pid].length = (int)seq_len;
            seq = NULL;
            unresolved--;
          }
        }
        free(header);
        header = xstrdup(line + 1);
        free(seq);
        seq = NULL;
        seq_cap = 0;
        seq_len = 0;
      } else if (header) {
        size_t len = strlen(line);
        if (seq_len + len + 1 > seq_cap) {
          seq_cap = seq_cap ? seq_cap * 2 : 1024;
          while (seq_len + len + 1 > seq_cap) seq_cap *= 2;
          seq = (char *)xrealloc(seq, seq_cap);
        }
        memcpy(seq + seq_len, line, len);
        seq_len += len;
        seq[seq_len] = '\0';
      }
    }
    if (header && seq) {
      char token[4096];
      sscanf(header, "%4095s", token);
      int pid = hashmap_get(protein_index, token);
      char prefixed[8192];
      if (pid < 0) {
        const char *short_id = strchr(token, '|') ? strrchr(token, '|') + 1 : token;
        snprintf(prefixed, sizeof(prefixed), "%s|%s", species, short_id);
        pid = hashmap_get(protein_index, prefixed);
      }
      if (pid >= 0 && proteins[pid].sequence == NULL) {
        proteins[pid].sequence = seq;
        proteins[pid].length = (int)seq_len;
        seq = NULL;
        unresolved--;
      }
    }
    free(seq);
    free(header);
    free(line);
    fclose(handle);
  }
  hashmap_free(&species_seen);
  if (unresolved > 0) {
    fprintf(stderr, "[select_group_representatives] missing sequences for %d proteins\n", unresolved);
    die("Could not load all required protein sequences");
  }
}

static int cmp_length_desc(const void *a, const void *b, void *ctx) {
  Protein *proteins = (Protein *)ctx;
  int pa = *(const int *)a, pb = *(const int *)b;
  if (proteins[pb].length != proteins[pa].length) return proteins[pb].length - proteins[pa].length;
  return strcmp(proteins[pa].name, proteins[pb].name);
}

static void sort_indices_by_length(int *items, int count, Protein *proteins) {
  for (int i = 1; i < count; i++) {
    int value = items[i];
    int j = i - 1;
    while (j >= 0 && cmp_length_desc(&value, &items[j], proteins) < 0) {
      items[j + 1] = items[j];
      j--;
    }
    items[j + 1] = value;
  }
}

static void choose_candidates(Group *groups, int group_count, Protein *proteins, Candidate **candidates, int *candidate_count, int candidate_limit) {
  int candidate_capacity = 0;
  for (int gid = 0; gid < group_count; gid++) {
    Group *group = &groups[gid];
    int limit = candidate_limit <= 0 || group->protein_count <= candidate_limit ? group->protein_count : candidate_limit;
    int *sorted = (int *)xmalloc((size_t)group->protein_count * sizeof(int));
    for (int i = 0; i < group->protein_count; i++) sorted[i] = group->proteins[i];
    sort_indices_by_length(sorted, group->protein_count, proteins);

    HashMap species_seen;
    hashmap_init(&species_seen, (size_t)limit * 2 + 16);
    for (int pass = 0; pass < 2 && group->candidate_count < limit; pass++) {
      for (int i = 0; i < group->protein_count && group->candidate_count < limit; i++) {
        int pid = sorted[i];
        if (proteins[pid].candidate_id >= 0) continue;
        char *species = species_from_protein(proteins[pid].name);
        if (pass == 0 && hashmap_get(&species_seen, species) >= 0) {
          free(species);
          continue;
        }
        if (pass == 0) hashmap_put(&species_seen, species, 1);
        else free(species);
        if (*candidate_count == candidate_capacity) {
          candidate_capacity = candidate_capacity ? candidate_capacity * 2 : 4096;
          *candidates = (Candidate *)xrealloc(*candidates, (size_t)candidate_capacity * sizeof(Candidate));
        }
        int cid = (*candidate_count)++;
        proteins[pid].candidate_id = cid;
        proteins[pid].candidate_local = group->candidate_count;
        (*candidates)[cid].protein = pid;
        (*candidates)[cid].group = gid;
        (*candidates)[cid].local = group->candidate_count;
        (*candidates)[cid].neighbors = NULL;
        (*candidates)[cid].neighbor_count = 0;
        (*candidates)[cid].neighbor_capacity = 0;
        group_add_candidate(group, cid);
      }
    }
    hashmap_free(&species_seen);
    free(sorted);
  }
}

static void add_neighbor(Candidate *candidate, int target, float distance) {
  for (int i = 0; i < candidate->neighbor_count; i++) {
    if (candidate->neighbors[i].target == target) {
      if (distance < candidate->neighbors[i].distance) candidate->neighbors[i].distance = distance;
      return;
    }
  }
  if (candidate->neighbor_count == candidate->neighbor_capacity) {
    candidate->neighbor_capacity = candidate->neighbor_capacity ? candidate->neighbor_capacity * 2 : 8;
    candidate->neighbors = (Neighbor *)xrealloc(candidate->neighbors, (size_t)candidate->neighbor_capacity * sizeof(Neighbor));
  }
  candidate->neighbors[candidate->neighbor_count].target = target;
  candidate->neighbors[candidate->neighbor_count].distance = distance;
  candidate->neighbor_count++;
}

static void load_compiled_dir(
  const char *dir,
  Protein *proteins,
  HashMap *protein_index,
  HashMap *short_index,
  Candidate *candidates
) {
  char *proteins_path = path_join(dir, "proteins.tsv");
  char *similarities_path = path_join(dir, "similarities.bin");
  FILE *ph = fopen(proteins_path, "r");
  if (!ph) die("Could not open compiled proteins.tsv");
  int cap = 1024, count = 0;
  int *local_to_pid = (int *)xmalloc((size_t)cap * sizeof(int));
  char *line = NULL;
  size_t line_cap = 0;
  uint64_t mapped = 0;
  uint64_t unmapped = 0;
  while (read_line(ph, &line, &line_cap)) {
    trim(line);
    if (count == cap) {
      cap *= 2;
      local_to_pid = (int *)xrealloc(local_to_pid, (size_t)cap * sizeof(int));
    }
    char *protein_id = strchr(line, '\t');
    protein_id = protein_id ? protein_id + 1 : line;
    int pid = lookup_protein_id(protein_index, short_index, protein_id);
    if (pid >= 0) mapped++;
    else unmapped++;
    local_to_pid[count++] = pid;
  }
  free(line);
  fclose(ph);

  FILE *sh = fopen(similarities_path, "rb");
  if (!sh) die("Could not open similarities.bin");
  SimilarityRecordPacked rec;
  uint64_t kept = 0;
  while (fread(&rec, sizeof(rec), 1, sh) == 1) {
    if (rec.query_idx >= (uint32_t)count || rec.subject_idx >= (uint32_t)count) continue;
    int qp = local_to_pid[rec.query_idx], sp = local_to_pid[rec.subject_idx];
    if (qp < 0 || sp < 0 || qp == sp) continue;
    if (proteins[qp].group != proteins[sp].group) continue;
    int qc = proteins[qp].candidate_id, sc = proteins[sp].candidate_id;
    if (qc < 0 || sc < 0 || qc == sc) continue;
    float similarity = rec.percent_match > rec.percent_identity ? rec.percent_match : rec.percent_identity;
    if (similarity < 0.0f) similarity = 0.0f;
    if (similarity > 100.0f) similarity = 100.0f;
    float distance = 1.0f - similarity / 100.0f;
    add_neighbor(&candidates[qc], sc, distance);
    add_neighbor(&candidates[sc], qc, distance);
    kept++;
  }
  fclose(sh);
  fprintf(
    stderr,
    "[select_group_representatives] indexed similarities kept from %s: %llu (mapped proteins=%llu unmapped=%llu)\n",
    dir,
    (unsigned long long)kept,
    (unsigned long long)mapped,
    (unsigned long long)unmapped
  );
  free(local_to_pid);
  free(proteins_path);
  free(similarities_path);
}

static void wrap_fasta(FILE *handle, const char *sequence) {
  size_t len = strlen(sequence);
  for (size_t i = 0; i < len; i += 80) {
    size_t chunk = len - i < 80 ? len - i : 80;
    fwrite(sequence + i, 1, chunk, handle);
    fputc('\n', handle);
  }
}

static float distance_between(Candidate *candidates, int left, int right) {
  Candidate *c = &candidates[left];
  for (int i = 0; i < c->neighbor_count; i++) {
    if (c->neighbors[i].target == right) return c->neighbors[i].distance;
  }
  return 1.0f;
}

static void write_representatives(const char *out_path, Group *groups, int group_count, Protein *proteins, Candidate *candidates, int reps_per_group, float min_distance) {
  FILE *out = fopen(out_path, "w");
  if (!out) die("Could not open representative output");
  int written = 0;
  for (int gid = 0; gid < group_count; gid++) {
    Group *group = &groups[gid];
    if (group->candidate_count == 0) continue;
    int limit = reps_per_group < group->candidate_count ? reps_per_group : group->candidate_count;
    float *min_dist = (float *)xmalloc((size_t)group->candidate_count * sizeof(float));
    int *selected = (int *)xmalloc((size_t)limit * sizeof(int));
    for (int i = 0; i < group->candidate_count; i++) min_dist[i] = 1.0f;

    int seed = 0;
    for (int i = 1; i < group->candidate_count; i++) {
      int p = candidates[group->candidates[i]].protein;
      int best = candidates[group->candidates[seed]].protein;
      if (proteins[p].length > proteins[best].length ||
          (proteins[p].length == proteins[best].length && strcmp(proteins[p].name, proteins[best].name) < 0)) {
        seed = i;
      }
    }
    int selected_count = 0;
    selected[selected_count++] = seed;
    while (selected_count < limit) {
      int center_cid = group->candidates[selected[selected_count - 1]];
      for (int i = 0; i < group->candidate_count; i++) {
        int cid = group->candidates[i];
        float d = distance_between(candidates, center_cid, cid);
        if (d < min_dist[i]) min_dist[i] = d;
      }
      int best_local = -1;
      float best_dist = -1.0f;
      for (int i = 0; i < group->candidate_count; i++) {
        int already = 0;
        for (int j = 0; j < selected_count; j++) {
          if (selected[j] == i) {
            already = 1;
            break;
          }
        }
        if (already) continue;
        int pid = candidates[group->candidates[i]].protein;
        int best_pid = best_local >= 0 ? candidates[group->candidates[best_local]].protein : -1;
        if (min_dist[i] > best_dist ||
            (min_dist[i] == best_dist && best_pid >= 0 && proteins[pid].length > proteins[best_pid].length)) {
          best_local = i;
          best_dist = min_dist[i];
        }
      }
      if (best_local < 0 || (selected_count > 0 && best_dist < min_distance)) break;
      selected[selected_count++] = best_local;
    }
    for (int i = 0; i < selected_count; i++) {
      int cid = group->candidates[selected[i]];
      int pid = candidates[cid].protein;
      fprintf(out, ">%s|rep%d|%s\n", group->name, i + 1, proteins[pid].name);
      wrap_fasta(out, proteins[pid].sequence);
      written++;
    }
    free(selected);
    free(min_dist);
  }
  fclose(out);
  fprintf(stderr, "[select_group_representatives] wrote %d representatives to %s\n", written, out_path);
}

int main(int argc, char **argv) {
  if (argc < 8) {
    fprintf(stderr, "usage: %s groups.txt fasta_dir out.faa reps_per_group candidate_limit min_distance compiled_dir...\n", argv[0]);
    return 2;
  }
  const char *groups_path = argv[1];
  const char *fasta_dir = argv[2];
  const char *out_path = argv[3];
  int reps_per_group = atoi(argv[4]);
  int candidate_limit = atoi(argv[5]);
  float min_distance = (float)atof(argv[6]);
  if (reps_per_group < 1) reps_per_group = 1;
  if (reps_per_group > 5) reps_per_group = 5;

  Group *groups = NULL;
  Protein *proteins = NULL;
  Candidate *candidates = NULL;
  int group_count = 0, protein_count = 0, candidate_count = 0;
  HashMap protein_index;
  HashMap short_index;
  hashmap_init(&protein_index, 1024);
  load_groups(groups_path, &groups, &group_count, &proteins, &protein_count, &protein_index);
  build_short_protein_index(proteins, protein_count, &short_index);
  fprintf(stderr, "[select_group_representatives] loaded %d groups and %d proteins\n", group_count, protein_count);
  load_fasta_sequences(fasta_dir, proteins, protein_count, &protein_index);
  choose_candidates(groups, group_count, proteins, &candidates, &candidate_count, candidate_limit);
  fprintf(stderr, "[select_group_representatives] selected %d candidates (limit=%d)\n", candidate_count, candidate_limit);
  for (int i = 7; i < argc; i++) {
    load_compiled_dir(argv[i], proteins, &protein_index, &short_index, candidates);
  }
  write_representatives(out_path, groups, group_count, proteins, candidates, reps_per_group, min_distance);
  return 0;
}
