#define _POSIX_C_SOURCE 200809L

#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define OUTPUT_BUFFER_SIZE (16 * 1024 * 1024)

static void usage(const char *prog) {
  fprintf(stderr, "usage: %s proteins.tsv mcl.tab\n", prog);
}

int main(int argc, char **argv) {
  if (argc != 3) {
    usage(argv[0]);
    return 2;
  }

  FILE *input = fopen(argv[1], "r");
  if (!input) {
    fprintf(stderr, "Could not open %s: %s\n", argv[1], strerror(errno));
    return 1;
  }
  FILE *output = fopen(argv[2], "w");
  if (!output) {
    fprintf(stderr, "Could not open %s: %s\n", argv[2], strerror(errno));
    fclose(input);
    return 1;
  }

  setvbuf(input, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);
  setvbuf(output, NULL, _IOFBF, OUTPUT_BUFFER_SIZE);

  char *line = NULL;
  size_t cap = 0;
  uint64_t index = 0;
  while (getline(&line, &cap, input) != -1) {
    size_t len = strlen(line);
    char *label = strchr(line, '\t');
    if (!label) {
      fprintf(stderr, "Invalid proteins.tsv line: missing tab separator\n");
      free(line);
      fclose(input);
      fclose(output);
      return 1;
    }
    label++;
    while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) {
      line[--len] = '\0';
    }
    if (fprintf(output, "%llu\t%s\n", (unsigned long long)index, label) < 0) {
      fprintf(stderr, "Could not write %s: %s\n", argv[2], strerror(errno));
      free(line);
      fclose(input);
      fclose(output);
      return 1;
    }
    index++;
  }

  free(line);
  if (ferror(input)) {
    fprintf(stderr, "Could not read %s: %s\n", argv[1], strerror(errno));
    fclose(input);
    fclose(output);
    return 1;
  }
  if (fclose(input) != 0 || fclose(output) != 0) {
    fprintf(stderr, "Could not close tab files cleanly\n");
    return 1;
  }
  return 0;
}
