#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define COPY_BUFFER_SIZE (64 * 1024 * 1024)

static void die_errno(const char *message, const char *path) {
  if (path) {
    fprintf(stderr, "%s: %s: %s\n", message, path, strerror(errno));
  } else {
    fprintf(stderr, "%s: %s\n", message, strerror(errno));
  }
  exit(1);
}

static void usage(const char *program) {
  fprintf(stderr, "usage: %s [-o output|-] input1 [input2 ...]\n", program);
}

static void copy_file(FILE *out, const char *path, char *buffer) {
  FILE *in = fopen(path, "rb");
  size_t bytes_read = 0;
  if (!in) die_errno("Could not open input edge file", path);

  while ((bytes_read = fread(buffer, 1, COPY_BUFFER_SIZE, in)) > 0) {
    if (fwrite(buffer, 1, bytes_read, out) != bytes_read) {
      fclose(in);
      die_errno("Could not write concatenated edge stream", NULL);
    }
  }
  if (ferror(in)) {
    fclose(in);
    die_errno("Could not read input edge file", path);
  }
  fclose(in);
}

int main(int argc, char **argv) {
  const char *output_path = NULL;
  int first_input = 1;
  FILE *out = stdout;
  char *buffer = NULL;

  if (argc >= 3 && strcmp(argv[1], "-o") == 0) {
    output_path = argv[2];
    first_input = 3;
  }
  if (first_input >= argc) {
    usage(argv[0]);
    return 1;
  }

  if (output_path && strcmp(output_path, "-") != 0) {
    out = fopen(output_path, "wb");
    if (!out) die_errno("Could not open output edge file", output_path);
  }
  setvbuf(out, NULL, _IOFBF, COPY_BUFFER_SIZE);

  buffer = (char *)malloc(COPY_BUFFER_SIZE);
  if (!buffer) {
    if (out != stdout) fclose(out);
    fprintf(stderr, "Out of memory\n");
    return 1;
  }

  for (int i = first_input; i < argc; i++) {
    copy_file(out, argv[i], buffer);
  }

  free(buffer);
  if (out != stdout && fclose(out) != 0) {
    die_errno("Could not close output edge file", output_path);
  }
  if (out == stdout && fflush(out) != 0) {
    die_errno("Could not flush stdout", NULL);
  }
  return 0;
}
