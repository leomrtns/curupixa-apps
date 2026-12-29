/* SPDX-License-Identifier: MIT */
/* Compare two ordered series expressed in a common feature space. Keep original
   rows for verification even when the search uses a reduced representation. */
#include <ctype.h>
#include <curupixa/core.h>
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  crpx_affine_options gaps;
  size_t project, symbols, seed;
  double baseline;
  bool check;
} options;

static void usage(FILE *out) {
  fprintf(
      out,
      "Usage: vector-align [options] query.tsv target.tsv\n"
      "One non-zero vector per line, same columns in both files. Output: "
      "one-based row pairs and gaps.\n"
      "  --mode fit|global|local   fit the whole query into the target by "
      "default\n"
      "  --baseline B              subtract B from each cosine (default 0.5)\n"
      "  --open G --extend E       gap costs G+(length-1)*E (default 1 and "
      "0.1)\n"
      "  --project R               shared random sign projection to R columns\n"
      "  --symbols K               joint spherical e-means with K centres\n"
      "  --band W                  FFT lag search then restrict paths to +/- W "
      "rows\n"
      "  --seed S                  reproducible random seed (default 1)\n"
      "  --check                   compare against a full original-space "
      "alignment\n");
}

static bool parse(int argc, char **argv, options *o) {
  crpx_affine_options_init(&o->gaps);
  o->gaps.mode = CRPX_AFFINE_FIT;
  o->baseline = .5;
  o->seed = 1;
  if (argc < 3)
    return false;
  for (int i = 1; i < argc - 2; i++) {
    const char *key = argv[i];
    if (!strcmp(key, "--check")) {
      o->check = true;
      continue;
    }
    if (++i >= argc - 2)
      return false;
    const char *s = argv[i];
    char *end;
    errno = 0;
    if (!strcmp(key, "--mode")) {
      if (!strcmp(s, "fit"))
        o->gaps.mode = CRPX_AFFINE_FIT;
      else if (!strcmp(s, "global"))
        o->gaps.mode = CRPX_AFFINE_GLOBAL;
      else if (!strcmp(s, "local"))
        o->gaps.mode = CRPX_AFFINE_LOCAL;
      else
        return false;
    } else if (!strcmp(key, "--open") || !strcmp(key, "--extend") ||
               !strcmp(key, "--baseline")) {
      double v = strtod(s, &end);
      if (errno || end == s || *end || !isfinite(v))
        return false;
      if (!strcmp(key, "--baseline"))
        o->baseline = v;
      else if (v < 0)
        return false;
      else if (!strcmp(key, "--open"))
        o->gaps.open = v;
      else
        o->gaps.extend = v;
    } else {
      if (!isdigit((unsigned char)*s))
        return false;
      uintmax_t v = strtoumax(s, &end, 10);
      if (errno || *end || v >= SIZE_MAX)
        return false;
      if (!strcmp(key, "--band"))
        o->gaps.radius = (size_t)v;
      else if (!strcmp(key, "--seed"))
        o->seed = (size_t)v;
      else if (!strcmp(key, "--project") && v)
        o->project = (size_t)v;
      else if (!strcmp(key, "--symbols") && v)
        o->symbols = (size_t)v;
      else
        return false;
    }
  }
  return true;
}

static void diagnostic(void *unused, crpx_diagnostic_level level,
                       const char *file, int line, const char *function,
                       const char *msg) {
  (void)unused;
  (void)file;
  (void)line;
  (void)function;
  fprintf(stderr, "%s: %s\n",
          level == CRPX_DIAGNOSTIC_ERROR     ? "error"
          : level == CRPX_DIAGNOSTIC_WARNING ? "warning"
                                             : "info",
          msg);
}

/* Store both matrices consecutively so their rows can share a projection and a
 * single alphabet. */
typedef struct {
  size_t rows, d, count, capacity;
  double *values;
} matrix;

static crpx_status read_rows(const char *path, matrix *a) {
  size_t prior = a->rows;
  crpx_file *file = NULL;
  crpx_status status = crpx_file_open(path, "r", CRPX_FILE_AUTO, &file);
  if (status) {
    fprintf(stderr, "Cannot open %s\n", path);
    return status;
  }
  char *line = NULL;
  size_t cap = 0, number = 0, len;
  while ((status = crpx_file_getline(file, &line, &cap, &len)) == CRPX_OK) {
    number++;
    size_t before = a->count;
    if (memchr(line, 0, len)) {
      status = CRPX_ERROR_PARSE;
      break;
    }
    char *p = line;
    while (*p) {
      while (isspace((unsigned char)*p))
        p++;
      if (!*p || *p == '#')
        break;
      char *end;
      errno = 0;
      double v = strtod(p, &end);
      if (errno || p == end || !isfinite(v) ||
          (*end && !isspace((unsigned char)*end))) {
        status = CRPX_ERROR_PARSE;
        break;
      }
      if (a->capacity == a->count) {
        if (a->capacity > SIZE_MAX / 2 / sizeof(double)) {
          status = CRPX_ERROR_OVERFLOW;
          break;
        }
        size_t next = a->capacity ? 2 * a->capacity : 256;
        double *new_values = realloc(a->values, next * sizeof(double));
        if (!new_values) {
          status = CRPX_ERROR_ALLOCATION;
          break;
        }
        a->values = new_values;
        a->capacity = next;
      }
      a->values[a->count++] = v;
      p = end;
    }
    if (status)
      break;
    if (a->count == before)
      continue;
    if (!a->d)
      a->d = a->count - before;
    if (a->count - before != a->d) {
      status = CRPX_ERROR_PARSE;
      break;
    }
    a->rows++;
  }
  if (status == CRPX_ERROR_NOT_FOUND)
    status = a->rows == prior ? CRPX_ERROR_PARSE : CRPX_OK;
  if (status)
    fprintf(stderr,
            "%s near line %zu: expected a non-empty rectangular matrix of "
            "finite numbers with matching columns.\n",
            path, number);
  free(line);
  crpx_status close = crpx_file_close(file);
  return status ? status : close;
}

/* Scale before taking a norm to handle very small and very large coordinates.
 */
static crpx_status normalise(double *x, size_t n, size_t d) {
  for (size_t i = 0; i < n; i++, x += d) {
    double max = 0, norm = 0;
    for (size_t j = 0; j < d; j++)
      max = fmax(max, fabs(x[j]));
    if (!max) {
      fprintf(stderr,
              "Zero vector at combined row %zu. Check the input or increase "
              "the projection dimension.\n",
              i + 1);
      return CRPX_ERROR_NUMERIC;
    }
    for (size_t j = 0; j < d; j++) {
      x[j] /= max;
      norm += x[j] * x[j];
    }
    norm = sqrt(norm);
    for (size_t j = 0; j < d; j++)
      x[j] /= norm;
  }
  return CRPX_OK;
}

static double dot(const double *x, const double *y, size_t d) {
  double sum = 0;
  for (size_t i = 0; i < d; i++)
    sum += x[i] * y[i];
  return sum;
}

/* Rank ungapped overlaps in the current coordinates. The search mode determines
   which bands can contain both required endpoints. */
static crpx_status choose_band(const crpx_affine_input *in,
                               crpx_affine_options *o) {
  size_t n = in->n, m = in->m;
  double *corr = malloc((n + m - 1) * sizeof(double));
  if (!corr)
    return CRPX_ERROR_ALLOCATION;
  crpx_status s =
      crpx_cross_correlate(in->x, n, in->y, m, in->width, NULL, corr);
  if (!s) {
    double best = -INFINITY;
    for (size_t l = 0; l < n + m - 1; l++) {
      size_t i = l < n - 1 ? n - 1 - l : 0, j = l >= n - 1 ? l - (n - 1) : 0;
      size_t a = n - i, b = m - j;
      /* Start anywhere on row 0 for fit, end anywhere on row n.
         For global alignment the band must also cover (0,0) and (n,m). */
      if (o->mode != CRPX_AFFINE_LOCAL &&
          (i > o->radius || (a > b && a - b > o->radius)))
        continue;
      if (o->mode == CRPX_AFFINE_GLOBAL &&
          (j > o->radius || (b > a && b - a > o->radius)))
        continue;
      double v = corr[l] + in->offset * (double)(a < b ? a : b);
      if (!isfinite(v)) {
        s = CRPX_ERROR_NUMERIC;
        break;
      }
      if (v > best) {
        best = v;
        o->diagonal = (ptrdiff_t)j - (ptrdiff_t)i;
      }
    }
    if (!s && best == -INFINITY) {
      fprintf(stderr, "The band is too narrow for the required endpoints. "
                      "Increase --band or omit it.\n");
      s = CRPX_ERROR_NOT_FOUND;
    }
  }
  free(corr);
  return s;
}

/* The same centre number has the same meaning in both sequences. This makes
   the substitution table reusable at every cell of the alignment. */
static crpx_status quantise(crpx_affine_input *in, const options *o,
                            crpx_partition **p, double **table) {
  size_t k = o->symbols, d = in->width;
  if (k > SIZE_MAX / sizeof(double) / k)
    return CRPX_ERROR_OVERFLOW;
  crpx_rng_stream rng;
  crpx_rng_stream_init(&rng, o->seed, 1);
  crpx_centroid_options cfg;
  crpx_centroid_options_init(&cfg);
  cfg.metric = CRPX_CENTROID_SPHERICAL;
  crpx_status s =
      crpx_centroids_fit(in->x, in->n + in->m, d, k, NULL, &rng, &cfg, NULL, p);
  if (s)
    return s;
  *table = malloc(k * k * sizeof(double));
  if (!*table)
    return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < k; i++)
    for (size_t j = 0; j <= i; j++)
      (*table)[i * k + j] = (*table)[j * k + i] =
          dot((*p)->centres + i * d, (*p)->centres + j * d, d);
  in->metric = CRPX_AFFINE_TABLE;
  in->table = *table;
  in->width = k;
  in->first = (*p)->labels;
  in->second = (*p)->labels + in->n;
  return CRPX_OK;
}

/* Rescore the proposed path in original coordinates. Store matches by query
   index to compare two paths even when their gap placements differ. */
static double visit(const crpx_affine_input *in, const crpx_affine_options *o,
                    const crpx_affine_result *r, bool print, size_t *matches,
                    size_t *count) {
  size_t i = r->first_begin, j = r->second_begin;
  double sum = 0;
  if (print)
    printf("query\ttarget\tcosine\n");
  for (size_t l = 0; l < r->length; l++) {
    char c = r->path[l];
    if (c == 'M') {
      double sim = dot(in->x + i * in->width, in->y + j * in->width, in->width);
      sum += sim + in->offset;
      if (matches)
        matches[i] = j + 1;
      if (count)
        ++*count;
      if (print)
        printf("%zu\t%zu\t%.10g\n", i + 1, j + 1, sim);
    } else {
      sum -= l && c == r->path[l - 1] ? o->extend : o->open;
      if (print && c == 'I')
        printf("-\t%zu\t-\n", j + 1);
      if (print && c == 'D')
        printf("%zu\t-\t-\n", i + 1);
    }
    if (c != 'I')
      i++;
    if (c != 'D')
      j++;
  }
  return sum;
}

static crpx_status compare(const crpx_affine_input *original,
                           const crpx_affine_options *o,
                           const crpx_affine_result *r) {
  crpx_affine_options full = *o;
  full.radius = SIZE_MAX;
  crpx_affine_result *ref = NULL;
  crpx_status s = crpx_affine_align(original, &full, NULL, &ref);
  if (s)
    return s;
  size_t *a = calloc(original->n, sizeof(*a)),
         *b = calloc(original->n, sizeof(*b));
  if (!a || !b)
    s = CRPX_ERROR_ALLOCATION;
  else {
    size_t na = 0, nb = 0, same = 0;
    double score = visit(original, o, r, false, a, &na);
    visit(original, o, ref, false, b, &nb);
    for (size_t i = 0; i < original->n; i++)
      if (a[i] && a[i] == b[i])
        same++;
    double f1 = na + nb ? 2. * same / (na + nb) : 1;
    fprintf(stderr,
            "full_score=%.12g loss=%.12g pairs=%zu full_pairs=%zu shared=%zu "
            "pair_f1=%.9g\n",
            ref->score, ref->score - score, na, nb, same, f1);
  }
  free(a);
  free(b);
  crpx_affine_result_free(ref);
  return s;
}

static crpx_status align_rows(matrix *data, size_t n, options *o) {
  if (o->project > data->d || o->symbols > data->rows) {
    fprintf(stderr, "Projection dimension exceeds input width or symbols "
                    "exceed the total row count.\n");
    return CRPX_ERROR_OUT_OF_RANGE;
  }
  crpx_status s = normalise(data->values, data->rows, data->d);
  if (s)
    return s;
  crpx_affine_input original = {0};
  original.n = n;
  original.m = data->rows - n;
  original.width = data->d;
  original.x = data->values;
  original.y = data->values + n * data->d;
  /* Unit vectors make a dot product equal to the cosine. */
  original.metric = CRPX_AFFINE_DOT;
  original.offset = -o->baseline;
  crpx_affine_input search = original;
  crpx_random_projection *projection = NULL;
  crpx_partition *p = NULL;
  crpx_affine_result *r = NULL;
  double *reduced = NULL, *table = NULL;
  if (o->project) {
    crpx_rng_stream rng;
    crpx_rng_stream_init(&rng, o->seed, 0);
    size_t d = o->project;
    reduced = malloc(data->rows * d * sizeof(double));
    if (!reduced)
      return CRPX_ERROR_ALLOCATION;
    s = crpx_random_projection_new(data->d, d, d, &rng, &projection);
    if (!s)
      s = crpx_random_projection_transform(projection, data->values, data->rows,
                                           reduced);
    if (!s)
      s = normalise(reduced, data->rows, d);
    search.x = reduced;
    search.y = reduced + n * d;
    search.width = d;
  }
  if (!s && o->gaps.radius != SIZE_MAX)
    s = choose_band(&search, &o->gaps);
  if (!s && o->symbols)
    s = quantise(&search, o, &p, &table);
  if (!s)
    s = crpx_affine_align(&search, &o->gaps, NULL, &r);
  if (!s && o->check)
    s = compare(&original, &o->gaps, r);
  if (!s) {
    double value = visit(&original, &o->gaps, r, true, NULL, NULL);
    fprintf(stderr, "search_score=%.12g original_score=%.12g seed=%zu",
            r->score, value, o->seed);
    if (o->gaps.radius != SIZE_MAX)
      fprintf(stderr, " diagonal=%td radius=%zu", o->gaps.diagonal,
              o->gaps.radius);
    fprintf(stderr, "\n");
    if (fflush(stdout) || ferror(stdout))
      s = CRPX_ERROR_IO;
  }
  crpx_affine_result_free(r);
  crpx_partition_free(p);
  crpx_random_projection_free(projection);
  free(reduced);
  free(table);
  return s;
}

int main(int argc, char **argv) {
  if (argc == 2 && !strcmp(argv[1], "--help")) {
    usage(stdout);
    return 0;
  }
  options o = {0};
  if (!parse(argc, argv, &o)) {
    usage(stderr);
    return 2;
  }
  crpx_diagnostic_set_handler(diagnostic, NULL);
  matrix data = {0};
  crpx_status s = read_rows(argv[argc - 2], &data);
  size_t n = data.rows;
  if (!s)
    s = read_rows(argv[argc - 1], &data);
  if (!s)
    s = align_rows(&data, n, &o);
  free(data.values);
  if (s)
    fprintf(stderr, "vector-align: %s\n", crpx_status_string(s));
  return s ? 1 : 0;
}
