/* SPDX-License-Identifier: MIT
 * Run a likelihood topology search or retain a supplied topology.
 * Keep file handling and comparisons separate from the optimiser. */
#include "fit.h"
#include <inttypes.h>
#include <float.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  fit_options fit;
  const char *alphabet, *alignment, *tree, *reference;
  double kappa;
} arguments;

static void usage (FILE *out)
{
  fprintf (out,
    "Usage: discrete-branches [options] alignment [starting-tree]\n"
    "Search unrooted topologies from NJ or one supplied tree. Write Newick to stdout.\n"
    "  --mode full|grid|compare|refine   continuous (default), discrete, independent searches,\n"
    "                                    or a grid search followed by continuous search\n"
    "  --points N     discrete lengths, 2 to 8 for topology search (default 8)\n"
    "  --rounds N     limit per search (default 100, or 20 with --fixed)\n"
    "  --patience N   stop after N rounds without a swap (minimum and default 2)\n"
    "  --reference T  report distances to the tree in file T after searching\n"
    "  --fixed        only fit supplied topology, allow 0 rounds to score its lengths\n"
    "  --min X        positive lower bound (default derived from starting lengths)\n"
    "  --max X        upper bound (default model saturation or largest starting edge)\n"
    "  --kappa X      DNA transition/transversion rate ratio (default 1, JC69)\n"
    "  --states ABC   equal-rates categorical model with the listed states instead of DNA\n");
}

static bool number (const char *text, double *value)
{
  char *end;
  errno = 0;
  *value = strtod (text, &end);
  return !errno && !*end && isfinite (*value) && *value > 0;
}

static bool count (const char *text, size_t *value)
{
  char *end;
  errno = 0;
  unsigned long long n = strtoull (text, &end, 10);
  if (errno || *end || *text < '0' || *text > '9' || n > SIZE_MAX) return false;
  *value = (size_t)n;
  return true;
}

static bool parse (int argc, char **argv, arguments *args)
{
  *args = (arguments){.fit = {.rounds = 100, .points = 8, .patience = 2, .minimum = NAN, .maximum = NAN}, .kappa = 1};
  bool has_kappa = false, has_points = false, has_rounds = false;
  int i = 1;
  while (i < argc && !strncmp (argv[i], "--", 2)) {
    const char *key = argv[i++];
    if (!strcmp (key, "--fixed")) {
      args->fit.fixed = true;
      continue;
    }
    if (i == argc) return false;
    const char *v = argv[i++];
    if (!strcmp (key, "--mode")) {
      if (!strcmp (v, "grid")) args->fit.mode = GRID;
      else if (!strcmp (v, "full")) args->fit.mode = FULL;
      else if (!strcmp (v, "refine")) args->fit.mode = REFINE;
      else if (!strcmp (v, "compare")) args->fit.mode = COMPARE;
      else return false;
    } else if (!strcmp (key, "--points")) {
      has_points = true;
      if (!count (v, &args->fit.points) || args->fit.points < 2 ||
          args->fit.points > SIZE_MAX / sizeof (double)) return false;
    } else if (!strcmp (key, "--rounds")) {
      has_rounds = true;
      if (!count (v, &args->fit.rounds)) return false;
    } else if (!strcmp (key, "--patience")) {
      if (!count (v, &args->fit.patience) || args->fit.patience < 2) return false;
    } else if (!strcmp (key, "--min")) {
      if (!number (v, &args->fit.minimum)) return false;
    } else if (!strcmp (key, "--max")) {
      if (!number (v, &args->fit.maximum)) return false;
    } else if (!strcmp (key, "--reference")) {
      args->reference = v;
    } else if (!strcmp (key, "--states")) {
      args->alphabet = v;
    } else if (!strcmp (key, "--kappa")) {
      has_kappa = true;
      if (!number (v, &args->kappa)) return false;
    } else return false;
  }
  if (argc - i < 1 || argc - i > 2) return false;
  args->alignment = argv[i];
  args->tree = argv[i + 1];
  if ((args->alphabet || args->fit.fixed) && !args->tree) return false;
  if (args->tree && !strncmp (args->tree, "--", 2)) return false;
  args->fit.k80 = args->kappa != 1;
  if (args->fit.fixed) {
    if (args->reference || args->fit.patience != 2) return false;
    if (!has_rounds) args->fit.rounds = 20;
  } else if (!args->fit.rounds || args->fit.points > 8) return false;
  return (isnan (args->fit.minimum) || isnan (args->fit.maximum) || args->fit.minimum < args->fit.maximum) && !(args->alphabet && has_kappa)
         && !(has_points && args->fit.mode == FULL);
}

/* The FASTA reader uppercases rows. Site-major indices allow a caller to
 * supply a generic unordered alphabet without a DNA ambiguity conversion. */
static crpx_status categorical (const crpx_alignment *a, const char *symbols, crpx_character_data **out)
{
  size_t k = strlen (symbols), n = crpx_alignment_taxa (a), sites = crpx_alignment_sites (a);
  if (k < 2 || strspn (symbols, "0123456789ABCDEFGHIJKLMNOPQRSTUVWYZ") != k) {
    fprintf (stderr, "List at least two uppercase letters or digits. X, ? and - mean missing.\n");
    return CRPX_ERROR_INVALID_ARGUMENT;
  }
  for (size_t j = 0; j < k; ++j)
    if (strchr (symbols + j + 1, symbols[j])) {
      fprintf (stderr, "Duplicate state '%c' in --states.\n", symbols[j]);
      return CRPX_ERROR_INVALID_ARGUMENT;
    }
  if (n > SIZE_MAX / sites) return CRPX_ERROR_OVERFLOW;
  size_t *values = calloc (n * sites, sizeof (*values));
  const char **names = calloc (n, sizeof (*names));
  crpx_status s = values && names ? CRPX_OK : CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < n && !s; ++i) {
    names[i] = crpx_alignment_name (a, i);
    const char *row = crpx_alignment_sequence (a, i);
    for (size_t j = 0; j < sites; ++j) {
      const char *symbol = strchr (symbols, row[j]);
      if (!symbol && !strchr ("?-X", row[j])) {
        fprintf (stderr, "%s, column %zu: '%c' is absent from --states.\n", names[i], j + 1, row[j]);
        s = CRPX_ERROR_INVALID_ARGUMENT;
        break;
      }
      values[j * n + i] = symbol ? (size_t)(symbol - symbols) : SIZE_MAX;
    }
  }
  if (!s) s = crpx_character_data_from_states (names, n, sites, k, values, NULL, true, out);
  free (values);
  free (names);
  return s;
}

/* A column observed in only one taxon contributes a constant under these
 * stationary models. An all-ones vector denotes missing data (including
 * gaps). Partial ambiguity still carries information. */
static crpx_status check_overlap (const crpx_character_data *data, crpx_global_t logger)
{
  size_t n = crpx_character_data_taxa (data), k = crpx_character_data_states (data);
  bool *shared = calloc (n, sizeof (*shared));
  if (!shared) return CRPX_ERROR_ALLOCATION;
  const double *row = crpx_character_data_pattern_data (data);
  for (size_t p = 0; p < crpx_character_data_patterns (data); ++p) {
    size_t first = n;
    for (size_t i = 0; i < n; ++i, row += k) {
      size_t j = 0;
      while (j < k && row[j] == 1) ++j;
      if (j == k) continue;
      if (first == n) first = i;
      else shared[first] = shared[i] = true;
    }
  }
  size_t missing = 0;
  for (size_t i = 0; i < n; ++i) missing += !shared[i];
  free (shared);
  if (missing == n) {
    crpx_logger_error (logger, "No column has observations for two or more taxa");
    return CRPX_ERROR_INVALID_ARGUMENT;
  }
  if (missing)
    crpx_logger_warning (logger, "Tips without shared observations: %zu. Their lengths are unconstrained", missing);
  return CRPX_OK;
}

static crpx_status read_tree (const char *path, crpx_tree_space **space, crpx_global_t logger)
{
  size_t offset = 0;
  crpx_status st = crpx_tree_space_read_file (path, space, &offset);
  if (st) crpx_logger_error (logger, "Cannot read %s at byte %zu (%s)", path, offset, crpx_status_string (st));
  else if (crpx_tree_space_size (*space) != 1) {
    crpx_logger_error (logger, "Expected one tree in %s, found %zu", path, crpx_tree_space_size (*space));
    st = CRPX_ERROR_INVALID_ARGUMENT;
  }
  return st;
}

/* Start once from ordinary neighbour joining. Corrected pairwise
 * distances omit ambiguity. The likelihood itself keeps ambiguity sets. */
static crpx_status neighbour_joining (const crpx_alignment *a, crpx_tree **tree, crpx_global_t logger)
{
  size_t n = crpx_alignment_taxa (a);
  const char **names = calloc (n, sizeof (*names));
  if (!names) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < n; ++i) names[i] = crpx_alignment_name (a, i);
  crpx_distance_matrix_t matrix = NULL;
  crpx_status st = crpx_alignment_distance_matrix (a, CRPX_DISTANCE_JC69, &matrix);
  if (!st) st = crpx_tree_neighbour_joining (matrix, names, false, tree);
  if (st) crpx_logger_error (logger, "Cannot initialise NJ. Check pairwise overlap and saturation or supply a tree");
  else fprintf (stderr, "start=nj distance=jc69\n");
  crpx_distance_matrix_free (matrix);
  free (names);
  return st;
}

/* Both statistics ignore rooting and branch lengths. Match by taxon
 * name even when an external reference uses a different tip order. */
static crpx_status compare_trees (const crpx_character_data *data, const char *label,
                                  const crpx_tree *a, const crpx_tree *b)
{
  size_t rf, n = crpx_character_data_taxa (data);
  crpx_status st = crpx_tree_rf_distance (a, b, false, &rf);
  if (st) return st;
  fprintf (stderr, "distance=%s rf=%zu", label, rf);
  /* Exhaustive enumeration costs choose(n,4). Keep reporting cheaper
   * than the search on large trees and always give the split distance. */
  if (n > 200) {
    fprintf (stderr, " quartets=skipped_above_200_tips\n");
    return CRPX_OK;
  }
  crpx_node_id *tips = calloc (2 * n, sizeof (*tips));
  if (!tips) return CRPX_ERROR_ALLOCATION;
  crpx_quartet_counts counts;
  st = crpx_character_data_map_tips (data, a, tips, n);
  if (!st) st = crpx_character_data_map_tips (data, b, tips + n, n);
  if (!st) st = crpx_tree_quartet_distance (a, tips, b, tips + n, n, &counts);
  free (tips);
  if (!st) fprintf (stderr, " quartet_disagreements=%" PRIu64 " quartets=%" PRIu64,
                    crpx_quartet_disagreements (&counts), counts.total);
  fprintf (stderr, "\n");
  return st;
}

static crpx_status searches (const arguments *args, const crpx_character_data *data,
                             const crpx_substitution_model *model, const crpx_tree *start,
                             const crpx_tree *reference, crpx_global_t logger, crpx_tree **result)
{
  fit_mode mode = args->fit.mode;
  crpx_tree *grid = NULL, *full = NULL;
  double grid_ll = 0, full_ll = 0;
  crpx_status st = CRPX_OK;
  if (mode != FULL)
    st = search_topology (start, data, model, &args->fit, true, logger, &grid, &grid_ll);
  /* Only refinement inherits a topology. Comparison starts independent
   * searches. Never expose a reference tree to the optimiser. */
  if (!st && mode != GRID)
    st = search_topology (mode == REFINE ? grid : start, data, model, &args->fit, false, logger, &full, &full_ll);
  if (!st && grid) st = compare_trees (data, "start_grid", start, grid);
  if (!st && full) st = compare_trees (data, "start_full", start, full);
  if (!st && grid && full) st = compare_trees (data, "grid_full", grid, full);
  if (!st && reference) st = compare_trees (data, "reference_start", reference, start);
  if (!st && reference && grid) st = compare_trees (data, "reference_grid", reference, grid);
  if (!st && reference && full) st = compare_trees (data, "reference_full", reference, full);
  if (!st) {
    bool use_grid = mode == GRID || (mode == COMPARE && grid_ll > full_ll);
    fprintf (stderr, "selected=%s logL=%.12f\n", use_grid ? "grid" : "full", use_grid ? grid_ll : full_ll);
    *result = use_grid ? grid : full;
    if (use_grid) grid = NULL;
    else full = NULL;
  }
  crpx_tree_free (grid);
  crpx_tree_free (full);
  return st;
}

static crpx_status read_data (const arguments *args, crpx_character_data **out,
                              crpx_substitution_model **model, crpx_tree **nj, crpx_global_t logger)
{
  crpx_alignment *a = NULL;
  crpx_status s = crpx_alignment_read (args->alignment, !args->tree, &a);
  if (s) return s;
  if (!crpx_alignment_is_aligned (a) || crpx_alignment_taxa (a) < 2 || !crpx_alignment_sites (a)) {
    fprintf (stderr, "Supply at least two non-empty rows of equal width.\n");
    s = CRPX_ERROR_INVALID_ARGUMENT;
  } else if (args->alphabet) {
    s = categorical (a, args->alphabet, out);
    if (!s) s = crpx_substitution_model_poisson (strlen (args->alphabet), model);
  } else {
    /* Equal frequencies give K80. Its kappa=1 case is JC69, for which
     * Curupixá has a specialised equal-rates transition calculation. */
    s = crpx_character_data_from_alignment_dna (a, true, out);
    if (!s && args->kappa == 1) s = crpx_substitution_model_poisson (4, model);
    else if (!s) s = crpx_substitution_model_hky ((double[]){1, 1, 1, 1}, args->kappa, model);
  }
  if (!s && !args->tree) s = neighbour_joining (a, nj, logger);
  crpx_alignment_free (a);
  return s;
}

static crpx_status analyse (const arguments *input, crpx_global_t logger)
{
  arguments settings = *input;
  arguments *args = &settings;

  crpx_character_data *data = NULL;
  crpx_substitution_model *model = NULL;
  crpx_tree_space *space = NULL, *reference = NULL;
  crpx_tree *tree = NULL, *nj = NULL;
  char *newick = NULL;
  crpx_status s = read_data (args, &data, &model, &nj, logger);
  if (s) {
    crpx_logger_error (logger, "Check alignment %s, alphabet and model (%s)", args->alignment, crpx_status_string (s));
    if (s == CRPX_ERROR_UNSUPPORTED)
      crpx_logger_error (logger, "For compressed input, enable the matching codec in Curupixá or decompress first");
    goto done;
  }
  s = check_overlap (data, logger);
  if (s) {
    if (s == CRPX_ERROR_ALLOCATION)
      crpx_logger_error (logger, "Insufficient memory to check overlap in %s", args->alignment);
    goto done;
  }
  if (args->tree) s = read_tree (args->tree, &space, logger);
  if (!s && args->reference) s = read_tree (args->reference, &reference, logger);
  if (s) goto done;
  fprintf (stderr, "taxa=%zu sites=%zu patterns=%zu model=%s", crpx_character_data_taxa (data),
           crpx_character_data_sites (data), crpx_character_data_patterns (data),
           args->alphabet ? "Mk" : (args->kappa == 1 ? "JC69" : "K80"));
  if (args->alphabet) fprintf (stderr, " states=%s\n", args->alphabet);
  else fprintf (stderr, " kappa=%.9g\n", args->kappa);

  const crpx_tree *start = nj ? nj : crpx_tree_space_get (space, 0);
  const crpx_tree *target = reference ? crpx_tree_space_get (reference, 0) : NULL;
  crpx_branch_length_range range;
  s = crpx_tree_get_branch_length_range (start, &range);
  if (s) goto done;
  double observation_scale = 1.0 / crpx_character_data_sites (data);
  double scale = fmax (range.present ? range.maximum : 0, observation_scale);
  double smallest = observation_scale;
  for (crpx_node_id v = 0; v < crpx_tree_node_count (start); ++v) if (v != crpx_tree_root (start)) {
    double length;
    s = crpx_tree_get_branch_length_or (start, v, 0, &length);
    if (s) goto done;
    if (length > 0 && length < smallest) smallest = length;
  }
  if (isnan (args->fit.minimum)) args->fit.minimum = smallest - nextafter (smallest, 0);
  /* Beyond this duration every contrast is smaller than machine precision under these models. */
  double states = crpx_character_data_states (data);
  double relaxation = args->fit.k80 ? fmax ((args->kappa + 2) / 4, (args->kappa + 2) / (2 * (args->kappa + 1)))
                                  : (states - 1) / states;
  if (isnan (args->fit.maximum)) args->fit.maximum = fmax (scale, -log (DBL_EPSILON) * relaxation);
  if (!(args->fit.minimum > 0 && args->fit.minimum < args->fit.maximum && isfinite (args->fit.maximum))) {
    s = CRPX_ERROR_INVALID_ARGUMENT;
    crpx_logger_error (logger, "Starting length range cannot supply finite optimisation bounds; specify --min and --max");
    goto done;
  }
  fprintf (stderr, "minimum_length=%.17g maximum_length=%.17g starting_minimum=%.17g starting_maximum=%.17g\n",
           args->fit.minimum, args->fit.maximum, range.minimum, range.maximum);

  if (args->fit.fixed) s = fit_branches (start, data, model, &args->fit, logger, &tree);
  else s = searches (args, data, model, start, target, logger, &tree);
  if (s) {
    crpx_logger_error (logger, "Tree analysis failed (%s). Check tip names, branch bounds and the tree shape",
                       crpx_status_string (s));
    goto done;
  }
  s = crpx_tree_to_newick (tree, &newick);
  if (!s && (printf ("%s\n", newick) < 0 || fflush (stdout))) s = CRPX_ERROR_IO;
  if (s) crpx_logger_error (logger, "Cannot write Newick (%s)", crpx_status_string (s));
done:
  crpx_tree_string_free (newick);
  crpx_tree_free (tree);
  crpx_tree_free (nj);
  crpx_tree_space_free (space);
  crpx_tree_space_free (reference);
  crpx_character_data_free (data);
  crpx_substitution_model_free (model);
  return s;
}

int main (int argc, char **argv)
{
  if (argc == 2 && !strcmp (argv[1], "--help")) {
    usage (stdout);
    return 0;
  }
  arguments args;
  if (!parse (argc, argv, &args)) {
    usage (stderr);
    return 2;
  }
  crpx_global_t logger = crpx_global_new (1, "warning");
  if (!logger) {
    fprintf (stderr, "Cannot initialise the Curupixá logger.\n");
    return 1;
  }
  crpx_diagnostic_handler old = crpx_diagnostic_set_handler (crpx_logger_diagnostic_callback, logger);
  crpx_status s = analyse (&args, logger);
  crpx_diagnostic_set_handler (old.callback, old.user_data);
  crpx_global_free (logger);
  return s ? 1 : 0;
}
