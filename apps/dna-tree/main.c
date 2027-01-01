/* SPDX-License-Identifier: MIT
 * Infer an unrooted tree from an aligned DNA matrix using the installed API. */
#include <curupixa/phylogenetics.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void usage (FILE *out)
{
  fprintf (out, "Usage: dna-tree [--method bionj|nj] [--distance jc69|k2p|p] [--min-sites N] [--min-length L] alignment\n"
                "Write one unrooted Newick tree to stdout. Defaults: bionj, jc69, 1 site per pair, minimum length 0 (retain estimated zeros).\n"
                "Input: aligned FASTA or NEXUS DNA. Only unambiguous bases count towards overlap.\n");
}

/* Retain the overlap of the least well sampled pair for the user. Reporting
 * the actual pair on failure distinguishes saturation from missing data. */
static crpx_status distances (const crpx_alignment *a, const char **names, crpx_sequence_distance model,
                              size_t minimum, crpx_distance_matrix_t *out)
{
  size_t n = crpx_alignment_taxa (a), least = crpx_alignment_sites (a);
  crpx_status s = crpx_distance_matrix_new (n, out);
  if (s) return s;
  for (size_t i = 1; i < n; ++i) {
    for (size_t j = 0; j < i; ++j) {
      double d;
      size_t used = 0;
      s = crpx_alignment_pairwise_distance (a, i, j, model, &d, &used);
      if (s && s != CRPX_ERROR_NOT_FOUND) return s;
      if (s || used < minimum) {
        fprintf (stderr, "%s and %s share %zu usable sites, need at least %zu.\n",
                 names[i], names[j], used, minimum);
        return CRPX_ERROR_NOT_FOUND;
      }
      if (!isfinite (d)) {
        fprintf (stderr, "Corrected distance saturated for %s and %s. Check the alignment or try --distance p.\n",
                 names[i], names[j]);
        return CRPX_ERROR_NUMERIC;
      }
      if (used < least) least = used;
      s = crpx_distance_matrix_set (*out, i, j, d);
      if (s) return s;
    }
  }
  fprintf (stderr, "taxa=%zu sites=%zu minimum_pair_overlap=%zu\n", n, crpx_alignment_sites (a), least);
  return CRPX_OK;
}

static crpx_status infer (const crpx_alignment *a, bool bionj, crpx_sequence_distance model,
                          size_t minimum, crpx_tree **tree)
{
  size_t n = crpx_alignment_taxa (a);
  if (n < 3 || !crpx_alignment_is_aligned (a) || !crpx_alignment_sites (a)) {
    fprintf (stderr, "Supply at least three aligned, non-empty DNA sequences.\n");
    return CRPX_ERROR_INVALID_ARGUMENT;
  }
  const char **names = calloc (n, sizeof (*names));
  if (!names) return CRPX_ERROR_ALLOCATION;
  crpx_distance_matrix_t matrix = NULL;
  for (size_t i = 0; i < n; ++i) names[i] = crpx_alignment_name (a, i);
  crpx_status s = distances (a, names, model, minimum, &matrix);
  if (!s) {
    /* Both constructors copy labels. Passing false constrains reported
     * branch lengths to be nonnegative, including on noisy matrices. */
    s = bionj ? crpx_tree_bionj (matrix, names, false, tree)
              : crpx_tree_neighbour_joining (matrix, names, false, tree);
  }
  crpx_distance_matrix_free (matrix);
  free (names);
  return s;
}

int main (int argc, char **argv)
{
  bool bionj = true;
  size_t minimum = 1;
  double floor_length = 0;
  crpx_sequence_distance model = CRPX_DISTANCE_JC69;
  if (argc == 2 && !strcmp (argv[1], "--help")) {
    usage (stdout);
    return 0;
  }
  int i = 1;
  for (; i + 1 < argc; i += 2) {
    const char *key = argv[i], *v = argv[i + 1];
    if (!strcmp (key, "--method") && (!strcmp (v, "nj") || !strcmp (v, "bionj"))) {
      bionj = !strcmp (v, "bionj");
    } else if (!strcmp (key, "--distance")) {
      if (!strcmp (v, "jc69")) model = CRPX_DISTANCE_JC69;
      else if (!strcmp (v, "k2p")) model = CRPX_DISTANCE_K2P;
      else if (!strcmp (v, "p")) model = CRPX_DISTANCE_P;
      else break;
    } else if (!strcmp (key, "--min-length")) {
      char *end;
      errno = 0;
      floor_length = strtod (v, &end);
      if (errno || end == v || *end || !isfinite (floor_length) || floor_length < 0) break;
    } else if (!strcmp (key, "--min-sites")) {
      char *end;
      errno = 0;
      unsigned long long m = strtoull (v, &end, 10);
      if (errno || !m || m > SIZE_MAX || *end || *v < '0' || *v > '9') break;
      minimum = (size_t)m;
    } else break;
  }
  if (i != argc - 1 || !strncmp (argv[i], "--", 2)) {
    usage (stderr);
    return 2;
  }

  /* The logger receives Curupixá warnings on this thread. Only the
   * serialised tree goes to stdout, so redirection produces valid Newick. */
  crpx_global_t log = crpx_global_new (1, "warning");
  if (!log) {
    fprintf (stderr, "Cannot initialise the Curupixá logger.\n");
    return 1;
  }
  crpx_diagnostic_handler old = crpx_diagnostic_set_handler (crpx_logger_diagnostic_callback, log);
  crpx_alignment *a = NULL;
  crpx_tree *tree = NULL;
  char *text = NULL;
  const char *step = "read aligned FASTA or NEXUS (compressed files require the matching codec)";
  crpx_status s = crpx_alignment_read (argv[i], true, &a);
  if (!s) {
    step = "infer a tree from aligned IUPAC DNA";
    const char *distance = model == CRPX_DISTANCE_P ? "p" : (model == CRPX_DISTANCE_JC69 ? "jc69" : "k2p");
    fprintf (stderr, "method=%s distance=%s\n", bionj ? "bionj" : "nj", distance);
    s = infer (a, bionj, model, minimum, &tree);
  }
  if (!s && floor_length > 0) {
    /* Joining can estimate exact zeros for identical sequences. Apply the requested floor
     * only to the inferred edges being exported. The root stem has no pairwise distance. */
    step = "apply the minimum inferred branch length";
    size_t changed = 0;
    for (crpx_node_id node = 0; !s && node < crpx_tree_node_count (tree); ++node) {
      if (node == crpx_tree_root (tree)) continue;
      double length;
      s = crpx_tree_get_branch_length (tree, node, &length);
      if (!s && length < floor_length) {
        s = crpx_tree_set_branch_length (tree, node, floor_length);
        ++changed;
      }
    }
    if (changed) crpx_logger_warning (log, "minimum_branch_length=%.6g applied to %zu inferred edges", floor_length, changed);
  }
  if (!s) {
    step = "write Newick";
    s = crpx_tree_to_newick (tree, &text);
    if (!s && (printf ("%s\n", text) < 0 || fflush (stdout))) s = CRPX_ERROR_IO;
  }
  if (s) crpx_logger_error (log, "%s: cannot %s (%s)", argv[i], step, crpx_status_string (s));
  crpx_tree_string_free (text);
  crpx_tree_free (tree);
  crpx_alignment_free (a);
  crpx_diagnostic_set_handler (old.callback, old.user_data);
  crpx_global_free (log);
  return s ? 1 : 0;
}
