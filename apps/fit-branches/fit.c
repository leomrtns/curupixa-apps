/* SPDX-License-Identifier: MIT
 * A bounded maximum-likelihood search on one topology. Curupixá owns the
 * pruning, derivative and transition calculations. The application chooses
 * proposal lengths, checks joint improvements and selects the final tree. */
#include "fit.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  const crpx_tree *tree;
  const crpx_character_data *data;
  const crpx_substitution_model *model;
  const fit_options *opt;
  crpx_likelihood_binding *binding;
  crpx_likelihood_workspace *pruning;
  crpx_reconstruction_workspace *messages;
  crpx_substitution_model *table;
  size_t n;
  crpx_node_id root, first, identity;
  double fraction;
  double *points, *scores, *proposal, *trial, *previous;
} search;

/* A reversible process gives the same likelihood for every division of
 * the path through a binary root. Fit its total even on rooted input, but
 * preserve the rooting flag and the ratio of the initial lengths. Split
 * equally if both lengths are zero or both are missing. */
static crpx_status starting_lengths (search *s, double *x, crpx_global_t logger)
{
  s->root = crpx_tree_root (s->tree);
  s->first = crpx_tree_first_child (s->tree, s->root);
  s->identity = CRPX_NODE_NONE;
  crpx_node_id second = crpx_tree_next_sibling (s->tree, s->first);
  if (second != CRPX_NODE_NONE && crpx_tree_next_sibling (s->tree, second) == CRPX_NODE_NONE)
    s->identity = second;

  size_t missing = 0, clipped = 0, unary = 0;
  for (size_t i = 0; i < s->n; ++i) {
    crpx_node_id child = crpx_tree_first_child (s->tree, (crpx_node_id)i);
    if (child != CRPX_NODE_NONE && crpx_tree_next_sibling (s->tree, child) == CRPX_NODE_NONE) ++unary;
    if (i == s->root) continue;
    crpx_status st = crpx_tree_branch_length_or (s->tree, (crpx_node_id)i, NAN, &x[i]);
    if (st) return st;
    if (isnan (x[i])) {
      ++missing;
      x[i] = 0.1;
    } else if (x[i] < 0) {
      ++clipped;
      x[i] = 0;
    }
  }
  if (s->identity != CRPX_NODE_NONE) {
    double a = x[s->first], b = x[s->identity], total = a + b;
    if (!isfinite (total)) return CRPX_ERROR_OVERFLOW;
    s->fraction = total > 0 ? a / total : 0.5;
    x[s->first] = total;
    x[s->identity] = 0;
  }
  for (size_t i = 0; i < s->n; ++i) {
    if (i == s->root || i == s->identity) continue;
    double bounded = fmax (s->opt->minimum, fmin (x[i], s->opt->maximum));
    if (bounded != x[i]) ++clipped;
    x[i] = bounded;
  }
  if (missing) crpx_logger_warning (logger, "Initialised %zu missing branch length%s to 0.1 before applying bounds",
                                    missing, missing == 1 ? "" : "s");
  if (clipped) crpx_logger_warning (logger, "Adjusted negative or out-of-bounds starting lengths (%zu adjustments)", clipped);
  if (unary) crpx_logger_warning (logger, "Unary nodes retained: %zu. Only the total length along each unary path is identifiable", unary);
  fprintf (stderr, "rooted=%s binary_root_combined=%s bounds=[%.10g,%.10g]\n",
           crpx_tree_is_rooted (s->tree) ? "yes" : "no", s->identity == CRPX_NODE_NONE ? "no" : "yes",
           s->opt->minimum, s->opt->maximum);
  return CRPX_OK;
}

/* Override lengths by node ID. Binding and direction snapshots must use
 * exactly the same convention at the root and for every trial. */
static crpx_likelihood_options lengths (const search *s, const double *x)
{
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  o.edge_values = x;
  o.edge_count = s->n;
  o.retain_partials = false;
  o.collapse_binary_root = s->identity != CRPX_NODE_NONE;
  if (o.collapse_binary_root) o.root_edge_value = x[s->first];
  return o;
}

static crpx_status score (search *s, const double *x, double *ll)
{
  crpx_likelihood_options o = lengths (s, x);
  crpx_status st = crpx_likelihood_evaluate_prepared (s->binding, s->model, &o, s->pruning, ll);
  if (!st && !isfinite (*ll)) return CRPX_ERROR_NUMERIC;
  return st;
}

/* Bracket a stationary point using the sign of the slope. Keep the best
 * actual score visited, including the starting value and the bound in
 * the ascent direction. Bisection handles unsafe Newton steps. */
static crpx_status continuous_edge (const search *s, const crpx_likelihood_directions *d,
                                    crpx_node_id id, double start, double *length, double *gain)
{
  crpx_branch_score current, end;
  crpx_status st = crpx_likelihood_evaluate_branch_length (d, id, start, &current);
  if (st) return st;
  *length = start;
  *gain = 0;
  double base = current.log_likelihood;
  bool increasing = current.first_derivative > 0;
  double bound = increasing ? s->opt->maximum : s->opt->minimum;
  if (start == bound || current.first_derivative == 0) return CRPX_OK;
  st = crpx_likelihood_evaluate_branch_length (d, id, bound, &end);
  if (st) return st;
  if (end.log_likelihood > base) {
    *gain = end.log_likelihood - base;
    *length = bound;
  }
  if (increasing ? end.first_derivative >= 0 : end.first_derivative <= 0) return CRPX_OK;

  double lo = fmin (start, bound), hi = fmax (start, bound), t = start;
  for (int step = 0; step < 20; ++step) {
    double next = current.second_derivative < 0 ? t - current.first_derivative / current.second_derivative : NAN;
    if (!(lo < next && next < hi)) next = lo + (hi - lo) / 2;
    if (fabs (next - t) <= 1e-10 * (1 + t)) break;
    t = next;
    st = crpx_likelihood_evaluate_branch_length (d, id, t, &current);
    if (st) return st;
    if (current.log_likelihood - base > *gain) {
      *gain = current.log_likelihood - base;
      *length = t;
    }
    if (current.first_derivative == 0) break;
    if (current.first_derivative > 0) lo = t;
    else hi = t;
  }
  return CRPX_OK;
}

static size_t nearest (const search *s, double x)
{
  size_t best = 0;
  for (size_t i = 1; i < s->opt->points; ++i)
    if (fabs (s->points[i] - x) < fabs (s->points[best] - x)) best = i;
  return best;
}

/* SIZE_MAX asks for one common edge length across all patterns. Each
 * likelihood includes pattern multiplicities. No lengths are integrated. */
static crpx_status grid_edge (search *s, const crpx_likelihood_directions *d,
                              crpx_node_id id, double start, double *length, double *gain)
{
  size_t n = s->opt->points;
  crpx_status st = crpx_likelihood_evaluate_branch_grid (d, id, s->table, SIZE_MAX, NULL, n, s->scores, NULL, NULL);
  if (st) return st;
  size_t current = nearest (s, start), best = current;
  for (size_t i = 0; i < n; ++i)
    if (s->scores[i] > s->scores[best]) best = i;
  *length = s->points[best];
  *gain = s->scores[best] - s->scores[current];
  return isfinite (*gain) ? CRPX_OK : CRPX_ERROR_NUMERIC;
}

/* All branches see the same starting tree in one round. The directional
 * messages cease to be valid as soon as any one length is changed. */
static crpx_status propose (search *s, const double *x, bool grid, crpx_node_id *strongest)
{
  crpx_likelihood_directions *d = NULL;
  crpx_likelihood_options o = lengths (s, x);
  crpx_branch_models models = {.baseline = grid ? s->table : s->model};
  crpx_status st = crpx_likelihood_directions_new (s->tree, s->data, &models, &o, s->messages, &d);
  *strongest = CRPX_NODE_NONE;
  double largest = 0;
  memcpy (s->proposal, x, s->n * sizeof (*x));
  for (size_t i = 0; i < s->n && !st; ++i) {
    if (i == s->root || i == s->identity) continue;
    crpx_node_id id = (crpx_node_id)i;
    double gain;
    if (grid) st = grid_edge (s, d, id, x[i], &s->proposal[i], &gain);
    else st = continuous_edge (s, d, id, x[i], &s->proposal[i], &gain);
    if (!st && gain > largest) {
      largest = gain;
      *strongest = id;
    }
  }
  crpx_likelihood_directions_free (d);
  return st;
}

/* Conditional gains need not add up. Check the whole tree under the
 * original model, shorten a joint continuous step if needed, then try
 * just the most promising edge. Never interpolate between grid points. */
static crpx_status update (search *s, double *x, bool grid, crpx_node_id strongest, double *ll)
{
  for (int attempt = 0; attempt <= 8; ++attempt) {
    if (!attempt) memcpy (s->trial, s->proposal, s->n * sizeof (*x));
    else if (grid || attempt == 8) {
      memcpy (s->trial, x, s->n * sizeof (*x));
      s->trial[strongest] = s->proposal[strongest];
    } else {
      for (size_t i = 0; i < s->n; ++i)
        s->trial[i] = x[i] + ldexp (s->proposal[i] - x[i], -attempt);
    }
    double candidate;
    crpx_status st = score (s, s->trial, &candidate);
    if (st) return st;
    if (candidate > *ll) {
      *ll = candidate;
      memcpy (x, s->trial, s->n * sizeof (*x));
      break;
    }
    if (grid && attempt) break;
  }
  return CRPX_OK;
}

/* A short internal branch can make two adjacent lengths strongly
 * correlated. Two successive updates often cancel their oscillation.
 * Continue along their net displacement while the full score improves. */
static crpx_status accelerate (search *s, double *x, double *ll)
{
  for (int i = 0; i < 6; ++i) {
    for (size_t j = 0; j < s->n; ++j) {
      double t = x[j] + 3 * (x[j] - s->previous[j]);
      s->trial[j] = j == s->root || j == s->identity ? 0 : fmax (s->opt->minimum, fmin (t, s->opt->maximum));
    }
    double value;
    crpx_status st = score (s, s->trial, &value);
    if (st) return st;
    if (value <= *ll) break;
    memcpy (x, s->trial, s->n * sizeof (*x));
    *ll = value;
  }
  return CRPX_OK;
}

static crpx_status optimise (search *s, double *x, bool grid, crpx_global_t logger, double *ll)
{
  if (grid) {
    for (size_t i = 0; i < s->n; ++i)
      if (i != s->root && i != s->identity) x[i] = s->points[nearest (s, x[i])];
  }
  crpx_status st = score (s, x, ll);
  if (st) return st;
  double start = *ll;
  size_t rounds = 0;
  const char *stop = s->opt->rounds ? "limit" : "score";
  while (rounds < s->opt->rounds) {
    double before = *ll;
    if (!grid && rounds % 2 == 0) memcpy (s->previous, x, s->n * sizeof (*x));
    crpx_node_id strongest;
    st = propose (s, x, grid, &strongest);
    if (st) return st;
    if (strongest != CRPX_NODE_NONE) {
      st = update (s, x, grid, strongest, ll);
      if (st) return st;
    }
    ++rounds;
    if (!grid && rounds % 2 == 0 && *ll > before) {
      st = accelerate (s, x, ll);
      if (st) return st;
    }
    if (*ll - before <= fmax (1e-7, 64 * DBL_EPSILON * fabs (before))) {
      stop = "tolerance";
      break;
    }
  }
  fprintf (stderr, "fit=%s start_logL=%.12f logL=%.12f rounds=%zu stop=%s\n",
           grid ? "grid" : "full", start, *ll, rounds, stop);
  if (!strcmp (stop, "limit"))
    crpx_logger_warning (logger, "The fit was still improving. Increase --rounds to continue the search");
  return CRPX_OK;
}

static crpx_status prepare_grid (search *s)
{
  size_t n = s->opt->points;
  s->points = calloc (n, sizeof (double));
  s->scores = calloc (n, sizeof (double));
  if (!s->points || !s->scores) return CRPX_ERROR_ALLOCATION;
  crpx_status st = crpx_length_grid_log (s->opt->minimum, s->opt->maximum, CRPX_LENGTH_FLOOR, n, s->points);
  if (st) return st;
  fprintf (stderr, "grid_points=%zu\n", n);
  return crpx_substitution_model_grid (s->model, s->points, n, CRPX_LENGTH_EXACT, CRPX_LENGTH_FLOOR, &s->table);
}

static crpx_status export_tree (const search *s, const double *x, crpx_tree **result)
{
  crpx_tree *tree = NULL;
  crpx_status st = crpx_tree_clone (s->tree, &tree);
  for (size_t i = 0; i < s->n && !st; ++i) {
    if (i == s->root) continue;  /* Preserve any stem annotation. */
    double value = x[i];
    if (s->identity != CRPX_NODE_NONE) {
      if (i == s->first) value = s->fraction * x[s->first];
      if (i == s->identity) value = x[s->first] - s->fraction * x[s->first];
    }
    st = crpx_tree_set_branch_length (tree, (crpx_node_id)i, value);
  }
  if (st) crpx_tree_free (tree);
  else *result = tree;
  return st;
}

crpx_status fit_branches (const crpx_tree *tree, const crpx_character_data *data,
                          const crpx_substitution_model *model, const fit_options *opt,
                          crpx_global_t logger, crpx_tree **result)
{
  search s = {.tree = tree, .data = data, .model = model, .opt = opt, .n = crpx_tree_node_count (tree)};
  *result = NULL;
  crpx_status st = crpx_likelihood_binding_new (tree, data, &s.binding);
  if (st) {
    crpx_logger_error (logger, "Check that all tree tips and alignment rows have unique, matching labels");
    return st;
  }
  double *x = calloc (s.n, sizeof (*x));
  double *discrete = calloc (s.n, sizeof (*discrete));
  s.proposal = calloc (s.n, sizeof (*x));
  s.trial = calloc (s.n, sizeof (*x));
  s.previous = calloc (s.n, sizeof (*x));
  if (!x || !s.previous || !discrete || !s.proposal || !s.trial) st = CRPX_ERROR_ALLOCATION;
  if (!st) st = starting_lengths (&s, x, logger);
  if (!st) st = crpx_likelihood_workspace_new (&s.pruning);
  if (!st) st = crpx_reconstruction_workspace_new (&s.messages);

  /* Keep the unsnapped starting point for an independent full fit. During
   * refinement, do not sacrifice a better input tree to coarse rounding. */
  double grid_ll = 0, full_ll = 0;
  if (!st && opt->mode != FULL) {
    st = prepare_grid (&s);
    if (!st) {
      memcpy (discrete, x, s.n * sizeof (*x));
      st = optimise (&s, discrete, true, logger, &grid_ll);
    }
  }
  if (!st && opt->mode == REFINE) {
    double initial;
    st = score (&s, x, &initial);
    if (!st && grid_ll > initial) memcpy (x, discrete, s.n * sizeof (*x));
  }
  if (!st && opt->mode != GRID) st = optimise (&s, x, false, logger, &full_ll);
  if (!st) {
    bool use_grid = opt->mode == GRID || (opt->mode == COMPARE && grid_ll > full_ll);
    if (opt->mode == COMPARE)
      fprintf (stderr, "full_minus_grid=%.12f\n", full_ll - grid_ll);
    fprintf (stderr, "selected=%s logL=%.12f\n", use_grid ? "grid" : "full", use_grid ? grid_ll : full_ll);
    st = export_tree (&s, use_grid ? discrete : x, result);
  }
  free (s.previous);
  free (x);
  free (discrete);
  free (s.proposal);
  free (s.trial);
  free (s.points);
  free (s.scores);
  crpx_substitution_model_free (s.table);
  crpx_reconstruction_workspace_free (s.messages);
  crpx_likelihood_workspace_free (s.pruning);
  crpx_likelihood_binding_free (s.binding);
  return st;
}
