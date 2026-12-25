/* SPDX-License-Identifier: MIT
 * Unrooted maximum likelihood by nearest-neighbour interchange (NNI).
 * This is the experimental part of discrete-branches. Curupixá supplies
 * trees, observations, transitions, swaps and independent whole-tree scores.
 * Both searches visit the same neighbourhood, but each chooses its own
 * exchanges using its own best lengths. No candidate needs a tree copy. */
#include "fit.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef crpx_node_id node;

/* For equal rates only 'change' is needed. Under Kimura's model an
 * A/G or C/T pair has an additional transition probability. */
typedef struct {
  double t, change, extra;
} length;

typedef struct {
  const fit_options *opt;
  const crpx_substitution_model *model;
  crpx_tree *tree;
  crpx_tree_workspace *order;
  crpx_likelihood_workspace *pruning;
  node root, tip, centre;
  size_t n, patterns, k, width, points;
  const size_t *weight;
  length grid[8], *edge;
  double *matrix, *down, *up, *observed, *left, *right, *same, *slope, *pairs;
  crpx_status status;
} search;

static node first (const search *s, node i) { return crpx_tree_first_child (s->tree, i); }
static node next (const search *s, node i) { return crpx_tree_next_sibling (s->tree, i); }
static node parent (const search *s, node i) { return crpx_tree_parent (s->tree, i); }
static double *below (const search *s, node i) { return s->down + i * s->width; }
static double *above (const search *s, node i) { return s->up + i * s->width; }

/* Orient the working copy from a terminal edge. The remaining subtree
 * then contains all n-3 internal edges, each with exactly two NNI moves.
 * The artificial zero half at centre never enters the set of lengths. */
static crpx_status orient (search *s, crpx_global_t log)
{
  node root = crpx_tree_root (s->tree);
  size_t degree = 0;
  for (node i = first (s, root); i != CRPX_NODE_NONE; i = next (s, i)) ++degree;
  bool imputed = false, labels = false;
  s->tip = CRPX_NODE_NONE;
  for (size_t i = 0; i < crpx_tree_node_count (s->tree); ++i) {
    node id = (node)i, a = first (s, id);
    const char *name = crpx_tree_label (s->tree, id);
    if (a == CRPX_NODE_NONE) {
      if (s->tip == CRPX_NODE_NONE || strcmp (name, crpx_tree_label (s->tree, s->tip)) < 0) s->tip = id;
    } else {
      if (id == root ? (degree != 2 && degree != 3) :
          (next (s, a) == CRPX_NODE_NONE || next (s, next (s, a)) != CRPX_NODE_NONE)) {
        crpx_logger_error (log, "NNI needs a binary unrooted tree. Use --fixed to retain a polytomy");
        return CRPX_ERROR_UNSUPPORTED;
      }
      if (name && *name) {
        /* A support value for the old split would be misleading after a swap. */
        crpx_status st = crpx_tree_set_label (s->tree, id, NULL);
        if (st) return st;
        labels = true;
      }
    }
    if (id == root) continue;
    double t;
    crpx_status st = crpx_tree_branch_length_or (s->tree, id, NAN, &t);
    if (st) return st;
    if (isnan (t) || t < 0) {
      st = crpx_tree_set_branch_length (s->tree, id, isnan (t) ? 0.1 : 0);
      if (st) return st;
      imputed = true;
    }
  }
  if (labels) crpx_logger_warning (log, "Removed internal labels before changing the splits");
  if (imputed) crpx_logger_warning (log, "Initialised missing lengths to 0.1 and negative lengths to zero before bounding");
  if (crpx_tree_is_rooted (s->tree))
    crpx_logger_warning (log, "Searching unrooted topologies under a reversible model. Use --fixed to preserve the root");
  crpx_status st = crpx_tree_set_rooted (s->tree, false);
  crpx_tree_edge_root_policy policy = degree == 2 ? CRPX_TREE_REUSE_BINARY_ROOT : CRPX_TREE_KEEP_OLD_ROOT;
  if (!st) st = crpx_tree_reroot_edge (s->tree, s->tip, 0, policy, &s->root);
  if (!st) st = crpx_tree_set_rooted (s->tree, false);
  if (!st) st = crpx_tree_validate_policy (s->tree, CRPX_TREE_REQUIRE_BINARY);
  if (st) return st;
  s->centre = next (s, s->tip);
  if (first (s, s->root) != s->tip || s->centre == CRPX_NODE_NONE) return CRPX_ERROR_TOPOLOGY;
  s->n = crpx_tree_node_count (s->tree);
  return CRPX_OK;
}

static crpx_status allocate (search *s, const crpx_character_data *data)
{
  s->patterns = crpx_character_data_patterns (data);
  s->k = crpx_character_data_states (data);
  s->weight = crpx_character_data_pattern_weights (data);
  if (s->k < 2 || !s->patterns || s->k > SIZE_MAX / s->patterns ||
      s->k * s->patterns > SIZE_MAX / sizeof (double) / s->n) return CRPX_ERROR_OVERFLOW;
  s->width = s->patterns * s->k;
  s->matrix = calloc (s->k * s->k, sizeof (double));
  s->edge = calloc (s->n, sizeof (length));
  s->down = calloc (s->n * s->width, sizeof (double));
  s->up = calloc (s->n * s->width, sizeof (double));
  s->observed = calloc (s->n * s->width, sizeof (double));
  s->left = calloc (s->width, sizeof (double));
  s->right = calloc (s->width, sizeof (double));
  s->same = calloc (s->patterns, sizeof (double));
  s->slope = calloc (s->patterns, sizeof (double));
  s->pairs = calloc (s->patterns, sizeof (double));
  if (!s->matrix || !s->edge || !s->down || !s->up || !s->observed || !s->left ||
      !s->right || !s->same || !s->slope || !s->pairs) return CRPX_ERROR_ALLOCATION;

  size_t n = crpx_character_data_taxa (data);
  node *tips = calloc (n, sizeof (node));
  if (!tips) return CRPX_ERROR_ALLOCATION;
  crpx_status st = crpx_character_data_map_tips (data, s->tree, tips, n);
  const double *values = crpx_character_data_pattern_data (data);
  if (!st) {
    for (size_t p = 0; p < s->patterns; ++p)
      for (size_t i = 0; i < n; ++i)
        memcpy (s->observed + tips[i] * s->width + p * s->k, values + (p * n + i) * s->k, s->k * sizeof (double));
  }
  free (tips);
  if (!st) st = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL | CRPX_TREE_WORKSPACE_SISTERS, &s->order);
  return st;
}

/* All rows of these symmetric transition matrices are permutations.
 * P(t)v = v + change*(mean(v)-v) + extra*(partner(v)-v). */
static length transition (search *s, double t)
{
  length value = {.t = t};
  if (s->status) return value;
  s->status = crpx_substitution_model_transition (s->model, t, CRPX_BRANCH_FIXED, s->matrix, s->k * s->k);
  if (!s->status) {
    value.change = s->k * s->matrix[1];
    if (s->opt->k80) value.extra = s->matrix[2] - s->matrix[1];
  }
  return value;
}

static size_t nearest (const search *s, double t)
{
  size_t best = 0;
  for (size_t i = 1; i < s->points; ++i)
    if (fabs (s->grid[i].t - t) < fabs (s->grid[best].t - t)) best = i;
  return best;
}

/* Approximate the empirical distribution of the starting lengths with
 * a small number of representatives. Square roots give short branches
 * more influence than clustering raw lengths. Hold the floor fixed so
 * an effectively zero edge remains possible after each exchange. */
static void adapt_grid (const search *s, double *points)
{
  double centre[8];
  for (size_t i = 0; i < s->points; ++i) centre[i] = sqrt (points[i]);
  for (int iteration = 0; iteration < 16; ++iteration) {
    double sum[8] = {0};
    size_t count[8] = {0};
    for (size_t i = 0; i < s->n; ++i) {
      if (i == s->root || i == s->centre) continue;
      double x = sqrt (s->edge[i].t);
      size_t j = 0;
      while (j + 1 < s->points && 2 * x > centre[j] + centre[j + 1]) ++j;
      sum[j] += x;
      ++count[j];
    }
    /* Leave an empty interval at its previous value. */
    for (size_t i = 1; i < s->points; ++i)
      if (count[i]) centre[i] = sum[i] / count[i];
  }
  for (size_t i = 1; i < s->points; ++i)
    points[i] = fmin (s->opt->maximum, fmax (s->opt->minimum, centre[i] * centre[i]));
}

/* Reserve one point for nearly zero edges. Spread the others over the
 * range of observed positive lengths. Ignore positive roundoff below
 * half a change across the alignment when choosing the shortest scale. */
static crpx_status initialise (search *s, size_t sites, crpx_global_t log)
{
  double lo = s->opt->minimum, hi = s->opt->maximum, shortest = hi, longest = lo;
  bool clipped = false;
  for (size_t i = 0; i < s->n; ++i) {
    if (i == s->root) continue;
    double t;
    crpx_status st = crpx_tree_branch_length (s->tree, (node)i, &t);
    if (st) return st;
    if (i == s->centre) {
      /* If the storage root was already on the terminal edge, reroot_edge
       * retains the original length on the opposite half. Join both. */
      s->edge[s->tip].t += t;
    } else s->edge[i].t += t;
  }
  for (size_t i = 0; i < s->n; ++i) {
    if (i == s->root || i == s->centre) continue;
    double t = s->edge[i].t;
    s->edge[i].t = fmin (hi, fmax (lo, t));
    if (t != s->edge[i].t) clipped = true;
    if (t > lo && t >= 0.5 / sites) shortest = fmin (shortest, t);
    longest = fmax (longest, s->edge[i].t);
  }
  if (clipped) crpx_logger_warning (log, "Adjusted starting lengths to the requested bounds");
  if (s->points) {
    double points[8] = {lo};
    if (s->points == 2) points[1] = longest > lo ? longest : hi;
    else {
      if (shortest >= longest || shortest <= lo) {
        longest = hi;
        shortest = fmax (sqrt (lo) * sqrt (hi) / 10, 0.5 / sites);
      }
      crpx_status st;
      if (shortest <= lo || shortest >= longest)
        st = crpx_length_grid_log (lo, hi, CRPX_LENGTH_FLOOR, s->points, points);
      else st = crpx_length_grid_log (shortest, longest, CRPX_LENGTH_FLOOR, s->points - 1, points + 1);
      if (st) return st;
    }
    adapt_grid (s, points);
    fprintf (stderr, "grid_lengths=");
    for (size_t i = 0; i < s->points; ++i) {
      s->grid[i] = transition (s, points[i]);
      fprintf (stderr, "%s%.12g", i ? "," : "", points[i]);
    }
    fprintf (stderr, "\n");
  }
  for (size_t i = 0; i < s->n; ++i) {
    if (i == s->root || i == s->centre) continue;
    double t = s->edge[i].t;
    s->edge[i] = s->points ? s->grid[nearest (s, t)] : transition (s, t);
  }
  return s->status;
}

/* Multiply the two incoming partials at a vertex. Keep their original
 * scale here so all three arrangements of a quartet remain comparable. */
static void product (const search *s, const double *a, const double *b, double *out)
{
  for (size_t i = 0; i < s->width; ++i) out[i] = a[i] * b[i];
}

static void subtree (const search *s, node i, double *out)
{
  node a = first (s, i);
  if (a == CRPX_NODE_NONE) memcpy (out, s->observed + i * s->width, s->width * sizeof (double));
  else product (s, below (s, a), below (s, next (s, a)), out);
}

/* The same transition works in either direction by reversibility.
 * Rescale each pattern independently. Every local gain is a log ratio
 * in which these scale factors and the uniform root frequency cancel. */
static void transmit (search *s, length edge, const double *v, double *out)
{
  size_t k = s->k;
  for (size_t p = 0; p < s->patterns; ++p, v += k, out += k) {
    double sum = 0;
    for (size_t j = 0; j < k; ++j) sum += v[j];
    if (!(sum > 0)) { s->status = CRPX_ERROR_NUMERIC; return; }
    double factor = (1 - edge.change - edge.extra) / sum;
    for (size_t j = 0; j < k; ++j) out[j] = factor * v[j] + edge.change / k;
    if (s->opt->k80)
      for (size_t j = 0; j < 4; ++j) out[j] += edge.extra * v[j ^ 2] / sum;
  }
}

/* Contract the partials once per split. For the equal-rates model each
 * pattern likelihood is affine in q = 1 - exp(-k*t/(k-1)). Kimura adds
 * a second coefficient for transitions between A/G and C/T. */
static void coefficients (search *s)
{
  size_t k = s->k;
  const double *a = s->left, *b = s->right;
  for (size_t p = 0; p < s->patterns; ++p, a += k, b += k) {
    double dot = 0, x = 0, y = 0;
    for (size_t j = 0; j < k; ++j) {
      x += a[j];
      y += b[j];
      dot += a[j] * b[j];
    }
    s->same[p] = dot;
    s->slope[p] = x * y / k - dot;
    if (s->opt->k80) s->pairs[p] = a[0]*b[2] + a[1]*b[3] + a[2]*b[0] + a[3]*b[1] - dot;
  }
}

static double local_score (search *s, length value)
{
  double score = 0;
  for (size_t p = 0; p < s->patterns; ++p) {
    double z = s->same[p] + value.change * s->slope[p] + value.extra * s->pairs[p];
    if (!(z > 0)) { s->status = CRPX_ERROR_NUMERIC; return -INFINITY; }
    score += s->weight[p] * log (z);
  }
  return score;
}

/* For JC69 and Mk the sum of logs of positive affine functions is
 * concave in q. Bracket its maximum using the derivative and take
 * safeguarded Newton steps. The maximum can also lie at a bound. */
static length continuous (search *s, length start)
{
  double scale = (double)s->k / (s->k - 1);
  double lo = -expm1 (-scale * s->opt->minimum), hi = -expm1 (-scale * s->opt->maximum);
  double q = start.change;
  for (unsigned i = 0; i < 48; ++i) {
    double g = 0, curvature = 0;
    for (size_t p = 0; p < s->patterns; ++p) {
      double d = s->slope[p] / (s->same[p] + q * s->slope[p]);
      g += s->weight[p] * d;
      curvature += s->weight[p] * d * d;
    }
    if (!isfinite (g) || !isfinite (curvature)) { s->status = CRPX_ERROR_NUMERIC; return start; }
    if (!curvature || !g || (g < 0 && q <= lo) || (g > 0 && q >= hi)) break;
    if (g > 0) lo = q;
    else hi = q;
    double trial = q + g / curvature;
    if (trial < lo || trial > hi) trial = i ? (lo + hi) / 2 : fmin (hi, fmax (lo, trial));
    if (fabs (trial - q) <= 1e-12) break;
    q = trial;
  }
  double t = q >= 1 ? s->opt->maximum : -log1p (-q) / scale;
  return transition (s, fmin (s->opt->maximum, fmax (s->opt->minimum, t)));
}

/* K80 lacks the one-parameter affine form. Search in log length by
 * golden section and compare both endpoints and the original value. */
static length kimura (search *s, length start)
{
  double lo = log (s->opt->minimum), hi = log (s->opt->maximum), r = 0.381966011250105;
  double a = lo + r * (hi - lo), b = hi - r * (hi - lo);
  double x = local_score (s, transition (s, exp (a))), y = local_score (s, transition (s, exp (b)));
  for (unsigned i = 0; i < 36; ++i) {
    if (x < y) {
      lo = a; a = b; x = y;
      b = hi - r * (hi - lo);
      y = local_score (s, transition (s, exp (b)));
    } else {
      hi = b; b = a; y = x;
      a = lo + r * (hi - lo);
      x = local_score (s, transition (s, exp (a)));
    }
  }
  length best = transition (s, exp (x > y ? a : b));
  double score = fmax (x, y);
  length choices[] = {start, transition (s, s->opt->minimum), transition (s, s->opt->maximum)};
  for (size_t i = 0; i < 3; ++i) {
    double value = local_score (s, choices[i]);
    if (value > score) { best = choices[i]; score = value; }
  }
  return best;
}

/* For equal rates the derivative decreases in q. Only the points
 * bracketing its zero can maximise the discrete score. This avoids
 * taking logarithms at every grid point. K80 still needs all scores. */
static void grid_candidates (const search *s, size_t *begin, size_t *end)
{
  size_t lo = 0, hi = s->points - 1;
  if (!s->opt->k80) {
    while (hi > lo + 1) {
      size_t mid = (lo + hi) / 2;
      double q = s->grid[mid].change, derivative = 0;
      for (size_t p = 0; p < s->patterns; ++p)
        derivative += s->weight[p] * s->slope[p] / (s->same[p] + q * s->slope[p]);
      if (derivative > 0) lo = mid;
      else hi = mid;
    }
  }
  *begin = lo;
  *end = hi;
}

static double optimise (search *s, length *value, double *improvement)
{
  coefficients (s);
  double initial = local_score (s, *value), best = initial;
  if (s->points) {
    size_t lo, hi;
    grid_candidates (s, &lo, &hi);
    for (size_t i = lo; i <= hi; ++i) {
      if (s->grid[i].t == value->t) continue;
      double score = local_score (s, s->grid[i]);
      if (score > best) { best = score; *value = s->grid[i]; }
    }
  } else {
    length candidate = s->opt->k80 ? kimura (s, *value) : continuous (s, *value);
    double score = local_score (s, candidate);
    if (score > best) { best = score; *value = candidate; }
  }
  if (improvement) *improvement += best - initial;
  return best;
}

/* Rebuild only after a topology change. Individual length updates below
 * refresh the affected partials during the same depth-first traversal. */
static crpx_status prepare (search *s)
{
  crpx_status st = crpx_tree_workspace_refresh (s->order, s->tree);
  if (st) return st;
  const node *post = crpx_tree_workspace_postorder (s->order);
  for (size_t j = 0; j < s->n && !s->status; ++j) {
    node i = post[j];
    if (i == s->root || i == s->centre) continue;
    subtree (s, i, s->right);
    transmit (s, s->edge[i], s->right, below (s, i));
  }
  return s->status;
}

/* Update each edge in turn. On returning from the first child its
 * new partial already includes every length change below that child.
 * The second child therefore sees the current tree. No recursion stack
 * is needed even for a comb-shaped tree. */
static double fit_lengths (search *s)
{
  double gain = 0;
  const node *sister = crpx_tree_workspace_sisters (s->order);
  subtree (s, s->centre, s->left);
  subtree (s, s->tip, s->right);
  optimise (s, &s->edge[s->tip], &gain);
  transmit (s, s->edge[s->tip], s->right, above (s, s->centre));
  node i = first (s, s->centre);
  while (i != s->centre && !s->status) {
    product (s, above (s, parent (s, i)), below (s, sister[i]), s->left);
    subtree (s, i, s->right);
    optimise (s, &s->edge[i], &gain);
    node child = first (s, i);
    if (child != CRPX_NODE_NONE) {
      transmit (s, s->edge[i], s->left, above (s, i));
      i = child;
      continue;
    }
    while (i != s->centre) {
      subtree (s, i, s->right);
      transmit (s, s->edge[i], s->right, below (s, i));
      node sibling = next (s, i);
      if (sibling != CRPX_NODE_NONE) { i = sibling; break; }
      i = parent (s, i);
    }
  }
  return gain;
}

typedef struct {
  node edge, child, sibling;
  length central;
  double gain;
} move;

/* At edge i consider AB|CD, AC|BD and BC|AD. A and B descend from i,
 * C is its sister, D is everything above its parent. Four surrounding
 * partials suffice for all three arrangements. Refit the central length
 * even on the incumbent, so a length improvement alone cannot win a swap. */
static move best_exchange (search *s)
{
  const node *pre = crpx_tree_workspace_preorder (s->order);
  const node *sister = crpx_tree_workspace_sisters (s->order);
  move best = {.edge = CRPX_NODE_NONE};
  for (size_t j = 0; j < s->n && !s->status; ++j) {
    node i = pre[j], a = first (s, i);
    if (i == s->root || i == s->centre || a == CRPX_NODE_NONE) continue;
    node b = next (s, a), c = sister[i];
    const double *d = above (s, parent (s, i));
    product (s, below (s, c), d, s->left);
    transmit (s, s->edge[i], s->left, above (s, i));
    product (s, below (s, a), below (s, b), s->right);
    length current = s->edge[i];
    double adjustment = 0;
    double incumbent = optimise (s, &current, &adjustment);
    for (int side = 0; side < 2; ++side) {
      node child = side ? a : b, kept = side ? b : a;
      product (s, below (s, child), d, s->left);
      product (s, below (s, kept), below (s, c), s->right);
      length central = current;
      double delta = optimise (s, &central, NULL) - incumbent;
      if (delta > 1e-7 && delta + adjustment > best.gain)
        best = (move){i, child, c, central, delta + adjustment};
    }
  }
  return best;
}

/* Check the sum of local gains against Curupixá's independent full
 * pruning calculation before releasing a result. Halve the artificial
 * terminal edge only for export. Its combined length is the parameter. */
static crpx_status score_tree (search *s, const crpx_character_data *data, double *ll)
{
  for (size_t i = 0; i < s->n; ++i) {
    if (i == s->root) continue;
    double t = i == s->centre || i == s->tip ? s->edge[s->tip].t * .5 : s->edge[i].t;
    crpx_status st = crpx_tree_set_branch_length (s->tree, (node)i, t);
    if (st) return st;
  }
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  o.collapse_binary_root = true;
  o.root_edge_value = s->edge[s->tip].t;
  o.retain_partials = false;
  crpx_status st = crpx_likelihood_evaluate (s->tree, data, s->model, &o, s->pruning, ll);
  if (!st && !isfinite (*ll)) st = CRPX_ERROR_NUMERIC;
  return st;
}

crpx_status search_topology (const crpx_tree *start, const crpx_character_data *data,
                             const crpx_substitution_model *model, const fit_options *opt,
                             bool grid, crpx_global_t logger, crpx_tree **result, double *score)
{
  search s = {.model = model, .opt = opt, .points = grid ? opt->points : 0};
  *result = NULL;
  if (crpx_tree_leaf_count (start) < 4) {
    crpx_logger_error (logger, "Unrooted topology search requires at least four tips. Use --fixed for fewer tips");
    return CRPX_ERROR_INVALID_ARGUMENT;
  }
  crpx_status st = crpx_tree_validate_policy (start, CRPX_TREE_REQUIRE_UNIQUE_TIPS);
  if (!st) st = crpx_tree_clone (start, &s.tree);
  if (!st) st = orient (&s, logger);
  if (!st) st = crpx_likelihood_workspace_new (&s.pruning);
  if (!st) st = allocate (&s, data);
  if (!st) st = initialise (&s, crpx_character_data_sites (data), logger);
  double initial = 0, gain = 0;
  if (!st) st = score_tree (&s, data, &initial);
  size_t moves = 0, rounds = 0, quiet = 0;
  if (!st) st = prepare (&s);
  if (!st) memcpy (above (&s, s.centre), below (&s, s.tip), s.width * sizeof (double));
  const char *stop = "limit";
  while (!st && rounds < opt->rounds) {
    /* Try exchanges before the first length sweep. On a poor starting
     * split, fitting the pendant lengths first can erase the evidence
     * favouring an alternative by sending two lengths to the upper bound. */
    move best = best_exchange (&s);
    if (s.status) { st = s.status; break; }
    ++rounds;
    if (best.edge != CRPX_NODE_NONE) {
      st = crpx_tree_swap_subtrees (s.tree, best.child, best.sibling);
      if (st) break;
      s.edge[best.edge] = best.central;
      gain += best.gain;
      ++moves;
      quiet = 0;
      st = prepare (&s);
      if (st) break;
    } else {
      ++quiet;
      /* If the length sweeps have not exposed any further improving
       * moves, return exactly the topology and lengths just checked. */
      if (quiet >= opt->patience && rounds > 1) { stop = "stable"; break; }
    }
    double increase = fit_lengths (&s);
    if (s.status) { st = s.status; break; }
    gain += increase;
    if (quiet && increase < 1e-6) { stop = "tolerance"; break; }
  }
  if (!st) st = score_tree (&s, data, score);
  if (!st && (!isfinite (gain) || fabs (*score - initial - gain) > 1e-7 + 1e-10 * fabs (*score))) {
    crpx_logger_error (logger, "Local likelihood gains disagree with whole-tree pruning");
    st = CRPX_ERROR_NUMERIC;
  }
  if (!st) {
    fprintf (stderr, "search=%s rounds=%zu moves=%zu stop=%s start_logL=%.12f logL=%.12f\n",
             grid ? "grid" : "full", rounds, moves, stop, initial, *score);
    if (!strcmp (stop, "limit"))
      crpx_logger_warning (logger, "Search reached the round limit. Increase --rounds to check convergence");
    *result = s.tree;
  }
  crpx_tree_workspace_free (s.order);
  crpx_likelihood_workspace_free (s.pruning);
  if (st) crpx_tree_free (s.tree);
  free (s.edge);
  free (s.matrix);
  free (s.down);
  free (s.up);
  free (s.observed);
  free (s.left);
  free (s.right);
  free (s.same);
  free (s.slope);
  free (s.pairs);
  return st;
}
