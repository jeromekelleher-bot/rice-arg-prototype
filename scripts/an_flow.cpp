// Reference implementation of the site-to-site tsls transitions. Each
// marginal tree is visited to detect a lapse in a donor's active lifetime.
#include "an_kernel.cpp"

struct Flow : Solver {
  Ids event, seen, lapsed, on_right, expires;
  int next = 0;
  Array f, b;
  double *flow;
  explicit Flow(Input z, double *output)
      : Solver(z), seen(n), on_right(n), f(n), b(n), flow(output) {
    for (int k = 0; k < z.events; k++)
      if (z.site[k] >= 0)
        event.push_back(k);
  }
  void cross(int s, bool right) {
    // At a breakpoint, endpoints with a change in activity must be exactly
    // those gaining or losing a last incident edge. Track these across all
    // breakpoints, including nodes with the same ID at both flanking sites.
    lapsed.clear();
    auto change = [&](int k) {
      delta.clear();
      for (int a = z.offset[k]; a < z.offset[k + 1]; a++) {
        int p = z.parent[a];
        for (int u : {z.child[a], p < 0 ? ~p : p})
          if (!mark[u]) {
            delta.push_back(u);
            mark[u] = 1 + live(u);
          }
      }
      edit(k, right);
      for (int u : delta) {
        if (mark[u] == 2 && !live(u) && !seen[u]) {
          lapsed.push_back(u);
          seen[u] = 1;
        }
        mark[u] = 0;
      }
    };
    if (right)
      while (j < event[s])
        change(++j);
    else
      while (j > event[s - 1])
        change(j--);
  }
  void clear_lapsed() {
    for (int u : lapsed)
      seen[u] = 0;
  }
  double stay(int s) const {
    return std::exp(-z.g * (z.x[event[s]] - z.x[event[s - 1]]));
  }
  void advance_site(int s) {
    V total = {};
    for (int u : active)
      total += f[u];
    cross(s, true);
    V lost = {};
    for (int u : lapsed) {
      lost += f[u];
      f[u] = V{};
    }
    clear_lapsed();
    double a = stay(s);
    V mass = (1. - a) * total;
    if (z.policy == RESET)
      mass += a * lost;
    V redraw = mass / double(active.size());
    for (int u : active)
      f[u] = f[u] * a + redraw;
    if (observed(s)) {
      decode(s);
      emission(f, s);
      rescale(f);
    }
  }
  void reverse_site(int s, const Array &left) {
    // b already includes the right site's emission. Before crossing, save
    // its value for the same-ID term, including redraws to a returning ID.
    V total = {};
    for (int u : active) {
      total += b[u];
      on_right[u] = s;
    }
    const double nright = active.size();
    V mean = total / nright;
    cross(s, false);
    double a = stay(s), r = 1. - a;
    V prior = {}, forced = {}, depart = {}, ordinary = {}, unchanged = {},
      same = {}, mass = {};
    for (size_t i = 0; i < active.size(); i++) {
      int u = active[i];
      V v = left[i];
      prior += v;
      bool left_panel = seen[u] || on_right[u] != s;
      if (left_panel) {
        expires[u] = s;
        depart += v;
        forced += v * mean * (z.policy == RESET ? 1. : r);
      } else {
        unchanged += a * v * b[u];
        ordinary += r * v * mean;
      }
      same += v * b[u] * ((left_panel && z.policy == RESET ? 1. : r) / nright);
    }
    mass = unchanged + ordinary + forced;
    V stats[] = {depart / prior, forced / mass, (ordinary + forced) / mass,
                 (ordinary + forced - same) / mass, depart * a / prior};
    for (int k = 0; k < 5; k++)
      for (int l = 0; l < LANES; l++)
        flow[(s * 5 + k) * LANES + l] = stats[k][l];
    for (int u : lapsed)
      b[u] = V{};
    for (int u : active) {
      if (seen[u] || on_right[u] != s)
        b[u] = mean * (z.policy == RESET ? 1. : r);
      else
        b[u] = a * b[u] + r * mean;
    }
    clear_lapsed();
  }
  void run() {
    int m = event.size();
    expires.assign(n, m);
    next = m - 1;
    int blocks = (m + z.block - 1) / z.block;
    std::vector<Array> check(blocks), replay(z.block + 1);
    seek(0);
    for (int u : active)
      f[u] = V{} + 1. / active.size();
    if (observed(0)) {
      decode(0);
      emission(f, 0);
      rescale(f);
    }
    for (int s = 0; s < m; s++) {
      if (s > 0)
        advance_site(s);
      if (s % z.block == 0)
        save(f, check[s / z.block]);
    }
    for (int u : active)
      b[u] = V{} + 1.;
    for (int k = blocks - 1; k >= 0; k--) {
      int lo = k * z.block, hi = std::min(m - 1, lo + z.block);
      seek(event[lo]);
      restore(check[k], f);
      replay[0] = check[k];
      for (int s = lo + 1; s <= hi; s++) {
        advance_site(s);
        save(f, replay[s - lo]);
      }
      for (int s = hi; s > lo; s--) {
        record(s, replay[s - lo], b, expires.data(), next);
        if (observed(s))
          next = s;
        reverse_site(s, replay[s - lo - 1]);
      }
    }
    record(0, check[0], b, expires.data(), next);
  }
};
extern "C" int discrete(const Input *input, double *extra) {
  try {
    Flow(*input, extra).run();
    return 0;
  } catch (const std::bad_alloc &) {
    return 1;
  } catch (const std::runtime_error &) {
    return 2;
  }
}
