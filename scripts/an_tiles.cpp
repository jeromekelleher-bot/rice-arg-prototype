// Build separately. An interval ends at the next emission or the tile limit.
// The active set spans all nodes throughout, including ancestral donors.
#include "an_kernel.cpp"

struct Tiles : Solver {
  Ids group, width, core, fixed, oldpar, old, size, labels, top;
  Array residual, forward, backward, correction, pool, hist;
  Vec survival, clock;
  double fixed_trace = 0, inside = 0;
  bool site_based = false;
  V pending = {};
  double contraction = 1.;
  explicit Tiles(Input input) : Solver(input, true), group(n, -1), residual(n) {
    if (!siblings() && input.model != CONSERVING)
      sub.resize(n);
  }

  // Update just changed edges. Materialise the active list only at tile ends.
  void edges(int k, bool right) {
    int a = z.offset[k], b = z.offset[k + 1];
    for (int h = a; h < b; h++) {
      int i = right ? h : a + b - 1 - h;
      int u = z.child[i], p = z.parent[i];
      bool add = (p >= 0) == right;
      if (p < 0)
        p = ~p;
      par[u] = add ? p : -1;
      degree[p] += add ? 1 : -1;
      for (int v : {p, u}) {
        auto bit = uint64_t(1) << (v % 64);
        if (live(v))
          bits[v / 64] |= bit;
        else
          bits[v / 64] &= ~bit;
      }
    }
  }
  void move(int target) {
    while (j < target)
      edges(++j, true);
    while (j > target)
      edges(j--, false);
    list();
  }
  // Skeleton = endpoints of edge changes, mutations and their ancestors.
  // Non-skeleton donors have the same nearest skeleton ancestor throughout.
  void partition(int lo, int hi) {
    core.clear();
    auto add = [&](int u) {
      while (u >= 0 && group[u] < 0) {
        group[u] = 0;
        core.push_back(u);
        u = par[u];
      }
    };
    for (int u : active)
      if (par[u] < 0)
        add(u);
    for (int i = z.offset[lo + 1]; i < z.offset[hi + 1]; i++) {
      add(z.child[i]);
      add(z.parent[i] < 0 ? ~z.parent[i] : z.parent[i]);
    }
    for (int k = lo + 1; k <= hi; k++) {
      int s = z.site[k];
      if (s >= 0)
        for (int i = z.moff[s]; i < z.moff[s + 1]; i++)
          add(z.mutation[i]);
    }
    if (siblings())
      leaf_groups();
    else {
      std::sort(core.begin(), core.end());
      int m = core.size();
      width.assign(m, 1);
      fixed.clear();
      for (int i = 0; i < m; i++)
        group[core[i]] = i;
      for (auto it = active.rbegin(); it != active.rend(); it++) {
        int u = *it;
        if (group[u] < 0) {
          group[u] = group[par[u]];
          width[group[u]]++;
          fixed.push_back(u);
          count[u] = 1;
        }
      }
      fixed_trace = 0;
      for (auto it = fixed.rbegin(); it != fixed.rend(); it++) {
        int u = *it, p = par[u];
        fixed_trace += count[u] - 1;
        if (core[group[p]] != p)
          count[p] += count[u];
      }
    }
    int m = core.size();
    oldpar.resize(m);
    old.resize(m);
    size.resize(m);
    labels.resize(m);
    pool.resize(m);
    if (siblings())
      sum.resize(m);
    top.resize(m);
    clock.resize(m);
    survival.assign(m, siblings() ? 0. : 1.);
    inside = 0;
  }
  void unpack(Array &v, Array &x) {
    x.resize(core.size());
    for (size_t i = 0; i < core.size(); i++)
      x[i] = live(core[i]) ? v[core[i]] : V{};
    for (int u : fixed)
      x[group[u]] += v[u];
    for (size_t i = 0; i < core.size(); i++)
      x[i] /= double(width[i]);
    for (int u : fixed)
      residual[u] = v[u] - x[group[u]];
    for (size_t i = 0; i < core.size(); i++)
      if (width[i] > 1)
        residual[core[i]] = v[core[i]] - x[i];
  }
  // Internal clocks on the fixed forest commute with one another. Only
  // their integrated hazard matters. External redraws contract all residuals
  // in the group by the same factor, even as the ancestor path changes.
  void finish(Array &v, const Array &x) {
    if (siblings()) {
      for (size_t i = 0; i < core.size(); i++) {
        v[core[i]] = x[i];
        if (width[i] > 1) {
          double r = std::exp(survival[i]);
          den[core[i]] = r;
          v[core[i]] += residual[core[i]] * r;
        }
      }
      for (int u : fixed)
        v[u] = x[group[u]] + residual[u] * den[core[group[u]]];
      return;
    }
    if (site_based) {
      for (size_t i = 0; i < core.size(); i++) {
        v[core[i]] = x[i];
        if (width[i] > 1)
          v[core[i]] += residual[core[i]] * contraction;
      }
      for (int u : fixed)
        v[u] = x[group[u]] + residual[u] * contraction;
      return;
    }
    double b = std::exp(-inside);
    for (int u : fixed)
      sub[u] = residual[u];
    for (auto it = fixed.rbegin(); it != fixed.rend(); it++) {
      int u = *it, p = par[u];
      if (core[group[p]] != p)
        sub[p] += sub[u];
    }
    for (size_t i = 0; i < core.size(); i++) {
      int u = core[i];
      v[u] = x[i];
      if (width[i] > 1) {
        sub[u] = V{};
        den[u] = survival[i];
        v[u] += residual[u] * survival[i];
      }
    }
    for (int u : fixed) {
      int p = par[u];
      double a = den[p];
      V shift = sub[p];
      if (degree[u]) {
        shift += sub[u] * (a * (1 - b) / count[u]);
        a *= b;
      }
      sub[u] = shift;
      den[u] = a;
      v[u] = x[group[u]] + shift + a * residual[u];
    }
  }
  int sizes() {
    int total = 0;
    for (size_t i = 0; i < core.size(); i++) {
      int u = core[i];
      top[i] = par[u] < 0 ? -1 : group[par[u]];
      size[i] = live(u) ? width[i] : 0;
      total += size[i];
    }
    for (size_t i = 0; i < core.size(); i++)
      if (top[i] >= 0)
        size[top[i]] += size[i];
    return total;
  }
  bool siblings() const {
    return z.model == PARENT || z.model == GNN || z.model == GRAND ||
           z.model == DIFFUSION;
  }
  // Aggregate unchanging leaf siblings that are never separated by a mutation
  // on this tile. The subspace orthogonal to the mean just decays.
  void leaf_groups() {
    for (int u : active)
      if (degree[u] && group[u] < 0) {
        group[u] = 0;
        core.push_back(u);
      }
    fixed.clear();
    for (int u : active)
      if (group[u] < 0) {
        int p = par[u];
        if (!mark[p]) {
          mark[p] = u + 1;
          core.push_back(u);
        } else
          fixed.push_back(u);
      }
    std::sort(core.begin(), core.end());
    width.assign(core.size(), 1);
    for (size_t i = 0; i < core.size(); i++)
      group[core[i]] = i;
    for (int u : fixed) {
      group[u] = group[mark[par[u]] - 1];
      width[group[u]]++;
    }
    for (int u : core)
      mark[u] = 0;
  }
  void walk(Array &x, double d, bool right) {
    int total = sizes(), m = int(core.size());
    const bool diff = z.model == DIFFUSION;
    double mean = 1, scale = 1;
    if (diff) {
      int edges = 0, maxd = 0;
      for (int i = 0; i < m; i++) {
        if (top[i] >= 0)
          edges += width[i];
        maxd = std::max(maxd, degree[core[i]] + (top[i] >= 0));
      }
      mean = 2. * edges / total;
      scale = maxd / mean;
    }
    double lambda = z.g + z.l * scale;
    if (lambda == 0)
      return;
    const double local = z.l / lambda;
    for (int i = 0; i < m; i++) {
      if (diff) {
        den[i] = local / mean;
        clock[i] =
            1 - z.g / lambda - den[i] * (degree[core[i]] + (top[i] >= 0));
      } else {
        int a = top[i] < 0 ? i : top[i];
        if (z.model == GRAND) {
          int p = top[a];
          while (p >= 0 && degree[core[p]] == 1)
            p = top[p];
          if (p >= 0)
            a = p;
        }
        anchor[i] = a;
        int exclude = z.model != PARENT;
        den[i] = local / std::max(1, size[a] - exclude);
        clock[i] = -exclude * den[i];
      }
      if (right && width[i] > 1)
        survival[i] -= lambda * d * (1 - clock[i]);
    }
    int chunks = std::max(1, int(std::ceil(lambda * d / 8)));
    double t = lambda * d / chunks;
    for (int chunk = 0; chunk < chunks; chunk++) {
      double w = std::exp(-t), norm = w;
      V mass = {};
      for (int i = 0; i < m; i++) {
        sum[i] = x[i] * w;
        mass += x[i] * double(width[i]);
      }
      for (int iter = 1;; iter++) {
        V shift = mass * (z.g / (lambda * total));
        if (diff) {
          for (int i = 0; i < m; i++)
            pool[i] = V{};
          for (int i = 0; i < m; i++)
            if (top[i] >= 0) {
              pool[top[i]] += x[i] * double(width[i]);
              pool[i] += x[top[i]];
            }
        } else if (right) {
          for (int i = 0; i < m; i++)
            pool[i] = V{};
          for (int i = 0; i < m; i++)
            pool[anchor[i]] += x[i] * (width[i] * den[i]);
          for (int i = m - 1; i >= 0; i--)
            if (top[i] >= 0)
              pool[i] += pool[top[i]];
        } else {
          for (int i = 0; i < m; i++)
            pool[i] = x[i] * double(width[i]);
          for (int i = 0; i < m; i++)
            if (top[i] >= 0)
              pool[top[i]] += pool[i];
        }
        w *= t / iter;
        norm += w;
        bool last =
            iter + 1 > t && w * t / (iter + 1 - t) < z.tolerance / chunks;
        if (!right)
          mass = V{};
        for (int i = 0; i < m; i++)
          if (size[i]) {
            V move = diff    ? pool[i] * den[i]
                     : right ? pool[i]
                             : pool[anchor[i]] * den[i];
            x[i] = shift + move + clock[i] * x[i];
            sum[i] += w * x[i];
            if (!right)
              mass += x[i] * double(width[i]);
          }
        if (last)
          break;
      }
      for (int i = 0; i < m; i++)
        x[i] = sum[i] / norm;
    }
  }
  void interval(Array &x, double d, bool accumulate) {
    if (d == 0)
      return;
    if (siblings())
      return walk(x, d, accumulate);
    int total = sizes();
    V mass = {};
    double trace = fixed_trace;
    for (size_t i = 0; i < core.size(); i++) {
      pool[i] = x[i] * double(width[i]);
      mass += pool[i];
      if (size[i])
        trace += size[i] - 1;
    }
    for (size_t i = 0; i < core.size(); i++)
      if (top[i] >= 0)
        pool[top[i]] += pool[i];
    double h = z.model == GLOBAL ? 0
                                 : z.l * d *
                                       (z.model == RAW ? 1.
                                        : trace        ? total / trace
                                                       : 0.);
    if (accumulate)
      inside += h;
    double a = std::exp(-z.g * d), b = std::exp(-h);
    V shift = mass * ((1 - a) / total);
    for (int i = int(core.size()) - 1; i >= 0; i--) {
      if (!size[i])
        continue;
      int p = top[i];
      V change = p < 0 ? shift : pool[p];
      double stay = p < 0 ? a : clock[p];
      if (size[i] > 1) {
        change += pool[i] * (stay * (1 - b) / size[i]);
        stay *= b;
      }
      pool[i] = change;
      clock[i] = stay;
      if (accumulate)
        survival[i] *= stay;
      x[i] = x[i] * stay + change;
    }
  }
  // At a boundary a group that disappears is always a singleton.
  void boundary(int k, Array &x, bool right) {
    if (z.offset[k] == z.offset[k + 1])
      return;
    if (right) {
      for (size_t i = 0; i < core.size(); i++) {
        int u = core[i];
        old[i] = live(u);
        oldpar[i] = par[u] < 0 ? -1 : group[par[u]];
      }
      edges(k, true);
    }
    int total = sizes();
    if (right) {
      V shift = {};
      if (z.policy == LINEAGE)
        std::fill(pool.begin(), pool.end(), V{});
      for (size_t i = 0; i < core.size(); i++)
        if (old[i] && !size[i]) {
          int p = oldpar[i];
          if (z.policy == LINEAGE)
            while (p >= 0 && !size[p])
              p = oldpar[p];
          if (z.policy == RESET || (z.policy == LINEAGE && p < 0))
            shift += x[i];
          else if (z.policy == LINEAGE)
            pool[p] += x[i] / double(size[p]);
          x[i] = V{};
        }
      shift /= double(total);
      if (z.policy != LOSS)
        for (int i = int(core.size()) - 1; i >= 0; i--)
          if (size[i]) {
            if (z.policy == LINEAGE) {
              pool[i] += top[i] < 0 ? shift : pool[top[i]];
              x[i] += pool[i];
            } else
              x[i] += shift;
          }
    } else {
      V mean = {};
      for (size_t i = 0; i < core.size(); i++) {
        pool[i] = x[i] * double(width[i]);
        mean += pool[i];
      }
      mean /= double(total);
      if (z.policy == LINEAGE)
        for (size_t i = 0; i < core.size(); i++)
          if (top[i] >= 0)
            pool[top[i]] += pool[i];
      edges(k, false);
      for (size_t i = 0; i < core.size(); i++) {
        int u = core[i];
        if (!live(u))
          x[i] = V{};
        else if (!size[i] && z.policy != LOSS) {
          int p = par[u];
          if (z.policy == LINEAGE)
            while (p >= 0 && !size[group[p]])
              p = par[p];
          x[i] = z.policy == LINEAGE && p >= 0
                     ? pool[group[p]] / double(size[group[p]])
                     : mean;
        }
      }
    }
  }
  // Upstream conserving redraws at the next site. Keep probability from
  // departed states pending across any intervening site-free trees.
  void conserving_step(Array &x, int k, bool right) {
    double a = 1.;
    if (z.site[k] >= 0) {
      int t = k - 1;
      while (z.site[t] < 0)
        t--;
      a = std::exp(-z.g * (z.x[k] - z.x[t]));
    }
    const size_t m = core.size();
    if (right) {
      edges(k, true);
      if (z.site[k] < 0) {
        for (size_t i = 0; i < m; i++)
          if (!live(core[i])) {
            pending += x[i];
            x[i] = V{};
          }
        return;
      }
      V all = pending, lost = pending;
      int total = 0;
      for (size_t i = 0; i < m; i++) {
        all += x[i] * double(width[i]);
        if (live(core[i]))
          total += width[i];
        else {
          lost += x[i];
          x[i] = V{};
        }
      }
      V shift = ((1 - a) * all + a * lost) / double(total);
      for (size_t i = 0; i < m; i++)
        if (live(core[i]))
          x[i] = x[i] * a + shift;
      pending = V{};
      contraction *= a;
    } else {
      if (z.site[k] >= 0) {
        V mass = {};
        int total = 0;
        for (size_t i = 0; i < m; i++)
          if (live(core[i])) {
            mass += x[i] * double(width[i]);
            total += width[i];
          }
        pending = mass / double(total);
        for (size_t i = 0; i < m; i++)
          x[i] = x[i] * a + pending * (1 - a);
      }
      for (size_t i = 0; i < m; i++)
        if (!live(core[i]))
          x[i] = pending;
      edges(k, false);
      for (size_t i = 0; i < m; i++)
        if (!live(core[i]))
          x[i] = V{};
    }
  }
  void tile(int lo, int hi, Array &f, Array *b) {
    partition(lo, hi);
    contraction = 1.;
    pending = V{};
    size_t m = core.size();
    unpack(f, forward);
    if (b)
      hist.resize(m * (hi - lo));
    for (int k = lo + 1; k <= hi; k++) {
      if (site_based)
        conserving_step(forward, k, true);
      else {
        interval(forward, z.x[k] - z.x[k - 1], true);
        boundary(k, forward, true);
      }
      if (b)
        std::copy(forward.begin(), forward.end(),
                  hist.begin() + m * (k - lo - 1));
    }
    j = hi;
    list();
    finish(f, forward);
    int last = z.site[hi];
    if (!b) {
      if (observed(last)) {
        decode(last);
        emission(f, last);
        rescale(f);
      }
    } else {
      if (observed(last)) {
        decode(last);
        emission(*b, last);
      }
      unpack(*b, backward);
      // The centred forward/backward inner product is invariant between
      // emissions, by adjointness. A mutation observes the entire group.
      correction.assign(m, V{});
      for (int u : fixed) {
        int i = group[u];
        correction[i] += (f[u] - forward[i]) * residual[u];
      }
      for (size_t i = 0; i < m; i++)
        if (width[i] > 1)
          correction[i] += (f[core[i]] - forward[i]) * residual[core[i]];
      for (int k = hi; k > lo; k--) {
        int s = z.site[k];
        if (s >= 0) {
          std::fill(labels.begin(), labels.end(), -1);
          for (int l = z.moff[s]; l < z.moff[s + 1]; l++)
            labels[group[z.mutation[l]]] = z.state[l];
          V all = {}, alt = {};
          for (int i = int(m) - 1; i >= 0; i--) {
            int p = par[core[i]];
            if (labels[i] < 0)
              labels[i] = p < 0 ? z.ancestral[s] : labels[group[p]];
            V w = hist[m * (k - lo - 1) + i] * backward[i] * double(width[i]) +
                  correction[i];
            all += w;
            if (labels[i])
              alt += w;
          }
          for (int l = 0; l < LANES; l++)
            z.output[s * LANES + l] = alt[l] / all[l];
        }
        if (site_based)
          conserving_step(backward, k, false);
        else {
          boundary(k, backward, false);
          interval(backward, z.x[k] - z.x[k - 1], false);
        }
      }
      j = lo;
      list();
      finish(*b, backward);
      if (observed(last))
        rescale(*b);
    }
    for (int u : fixed)
      group[u] = -1;
    for (int u : core)
      group[u] = -1;
  }
  void solve() {
    Ids cuts{0};
    for (int k = 1; k < z.events; k++)
      if ((k - cuts.back() >= z.block && (!site_based || z.site[k] >= 0)) ||
          observed(z.site[k]) || k == z.events - 1)
        cuts.push_back(k);
    // One forward pass creates one snapshot per block. In reverse order
    // a block can reuse every later snapshot for replay. With K slots the
    // successive blocks hold K, K-1, ..., 1 tiles, at most K(K+1)/2 total.
    int nt = int(cuts.size()) - 1, slots = 0;
    while (int64_t(slots) * (slots + 1) / 2 < nt)
      slots++;
    std::vector<Array> check(slots);
    Ids starts{0};
    for (int length = slots; starts.back() < nt; length--)
      starts.push_back(std::min(nt, starts.back() + length));
    Array f(n), b(n);
    move(0);
    for (int u : active)
      f[u] = V{} + 1. / active.size();
    if (observed(z.site[0])) {
      decode(z.site[0]);
      emission(f, z.site[0]);
      rescale(f);
    }
    size_t max_active = 0;
    for (int block = 0; block + 1 < int(starts.size()); block++) {
      save(f, check[block]);
      for (int t = starts[block]; t < starts[block + 1]; t++) {
        max_active = std::max(max_active, active.size());
        if (t + 1 < nt)
          tile(cuts[t], cuts[t + 1], f, nullptr);
      }
    }
    for (int block = int(starts.size()) - 2; block >= 0; block--) {
      int lo = starts[block], hi = starts[block + 1];
      move(cuts[lo]);
      auto read = [&](const Array &a) {
        for (size_t i = 0; i < active.size(); i++)
          f[active[i]] = a[i];
      };
      read(check[block]);
      for (int t = lo; t < hi; t++) {
        if (t > lo) {
          auto &slot = check[block + t - lo];
          // Avoid geometric capacity growth as marginal trees change size.
          slot.reserve(max_active);
          save(f, slot);
        }
        if (t + 1 < hi)
          tile(cuts[t], cuts[t + 1], f, nullptr);
      }
      for (int t = hi - 1; t >= lo; t--) {
        if (t == nt - 1)
          std::fill(b.begin(), b.end(), V{} + 1.);
        move(cuts[t]);
        read(check[block + t - lo]);
        tile(cuts[t], cuts[t + 1], f, &b);
      }
    }
    if (!nt)
      for (int u : active)
        b[u] = V{} + 1.;
    save(f, hist);
    // The final replay has overwritten f with the end of tile 0.
    if (nt)
      hist = check.front();
    record(z.site[0], hist, b);
  }
};
extern "C" int tiled(const Input *input) {
  try {
    Tiles solver(*input);
    solver.site_based = (input->model == CONSERVING);
    solver.solve();
    return 0;
  } catch (const std::bad_alloc &) {
    return 1;
  } catch (const std::runtime_error &) {
    return 2;
  }
}
