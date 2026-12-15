// Lanes 2r and 2r+1 carry homologs of mixture component r.
#include "an_tiles.cpp"
#include <array>
constexpr int K = LANES / 2;
struct Mix {
  int rank = 1;
  bool anchored = false;
  double w[K] = {1};
};
struct Cross {
  V a[LANES] = {};
  void add(V f, V b, double scale = 1.) {
    for (int i = 0; i < LANES; i++)
      a[i] += b * (f[i] * scale);
  }
};
struct Joint : Tiles {
  Mix left, right;
  double *gp, *link;
  double logp = 0;
  Joint(Input in, double *g, double *l) : Tiles(in), gp(g), link(l) {
    site_based = z.model == CONSERVING;
  }
  int call(int s) { return s < 0 ? -1 : z.query[s]; }
  // Observe and orient at the latest heterozygote. When full, forget
  // the oldest phase bit by averaging the two conditional marginals.
  double observe(Array &v, Mix &mix, int s) {
    int y = call(s);
    if (y < 0)
      return 1;
    decode(s);
    int r = mix.rank, branches = y == 1 && mix.anchored ? 2 : 1;
    int m = r * branches, group_size = m > K ? 2 : 1;
    V mass[2] = {};
    for (int u : active)
      mass[allele[u]] += v[u];
    double w[LANES] = {}, tot = 0;
    double scale[2][LANES][2] = {};
    Mix next{};
    next.w[0] = 0;
    next.rank = m / group_size;
    next.anchored = mix.anchored || y == 1;
    for (int i = 0; i < m; i++) {
      int t = i % r;
      w[i] = mix.w[t];
      for (int j = 0; j < 2; j++) {
        int a = (y == 2 || (y == 1 && j == 1));
        int src = 2 * t + (j ^ (i / r));
        double norm = 0;
        for (int h = 0; h < 2; h++) {
          double e = h == a ? 1 - z.mu : z.mu;
          scale[h][i][j] = e;
          norm += mass[h][src] * e;
        }
        w[i] *= norm;
        for (int h = 0; h < 2; h++)
          scale[h][i][j] /= norm;
      }
      next.w[i / group_size] += w[i];
      tot += w[i];
    }
    if (!(tot > 0))
      throw std::runtime_error("impossible genotype");
    for (int i = 0; i < m; i++)
      for (int h = 0; h < 2; h++)
        for (int j = 0; j < 2; j++)
          scale[h][i][j] *= w[i] / next.w[i / group_size];
    for (int u : active) {
      V x = v[u], out = {};
      for (int i = 0; i < m; i++)
        for (int j = 0; j < 2; j++)
          out[2 * (i / group_size) + j] +=
              x[2 * (i % r) + (j ^ (i / r))] * scale[allele[u]][i][j];
      v[u] = out;
    }
    for (int i = 0; i < next.rank; i++)
      next.w[i] /= tot;
    double zobs = tot * (y == 1 && !mix.anchored ? 2 : 1);
    mix = next;
    return zobs;
  }
  void contract(int s, const Cross &all, const Cross &alt) {
    double mass[3] = {}, orientation[2] = {};
    for (int i = 0; i < left.rank; i++)
      for (int j = 0; j < right.rank; j++) {
        double w = left.w[i] * right.w[j];
        for (int a = 0; a < 2; a++) {
          int u = 2 * i, v = 2 * j + a, t = 2 * j + 1 - a;
          double x = all.a[u][v], y = all.a[u + 1][t];
          double p = alt.a[u][v], q = alt.a[u + 1][t];
          orientation[a] += w * x * y;
          mass[0] += w * (x - p) * (y - q);
          mass[1] += w * (p * (y - q) + q * (x - p));
          mass[2] += w * p * q;
        }
      }
    double total = orientation[0] + orientation[1];
    if (!(total > 0))
      throw std::runtime_error("zero posterior");
    if (call(s) == 1)
      link[s] = orientation[0] / total;
    for (int h = 0; h < 3; h++)
      gp[3 * s + h] = call(s) < 0 ? mass[h] / total : double(call(s) == h);
  }
  void at(int s, Array &f, Array &b) {
    Cross all, alt;
    if (call(s) < 0)
      decode(s);
    for (int u : active) {
      all.add(f[u], b[u]);
      if (call(s) < 0 && allele[u])
        alt.add(f[u], b[u]);
    }
    contract(s, all, alt);
  }
  void replay(int lo, int hi, Array &f, Array *b) {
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
    if (!b)
      logp += std::log(observe(f, left, last));
    else {
      if (call(last) >= 0) {
        if (call(last) == 1) {
          Mix tmp = left;
          observe(f, left, last);
          at(last, f, *b);
          left = tmp;
          // Reconstruct unobserved values for the residual correction.
          finish(f, forward);
        } else
          for (int h = 0; h < 3; h++)
            gp[3 * last + h] = double(h == call(last));
        observe(*b, right, last);
      }
      unpack(*b, backward);
      std::vector<Cross> corr(m);
      auto add = [&](int u) {
        int i = group[u];
        corr[i].add(f[u] - forward[i], residual[u]);
      };
      for (int u : fixed)
        add(u);
      for (size_t i = 0; i < m; i++)
        if (width[i] > 1)
          add(core[i]);
      for (int k = hi; k > lo; k--) {
        int s = z.site[k];
        if (s >= 0 && call(s) < 0) {
          std::fill(labels.begin(), labels.end(), -1);
          for (int t = z.moff[s]; t < z.moff[s + 1]; t++)
            labels[group[z.mutation[t]]] = z.state[t];
          Cross all, alt;
          for (int i = int(m) - 1; i >= 0; i--) {
            int p = par[core[i]];
            if (labels[i] < 0)
              labels[i] = p < 0 ? z.ancestral[s] : labels[group[p]];
            V x = hist[m * (k - lo - 1) + i], y = backward[i];
            for (int h = 0; h < LANES; h++) {
              V v = y * (x[h] * double(width[i])) + corr[i].a[h];
              all.a[h] += v;
              if (labels[i])
                alt.a[h] += v;
            }
          }
          contract(s, all, alt);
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
          call(z.site[k]) >= 0 || k == z.events - 1)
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
    logp = std::log(observe(f, left, 0));
    std::vector<Mix> weights(slots);
    size_t max_active = 0;
    for (int block = 0; block + 1 < int(starts.size()); block++) {
      save(f, check[block]);
      weights[block] = left;
      for (int t = starts[block]; t < starts[block + 1]; t++) {
        max_active = std::max(max_active, active.size());

        replay(cuts[t], cuts[t + 1], f, nullptr);
      }
    }
    double original_logp = logp;
    for (int block = int(starts.size()) - 2; block >= 0; block--) {
      int lo = starts[block], hi = starts[block + 1];
      move(cuts[lo]);
      auto read = [&](const Array &a) {
        for (size_t i = 0; i < active.size(); i++)
          f[active[i]] = a[i];
      };
      read(check[block]);
      left = weights[block];
      for (int t = lo; t < hi; t++) {
        if (t > lo) {
          auto &slot = check[block + t - lo];
          // Avoid geometric capacity growth as marginal trees change size.
          slot.reserve(max_active);
          save(f, slot);
          weights[block + t - lo] = left;
        }
        if (t + 1 < hi)
          replay(cuts[t], cuts[t + 1], f, nullptr);
      }
      for (int t = hi - 1; t >= lo; t--) {
        if (t == nt - 1)
          for (auto &x : b)
            x[0] = x[1] = 1;
        move(cuts[t]);
        read(check[block + t - lo]);
        left = weights[block + t - lo];
        replay(cuts[t], cuts[t + 1], f, &b);
      }
    }
    if (!nt)
      for (int u : active)
        b[u] = V{} + 1.;
    if (nt) {
      left = weights[0];
      for (size_t i = 0; i < active.size(); i++)
        f[active[i]] = check.front()[i];
    }
    at(0, f, b);
    logp = original_logp;
  }
};
extern "C" int joint(Input *in, double *gp, double *link, double *logp) {
  try {
    Joint s(*in, gp, link);
    s.solve();
    *logp = s.logp;
    return 0;
  } catch (std::exception &) {
    return 1;
  }
}
