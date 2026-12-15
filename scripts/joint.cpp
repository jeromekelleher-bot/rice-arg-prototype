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
  // Optional greedy pair reductions at an anchor. Work on 2K oriented
  // products, each factor normalized over the active marginal donors.
  double reduce(Array &v, Mix &mix, int s) {
    int r = mix.rank, m = 2 * r;
    std::vector<std::array<double, 2>> factors(active.size() * m);
    double w[LANES] = {}, total = 0;
    for (int i = 0; i < m; i++) {
      double norm[2] = {};
      for (size_t t = 0; t < active.size(); t++) {
        int u = active[t];
        for (int h = 0; h < 2; h++) {
          double p = v[u][2 * (i % r) + (h ^ (i / r))] *
                     (allele[u] == h ? 1 - z.mu : z.mu);
          factors[i * active.size() + t][h] = p;
          norm[h] += p;
        }
      }
      w[i] = mix.w[i % r] * norm[0] * norm[1];
      total += w[i];
      for (size_t t = 0; t < active.size(); t++)
        for (int h = 0; h < 2; h++)
          factors[i * active.size() + t][h] /= norm[h];
    }
    for (int i = 0; i < m; i++)
      w[i] /= total;
    auto row = [&](int i) { return factors.data() + i * active.size(); };
    double spent = 0;
    int forced = 0;
    while (m > 1) {
      double best = 1e100;
      int a = 0, b = 1;
      for (int i = 0; i < m; i++)
        for (int j = i + 1; j < m; j++) {
          double d[2] = {};
          for (size_t t = 0; t < active.size(); t++)
            for (int h = 0; h < 2; h++)
              d[h] += std::abs(row(i)[t][h] - row(j)[t][h]);
          double cost = w[i] * w[j] / (w[i] + w[j]) * d[0] * d[1];
          if (cost < best) {
            best = cost;
            a = i;
            b = j;
          }
        }
      if (spent + best > 0.001) {
        if (m <= K)
          break;
        forced++;
      }
      spent += best;
      double sum = w[a] + w[b];
      for (size_t t = 0; t < active.size(); t++) {
        for (int h = 0; h < 2; h++)
          row(a)[t][h] = (row(a)[t][h] * w[a] + row(b)[t][h] * w[b]) / sum;
        row(b)[t] = row(m - 1)[t];
      }
      w[a] = sum;
      w[b] = w[m - 1];
      m--;
    }
    mix.rank = m;
    for (int i = 0; i < m; i++)
      mix.w[i] = w[i];
    for (size_t t = 0; t < active.size(); t++) {
      V value = {};
      for (int i = 0; i < m; i++)
        for (int h = 0; h < 2; h++)
          value[2 * i + h] = row(i)[t][h];
      v[active[t]] = value;
    }
    int offset = 6 * s + (&mix == &right ? 3 : 0);
    z.stats[offset] = m;
    z.stats[offset + 1] = spent;
    z.stats[offset + 2] = forced;
    return total;
  }
  // Observe and orient at the latest heterozygote. When full, forget
  // the oldest phase bit by averaging the two conditional marginals.
  double observe(Array &v, Mix &mix, int s) {
    int y = call(s);
    if (y < 0)
      return 1;
    decode(s);
    if (z.stats && y == 1 && mix.anchored)
      return reduce(v, mix, s);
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
  // Diagnostic replay on short panels only. Full active-node messages
  // give an independent check of the tile approximation and reveal
  // events hidden by grouping. Each output averages over the two homologs.
  double fraction(const Cross &all, const Cross &subset) {
    double num = 0, denom = 0;
    for (int i = 0; i < left.rank; i++)
      for (int j = 0; j < right.rank; j++) {
        double w = left.w[i] * right.w[j];
        for (int a = 0; a < 2; a++) {
          int u = 2 * i, v = 2 * j + a, t = 2 * j + 1 - a;
          double x = all.a[u][v], y = all.a[u + 1][t];
          num += w * (x * subset.a[u + 1][t] + subset.a[u][v] * y);
          denom += 2 * w * x * y;
        }
      }
    return num / denom;
  }
  void full_vectors() {
    if (z.model != HIERARCHY ||
        (z.posterior && (z.l <= 0 || z.stats || z.samples)))
      throw std::runtime_error("unsupported full vector comparison");
    Array f(n), b(n);
    std::vector<Array> saved(z.events);
    std::vector<Mix> weight(z.events);
    seek(0);
    int samples = std::count(z.is_sample, z.is_sample + n, 1);
    for (int u : donor)
      f[u] = V{} + 1. / donor.size();
    for (int k = 0; k < z.events; k++) {
      if (k) {
        propagate(f, z.x[k] - z.x[k - 1], false);
        edit(k, true, &f);
      }
      if (z.samples && int(donor.size()) != samples)
        throw std::runtime_error(
            "sample control assumes continuously active tips");
      logp += std::log(observe(f, left, z.site[k]));
      save(f, saved[k]);
      weight[k] = left;
    }
    for (int u : donor)
      b[u][0] = b[u][1] = 1;
    for (int k = z.events - 1; k >= 0; k--) {
      left = weight[k];
      restore(saved[k], f);
      int s = z.site[k];
      if (s >= 0) {
        at(s, f, b);
        if (z.posterior && call(s) < 0) {
          Cross all, ancestral;
          for (int u : active) {
            all.add(f[u], b[u]);
            if (!z.is_sample[u])
              ancestral.add(f[u], b[u]);
          }
          z.posterior[4 * k] = fraction(all, ancestral);
        }
        observe(b, right, s);
      }
      if (!k)
        break;
      edit(k, false, &b);
      if (z.samples) {
        propagate(b, z.x[k] - z.x[k - 1], true);
        continue;
      }
      left = weight[k - 1];
      restore(saved[k - 1], f);
      double d = z.x[k] - z.x[k - 1];
      // den[u] is the probability that neither a global clock nor
      // any applicable subtree clock rang on this interval.
      propagate(f, d, false);
      Cross all, forced, none, global;
      V mass = {}, likelihood = {};
      for (size_t h = 0; h < active.size(); h++) {
        int u = active[h];
        V x = saved[k - 1][h];
        all.add(f[u], b[u]);
        none.add(x, b[u], den[u]);
        mass += x;
        likelihood += b[u];
      }
      if (z.offset[k] != z.offset[k + 1])
        for (int u : dest)
          forced.add(f[u], b[u]);
      global.add(mass, likelihood, -std::expm1(-z.g * d) / active.size());
      z.posterior[4 * k + 1] = fraction(all, forced);
      z.posterior[4 * k + 2] = fraction(all, global);
      z.posterior[4 * k + 3] = 1 - fraction(all, none) - z.posterior[4 * k + 2];
      propagate(b, d, true);
    }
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
    if (in->posterior || in->samples)
      s.full_vectors();
    else
      s.solve();
    *logp = s.logp;
    return 0;
  } catch (std::exception &) {
    return 1;
  }
}
