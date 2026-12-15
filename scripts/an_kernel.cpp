// Every-tree ARG-LS. Nodes are in increasing time order. Node -1 is a
// sentinel. All workspace is private to a batch of LANES independent queries.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>
#ifndef LANES
#define LANES 4
#endif
using V = double __attribute__((vector_size(LANES * sizeof(double))));
using Array = std::vector<V>;
using Ids = std::vector<int>;
using Vec = std::vector<double>;
enum Model {
  GLOBAL,
  PARENT,
  GNN,
  GRAND,
  HIERARCHY,
  DIFFUSION,
  RAW,
  CONSERVING
};
enum Policy { RESET, LOSS, LINEAGE };

struct Input {
  int nodes, events, model, policy, samples, block;
  double g, l, mu, tolerance;
  const int *site, *offset, *child, *parent, *moff, *mutation, *probe;
  const int8_t *state, *ancestral, *is_sample, *query;
  const double *x, *time;
  double *output, *stats, *posterior;
};

struct Solver {
  Input z;
  int n, j = -1;
  Ids par, degree, active, donor, count, anchor, delta, leaving, dest, mark,
      allele, depth;
  std::vector<uint64_t> bits;
  Vec den, diag;
  Array sub, step, sum;
  double rate = 0, mean_degree = 0;
  explicit Solver(Input input, bool tiled = false)
      : z(input), n(z.nodes), par(n, -1), degree(n), count(n), anchor(n),
        mark(n), allele(n), depth(n), bits((n + 63) / 64), den(n), diag(n),
        sub(tiled ? 0 : n), step(tiled ? 0 : n), sum(tiled ? 0 : n) {}
  bool eligible(int u) const { return !z.samples || z.is_sample[u]; }
  bool live(int u) const { return degree[u] || par[u] >= 0; }
  void list() {
    active.clear();
    for (size_t w = 0; w < bits.size(); w++) {
      auto v = bits[w];
      while (v) {
        active.push_back(int(w * 64 + __builtin_ctzll(v)));
        v &= v - 1;
      }
    }
    donor.clear();
    if (z.samples) {
      for (int u : active)
        if (eligible(u))
          donor.push_back(u);
    } else
      donor = active;
    if (donor.empty())
      throw std::runtime_error("empty tree");
  }
  // Each event lists removals (bitwise complemented parent), then insertions.
  // Compute which nodes leave before editing edges, so a lineage fallback
  // can find the nearest persistent ancestor in the old tree.
  void edit(int k, bool forward, Array *message = nullptr) {
    int begin = z.offset[k], end = z.offset[k + 1];
    if (begin == end)
      return;
    auto visit = [&](auto fn) {
      for (int i = begin; i < end; i++) {
        int a = forward ? i : begin + end - 1 - i;
        int p = z.parent[a];
        fn(z.child[a], p < 0 ? ~p : p, (p >= 0) == forward);
      }
    };
    leaving.clear();
    dest.clear();
    V incoming = {};
    if (message && !z.samples) {
      delta.clear();
      visit([&](int c, int p, bool add) {
        for (int u : {c, p}) {
          if (!mark[u]) {
            delta.push_back(u);
            mark[u] = 1 + degree[u] + (par[u] >= 0);
          }
          mark[u] += add ? 1 : -1;
        }
      });
      for (int u : delta) {
        if (mark[u] == 1 && live(u)) {
          leaving.push_back(u);
          if (forward) {
            int a = -1;
            if (z.policy == LINEAGE) {
              a = par[u];
              while (a >= 0 && mark[a] == 1)
                a = par[a];
            }
            dest.push_back(a);
          }
        }
        if (!forward && mark[u] > 1 && !live(u))
          dest.push_back(u);
      }
      for (int u : delta)
        mark[u] = 0;
      if (!forward && !dest.empty() && z.policy != LOSS) {
        for (int u : active)
          incoming += (*message)[u];
        incoming /= double(active.size());
        if (z.policy == LINEAGE) {
          for (int u : active) {
            sub[u] = (*message)[u];
            count[u] = 1;
          }
          for (int u : active)
            if (par[u] >= 0) {
              sub[par[u]] += sub[u];
              count[par[u]] += count[u];
            }
        }
      }
    }
    visit([&](int c, int p, bool add) {
      degree[p] += add ? 1 : -1;
      par[c] = add ? p : -1;
      for (int u : {p, c}) {
        uint64_t bit = uint64_t(1) << (u % 64);
        if (live(u))
          bits[u / 64] |= bit;
        else
          bits[u / 64] &= ~bit;
      }
    });
    list();
    if (!message || z.samples)
      return;
    Array &v = *message;
    // Slots of absent nodes are kept zero. In reverse the forward
    // departures are the arrivals from the reverse edit.
    if (!forward) {
      for (int u : leaving)
        v[u] = V{};
      for (int u : dest)
        mark[u] = 1;
      for (int u : dest) {
        int a = par[u];
        while (a >= 0 && mark[a])
          a = par[a];
        v[u] = (a < 0 || z.policy != LINEAGE) ? incoming
                                              : sub[a] / double(count[a]);
      }
      for (int u : dest)
        mark[u] = 0;
    } else if (!leaving.empty()) {
      V total = {};
      if (z.policy == LINEAGE) {
        for (int u : active) {
          sub[u] = V{};
          count[u] = 1;
        }
        for (int u : active)
          if (par[u] >= 0)
            count[par[u]] += count[u];
      }
      for (size_t i = 0; i < leaving.size(); i++) {
        int u = leaving[i], a = dest[i];
        if (a < 0)
          total += v[u];
        else
          sub[a] += v[u] / double(count[a]);
        v[u] = V{};
      }
      total /= double(active.size());
      if (z.policy == RESET)
        for (int u : active)
          v[u] += total;
      if (z.policy == LINEAGE)
        for (auto it = active.rbegin(); it != active.rend(); ++it) {
          int u = *it;
          sub[u] += par[u] >= 0 ? sub[par[u]] : total;
          v[u] += sub[u];
        }
    }
  }
  void seek(int target) {
    while (j < target)
      edit(++j, true);
    while (j > target)
      edit(j--, false);
  }
  void prepare() {
    if (z.model == GLOBAL || z.l == 0)
      return;
    if (z.model == DIFFUSION) {
      double trace = 0, maxd = 0;
      for (int u : active)
        den[u] = degree[u] + (par[u] >= 0);
      if (z.samples) {
        // Schur complement of the graph Laplacian onto samples.
        for (int u : active)
          if (!eligible(u) && par[u] >= 0)
            den[par[u]] -= 1 / den[u];
        for (auto it = active.rbegin(); it != active.rend(); ++it) {
          int u = *it, p = par[u];
          diag[u] = eligible(u) ? 0
                                : 1 / den[u] +
                                      (p < 0 ? 0 : diag[p] / (den[u] * den[u]));
        }
      }
      for (int u : donor) {
        den[u] = degree[u] + (par[u] >= 0);
        if (z.samples && par[u] >= 0)
          den[u] -= diag[par[u]];
      }
      if (z.samples)
        for (int u : active)
          if (!eligible(u) && par[u] >= 0 && eligible(par[u]))
            den[par[u]] -= diag[u];
      for (int u : donor) {
        trace += den[u];
        maxd = std::max(maxd, den[u]);
      }
      mean_degree = trace / donor.size();
      rate = mean_degree ? maxd / mean_degree : 0;
      return;
    }
    for (int u : active)
      count[u] = eligible(u);
    for (int u : active)
      if (par[u] >= 0)
        count[par[u]] += count[u];
    if (z.model == HIERARCHY || z.model == RAW) {
      double trace = 0;
      for (int u : active)
        if (degree[u] && count[u])
          trace += count[u] - 1;
      rate = (z.model == RAW ? 1 : trace ? donor.size() / trace : 0);
      return;
    }
    for (int u : donor) {
      int a = par[u] < 0 ? u : par[u];
      if (z.model != PARENT) {
        while (count[a] <= 1 && par[a] >= 0)
          a = par[a];
        if (z.model == GRAND) {
          int p = par[a];
          while (p >= 0 && degree[p] == 1)
            p = par[p];
          if (p >= 0)
            a = p;
        }
      }
      anchor[u] = a;
      den[u] = 1. / std::max(1, count[a] - (z.model != PARENT));
    }
    rate = 1;
  }
  // One application of the local generator, scaled to departure rate <= 1.
  void local(const Array &v, bool backward) {
    if (z.model == DIFFUSION) {
      for (int u : active)
        sub[u] = eligible(u) ? v[u] : V{};
      if (z.samples) {
        for (int u : active)
          if (par[u] >= 0 && !eligible(par[u]))
            sub[par[u]] += eligible(u) ? v[u] : sub[u] / den[u];
        for (auto it = active.rbegin(); it != active.rend(); ++it) {
          int u = *it;
          if (!eligible(u))
            sub[u] = (sub[u] + (par[u] < 0 ? V{} : sub[par[u]])) / den[u];
        }
      }
      for (int u : donor)
        step[u] = V{};
      for (int u : active)
        if (par[u] >= 0) {
          V d = sub[u] - sub[par[u]];
          step[u] -= d;
          step[par[u]] += d;
        }
      for (int u : donor)
        step[u] /= rate * mean_degree;
    } else {
      for (int u : active)
        sub[u] = V{};
      if (backward) {
        for (int u : donor)
          sub[u] = v[u];
        for (int u : active)
          if (par[u] >= 0)
            sub[par[u]] += sub[u];
        for (int u : donor)
          step[u] = (sub[anchor[u]] - v[u] * double(count[anchor[u]])) * den[u];
      } else {
        for (int u : donor)
          sub[anchor[u]] += v[u] * den[u];
        for (auto it = active.rbegin(); it != active.rend(); ++it)
          if (par[*it] >= 0)
            sub[*it] += sub[par[*it]];
        for (int u : donor)
          step[u] = sub[u] - v[u] * (double(count[anchor[u]]) * den[u]);
      }
    }
  }
  void propagate(Array &v, double d, bool backward) {
    if (d == 0)
      return;
    if (z.l == 0 || z.model == GLOBAL || z.model == HIERARCHY ||
        z.model == RAW) {
      V total = {};
      for (int u : donor)
        total += v[u];
      double a = std::exp(-z.g * d);
      V shift = total * (-std::expm1(-z.g * d) / donor.size());
      if (z.l == 0 || z.model == GLOBAL) {
        for (int u : donor)
          v[u] = a * v[u] + shift;
        return;
      }
      prepare();
      double b = std::exp(-z.l * rate * d);
      for (int u : active)
        sub[u] = eligible(u) ? v[u] : V{};
      for (int u : active)
        if (par[u] >= 0)
          sub[par[u]] += sub[u];
      // The highest clock that rang determines the final redraw.
      for (auto it = active.rbegin(); it != active.rend(); ++it) {
        int u = *it, p = par[u];
        double stay = p < 0 ? a : den[p];
        V add = p < 0 ? shift : sub[p];
        if (degree[u] && count[u]) {
          add += sub[u] * (stay * (1 - b) / count[u]);
          stay *= b;
        }
        sub[u] = add;
        den[u] = stay;
        if (eligible(u))
          v[u] = add + stay * v[u];
      }
      return;
    }
    prepare();
    double lambda = z.g + rate * z.l;
    if (!lambda)
      return;
    int chunks = std::max(1, int(std::ceil(lambda * d / 8)));
    double t = lambda * d / chunks;
    double global = z.g / lambda, loc = z.l * rate / lambda;
    for (int chunk = 0; chunk < chunks; chunk++) {
      double w = std::exp(-t), mass = w;
      for (int u : donor)
        sum[u] = w * v[u];
      for (int k = 1;; k++) {
        V total = {};
        for (int u : donor)
          total += v[u];
        V c = total * (global / donor.size());
        if (loc > 0)
          local(v, backward);
        w *= t / k;
        mass += w;
        for (int u : donor) {
          v[u] = c + loc * (v[u] + step[u]);
          sum[u] += v[u] * w;
        }
        // Bound the remaining Poisson tail by a geometric series.
        if (k + 1 > t && w * t / (k + 1 - t) < z.tolerance / chunks)
          break;
      }
      for (int u : donor)
        v[u] = sum[u] / mass;
    }
  }
  V rescale(Array &v) {
    V total = {};
    for (int u : donor)
      total += v[u];
    for (int h = 0; h < LANES; h++)
      if (!(total[h] > 0))
        throw std::runtime_error("impossible");
    V a = (V{} + 1.) / total;
    for (int u : donor)
      v[u] *= a;
    return total;
  }
  void decode(int s) {
    for (int u : active)
      allele[u] = -1;
    for (int k = z.moff[s]; k < z.moff[s + 1]; k++)
      allele[z.mutation[k]] = z.state[k];
    for (auto it = active.rbegin(); it != active.rend(); ++it) {
      int u = *it;
      if (allele[u] < 0)
        allele[u] = par[u] < 0 ? z.ancestral[s] : allele[par[u]];
    }
  }
  bool observed(int s) {
    if (s < 0)
      return false;
    for (int k = 0; k < LANES; k++)
      if (z.query[LANES * s + k] >= 0)
        return true;
    return false;
  }
  void emission(Array &v, int s) {
    V e[2] = {};
    for (int i = 0; i < 2; i++)
      for (int k = 0; k < LANES; k++) {
        int h = z.query[LANES * s + k];
        e[i][k] = h < 0 ? 1. : h == i ? 1 - z.mu : z.mu;
      }
    for (int u : donor)
      v[u] *= e[allele[u]];
  }
  void save(Array &v, Array &snapshot) {
    snapshot.resize(donor.size());
    for (size_t i = 0; i < donor.size(); i++)
      snapshot[i] = v[donor[i]];
  }
  void restore(const Array &snapshot, Array &v) {
    std::fill(v.begin(), v.end(), V{});
    for (size_t i = 0; i < donor.size(); i++)
      v[donor[i]] = snapshot[i];
  }
  void advance(Array &f) {
    propagate(f, z.x[j + 1] - z.x[j], false);
    edit(++j, true, &f);
    int s = z.site[j];
    if (observed(s)) {
      decode(s);
      emission(f, s);
      rescale(f);
    }
  }
  void record(int s, const Array &f, Array &b, const int *expires = nullptr,
              int next = 0) {
    decode(s);
    V total = {}, alt = {};
    for (size_t i = 0; i < donor.size(); i++) {
      int u = donor[i];
      V w = f[i] * b[u];
      total += w;
      if (allele[u])
        alt += w;
    }
    for (int k = 0; k < LANES; k++)
      z.output[LANES * s + k] = alt[k] / total[k];
    if (z.probe && z.probe[s] >= 0) {
      size_t offset = size_t(z.probe[s]) * n * LANES;
      for (size_t i = 0; i < donor.size(); i++) {
        int u = donor[i];
        V w = f[i] * b[u] / total;
        for (int k = 0; k < LANES; k++)
          z.posterior[offset + size_t(u) * LANES + k] = w[k];
      }
    }
    if (z.stats) {
      V st[9] = {};
      for (int u : active)
        count[u] = z.is_sample[u];
      for (int u : active)
        if (par[u] >= 0)
          count[par[u]] += count[u];
      for (auto it = active.rbegin(); it != active.rend(); ++it)
        depth[*it] = par[*it] < 0 ? 0 : 1 + depth[par[*it]];
      for (size_t i = 0; i < donor.size(); i++) {
        int u = donor[i];
        V w = f[i] * b[u] / total;
        st[0] += w * double(z.is_sample[u]);
        st[1] += w * z.time[u];
        st[2] += w * double(depth[u]);
        st[3] += w * double(count[u]);
        st[4] += w * w;
        st[5] += w * double(z.is_sample[u] * allele[u]);
        st[6] += w * double(!z.is_sample[u] * allele[u]);
        if (expires) {
          if (expires[u] <= next)
            st[7] += w;
          if (!z.is_sample[u] && expires[u] > next)
            st[8] += w;
        }
      }
      for (int r = 0; r < 9; r++)
        for (int k = 0; k < LANES; k++)
          z.stats[(s * 9 + r) * LANES + k] = st[r][k];
    }
    if (observed(s)) {
      emission(b, s);
      rescale(b);
    }
  }
  void solve() {
    int blocks = (z.events + z.block - 1) / z.block;
    std::vector<Array> check(blocks), replay(z.block);
    Array f(n), b(n);
    seek(0);
    for (int u : donor)
      f[u] = V{} + 1. / donor.size();
    if (observed(z.site[0])) {
      decode(z.site[0]);
      emission(f, z.site[0]);
      rescale(f);
    }
    for (int k = 0; k < blocks; k++) {
      while (j < k * z.block)
        advance(f);
      save(f, check[k]);
    }
    for (int k = blocks - 1; k >= 0; k--) {
      int start = k * z.block, end = std::min(start + z.block, z.events);
      seek(start);
      restore(check[k], f);
      for (int i = start; i < end; i++) {
        if (i > start)
          advance(f);
        if (z.site[i] >= 0)
          save(f, replay[i - start]);
      }
      if (k == blocks - 1)
        for (int u : donor)
          b[u] = V{} + 1.;
      for (int i = end - 1; i >= start; i--) {
        int s = z.site[i];
        if (s >= 0)
          record(s, replay[i - start], b);
        if (i > 0) {
          edit(j--, false, &b);
          propagate(b, z.x[i] - z.x[i - 1], true);
        }
      }
    }
  }
};
extern "C" int batch_lanes() { return LANES; }

extern "C" int smooth(const Input *input) {
  try {
    Solver(*input).solve();
    return 0;
  } catch (const std::bad_alloc &) {
    return 1;
  } catch (const std::runtime_error &) {
    return 2;
  }
}
