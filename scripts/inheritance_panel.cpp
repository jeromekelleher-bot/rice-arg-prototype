// Build conditioning panels jointly during one sweep over a donor tree
// sequence. Unphased typed genotypes only. Each target gets two overlapping
// 64-marker windows. Choose compatible donors, then look for complements at
// heterozygotes.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Bits = uint64_t;
#ifndef DONORS_PER_WINDOW
#define DONORS_PER_WINDOW 12
#endif
constexpr int K = DONORS_PER_WINDOW;
static_assert(K > 0 && K <= 128);
extern "C" int donor_count() { return K; }

extern "C" void choose(int n, int targets, int windows, const Bits *panel,
                       const Bits *ones, const Bits *twos, int *out) {
  for (int w = 0; w < windows; w++) {
    auto word = panel + w * n;
    for (int i = 0; i < targets; i++) {
      auto h = ones[w * targets + i], a = twos[w * targets + i];
      vector<pair<int, int>> pool;
      int hist[65] = {};
      for (int j = 0; j < n; j++)
        hist[__builtin_popcountll((word[j] ^ a) & ~h)]++;
      int limit = 0, total = hist[0];
      while (total < 128 && total < n)
        total += hist[++limit];
      for (int j = 0; j < n; j++) {
        int d = __builtin_popcountll((word[j] ^ a) & ~h);
        if (d <= limit)
          pool.emplace_back(d, j);
      }
      // Avoid making arbitrary ties depend on the target's phase.
      int len = min(128, (int)pool.size());
      partial_sort(pool.begin(), pool.begin() + len, pool.end());
      auto row = out + K * (w * targets + i);
      for (int k = 0; k < K; k++) {
        int chosen = -1, best = 1000;
        for (int l = 0; l < len; l++) {
          int j = pool[l].second;
          int d = 2 * pool[l].first;
          if (k % 2)
            d += __builtin_popcountll(~(word[row[k - 1]] ^ word[j]) & h);
          if (d < best && find(row, row + k, j) == row + k) {
            chosen = j;
            best = d;
          }
        }
        row[k] = chosen;
      }
    }
  }
}

struct Panel {
  Bits bit;
  vector<int> path, live;
  vector<int> rep, up, start;
  FILE *edges, *mut;
  void close_edge(int u, int end) {
    if (up[u] >= 0) {
      int record[] = {start[u], end, up[u], u};
      fwrite(record, sizeof(record), 1, edges);
    }
  }
  void rebuild(int site, const int *samples, const vector<int> &parent,
               vector<Bits> &used, vector<int> &degree, vector<int> &next) {
    for (int u : path)
      used[u] ^= bit;
    path.clear();
    // Follow each selected lineage up to its first shared ancestor.
    for (int k = 0; k < 2 * K; k++) {
      int u = samples[k];
      if (used[u] & bit)
        continue;
      degree[u] = 2;
      while (u != -1) {
        if (used[u] & bit)
          break;
        used[u] |= bit;
        path.push_back(u);
        int p = parent[u];
        if (p != -1) {
          if (!(used[p] & bit))
            degree[p] = 0;
          degree[p]++;
          rep[p] = u;
        }
        u = p;
      }
    }
    // Keep branching nodes and roots. Unary paths map to their
    // first retained descendant, including the selected leaf.
    vector<int> now;
    for (int u : path) {
      if (degree[u] >= 2 || parent[u] == -1) {
        int p = parent[u];
        while (p != -1 && degree[p] < 2 && parent[p] != -1)
          p = parent[p];
        next[u] = p;
        rep[u] = u;
        now.push_back(u);
      } else
        next[u] = -2;
    }
    for (int u : path) {
      int v = u;
      while (rep[v] != v)
        v = rep[v];
      rep[u] = v;
    }
    for (int u : live) {
      if (!(used[u] & bit) || next[u] != up[u]) {
        close_edge(u, site);
        up[u] = -2;
      }
    }
    for (int u : now) {
      if (up[u] == -2) {
        start[u] = site;
        up[u] = next[u];
      }
    }
    live.swap(now);
  }
};
extern "C" int project(const char *folder, int n, int count, int m, int ne,
                       int nm, const int *selected, const int *window,
                       const double *pos, const double *left,
                       const double *right, const int *parents,
                       const int *children, const int *in, const int *out,
                       const int *ms, const int *mn, const int8_t *alleles) {
  vector<Panel> panels(count);
  vector<Bits> used(n);
  vector<int> parent(n, -1), degree(n), next(n);
  for (int i = 0; i < count; i++) {
    auto &q = panels[i];
    q.bit = Bits(1) << i;
    q.rep.resize(n);
    q.up.assign(n, -2);
    q.start.resize(n);
    string name = string(folder) + "/" + to_string(i);
    q.edges = fopen((name + ".edges").c_str(), "wb");
    q.mut = fopen((name + ".mut").c_str(), "wb");
    if (!q.edges || !q.mut)
      return -1;
  }
  int a = 0, b = 0, k = 0;
  for (int j = 0; j < m; j++) {
    Bits dirty = 0;
    // A node may disappear and return between markers. Process
    // endpoint events in coordinate order, then sample the marker tree.
    while (true) {
      double add = a < ne ? left[in[a]] : 1e100;
      double del = b < ne ? right[out[b]] : 1e100;
      if (min(add, del) > pos[j])
        break;
      bool drop = del <= add;
      int e = drop ? out[b++] : in[a++];
      int c = children[e];
      parent[c] = drop ? -1 : parents[e];
      dirty |= used[c];
    }
    if (!j || window[j] != window[j - 1])
      dirty = (Bits(1) << count) - 1;
    while (dirty) {
      int i = __builtin_ctzll(dirty);
      dirty &= dirty - 1;
      panels[i].rebuild(j, selected + (window[j] * count + i) * 2 * K, parent,
                        used, degree, next);
    }
    for (; k < nm && ms[k] == j; k++) {
      Bits mask = used[mn[k]];
      while (mask) {
        int i = __builtin_ctzll(mask);
        mask &= mask - 1;
        auto &q = panels[i];
        int row[] = {j, q.rep[mn[k]], alleles[k]};
        fwrite(row, sizeof(row), 1, q.mut);
      }
    }
  }
  for (auto &q : panels) {
    for (int u : q.live)
      q.close_edge(u, m);
    if (fclose(q.edges) || fclose(q.mut))
      return -1;
  }
  return 0;
}
