// Annotate both sides of sample parent changes on the original marginal trees.
#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

using Counts = std::array<int, 16>; // total, two-way, five-way and eight-way labels
using Side = std::array<int8_t, 3>;

extern "C" int changes(int nodes, int edges, int first, int refs, int query,
                       const int *labels, const double *left, const double *right,
                       const int *pa, const int *ch, const int *ins, const int *rem,
                       int capacity, int *samples, int *positions, int8_t *sides) {
    std::vector<Counts> counts(nodes);
    std::vector<int> parent(nodes, -1), old(nodes, -1);
    std::vector<Side> before(nodes);
    for (int i = 0; i < refs; i++) {
        auto &c = counts[first + i];
        c[0] = 1;
        c[1 + labels[i]] = 1;
        c[3 + labels[refs + i]] = 1;
        c[8 + labels[2 * refs + i]] = 1;
    }
    auto annotate = [&](int u, int p) {
        // Count other reference haplotypes, excluding both phases of this accession.
        bool reference = u < first + refs;
        int other = first + ((u - first) ^ 1);
        while (p >= 0) {
            int removed = 0;
            if (reference) {
                removed = 1;
                if (counts[p][0] >= 9) {
                    int v = parent[other];
                    while (v >= 0 && v != p)
                        v = parent[v];
                    if (v == p)
                        removed++;
                }
            }
            int n = counts[p][0] - removed;
            if (n >= 8) {
                Side side = {-1, -1, -1};
                int offset = 1;
                for (int j = 0; j < 3; j++) {
                    int k = j == 0 ? 2 : (j == 1 ? 5 : 8);
                    for (int t = 0; t < k; t++) {
                        int number = counts[p][offset + t];
                        if (reference && labels[j * refs + u - first] == t)
                            number -= removed;
                        if (number * 10 >= 7 * n)
                            side[j] = t;
                    }
                    offset += k;
                }
                return side;
            }
            p = parent[p];
        }
        return Side{-1, -1, -1};
    };
    auto update = [&](int p, int u, int sign) {
        if (!counts[u][0])
            return;
        while (p >= 0) {
            for (int j = 0; j < 16; j++)
                counts[p][j] += sign * counts[u][j];
            p = parent[p];
        }
    };
    int a = 0, b = 0, out = 0;
    while (a < edges) {
        double x = left[ins[a]];
        if (b < edges)
            x = std::min(x, right[rem[b]]);
        int begin = a, end = b;
        while (end < edges && right[rem[end]] == x)
            end++;
        for (int j = b; j < end; j++) {
            int u = ch[rem[j]];
            if (u >= query) {
                old[u] = parent[u];
                before[u] = annotate(u, parent[u]);
            }
        }
        while (b < end) {
            int h = rem[b++], u = ch[h];
            update(pa[h], u, -1);
            parent[u] = -1;
        }
        while (a < edges && left[ins[a]] == x) {
            int h = ins[a++], u = ch[h];
            parent[u] = pa[h];
            update(pa[h], u, 1);
        }
        for (int j = begin; j < a; j++) {
            int u = ch[ins[j]];
            if (u >= query && old[u] != -1 && old[u] != parent[u]) {
                if (out >= capacity)
                    return -1;
                samples[out] = u - query;
                positions[out] = int(x);
                auto after = annotate(u, parent[u]);
                // In the receiving tree, can one population-enriched clade
                // enclose both parents? An absent predecessor gives no MRCA.
                int p = old[u], q = parent[u], depth = 0;
                for (int v = p; v >= 0; v = parent[v])
                    depth++;
                for (int v = q; v >= 0; v = parent[v])
                    depth--;
                for (; depth > 0; depth--)
                    p = parent[p];
                for (; depth < 0; depth++)
                    q = parent[q];
                while (p != q) {
                    p = parent[p];
                    q = parent[q];
                }
                Side common = p < 0 ? Side{-2, -2, -2} : annotate(u, p);
                for (int t = 0; t < 3; t++) {
                    sides[9 * out + 3 * t] = before[u][t];
                    sides[9 * out + 3 * t + 1] = after[t];
                    sides[9 * out + 3 * t + 2] = common[t];
                }
                out++;
            }
        }
        for (int j = begin; j < a; j++)
            old[ch[ins[j]]] = -1;
        // A sample with a gap in its path has no adjacent switch there.
        for (int j = end - 1; j >= 0 && right[rem[j]] == x; j--)
            old[ch[rem[j]]] = -1;
    }
    return out;
}
