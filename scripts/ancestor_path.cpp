// Viterbi on the active nodes of the tsinfer ancestor checkpoint.
// Each packed tree is a preorder of ancestor IDs. At a clade start, the
// length tells us how many consecutive nodes form one refresh group.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

constexpr unsigned BITS = 22;
constexpr unsigned NODE = (1u << BITS) - 1;
constexpr unsigned ENTER = 1u << 31;
constexpr double NEG = -std::numeric_limits<double>::infinity();

extern "C" int pack(int tree, int n, int cap, const int *order, const int *parent, int *last,
                    int *rank, int *sizes, uint32_t *packed) {
    for (int i = 0; i < n; ++i) {
        int u = order[i];
        sizes[u] = 1;
        rank[u] = i;
        packed[i] = u | (last[u] != tree - 1 ? ENTER : 0);
        last[u] = tree;
    }
    for (int i = n - 1; i > 0; --i) {
        int u = order[i];
        if (parent[u] < 0)
            return -1;
        sizes[parent[u]] += sizes[u];
    }
    int groups = 0;
    for (int i = 0; i < n;) {
        int len = sizes[order[i]];
        if (len > cap)
            len = 1;
        packed[i] |= (len - 1) << BITS;
        i += len;
        groups++;
    }
    return groups;
}

struct Link {
    int prev, end, node;
};
struct State {
    double value;
    int link;
    int node;
};

extern "C" int ancestor_viterbi(int nodes, int sites, int cap, const uint32_t *packed,
                                const int64_t *offset, const int *count, const int *left,
                                const int *right, const int8_t *q, const double *r, double g,
                                double l, double mu, int *path, double *score, int *links) {
    std::vector<State> values(nodes, {NEG, -1, -1});
    std::vector<Link> trail;
    std::vector<double> local(cap + 1), stay(cap + 1);
    State best{NEG, -1, -1};
    double mismatch = std::log(mu / (1 - mu));
    for (int j = 0; j < sites; ++j) {
        auto row = packed + offset[j];
        bool new_tree = j == 0 || offset[j] != offset[j - 1];
        double d = std::log1p(-r[j]);
        double global = -std::expm1(g * d) / nodes;
        double within = std::exp(g * d) * -std::expm1(l * d);
        double no_refresh = std::exp((g + l) * d);
        for (int k = 1; k <= cap; ++k) {
            local[k] = std::log(global + within / k);
            stay[k] = std::log(global + within / k + no_refresh);
        }
        State jump = best;
        jump.value += std::log(global);
        int shared = -1;
        State next{NEG, -1, -1};
        for (int i = 0; i < count[j];) {
            int k = 1 + ((row[i] & ~ENTER) >> BITS);
            State leader{NEG, -1, -1};
            for (int t = i; t < i + k; ++t) {
                auto &v = values[row[t] & NODE];
                if (new_tree && (row[t] & ENTER))
                    v.value = NEG;
                if (v.value > leader.value)
                    leader = v;
            }
            leader.value += local[k];
            bool near = leader.value > jump.value;
            State prev = near ? leader : jump;
            int local_link = -1;
            int &link = near ? local_link : shared;
            for (int t = i; t < i + k; ++t) {
                int u = row[t] & NODE;
                State &v = values[u];
                v.node = u;
                if (j == 0)
                    v.value = 0;
                else {
                    v.value += stay[k];
                    if (prev.value > v.value) {
                        if (link == -1) {
                            link = int(trail.size());
                            trail.push_back({prev.link, j, prev.node});
                        }
                        v.link = link;
                        v.value = prev.value;
                    }
                }
                if (q[j] >= 0 && q[j] != int(left[j] <= t && t < right[j]))
                    v.value += mismatch;
                if (v.value > next.value)
                    next = v;
            }
            i += k;
        }
        best = next;
        if (trail.size() > 50000000)
            return -2;
    }
    if (!std::isfinite(best.value))
        return -1;
    *score = best.value;
    *links = int(trail.size());
    int end = sites;
    while (best.link != -1) {
        Link a = trail[best.link];
        std::fill(path + a.end, path + end, best.node);
        best.node = a.node;
        best.link = a.prev;
        end = a.end;
    }
    std::fill(path, path + end, best.node);
    return 0;
}

// Score the state path at each site, before recording sample mutations.
// 'same' is -1 if the predecessor is no longer available on entry.
extern "C" int describe(int nodes, int sites, int m, const uint32_t *packed,
                        const int64_t *offset, const int *count, const int *left,
                        const int *right, const int *paths, int8_t *alleles, int8_t *same,
                        int16_t *sizes) {
    std::vector<int> rank(nodes), group(nodes), seen(nodes, -1), width(nodes);
    int tree = -1;
    for (int j = 0; j < sites; ++j) {
        auto row = packed + offset[j];
        if (j == 0 || offset[j] != offset[j - 1]) {
            tree++;
            for (int i = 0; i < count[j];) {
                int k = 1 + ((row[i] & ~ENTER) >> BITS);
                for (int t = i; t < i + k; t++) {
                    int u = row[t] & NODE;
                    seen[u] = tree;
                    rank[u] = t;
                    group[u] = i;
                    width[u] = k;
                }
                i += k;
            }
        }
        for (int p = 0; p < m; p++) {
            int h = p * sites + j;
            int u = paths[h];
            if (u < 0 || u >= nodes || seen[u] != tree)
                return -1;
            alleles[h] = left[j] <= rank[u] && rank[u] < right[j];
            sizes[h] = width[u];
            int old = paths[h - (j > 0)];
            same[h] = seen[old] != tree ? -1 : group[u] == group[old];
        }
    }
    return 0;
}
