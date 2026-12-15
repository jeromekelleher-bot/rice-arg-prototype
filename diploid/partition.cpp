// Minimum-change labelling of a marginal tree with observed marker haplotypes.
// Input samples must be leaves. Node IDs are mapped to postorder indices.
#include <algorithm>
#include <cstdint>
#include <vector>

extern "C" int partition(int n, int nodes, int m, const int *post, const int *parent,
                         const int *sample, const int *label, uint16_t *group) {
    std::vector<int> index(nodes, -1), state(m), component(m);
    std::vector<std::vector<int>> candidates(m);
    std::vector<int> count(n);
    for (int j = 0; j < m; ++j)
        index[post[j]] = j;
    for (int j = 0; j < n; ++j) {
        if (index[sample[j]] < 0)
            return -1;
        candidates[index[sample[j]]].push_back(label[j]);
    }
    // A child's optimal states each save one change if inherited.
    for (int j = 0; j < m; ++j) {
        auto &v = candidates[j];
        if (v.empty())
            return -1;
        int best = 0;
        for (int x : v)
            best = std::max(best, ++count[x]);
        int k = 0;
        for (int x : v) {
            if (count[x] == best)
                v[k++] = x;
            count[x] = 0;
        }
        v.resize(k);
        int p = parent[post[j]];
        if (p != -1) {
            auto &dst = candidates[index[p]];
            dst.insert(dst.end(), v.begin(), v.end());
        }
    }
    int next = 0;
    for (int j = m - 1; j >= 0; --j) {
        const auto &v = candidates[j];
        int p = parent[post[j]];
        if (p != -1 && std::find(v.begin(), v.end(), state[index[p]]) != v.end()) {
            state[j] = state[index[p]];
            component[j] = component[index[p]];
        } else {
            state[j] = v.front();
            component[j] = next++;
        }
    }
    // Compress IDs in sample order, ignoring any internal-only components.
    std::vector<int> used(next, -1);
    int size = 0;
    for (int j = 0; j < n; ++j) {
        int &id = used[component[index[sample[j]]]];
        if (id == -1)
            id = size++;
        group[j] = id;
    }
    return size;
}

// Sparse minor-allele counts per component. Only hidden sites are needed.
extern "C" int64_t counts(int n, int m, const uint16_t *group, const int64_t *offset,
                          const int *ids, int64_t *ends, uint16_t *pairs) {
    std::vector<uint16_t> freq(n), seen(n);
    int64_t out = 0;
    for (int t = 0; t < m; ++t) {
        int k = 0;
        for (int64_t j = offset[t]; j < offset[t + 1]; ++j) {
            int g = group[ids[j]];
            if (freq[g]++ == 0)
                seen[k++] = g;
        }
        for (int j = 0; j < k; ++j) {
            int g = seen[j];
            pairs[2 * out] = g;
            pairs[2 * out + 1] = freq[g];
            freq[g] = 0;
            ++out;
        }
        ends[t] = out;
    }
    return out;
}
