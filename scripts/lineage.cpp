// Piecewise constant, nested clade averaging. Sample indices fit in uint16_t.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>

using Vec = std::vector<double>;
using Label = uint16_t;

extern "C" void partition(int n, int m, int nodes, const int *sample, const int *post,
                          const int *parent, int levels, const int *caps, Label *out) {
    // Reuse storage across trees. Only the nodes in postorder are active.
    static thread_local std::vector<int> size, label;
    size.resize(nodes);
    label.resize(nodes);
    for (int j = 0; j < m; ++j)
        size[post[j]] = 0;
    for (int i = 0; i < n; ++i)
        size[sample[i]] = 1;
    for (int j = 0; j < m; ++j) {
        int u = post[j], p = parent[u];
        if (p >= 0)
            size[p] += size[u];
    }
    for (int k = 0; k < levels; ++k) {
        int next = 0;
        for (int j = m - 1; j >= 0; --j) {
            int u = post[j], p = parent[u];
            if (size[u] > 0 && size[u] <= caps[k])
                label[u] = (p < 0 || size[p] > caps[k]) ? next++ : label[p];
        }
        for (int i = 0; i < n; ++i)
            *out++ = label[sample[i]];
    }
}

// Sufficient statistics for applying exp(d Q) at arbitrary d in a segment.
struct Means {
    int n, levels;
    const Label *groups = nullptr;
    int bins = 0;
    double mean;
    Vec value, count;
    Means(int n, int l) : n(n), levels(l), value(n * l), count(n) {}
    void build(const double *v, const Label *g) {
        mean = std::accumulate(v, v + n, 0.0) / n;
        if (levels == 1) {
            // Both halves adjacent to a marker share a partition. Clear and
            // divide only its populated range, reusing counts on the second half.
            if (groups != g) {
                groups = g;
                bins = 1 + *std::max_element(g, g + n);
                std::fill_n(count.data(), bins, 0.);
                for (int i = 0; i < n; ++i)
                    count[g[i]] += 1;
            }
            auto *s = value.data();
            std::fill_n(s, bins, 0.);
            for (int i = 0; i < n; ++i)
                s[g[i]] += v[i];
            for (int i = 0; i < bins; ++i)
                s[i] /= std::max(1., count[i]);
            return;
        }
        groups = g;
        for (int k = 0; k < levels; ++k, g += n) {
            double *s = value.data() + k * n;
            std::fill(s, s + n, 0);
            std::fill(count.begin(), count.end(), 0);
            for (int i = 0; i < n; ++i) {
                s[g[i]] += v[i];
                count[g[i]] += 1;
            }
            for (int i = 0; i < n; ++i)
                s[i] /= std::max(1., count[i]);
        }
    }
};

// The coarsest refresh that occurred determines the averaging operator.
struct Coeff {
    double stay, global, local[5];
    Coeff(double d, double g, double l, int levels) {
        double p = std::exp(-g * d);
        global = 1 - p;
        if (levels) {
            double a = std::exp(-l * d / levels);
            for (int k = levels - 1; k >= 0; --k) {
                local[k] = p * (1 - a);
                p *= a;
            }
        }
        stay = p;
    }
    inline double at(int i, const double *v, const Means &m) const {
        double y = stay * v[i] + global * m.mean;
        for (int k = 0; k < m.levels; ++k) {
            int off = k * m.n;
            y += local[k] * m.value[off + m.groups[off + i]];
        }
        return y;
    }
    void apply(int n, const double *v, const Means &m, double *out) const {
        if (m.levels == 1) {
            const double c = global * m.mean;
            for (int i = 0; i < n; ++i)
                out[i] = stay * v[i] + c + local[0] * m.value[m.groups[i]];
            return;
        }
        for (int i = 0; i < n; ++i)
            out[i] = at(i, v, m);
    }
};

extern "C" void lineage(int n, int segments, int levels, int block, const int *ids,
                        const int64_t *offsets, const int8_t *q, const double *x,
                        const double *edges, const int *starts, const int *rows,
                        const Label *groups, double g, double l, double mu, double *out) {
    Vec f(n, 1), b(n, 1), tmp(n);
    Vec checkpoint(size_t((segments + block - 1) / block) * n);
    Vec replay(size_t(block) * n);
    Means left(n, levels), right(n, levels);
    std::vector<Vec> saved(block);
    Vec saved_mean(block);
    auto emit = [&](double *v, int j) {
        if (starts[j] == starts[j + 1] || q[starts[j]] < 0)
            return;
        int s = starts[j];
        double ratio = q[s] ? (1 - mu) / mu : mu / (1 - mu);
        for (int64_t a = offsets[s]; a < offsets[s + 1]; ++a)
            v[ids[a]] *= ratio;
        double scale = n / std::accumulate(v, v + n, 0.0);
        for (int i = 0; i < n; ++i)
            v[i] *= scale;
    };
    auto labels = [&](int j) { return groups + size_t(rows[j]) * n * levels; };
    auto advance = [&](int j, double *save) {
        emit(f.data(), j);
        if (save)
            std::copy(f.begin(), f.end(), save);
        left.build(f.data(), labels(j));
        if (save && levels == 1) {
            saved_mean[j % block] = left.mean;
            saved[j % block].assign(left.value.begin(), left.value.begin() + left.bins);
        }
        Coeff(edges[j + 1] - edges[j], g, l, levels).apply(n, f.data(), left, f.data());
    };
    for (int j = 0; j < segments; ++j) {
        if (j % block == 0)
            std::copy(f.begin(), f.end(), checkpoint.data() + size_t(j / block) * n);
        if (j / block == (segments - 1) / block)
            break;
        advance(j, nullptr);
    }
    for (int end = segments; end > 0;) {
        int start = (end - 1) / block * block;
        std::copy_n(checkpoint.data() + size_t(start / block) * n, n, f.data());
        for (int j = start; j < end; ++j)
            advance(j, replay.data() + size_t(j - start) * n);
        for (int j = end - 1; j >= start; --j) {
            const double *v = replay.data() + size_t(j - start) * n;
            auto lab = labels(j);
            right.build(b.data(), lab);
            Coeff(edges[j + 1] - edges[j], g, l, levels)
                .apply(n, b.data(), right, tmp.data());
            if (starts[j] < starts[j + 1]) {
                if (levels == 1) {
                    left.groups = lab;
                    left.mean = saved_mean[j % block];
                    const auto &s = saved[j % block];
                    std::copy(s.begin(), s.end(), left.value.begin());
                } else {
                    left.build(v, lab);
                }
                double z = std::inner_product(v, v + n, tmp.data(), 0.);
                for (int s = starts[j]; s < starts[j + 1]; ++s) {
                    Coeff a(x[s] - edges[j], g, l, levels),
                        c(edges[j + 1] - x[s], g, l, levels);
                    double sum = 0;
                    if (levels == 1) {
                        double f0 = a.global * left.mean, b0 = c.global * right.mean;
                        for (int64_t h = offsets[s]; h < offsets[s + 1]; ++h) {
                            int i = ids[h], k = lab[i];
                            double fi = a.stay * v[i] + f0 + a.local[0] * left.value[k];
                            double bi = c.stay * b[i] + b0 + c.local[0] * right.value[k];
                            sum += fi * bi;
                        }
                    } else
                        for (int64_t h = offsets[s]; h < offsets[s + 1]; ++h) {
                            int i = ids[h];
                            sum += a.at(i, v, left) * c.at(i, b.data(), right);
                        }
                    out[s] = sum / z;
                }
            }
            b.swap(tmp);
            emit(b.data(), j);
        }
        // The restored forward means don't carry their counts.
        left.groups = nullptr;
        end = start;
    }
}
