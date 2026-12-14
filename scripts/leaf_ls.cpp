// Sample-only Li-Stephens posterior. Use symmetry to filter independently
// from both ends. Store forward messages only at observed markers.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

extern "C" void leaf(int n, int m, int k, const int *typed, const int *ids,
                     const int64_t *offset, const int8_t *query, const double *x,
                     double error, double *out, double *linear, double *pruned) {
    std::vector<double> forward(size_t(n) * (k + 1), 1), right(n, 1), product(n);
    std::vector<double> emission(n);
    std::vector<double> left_kept(n), right_kept(n);
    // Messages have mean one. A switch therefore replaces a weight by 1.
    auto update = [&](const double *src, double *dest, int j, double stay) {
        double base = query[j] ? error : 1 - error;
        std::fill(emission.begin(), emission.end(), base);
        for (auto a = offset[j]; a < offset[j + 1]; a++)
            emission[ids[a]] = 1 - base;
        double total = 0;
        for (int i = 0; i < n; ++i) {
            dest[i] = (stay * src[i] + (1 - stay)) * emission[i];
            total += dest[i];
        }
        for (int i = 0; i < n; ++i)
            dest[i] *= n / total;
    };
    for (int t = 0; t < k; t++) {
        double *f = forward.data() + size_t(t) * n;
        update(f, f + n, typed[t], t == 0 ? 0 : exp(x[typed[t - 1]] - x[typed[t]]));
    }
    for (int t = k; t >= 0; t--) {
        int l = t ? typed[t - 1] : 0, r = t < k ? typed[t] : m - 1;
        const double *f = forward.data() + size_t(t) * n;
        double sum = 0;
        for (int i = 0; i < n; ++i)
            sum += (product[i] = f[i] * right[i]);
        double norm = n + exp(x[l] - x[r]) * (sum - n);
        // Optional approximation: linearly interpolate marker posteriors,
        // with or without discarding states weak at both ends.
        double left_sum = 0, right_sum = 0, stay = exp(x[l] - x[r]);
        if (linear) {
            for (int i = 0; i < n; ++i) {
                double a = stay * product[i] + (1 - stay) * f[i];
                double b = stay * product[i] + (1 - stay) * right[i];
                if (t == 0)
                    a = b;
                if (t == k)
                    b = a;
                if (std::max(a, b) <= 0.9999 * norm / n)
                    a = b = 0;
                left_sum += (left_kept[i] = a);
                right_sum += (right_kept[i] = b);
            }
        }
        for (int j = l; j < (t == k ? m : r); j++) {
            double a = exp(x[l] - x[j]), b = exp(x[j] - x[r]);
            double u = 0, v = 0, w = 0;
            for (auto h = offset[j]; h < offset[j + 1]; h++) {
                int i = ids[h];
                u += f[i];
                v += right[i];
                w += product[i];
            }
            out[j] = (a * b * w + a * (1 - b) * u + (1 - a) * b * v +
                      (1 - a) * (1 - b) * (offset[j + 1] - offset[j])) /
                     norm;
            if (linear) {
                double z = t == 0 ? 1 : (t == k ? 0 : (x[j] - x[l]) / (x[r] - x[l]));
                linear[j] = (stay * w + (1 - stay) * ((1 - z) * u + z * v)) / norm;
                double left_mass = 0, right_mass = 0;
                for (auto h = offset[j]; h < offset[j + 1]; h++) {
                    left_mass += left_kept[ids[h]];
                    right_mass += right_kept[ids[h]];
                }
                pruned[j] = ((1 - z) * left_mass + z * right_mass) /
                            ((1 - z) * left_sum + z * right_sum);
            }
        }
        if (t)
            update(right.data(), right.data(), l, exp(x[l] - x[r]));
    }
}

// Compact the carrier lists for a query-specific subset.
extern "C" void subset(int m, const int *lookup, const int *ids, const int64_t *offset,
                       int *out, int64_t *ends) {
    int64_t count = 0;
    ends[0] = 0;
    for (int j = 0; j < m; j++) {
        for (auto i = offset[j]; i < offset[j + 1]; i++) {
            int id = lookup[ids[i]];
            if (id >= 0)
                out[count++] = id;
        }
        ends[j + 1] = count;
    }
}
