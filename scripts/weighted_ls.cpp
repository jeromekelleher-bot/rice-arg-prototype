// Piecewise constant refresh distributions on sample states. At a boundary
// the transition INTO the first new site uses the new distribution.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

extern "C" int weighted(int n, int m, int k, int width, const int *knots, const int *region,
                        const int *panel, const int *ids, const int64_t *offset,
                        const int8_t *q, const double *x, double error, double background,
                        int hard, double *out) {
    std::vector<double> forward(size_t(n) * k), pi(n), right(n, 1), emission(n), product(n);
    int current = -1;
    auto set_pi = [&](int j) {
        if (current == region[j])
            return;
        current = region[j];
        std::fill(pi.begin(), pi.end(), background / n);
        for (int i = 0; i < width; i++)
            pi[panel[current * width + i]] += (1 - background) / width;
    };
    auto observe = [&](int j) {
        if (q[j] < 0)
            return;
        double base = q[j] ? error : 1 - error;
        std::fill(emission.begin(), emission.end(), base);
        for (auto h = offset[j]; h < offset[j + 1]; h++)
            emission[ids[h]] = 1 - base;
    };
    // Pre- and post-boundary sites are both knots. All other stretches
    // collapse exactly because repeated refreshes have the same distribution.
    for (int t = 0; t < k; t++) {
        int j = knots[t];
        set_pi(j);
        observe(j);
        double *f = forward.data() + size_t(t) * n;
        if (t == 0)
            std::copy(pi.begin(), pi.end(), f);
        else {
            auto prev = f - n;
            double stay = exp(x[knots[t - 1]] - x[j]), refresh = 1 - stay;
            if (hard && region[j] != region[knots[t - 1]]) {
                for (int i = 0; i < n; i++)
                    if (pi[i] == 0)
                        refresh += stay * prev[i];
                for (int i = 0; i < n; i++)
                    f[i] = pi[i] == 0 ? 0 : stay * prev[i] + refresh * pi[i];
            } else {
                for (int i = 0; i < n; i++)
                    f[i] = stay * prev[i] + refresh * pi[i];
            }
        }
        if (q[j] >= 0) {
            double total = 0;
            for (int i = 0; i < n; i++)
                total += (f[i] *= emission[i]);
            if (!(total > 0))
                return 1;
            for (int i = 0; i < n; i++)
                f[i] /= total;
        }
    }
    for (int t = k - 1; t >= 0; t--) {
        int r = knots[t];
        auto f = forward.data() + size_t(t) * n;
        double norm = 0, alt = 0;
        for (int i = 0; i < n; i++)
            norm += f[i] * right[i];
        for (auto h = offset[r]; h < offset[r + 1]; h++)
            alt += f[ids[h]] * right[ids[h]];
        out[r] = alt / norm;
        if (!t)
            break;
        int l = knots[t - 1];
        set_pi(r);
        if (q[r] >= 0) {
            observe(r);
            for (int i = 0; i < n; i++)
                right[i] *= emission[i];
        }
        double mean = 0;
        for (int i = 0; i < n; i++)
            mean += pi[i] * right[i];
        double stay = exp(x[l] - x[r]);
        auto prev = f - n;
        if (l + 1 < r) {
            double dot = 0;
            for (int i = 0; i < n; i++)
                dot += (product[i] = prev[i] * right[i]);
            double denom = stay * dot + (1 - stay) * mean;
            for (int j = l + 1; j < r; j++) {
                double a = exp(x[l] - x[j]), b = exp(x[j] - x[r]);
                double u = 0, v = 0, w = 0, z = 0;
                for (auto h = offset[j]; h < offset[j + 1]; h++) {
                    int i = ids[h];
                    u += product[i];
                    v += prev[i];
                    w += pi[i] * right[i];
                    z += pi[i];
                }
                out[j] = (stay * u + a * (1 - b) * mean * v + (1 - a) * b * w +
                          (1 - a) * (1 - b) * mean * z) /
                         denom;
            }
        }
        // Adjoint transition. A state forced out has no stay term.
        bool change = hard && region[l] != region[r];
        double scale = 0;
        for (int i = 0; i < n; i++) {
            right[i] = (change && pi[i] == 0) ? mean : stay * right[i] + (1 - stay) * mean;
            scale = std::max(scale, right[i]);
        }
        if (!(scale > 0))
            return 2;
        for (int i = 0; i < n; i++)
            right[i] /= scale;
    }
    return 0;
}
