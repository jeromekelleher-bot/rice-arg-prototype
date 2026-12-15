// Piecewise constant refresh distributions on sample states. At a boundary
// the transition INTO the first new site uses the new distribution.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

extern "C" int weighted_rows(int n, int m, int k, int width, const int *knots, const int *region,
                        const int *panel, const int *ids, const int64_t *offset,
                        const int8_t *q, const double *x, double error, double background,
                        int hard, double *out, const int *bounds) {
    // Retain every 256th row, then replay each block before its reverse pass.
    // Block boundaries do not change the Markov chain.
    const int stride = 256;
    std::vector<double> checkpoints(size_t(n) * (1 + k / stride));
    std::vector<double> forward(size_t(n) * (stride + 1)), pi(n), right(n, 1), emission(n), product(n);
    int current = -1;
    auto set_pi = [&](int j) {
        if (current == region[j])
            return;
        current = region[j];
        std::fill(pi.begin(), pi.end(), background / n);
        int start = bounds ? bounds[current] : current * width;
        int stop = bounds ? bounds[current+1] : start + width;
        for (int i = start; i < stop; i++)
            pi[panel[i]] += (1 - background) / (stop - start);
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
    auto advance = [&](int t, double *f) {
        int j = knots[t];
        set_pi(j);
        observe(j);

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
        return 0;
    };
    for (int t = 0; t < k; t++) {
        int slot = t == 0 ? 0 : (t - 1) % stride + 1;
        double *f = forward.data() + size_t(slot) * n;
        if (advance(t, f))
            return 1;
        if (t % stride == 0) {
            std::copy_n(f, n, checkpoints.data() + size_t(t / stride) * n);
            if (t && t + 1 < k)
                std::copy_n(f, n, forward.data());
        }
    }
    int start = ((k - 2) / stride) * stride;
    for (int t = k - 1; t >= 0; t--) {
        if (t && t == start) {
            start -= stride;
            std::copy_n(checkpoints.data() + size_t(start / stride) * n, n, forward.data());
            for (int j = 1; j <= stride; j++)
                if (advance(start + j, forward.data() + size_t(j) * n))
                    return 1;
        }
        int r = knots[t];
        auto f = forward.data() + size_t(t - start) * n;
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

extern "C" int weighted(int n, int m, int k, int width, const int *knots, const int *region,
                        const int *panel, const int *ids, const int64_t *offset,
                        const int8_t *q, const double *x, double error, double background,
                        int hard, double *out) {
    return weighted_rows(n, m, k, width, knots, region, panel, ids, offset, q, x,
                         error, background, hard, out, nullptr);
}
