// Active-node counts and unions of inherited values on changing forests.
#include <algorithm>
#include <cstdint>
#include <set>
#include <vector>

struct Forest {
    std::vector<int> parent, size, index;
    std::set<int> roots;
    int incoming = 0, outgoing = 0;
    Forest(int n) : parent(n, -1), size(n, 1), index(n, -1) {}

    void edge(int p, int c, bool insert) {
        if (insert) {
            if (size[c] > 1)
                roots.erase(c);
            if (parent[p] < 0 && size[p] == 1)
                roots.insert(p);
        }
        parent[c] = insert ? p : -1;
        const int change = insert ? size[c] : -size[c];
        for (int u = p; u >= 0; u = parent[u])
            size[u] += change;
        if (!insert) {
            if (size[c] > 1)
                roots.insert(c);
            if (parent[p] < 0 && size[p] == 1)
                roots.erase(p);
        }
    }

    bool active(int u) const { return parent[u] >= 0 || size[u] > 1; }
};

extern "C" Forest *create_forest(int n) { return new Forest(n); }
extern "C" void destroy_forest(Forest *f) { delete f; }

// Process all intervening breakpoints, including trees with no sites.
extern "C" int advance_forest(Forest *f, double x, int m, const double *left,
                              const double *right, const int *p, const int *c,
                              const int *ins, const int *rem) {
    while (f->incoming < m || f->outgoing < m) {
        bool remove =
            f->incoming == m ||
            (f->outgoing < m && right[rem[f->outgoing]] <= left[ins[f->incoming]]);
        int e = remove ? rem[f->outgoing] : ins[f->incoming];
        if ((remove ? right[e] : left[e]) > x)
            break;
        f->edge(p[e], c[e], !remove);
        if (remove)
            f->outgoing++;
        else
            f->incoming++;
    }
    return f->roots.size();
}

// The union is a smaller forest. Each marked node owns its full subtree
// minus the subtrees of its closest marked descendants (itself included).
extern "C" int overlay(Forest *f, int m, const int *marks, int *nodes, int *above,
                       int *mass, int *mapping) {
    int k = 0;
    for (int u : f->roots) {
        f->index[u] = k;
        nodes[k++] = u;
    }
    for (int i = 0; i < m; i++) {
        int u = marks[i];
        if (!f->active(u)) {
            mapping[i] = -1;
            continue;
        }
        if (f->index[u] == -1) {
            f->index[u] = k;
            nodes[k++] = u;
        }
        mapping[i] = f->index[u];
    }
    for (int i = 0; i < k; i++)
        mass[i] = f->size[nodes[i]];
    for (int i = 0; i < k; i++) {
        int p = f->parent[nodes[i]];
        while (p >= 0 && f->index[p] < 0)
            p = f->parent[p];
        above[i] = p < 0 ? -1 : f->index[p];
        if (p >= 0)
            mass[above[i]] -= f->size[nodes[i]];
    }
    for (int i = 0; i < k; i++)
        f->index[nodes[i]] = -1;
    return k;
}

// Labels can be in arbitrary order. Fill each missing entry once.
extern "C" void inherit(int k, int width, const int *above, double *values,
                        const double *defaults) {
    for (int j = 0; j < width; j++) {
        double *v = values + k * j;
        for (int i = 0; i < k; i++) {
            int p = i;
            while (p >= 0 && v[p] < 0)
                p = above[p];
            double x = p < 0 ? defaults[j] : v[p];
            for (int u = i; u != p; u = above[u])
                v[u] = x;
        }
    }
}
