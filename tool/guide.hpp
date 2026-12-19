#pragma once
#include "data.hpp"

struct Reciprocal {
    float from_a, from_b;
};

inline vector<Reciprocal> rank_hits(const Proteome& db, const vector<Edge>& edges) {
    const auto& p = db.proteins;
    vector<int> start(p.size()+1);
    for (const Edge& e : edges) { ++start[e.a+1]; ++start[e.b+1]; }
    std::partial_sum(start.begin(), start.end(), start.begin());
    vector<int> cursor = start, incident(start.back());
    for (int i = 0; i < int(edges.size()); ++i) {
        incident[cursor[edges[i].a]++] = i;
        incident[cursor[edges[i].b]++] = i;
    }
    vector<Reciprocal> rank(edges.size());
    vector<float> best(db.species_count, 0.0f);
    for (int i = 0; i < int(p.size()); ++i) {
        for (int loc = start[i]; loc < start[i+1]; ++loc) {
            const auto& e = edges[incident[loc]];
            int s = p[e.a == i ? e.b : e.a].species;
            best[s] = std::max(best[s], e.similarity);
        }
        for (int loc = start[i]; loc < start[i+1]; ++loc) {
            int k = incident[loc];
            const auto& e = edges[k];
            bool from_a = (e.a == i);
            int s = p[from_a ? e.b : e.a].species;
            (from_a ? rank[k].from_a : rank[k].from_b) = e.similarity / best[s];
        }
        for (int loc = start[i]; loc < start[i+1]; ++loc) {
            const auto& e = edges[incident[loc]];
            best[p[e.a == i ? e.b : e.a].species] = 0.0f;
        }
    }
    return rank;
}

class GuideTree {
    struct Observation {
        int a, b;
        float sim;
    };
    vector<int> parent, depth;
    vector<vector<int>> ancestor;
    vector<float> level;

    int merge(int x, int y, float similarity) {
        int node = int(parent.size());
        parent[x] = parent[y] = node;
        parent.push_back(node);
        level.push_back(similarity);
        return node;
    }

    void average_linkage(int n, const vector<Observation>& medians) {
        vector<float> matrix(size_t(n)*n, 0);
        for (auto pair : medians)
            matrix[size_t(pair.a)*n + pair.b] = matrix[size_t(pair.b)*n + pair.a] = pair.sim;
        vector<int> count(n, 1), node(n), chain;
        std::iota(node.begin(), node.end(), 0);
        for (int active = n; active > 1;) {
            if (chain.empty()) {
                int i = 0;
                while (!count[i]) ++i;
                chain.push_back(i);
            }
            int a = chain.back();
            int prev = chain.size() >= 2 ? chain[chain.size()-2] : -1;
            int best = prev;
            const float* row = &matrix[size_t(a)*n];
            for (int b = 0; b < n; ++b)
                if (b != a && count[b] && (best < 0 || row[b] > row[best])) best = b;
            if (best != prev) {
                chain.push_back(best);
                continue;
            }
            int b = best;
            node[a] = merge(node[a], node[b], row[b]);
            float wa = count[a] / float(count[a]+count[b]);
            for (int k = 0; k < n; ++k) {
                if (k == a || k == b || !count[k]) continue;
                float sim = wa * row[k] + (1-wa) * matrix[size_t(b)*n + k];
                matrix[size_t(a)*n + k] = matrix[size_t(k)*n + a] = sim;
            }
            count[a] += count[b];
            count[b] = 0;
            chain.resize(chain.size()-2);
            --active;
        }
    }

    // Keep the guide sparse if there are too many genomes for a square matrix.
    void sparse_linkage(int n, vector<Observation>& medians) {
        std::sort(medians.begin(), medians.end(), [](auto a, auto b) {
            if (a.sim != b.sim) return a.sim > b.sim;
            if (a.a != b.a) return a.a < b.a;
            return a.b < b.b;
        });
        Partition parts(n);
        vector<int> node(n);
        std::iota(node.begin(), node.end(), 0);
        for (auto pair : medians) {
            int a = parts.find(pair.a), b = parts.find(pair.b);
            if (a == b) continue;
            parts.join(a, b);
            node[parts.find(a)] = merge(node[a], node[b], pair.sim);
        }
        vector<int> roots;
        for (int i = 0; i < n; ++i)
            if (parts.find(i) == i) roots.push_back(node[i]);
        while (roots.size() > 1) {
            vector<int> next;
            for (size_t i = 0; i < roots.size(); i += 2)
                next.push_back(i+1 < roots.size() ? merge(roots[i], roots[i+1], 0) : roots[i]);
            roots.swap(next);
        }
    }

public:
    GuideTree(const Proteome& db, const vector<Edge>& edges, const vector<Reciprocal>& rank)
        : parent(db.species_count), level(db.species_count, 1) {
        std::iota(parent.begin(), parent.end(), 0);
        vector<Observation> sample;
        for (size_t i = 0; i < edges.size(); ++i) {
            const Edge& e = edges[i];
            int a = db.proteins[e.a].species, b = db.proteins[e.b].species;
            if (a == b || std::min(rank[i].from_a, rank[i].from_b) < 1) continue;
            sample.push_back({std::min(a,b), std::max(a,b), e.similarity});
        }
        std::sort(sample.begin(), sample.end(), [](auto x, auto y) {
            if (x.a != y.a) return x.a < y.a;
            if (x.b != y.b) return x.b < y.b;
            return x.sim < y.sim;
        });
        vector<Observation> medians;
        for (size_t i = 0; i < sample.size();) {
            size_t j = i + 1;
            while (j < sample.size() && sample[i].a == sample[j].a && sample[i].b == sample[j].b) ++j;
            medians.push_back(sample[i + (j-i)/2]);
            i = j;
        }
        vector<Observation>().swap(sample);
        if (db.species_count <= 2048) average_linkage(db.species_count, medians);
        else sparse_linkage(db.species_count, medians);
        depth.resize(parent.size());
        int tallest = 0;
        for (int i = root()-1; i >= 0; --i) {
            depth[i] = 1 + depth[parent[i]];
            tallest = std::max(tallest, depth[i]);
        }
        ancestor.push_back(parent);
        for (int64_t step = 2; step <= tallest; step *= 2) {
            const auto& up = ancestor.back();
            vector<int> next(up.size());
            for (size_t i = 0; i < next.size(); ++i) next[i] = up[up[i]];
            ancestor.push_back(std::move(next));
        }
    }

    int root() const { return int(parent.size())-1; }
    vector<int> root_children(int species_count) const {
        vector<int> child(parent.size());
        for (int i = root()-1; i >= 0; --i) child[i] = parent[i] == root() ? i : child[parent[i]];
        child.resize(species_count);
        return child;
    }
    float similarity(int node) const { return level[node]; }
    int lca(int a, int b) const {
        if (depth[a] < depth[b]) std::swap(a,b);
        int diff = depth[a] - depth[b];
        for (int k = 0; diff; ++k, diff >>= 1)
            if (diff & 1) a = ancestor[k][a];
        if (a == b) return a;
        for (int k = int(ancestor.size())-1; k >= 0; --k)
            if (ancestor[k][a] != ancestor[k][b]) {
                a = ancestor[k][a];
                b = ancestor[k][b];
            }
        return parent[a];
    }
};
