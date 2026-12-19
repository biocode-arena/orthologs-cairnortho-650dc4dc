#pragma once
#include "guide.hpp"

struct ClusterHit {
    int a, b;
    float value;
};

inline bool by_group_pair(ClusterHit x, ClusterHit y) {
    return x.a < y.a || (x.a == y.a && x.b < y.b);
}
inline bool by_strength(ClusterHit x, ClusterHit y) {
    return x.value != y.value ? x.value > y.value : by_group_pair(x,y);
}

struct Clusters {
    Partition sets;
    vector<int> span, size;
    const GuideTree& tree;

    Clusters(const Proteome& db, const GuideTree& guide)
        : sets(db.proteins.size()), size(db.proteins.size(), 1), tree(guide) {
        for (const auto& p : db.proteins) span.push_back(p.species);
    }
    void join(int a, int b) {
        a = sets.find(a); b = sets.find(b);
        if (a == b) return;
        int clade = tree.lca(span[a], span[b]);
        int count = size[a] + size[b];
        sets.join(a,b);
        int merged = sets.find(a);
        size[merged] = count;
        span[merged] = clade;
    }
};

inline void backbone(const Proteome& db, const vector<Edge>& edges, const vector<Reciprocal>& rank,
                     Clusters& groups) {
    const auto& tree = groups.tree;
    vector<vector<int>> at_node(tree.root()+1);
    for (int i = 0; i < int(edges.size()); ++i) {
        const Edge& e = edges[i];
        int a = db.proteins[e.a].species, b = db.proteins[e.b].species;
        if (a != b) at_node[tree.lca(a,b)].push_back(i);
    }
    vector<int> taken(db.proteins.size(), -1);
    vector<float> best(db.proteins.size());
    vector<ClusterHit> observations, links;
    for (int node = db.species_count; node <= tree.root(); ++node) {
        observations.clear(); links.clear();
        for (int i : at_node[node]) {
            const Edge& e = edges[i];
            int a = groups.sets.find(e.a), b = groups.sets.find(e.b);
            float r = std::min(rank[i].from_a, rank[i].from_b);
            observations.push_back({std::min(a,b), std::max(a,b), e.similarity * (0.50f + 0.50f*r)});
        }
        std::sort(observations.begin(), observations.end(), by_group_pair);
        for (size_t i = 0; i < observations.size();) {
            int a = observations[i].a, b = observations[i].b;
            size_t j = i;
            double sum = 0;
            float peak = 0;
            while (j < observations.size() && observations[j].a == a && observations[j].b == b) {
                peak = std::max(peak, observations[j].value);
                sum += observations[j++].value;
            }
            double possible = double(groups.size[a]) * groups.size[b];
            float value = 0.5 * peak + 0.5 * sum / possible;
            links.push_back({a, b, value});
            best[a] = best[b] = 0;
            i = j;
        }
        for (auto l : links) {
            best[l.a] = std::max(best[l.a], l.value);
            best[l.b] = std::max(best[l.b], l.value);
        }
        for (auto& l : links) {
            float r = l.value / std::max(best[l.a], best[l.b]);
            l.value = r < 0.55f ? 0.0f : l.value * std::sqrt(r);
        }
        std::sort(links.begin(), links.end(), by_strength);
        for (auto l : links) {
            if (l.value <= 0) break;
            if (taken[l.a] == node || taken[l.b] == node) continue;
            groups.join(l.a, l.b);
            taken[l.a] = taken[l.b] = node;
        }
    }
}

struct Recruitment {
    int a, b;
    float strength;
    bool separate_duplications;
};

struct CopyVote {
    float peak = 0, outside_peak = 0;
    double sum = 0;
    int outgroup = -1;
    bool multiple_outgroups = false, reciprocal = false;

    void add(bool outside, int species, float sim, float ratio, float reverse, bool close) {
        bool directed = outside && ratio >= 0.82f;
        if (!directed && !close) return;
        float value = sim * (outside ? 0.65f + 0.35f*ratio : 0.72f);
        peak = std::max(peak,value);
        sum += value;
        if (directed) {
            if (outgroup < 0) outgroup = species;
            else if (outgroup != species) multiple_outgroups = true;
            outside_peak = std::max(outside_peak,sim);
            reciprocal = reciprocal || reverse >= 0.82f;
        }
    }

    float support(double possible, float reference, float same_genome) const {
        // A lone asymmetric outgroup hit can be an old paralog whose ortholog
        // was lost. Weak hits need corroboration across genomes or a closer copy.
        if (peak < 0.53f*reference && !multiple_outgroups && !reciprocal &&
            same_genome < std::max(0.12f, 1.3f*outside_peak)) return 0;
        return 0.58*peak + 0.42*sum/possible;
    }
};

inline void add_copies(const Proteome& db, const vector<Edge>& edges, const vector<Reciprocal>& rank,
                       Clusters& groups) {
    const auto& tree = groups.tree;
    const int root = tree.root(), n = db.proteins.size();
    const auto side = tree.root_children(db.species_count);
    vector<int> label(n), left(n), root_matches(n);
    for (int i = 0; i < n; ++i) {
        label[i] = groups.sets.find(i);
        left[label[i]] += side[db.proteins[i].species] == side[0];
    }
    struct Between { int a, b, index; };
    vector<Between> between;
    vector<float> root_strength(n);
    vector<double> gene_distance(n,1), guide_distance(n,1);
    for (int i = 0; i < int(edges.size()); ++i) {
        const auto& e = edges[i];
        int a = label[e.a], b = label[e.b];
        if (a != b) {
            between.push_back({std::min(a,b),std::max(a,b),i});
            continue;
        }
        int sa = db.proteins[e.a].species, sb = db.proteins[e.b].species;
        if (sa == sb) continue;
        int node = tree.lca(sa,sb);
        if (node == root) {
            root_strength[a] += e.similarity;
            ++root_matches[a];
        }
        gene_distance[a] -= std::log(std::clamp(e.similarity,0.03f,1.0f));
        guide_distance[a] -= std::log(std::clamp(tree.similarity(node),0.03f,1.0f));
    }
    for (int i = 0; i < n; ++i) {
        if (root_matches[i]) root_strength[i] /= root_matches[i];
        else {
            double rate = std::clamp(gene_distance[i]/guide_distance[i], 0.45, 1.8);
            root_strength[i] = std::max(0.16, std::pow(std::max(0.20f,tree.similarity(root)), rate));
        }
    }
    std::sort(between.begin(), between.end(), [](Between x, Between y) {
        if (x.a != y.a) return x.a < y.a;
        if (x.b != y.b) return x.b < y.b;
        return x.index < y.index;
    });
    vector<Recruitment> links;
    vector<float> best(n);
    vector<int> choice(n,-1);
    for (size_t at = 0; at < between.size();) {
        int a = between[at].a, b = between[at].b;
        bool across_root = groups.span[a] == root && groups.span[b] == root;
        float reference = std::sqrt(root_strength[a] * root_strength[b]);
        double possible = double(groups.size[a]) * groups.size[b];

        CopyVote vote_a, vote_b;
        float same_genome = 0;
        double within[2]{}, alternates = 0;
        int copies[2]{};
        do {
            int i = between[at++].index;
            const auto& e = edges[i];
            bool forward = (label[e.a] == a);
            int sa = db.proteins[forward ? e.a : e.b].species;
            int sb = db.proteins[forward ? e.b : e.a].species;
            float ra = forward ? rank[i].from_a : rank[i].from_b;
            float rb = forward ? rank[i].from_b : rank[i].from_a;
            if (across_root) {
                if (sa == sb) {
                    int k = side[sa] == side[0];
                    within[k] += e.similarity;
                    ++copies[k];
                } else if (side[sa] != side[sb]) alternates += e.similarity;
            } else {
                // For each copy, look for its own best hit outside the smallest
                // clade that contains it. Alternatively, its distance to a second
                // copy can be shorter than the family's inferred root distance.
                bool out_a = tree.lca(groups.span[a],sb) != groups.span[a];
                bool out_b = tree.lca(groups.span[b],sa) != groups.span[b];
                bool close = e.similarity >= 0.86f * reference;
                if (sa == sb) same_genome = std::max(same_genome,e.similarity);
                if (groups.span[a] != root) vote_a.add(out_a,sb,e.similarity,ra,rb,close);
                if (groups.span[b] != root) vote_b.add(out_b,sa,e.similarity,rb,ra,close);
            }
        } while (at < between.size() && between[at].a == a && between[at].b == b);

        if (across_root) {
            // Two root-spanning groups can also arise from independent expansions
            // in the two daughters. Test the two possible distance sums on a log
            // scale, requiring support for the alternative pairings across the root.
            if (!copies[0] || !copies[1]) continue;
            double w0 = within[0]/copies[0], w1 = within[1]/copies[1];
            double alternatives = double(left[a])*(groups.size[b]-left[b]) +
                                  double(left[b])*(groups.size[a]-left[a]);
            if (w0*w1 < 1.35*reference*reference || std::min(w0,w1) < 0.95*reference ||
                alternates < 0.77*reference*alternatives) continue;
            links.push_back({a,b,float(std::sqrt(w0*w1)),true});
            continue;
        }
        float score_a = vote_a.support(possible,reference,same_genome);
        float score_b = vote_b.support(possible,reference,same_genome);
        if (!(score_a > 0 || score_b > 0)) continue;
        links.push_back({a,b,std::max(score_a,score_b),false});
        if (score_a > best[a]) { best[a] = score_a; choice[a] = b; }
        if (score_b > best[b]) { best[b] = score_b; choice[b] = a; }
    }
    std::sort(links.begin(), links.end(), [](const Recruitment& x, const Recruitment& y) {
        if (x.strength != y.strength) return x.strength > y.strength;
        if (x.a != y.a) return x.a < y.a;
        return x.b < y.b;
    });
    for (const auto& l : links) {
        int a = groups.sets.find(l.a), b = groups.sets.find(l.b);
        if (a == b) continue;
        if (!l.separate_duplications) {
            if (choice[l.a] != l.b && choice[l.b] != l.a) continue;
            if (groups.span[a] == root && groups.span[b] == root) continue;
        }
        groups.join(a,b);
    }
}

inline Partition group(const Proteome& db, const vector<Edge>& edges, vector<char>* restricted = nullptr) {
    if (db.species_count < 2) return Partition(db.proteins.size());
    auto rank = rank_hits(db, edges);
    GuideTree tree(db, edges, rank);
    Clusters groups(db, tree);
    backbone(db, edges, rank, groups);
    add_copies(db, edges, rank, groups);
    if (restricted) {
        restricted->resize(db.proteins.size());
        for (int i = 0; i < int(restricted->size()); ++i)
            (*restricted)[i] = groups.span[groups.sets.find(i)] != tree.root();
    }
    return std::move(groups.sets);
}
