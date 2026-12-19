#pragma once
#include "search.hpp"

inline vector<Edge> recover(const Proteome& db, const Chemistry& chem, int threads, Partition& groups,
                            const vector<Edge>& edges, const vector<char>& restricted) {
    const auto& p = db.proteins;
    int n = p.size();
    vector<int> label(n), size(n), center(n,-1), other(n,-1);
    vector<float> centrality(n), to_center(n), diversity(n);
    for (int i = 0; i < n; ++i) { label[i] = groups.find(i); ++size[label[i]]; }
    for (auto e : edges) {
        if (label[e.a] == label[e.b]) {
            centrality[e.a] += e.similarity;
            centrality[e.b] += e.similarity;
        }
    }
    for (int i = 0; i < n; ++i) {
        int& c = center[label[i]];
        if (c < 0 || centrality[i] > centrality[c]) c = i;
    }
    for (auto e : edges) {
        if (label[e.a] != label[e.b]) continue;
        if (center[label[e.a]] == e.a) to_center[e.b] = e.similarity;
        if (center[label[e.b]] == e.b) to_center[e.a] = e.similarity;
    }
    for (int i = 0; i < n; ++i) {
        int g = label[i], c = center[g];
        if (i == c || p[i].species == p[c].species || to_center[i] > 0.92f) continue;
        diversity[i] = (1 - to_center[i]) * (0.25f + centrality[i]) *
                       std::min(1.0f, p[i].length() / float(std::max(1, p[c].length())));
        if (other[g] < 0 || diversity[i] > diversity[other[g]]) other[g] = i;
    }

    vector<int> targets, queries;
    int64_t target_residues = 0, query_residues = 0, singleton_residues = 0;
    int max_length = 0, max_db_length = 0;
    for (const auto& seq : p) max_db_length = std::max(max_db_length, seq.length());
    for (int i = 0; i < n; ++i) {
        int g = label[i];
        if ((!p[i].length()) || (i != center[g] && i != other[g])) continue;
        targets.push_back(i);
        target_residues += std::max(12,p[i].length());
        max_length = std::max(max_length, p[i].length());
        if (restricted[i]) {
            queries.push_back(i);
            query_residues += std::max(12,p[i].length());
            if (size[g] == 1) singleton_residues += std::max(12,p[i].length());
        }
    }
    if (queries.empty() || targets.size() < 2) return {};
    // If the entire comparison fits a small cell budget, omit word filtering.
    bool all = double(query_residues)*target_residues <= 80000000;
    bool singletons = double(singleton_residues)*target_residues <= 160000000;
    bool entire_archive = double(all ? query_residues : singleton_residues) * std::max(db.residues, int64_t(n)*12) <= 160000000;
    vector<int> exact, seeded;
    vector<char> mode(n);
    for (int i : queries) {
        bool exhaustive = (all || (singletons && size[label[i]] == 1)) &&
                          int64_t(entire_archive ? max_db_length : max_length)*p[i].length() <= 6000000;
        mode[i] = exhaustive ? 2 : 1;
        (exhaustive ? exact : seeded).push_back(i);
    }
    auto allowed = [&](int i, int j) {
        if (label[i] == label[j]) return false;
        // An exhaustive comparison takes precedence over a seed-filtered one.
        if (mode[i] == mode[j]) return j < i;
        return mode[i] > mode[j];
    };
    vector<Edge> extra;
    if (!exact.empty()) {
        int count = entire_archive ? n : int(targets.size());
        int chunks = std::min(1 + (threads-1)/int(exact.size()), 1 + (count-1)/48);
        int tasks = int(exact.size())*chunks;
        extra = parallel_search(tasks, threads, [&](auto& rows, auto& next) {
            FullAligner full(chem);
            for (int k; (k = next.fetch_add(1)) < tasks;) {
                int i = exact[k/chunks], chunk = k%chunks;
                int begin = int64_t(count)*chunk/chunks;
                int end = int64_t(count)*(chunk+1)/chunks;
                for (int t = begin; t < end; ++t) {
                    int j = entire_archive ? t : targets[t];
                    if (!allowed(i,j)) continue;
                    auto region = full.local(p[i],p[j],chem.minimum_evidence+2);
                    float sim = score_region(chem,p[i],p[j],region,2);
                    if (sim > 0) rows[k].push_back({i,j,sim});
                }
            }
        });
    }
    if (!seeded.empty()) {
        SeedIndex index(db, chem, targets, true);
        auto found = parallel_search(seeded.size(), threads, [&](auto& rows, auto& next) {
            ProteinSearch engine(chem, db, index);
            for (int k; (k = next.fetch_add(1)) < int(seeded.size());) {
                int i = seeded[k];
                engine.query(i,n,[&](int j){ return allowed(i,j); },true,rows[k]);
            }
        });
        extra.insert(extra.end(),found.begin(),found.end());
    }
    return extra;
}
