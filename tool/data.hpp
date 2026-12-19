#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using std::vector;

struct Protein {
    std::string id, seq;
    int species;
    int self = 0;
    float log_length = 0, inv_self = 0, rank_factor = 0;
    std::array<float,20> frequency{}, odds{};
    int length() const { return int(seq.size()); }
};

struct Edge {
    int a, b;
    float similarity;
};

struct Partition {
    vector<int> parents;
    explicit Partition(int n) : parents(n) { std::iota(parents.begin(), parents.end(), 0); }
    int find(int a) {
        while (parents[a] != a) a = parents[a] = parents[parents[a]];
        return a;
    }
    void join(int a, int b) {
        a = find(a);
        b = find(b);
        if (a > b) std::swap(a, b);
        parents[b] = a;
    }
};

struct Proteome {
    vector<Protein> proteins;
    int species_count = 0;
    int64_t residues = 0;
};

inline Proteome read_proteins() {
    Proteome db;
    std::string line;
    while (std::getline(std::cin, line)) {
        size_t first = line.find('\t');
        size_t second = line.find('\t', first + 1);
        if (first == line.npos || second == line.npos) throw std::runtime_error("bad protein record");
        int species = std::stoi(line.substr(0, first));
        db.proteins.push_back({line.substr(first + 1, second - first - 1), line.substr(second + 1), species});
        db.species_count = std::max(db.species_count, species + 1);
        db.residues += db.proteins.back().length();
    }
    return db;
}

// Collapse exact copies within a genome. Keep one sequence per genome available
// to the guide and keep the original identifiers for output.
struct IdenticalCopies {
    vector<std::pair<std::string,int>> aliases;
    vector<Edge> links;

    explicit IdenticalCopies(Proteome& db) {
        auto& p = db.proteins;
        int n = p.size();
        vector<int> order(n), rep(n);
        std::iota(order.begin(), order.end(), 0);
        std::iota(rep.begin(), rep.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            if (p[a].seq != p[b].seq) return p[a].seq < p[b].seq;
            if (p[a].species != p[b].species) return p[a].species < p[b].species;
            return a < b;
        });
        for (int i = 0; i < n;) {
            int first = order[i], end = i+1;
            while (end < n && p[order[end]].seq == p[first].seq) ++end;
            if (end-i > 1 && informative(p[first].seq)) {
                int same = first;
                for (int k = i+1; k < end; ++k) {
                    int j = order[k];
                    if (p[same].species == p[j].species) rep[j] = same;
                    else {
                        links.push_back({first,j,1});
                        if (same != first) links.push_back({same,j,1});
                        same = j;
                    }
                }
            }
            i = end;
        }
        int count = 0;
        vector<int> compact(n);
        db.residues = 0;
        for (int i = 0; i < n; ++i) {
            if (rep[i] != i) {
                aliases.emplace_back(std::move(p[i].id), compact[rep[i]]);
                continue;
            }
            compact[i] = count;
            db.residues += p[i].length();
            if (count != i) p[count] = std::move(p[i]);
            ++count;
        }
        p.resize(count);
        for (auto& e : links) { e.a = compact[e.a]; e.b = compact[e.b]; }
    }

    static bool informative(const std::string& s) {
        unsigned seen = 0;
        int residues = 0;
        for (unsigned char c : s) {
            if (c < 'A' || c > 'Z' || c == 'X' || c == 'B' || c == 'Z') continue;
            seen |= 1u << (c-'A');
            ++residues;
        }
        return residues >= 6 && __builtin_popcount(seen) >= 3;
    }
};

inline void combine_hits(vector<Edge>& edges, const vector<Edge>& additional) {
    if (additional.empty()) return;
    edges.insert(edges.end(), additional.begin(), additional.end());
    for (auto& e : edges) if (e.a > e.b) std::swap(e.a,e.b);
    std::sort(edges.begin(), edges.end(), [](Edge e, Edge f) {
        if (e.b != f.b) return e.b < f.b;
        if (e.a != f.a) return e.a < f.a;
        return e.similarity > f.similarity;
    });
    edges.erase(std::unique(edges.begin(), edges.end(), [](Edge e, Edge f) {
        return e.a == f.a && e.b == f.b;
    }), edges.end());
}
