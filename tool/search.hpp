#pragma once
#include "local.hpp"
#include <mutex>
#include <system_error>

struct Posting {
    int protein, position;
    uint32_t context;
};

class SeedIndex {
    int weight, bins, sample_mask = 0, context_gate;
    std::array<int, 8> pattern{}, flank{};
    int classes[Chemistry::states];
    vector<uint32_t> offset;
    vector<Posting> postings;

    static uint32_t mix(uint32_t x) {
        x ^= x >> 16;
        x *= 0x7feb352du;
        x ^= x >> 15;
        x *= 0x846ca68bu;
        return x ^ (x >> 16);
    }
    uint32_t context(const Protein& p, int pos, int missing) const {
        uint32_t key = 0;
        for (int delta : flank) {
            int j = pos + delta;
            int c = unsigned(j) < unsigned(p.length()) ? classes[int(p.seq[j])] : -1;
            key = (key << 4) | (c < 0 ? missing : c);
        }
        return key;
    }

public:
    int span;
    SeedIndex(const Proteome& db, const Chemistry& chem, const vector<int>& targets, bool sensitive) {
        int64_t residues = 0;
        for (int i : targets) residues += db.proteins[i].length();
        if (sensitive) weight = residues <= 1000000 ? 4 : residues <= 16000000 ? 5 : 6;
        else weight = residues <= 2200000 ? 5 : residues <= 32000000 ? 6 : residues <= 180000000 ? 7 : 8;
        switch (weight) {
            case 4: pattern = {0,2,3,5}; break;
            case 5: pattern = sensitive ? std::array<int,8>{0,2,4,5,8} : std::array<int,8>{0,1,3,5,6}; break;
            case 6: pattern = sensitive ? std::array<int,8>{0,2,3,6,8,10} : std::array<int,8>{0,1,3,5,7,8}; break;
            case 7: pattern = {0,1,3,4,6,8,9}; break;
            default: pattern = {0,1,3,5,6,8,10,11}; break;
        }
        span = 1 + pattern[weight-1];
        int count = 0;
        for (int j = 0; j < span; ++j)
            if (std::find(pattern.begin(), pattern.begin()+weight, j) == pattern.begin()+weight) flank[count++] = j;
        for (int j = 1; count < 8; ++j) {
            flank[count++] = -j;
            if (count < 8) flank[count++] = span + j - 1;
        }
        int space = 1;
        for (int i = 0; i < weight; ++i) space *= 12;
        bins = std::min(space, 1<<24);
        // Sample by word type so a retained type stays comparable throughout the input.
        while (residues / (1 + sample_mask) > 96000000) sample_mask = 2*sample_mask + 1;
        context_gate = sensitive ? 32 : 12;
        std::copy_n(chem.seed_letter, Chemistry::states, classes);
        vector<uint32_t> counts(bins);
        for (int i : targets) words(db.proteins[i], [&](int key, int) { ++counts[key]; });
        const uint32_t cap = std::clamp(db.species_count * 10, 96, 1024);
        struct SampledList { uint32_t seen, stride, phase; };
        vector<SampledList> sampled;
        constexpr uint32_t tag = 1u << 31;
        offset.resize(bins + 1);
        for (int key = 0; key < bins; ++key) {
            uint32_t n = counts[key], keep = 0;
            if (n > cap && n <= 4ull*db.species_count) {
                // A word from a nearly universal protein may exceed the cap by
                // occurring only once per genome. Spread its postings across taxa.
                uint32_t stride = 1 + (n-1)/64, phase = mix(key)%stride;
                keep = 1 + (n-1-phase)/stride;
                counts[key] = tag | uint32_t(sampled.size());
                sampled.push_back({0,stride,phase});
            } else {
                if (n >= (sensitive ? 1u : 2u) && n <= cap) keep = n;
                counts[key] = offset[key];
            }
            if (keep >= tag-offset[key]) throw std::length_error("seed index too large");
            offset[key+1] = offset[key] + keep;
        }
        postings.resize(offset.back());
        for (int i : targets) {
            const auto& p = db.proteins[i];
            words(p, [&](int key, int pos) {
                uint32_t n = offset[key+1] - offset[key];
                if (!n) return;
                uint32_t slot = counts[key];
                if (slot & tag) {
                    auto& list = sampled[slot ^ tag];
                    uint32_t ordinal = list.seen++;
                    if (ordinal%list.stride != list.phase) return;
                    slot = offset[key] + ordinal/list.stride;
                } else ++counts[key];
                uint32_t flank_key = int(n) >= context_gate ? context(p, pos, 15) : 0;
                postings[slot] = {i, pos, flank_key};
            });
        }
    }

    template<class Func>
    void words(const Protein& p, Func visit) const {
        int end = p.length() - span;
        for (int pos = 0; pos <= end; ++pos) {
            int key = 0, k = 0;
            for (; k < weight; ++k) {
                int c = classes[int(p.seq[pos+pattern[k]])];
                if (c < 0) break;
                key = key * 12 + c;
            }
            if (k != weight) continue;
            if (bins == (1<<24) || sample_mask) {
                uint32_t hash = mix(key);
                if (hash & sample_mask) continue;
                if (bins == (1<<24)) key = hash >> 8;
            }
            visit(key, pos);
        }
    }

    template<class Func>
    void matches(const Protein& p, int upper, Func visit) const {
        words(p, [&](int key, int pos) {
            uint32_t begin = offset[key], end = offset[key+1];
            if (begin == end) return;
            bool gate = int(end-begin) >= context_gate && p.length() >= 18;
            uint32_t flank_key = gate ? context(p, pos, 14) : 0;
            for (uint32_t j = begin; j < end; ++j) {
                const auto& hit = postings[j];
                if (hit.protein >= upper) break;
                if (gate) {
                    uint32_t d = flank_key ^ hit.context;
                    uint32_t eq = ~(d | (d>>1) | (d>>2) | (d>>3)) & 0x11111111u;
                    if ((eq & (eq-1)) == 0) continue;
                }
                visit(pos, hit);
            }
        });
    }
};

struct DiagonalCache {
    int query = -1, target = -1, diagonal = 0, end = 0;
};

class ProteinSearch {
    const Chemistry& chem;
    const Proteome& db;
    const SeedIndex& index;
    vector<DiagonalCache> cache;
    vector<Segment> best;
    vector<int> used;
    GappedAligner align;
    FullAligner full;
    struct Candidate {
        int target, species;
        float rank;
        bool keep = false;
    };
    vector<Candidate> candidates;
    vector<int> firsts;

    void shortlist(bool sensitive) {
        auto stronger = [](Candidate a, Candidate b) {
            return a.rank != b.rank ? a.rank > b.rank : a.target < b.target;
        };
        if (sensitive && candidates.size() > 32) {
            std::nth_element(candidates.begin(), candidates.begin()+32, candidates.end(), stronger);
            candidates.resize(32);
        }
        std::sort(candidates.begin(), candidates.end(), [&](Candidate a, Candidate b) {
            return a.species != b.species ? a.species < b.species : stronger(a,b);
        });
        firsts.clear();
        int species = -1, count = 0, kept = 0;
        for (auto c : candidates) {
            if (c.species != species) {
                species = c.species;
                count = 0;
                firsts.push_back(kept);
            }
            if (++count <= (sensitive ? 8 : 24)) {
                // Reduce the priority of successive hits from the same genome.
                c.rank /= 1.0f + 0.20f*(count-1);
                candidates[kept++] = c;
            }
        }
        candidates.resize(kept);
        int budget = std::clamp(24+4*db.species_count, 96, 256);
        if (kept <= budget) return;
        // Reserve some comparisons for hits distributed across the represented genomes.
        int reserved = std::min(int(firsts.size()), budget/2);
        for (int k = 0; k < reserved; ++k)
            candidates[firsts[int64_t(k)*firsts.size()/reserved]].keep = true;
        auto priority = [&](Candidate a, Candidate b) { return a.keep != b.keep ? a.keep : stronger(a,b); };
        std::nth_element(candidates.begin(),candidates.begin()+budget,candidates.end(),priority);
        candidates.resize(budget);
        std::sort(candidates.begin(),candidates.end(),stronger);
    }

public:
    ProteinSearch(const Chemistry& c, const Proteome& d, const SeedIndex& idx)
        : chem(c), db(d), index(idx), cache(32768), best(d.proteins.size()), full(c) {}

    template<class Allowed>
    void query(int i, int upper, Allowed allowed, bool sensitive, vector<Edge>& edges) {
        const auto& q = db.proteins[i];
        used.clear();
        candidates.clear();
        index.matches(q, upper, [&](int pos, Posting hit) {
            int j = hit.protein, diagonal = hit.position - pos;
            if (!allowed(j)) return;
            uint32_t slot = ((uint32_t(j) * 2654435761u) ^ (uint32_t(diagonal) * 2246822519u)) >> 17;
            auto& entry = cache[slot];
            if (entry.query == i && entry.target == j && entry.diagonal == diagonal &&
                pos + index.span <= entry.end) return;
            const auto& saved = best[j];
            if (saved.raw && saved.target-saved.query == diagonal && pos >= saved.query &&
                pos + index.span <= saved.query + saved.length) return;
            int inspected;
            auto segment = ungapped(chem, q, db.proteins[j], pos, hit.position, index.span, inspected);
            entry = {i, j, diagonal, inspected};
            if (segment.raw >= 18 && segment.raw > best[j].raw) {
                if (!best[j].raw) used.push_back(j);
                best[j] = segment;
            }
        });
        for (int j : used) {
            const auto& t = db.proteins[j];
            double ln_area = q.log_length + t.log_length;
            if (best[j].raw * chem.scale >= (sensitive ? 0.78 * ln_area - 2.0 : 0.92 * ln_area - 0.5))
                candidates.push_back({j, t.species, best[j].raw * t.rank_factor});
        }
        shortlist(sensitive);
        for (auto c : candidates) {
            int j = c.target;
            const auto& t = db.proteins[j];
            if (sensitive && int64_t(q.length()) * t.length() <= 6000000) {
                float sim = score_region(chem, q, t, full.local(q, t, chem.minimum_evidence + 2), 2);
                if (sim > 0) edges.push_back({j, i, sim});
                continue;
            }
            Region region = align.anchored(chem, q, t, best[j]);
            float s = score_region(chem, q, t, region);
            if (region.raw * chem.scale >= q.log_length + t.log_length + 6 &&
                region.query < 0.54*q.length() && region.target < 0.54*t.length() &&
                int64_t(q.length())*t.length() <= 4000000) {
                auto complete = full.local(q, t, chem.minimum_evidence);
                s = std::max(s, score_region(chem, q, t, complete));
            }
            if (s > 0) edges.push_back({j, i, s});
        }
        for (int j : used) best[j].raw = 0;
    }
};

template<class Worker>
inline vector<Edge> parallel_search(int count, int threads, Worker worker) {
    vector<vector<Edge>> rows(count);
    std::atomic<int> next{0};
    std::mutex mutex;
    std::exception_ptr failure;
    auto work = [&]() {
        try {
            worker(rows,next);
        } catch (...) {
            next.store(count);
            std::lock_guard<std::mutex> lock(mutex);
            if (!failure) failure = std::current_exception();
        }
    };
    vector<std::thread> workers;
    for (int k = 1; k < std::min(threads, count); ++k) {
        try { workers.emplace_back(work); }
        catch (const std::system_error&) { break; }
    }
    work();
    for (auto& t : workers) t.join();
    if (failure) std::rethrow_exception(failure);
    vector<Edge> edges;
    size_t hits = 0;
    for (const auto& row : rows) hits += row.size();
    edges.reserve(hits);
    for (auto& row : rows) {
        edges.insert(edges.end(), row.begin(), row.end());
        vector<Edge>().swap(row);
    }
    return edges;
}

inline vector<Edge> search(const Proteome& db, const Chemistry& chem, int threads) {
    int n = db.proteins.size();
    vector<int> ids(n);
    std::iota(ids.begin(), ids.end(), 0);
    SeedIndex index(db, chem, ids, false);
    return parallel_search(n, threads, [&](auto& rows, auto& next) {
        ProteinSearch engine(chem, db, index);
        for (int i; (i = next.fetch_add(1)) < n;)
            engine.query(i, i, [](int){ return true; }, false, rows[i]);
    });
}
