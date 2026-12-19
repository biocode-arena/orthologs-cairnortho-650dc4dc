#pragma once
#include "data.hpp"

struct Chemistry {
    static constexpr int letters = 21;
    static constexpr int unknown = 20;
    static constexpr int states = 2 * letters;
    std::array<uint8_t, 256> encode;
    int8_t value[states][states];
    int seed_letter[states];
    static constexpr double gap_scale = 0.85;
    double scale, minimum_evidence;

    explicit Chemistry(Proteome& db) {
        const std::string alphabet = "ACDEFGHIKLMNPQRSTVWY";
        encode.fill(unknown);
        std::fill_n(seed_letter, states, -1);
        for (int i = 0; i < 20; ++i) encode[(unsigned)alphabet[i]] = i;
        encode['U'] = encode['C'];
        encode['O'] = encode['K'];
        encode['J'] = encode['L'];

        const char* classes[] = {"A","C","DE","FY","G","H","ILMV","KR","NQ","P","ST","W"};
        for (int c = 0; c < 12; ++c)
            for (const char* it = classes[c]; *it; ++it) seed_letter[encode[(unsigned)*it]] = c;

        std::array<double, 20> freq;
        freq.fill(20.0);
        for (auto& p : db.proteins) {
            for (char& x : p.seq) {
                x = encode[(unsigned char)x];
                if (x < unknown) ++freq[int(x)];
            }
        }
        double sum = std::accumulate(freq.begin(), freq.end(), 0.0);
        for (double& f : freq) f /= sum;

        // Use chemical properties for substitutions and the input background for identities.
        for (auto& row : value) std::fill_n(row, states, int8_t(-3));
        auto compatible = [&](const std::string& group, int score) {
            for (char a : group)
                for (char b : group)
                    value[encode[(unsigned)a]][encode[(unsigned)b]] = score;
        };
        compatible("ACFILMVWY", -1);
        compatible("DEHKNQRST", -1);
        for (auto s : {"AGST","NE","DQ","HY","LMF","ATV","EK","KQ","HR"}) compatible(s, 0);
        for (auto s : {"DN","EQ","AS","AV","FYW","NQ","ILMV"}) compatible(s, 1);
        for (auto s : {"DE","KR","ST","FY","ILV","LM"}) compatible(s, 2);
        for (int a = 0; a < 20; ++a)
            value[a][a] = std::clamp(int(std::lround(1 - std::log2(freq[a]))), 4, 9);
        for (int a = 0; a < states; ++a) {
            for (int b = 0; b < states; ++b) {
                if (a >= letters || b >= letters) {
                    int s = value[a % letters][b % letters];
                    value[a][b] = s > 0 ? (s / 3) : s;
                }
            }
        }

        double lo = 0.0, hi = 1.0;
        for (int step = 0; step < 32; ++step) {
            double mid = (lo + hi) * 0.5;
            double mass = 0;
            for (int a = 0; a < 20; ++a)
                for (int b = 0; b < 20; ++b)
                    mass += freq[a] * freq[b] * std::exp(mid * value[a][b]);
            if (mass > 1.0) hi = mid;
            else lo = mid;
        }
        scale = std::max(0.12, gap_scale * lo);
        minimum_evidence = 4.0 + 0.8 * std::log1p(db.proteins.size() / 2000.0);
        double odds[20][20];
        for (int a = 0; a < 20; ++a)
            for (int b = 0; b < 20; ++b) odds[a][b] = std::exp(lo * value[a][b]);
        for (auto& p : db.proteins) {
            for (int a = 0; a < 20; ++a) p.frequency[a] = 32 * freq[a];
            int known = 0;
            for (unsigned char x : p.seq)
                if (x < unknown) { ++p.frequency[x]; ++known; }
            for (auto& f : p.frequency) f /= known + 32;
            for (int b = 0; b < 20; ++b)
                for (int a = 0; a < 20; ++a) p.odds[b] += p.frequency[a] * odds[a][b];
            mask(p.seq);
            for (unsigned char x : p.seq) p.self += std::max(1, int(value[x][x]));
            p.log_length = std::log(std::max(1, p.length()));
            p.inv_self = 1.0 / std::sqrt(std::max(1, p.self));
            p.rank_factor = std::sqrt(p.inv_self);
        }
    }

    // Penalize matches to strongly over-represented residues in a local window.
    static void mask(std::string& s) {
        std::array<int, letters> count{};
        int lo = 0, hi = 0;
        for (int i = 0; i < int(s.size()); ++i) {
            while (hi < int(s.size()) && hi <= i + 12) ++count[int(s[hi++])];
            while (lo < i - 12) --count[int(s[lo++]) % letters];
            int size = hi - lo, x = s[i];
            if (size >= 8 && count[x] * 100 >= 36 * size) s[i] += letters;
        }
    }
};

struct Segment {
    int raw = 0;
    int query = 0, target = 0, length = 0;
};

inline Segment ungapped(const Chemistry& chem, const Protein& q, const Protein& t,
                        int qp, int tp, int span, int& inspected) {
    const int drop = 13;
    int left = 0, left_size = 0, right = 0, right_size = 0;
    int score = 0;
    for (int i = 1, lim = std::min(qp, tp); i <= lim; ++i) {
        score += chem.value[int(q.seq[qp-i])][int(t.seq[tp-i])];
        if (score > left) { left = score; left_size = i; }
        if (score < left - drop) break;
    }
    score = 0;
    int limit = std::min(q.length() - qp, t.length() - tp);
    int i = span;
    for (; i < limit; ++i) {
        score += chem.value[int(q.seq[qp+i])][int(t.seq[tp+i])];
        if (score > right) { right = score; right_size = i - span + 1; }
        if (score < right - drop) break;
    }
    inspected = qp + span + right_size;
    int raw = left + right;
    for (i = 0; i < span; ++i) raw += chem.value[int(q.seq[qp+i])][int(t.seq[tp+i])];
    return {raw, qp - left_size, tp - left_size, left_size + span + right_size};
}

struct Extension {
    int score = 0, query = 0, target = 0;
};

struct Region {
    int raw = 0, query = 0, target = 0;
};

inline float score_region(const Chemistry& chem, const Protein& q, const Protein& t, Region hit,
                          double extra = 0) {
    double evidence = hit.raw * chem.scale - q.log_length - t.log_length;
    if (evidence < chem.minimum_evidence + extra) return 0;
    double mass = std::inner_product(q.odds.begin(), q.odds.end(), t.frequency.begin(), 0.0);
    // The composition offset is measured at the ungapped scale, as are the odds.
    double correction = Chemistry::gap_scale * std::max(0.0, std::log(mass)) * std::min(hit.query, hit.target);
    evidence -= correction;
    double qc = hit.query / double(q.length()), tc = hit.target / double(t.length());
    if (evidence < chem.minimum_evidence + extra) return 0;
    if (std::max(qc,tc) < 0.38 && (evidence < 17 + extra || std::max(qc,tc) < 0.12)) return 0;
    if (std::min(qc,tc) < 0.12 && (evidence < 10 + extra || std::max(qc,tc) < 0.70)) return 0;
    return (hit.raw - correction / chem.scale) * q.inv_self * t.inv_self;
}

class GappedAligner {
    vector<int> h, gap;
public:
    // X-drop extension from one end of an ungapped segment, with affine gaps.
    template<int direction>
    Extension extend(const Chemistry& chem, const char* q, int m, const char* t, int n) {
        constexpr int open = 10, extend_gap = 1, drop = 46, band = 84;
        constexpr int dead = -100000000;
        Extension best;
        if (m <= 0 || n <= 0) return best;
        if (int(h.size()) <= n) { h.resize(n + 1); gap.resize(n + 1); }
        int lo = 0, hi = std::min(n, 1 + (drop - open) / extend_gap);
        for (int j = 0; j <= hi; ++j) {
            h[j] = j == 0 ? 0 : -open - (j-1)*extend_gap;
            gap[j] = dead;
        }
        int middle = 0;
        for (int i = 1; i <= m; ++i) {
            const auto& subst = chem.value[int(q[(i-1)*direction])];
            int begin = std::max(lo, middle - band);
            int end = std::min(n, middle + band + 1);
            int diag = begin > lo ? h[begin-1] : dead;
            int left = dead, horizontal = dead;
            int next_lo = end + 1, next_hi = -1, row_best = dead;
            for (int j = begin; j <= end; ++j) {
                int up = j <= hi ? h[j] : dead;
                int vertical = j <= hi ? std::max(up - open, gap[j] - extend_gap) : dead;
                horizontal = std::max(left - open, horizontal - extend_gap);
                int aligned = j > 0 ? diag + subst[int(t[(j-1)*direction])] : dead;
                left = std::max({aligned, vertical, horizontal});
                diag = up;
                if (left < best.score - drop) {
                    h[j] = gap[j] = left = horizontal = dead;
                    if (j > hi) break;
                } else {
                    h[j] = left;
                    gap[j] = vertical;
                    next_lo = std::min(next_lo, j);
                    next_hi = j;
                    if (left > row_best) { row_best = left; middle = j; }
                    if (left > best.score) best = {left, i, j};
                }
            }
            if (next_hi < next_lo) break;
            lo = next_lo;
            hi = next_hi;
        }
        return best;
    }

    Region anchored(const Chemistry& chem, const Protein& q, const Protein& t, Segment s) {
        Extension l, r;
        if (s.query && s.target)
            l = extend<-1>(chem, q.seq.data()+s.query-1, s.query, t.seq.data()+s.target-1, s.target);
        int qe = s.query + s.length, te = s.target + s.length;
        if (qe < q.length() && te < t.length())
            r = extend<1>(chem, q.seq.data()+qe, q.length()-qe, t.seq.data()+te, t.length()-te);
        return {l.score + s.raw + r.score, s.length + l.query + r.query, s.length + l.target + r.target};
    }
};
