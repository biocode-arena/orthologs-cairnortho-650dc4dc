#pragma once
#include "align.hpp"
#ifdef __SSE2__
#include <emmintrin.h>
#endif

// Local alignment over the full rectangle. Queries are reused across subjects.
class LocalProfile {
    const Chemistry& chemistry;
    const char* sequence = nullptr;
    int size = 0, step = 1;

    Extension scalar(const char* target, int n, int stride, int goal) const {
        vector<int> h(size+1), e(size+1, -10);
        Extension best;
        for (int j = 0; j < n; ++j) {
            const auto& subst = chemistry.value[int(target[j*stride])];
            int diag = 0, f = -10;
            for (int i = 1; i <= size; ++i) {
                int up = h[i];
                e[i] = std::max(up - 10, e[i] - 1);
                f = std::max(h[i-1] - 10, f - 1);
                h[i] = std::max({0, diag + subst[int(sequence[(i-1)*step])], e[i], f});
                diag = up;
                if (h[i] > best.score) best = {h[i], i, j+1};
            }
            if (best.score >= goal) break;
        }
        return best;
    }

#ifdef __SSE2__
    struct Block { __m128i v; };
    int blocks = 0;
    vector<Block> profile, h, gap, best_column;
    static int largest(__m128i v) {
        v = _mm_max_epi16(v, _mm_srli_si128(v, 8));
        v = _mm_max_epi16(v, _mm_srli_si128(v, 4));
        v = _mm_max_epi16(v, _mm_srli_si128(v, 2));
        return _mm_extract_epi16(v, 0);
    }
    Extension striped(const char* target, int n, int stride, int goal) {
        __m128i zero = _mm_setzero_si128(), open = _mm_set1_epi16(10), ext = _mm_set1_epi16(1);
        __m128i skip1 = _mm_set1_epi16(std::min(32000, blocks));
        __m128i skip2 = _mm_set1_epi16(std::min(32000, 2*blocks));
        __m128i skip4 = _mm_set1_epi16(std::min(32000, 4*blocks));
        for (int k = 0; k < blocks; ++k) h[k].v = gap[k].v = zero;
        Extension best;
        __m128i record = zero;
        for (int j = 0; j < n; ++j) {
            const Block* scores = &profile[int(target[j*stride]) * blocks];
            __m128i diag = _mm_slli_si128(h[blocks-1].v, 2), f = zero, peak = zero;
            for (int k = 0; k < blocks; ++k) {
                __m128i old = h[k].v;
                __m128i s = _mm_adds_epi16(diag, scores[k].v);
                s = _mm_max_epi16(_mm_max_epi16(s, gap[k].v), _mm_max_epi16(f, zero));
                diag = old;
                h[k].v = s;
                peak = _mm_max_epi16(peak, s);
                __m128i start = _mm_subs_epi16(s, open);
                gap[k].v = _mm_max_epi16(start, _mm_subs_epi16(gap[k].v, ext));
                f = _mm_max_epi16(start, _mm_subs_epi16(f, ext));
            }
            // Each lane now knows the carry it generated. A prefix maximum with
            // distance penalties propagates these carries across stripe boundaries.
            f = _mm_slli_si128(f, 2);
            f = _mm_max_epi16(f, _mm_subs_epi16(_mm_slli_si128(f, 2), skip1));
            f = _mm_max_epi16(f, _mm_subs_epi16(_mm_slli_si128(f, 4), skip2));
            f = _mm_max_epi16(f, _mm_subs_epi16(_mm_slli_si128(f, 8), skip4));
            for (int k = 0; k < blocks; ++k) {
                if (!_mm_movemask_epi8(_mm_cmpgt_epi16(f, zero))) break;
                h[k].v = _mm_max_epi16(h[k].v, f);
                gap[k].v = _mm_max_epi16(gap[k].v, _mm_subs_epi16(f, open));
                peak = _mm_max_epi16(peak, f);
                f = _mm_subs_epi16(f, ext);
            }
            if (_mm_movemask_epi8(_mm_cmpgt_epi16(peak, record))) {
                best.score = largest(peak);
                best.target = j+1;
                record = _mm_set1_epi16(best.score);
                std::copy_n(h.begin(), blocks, best_column.begin());
                if (best.score >= goal) break;
            }
        }
        // On tied endpoints use the first column, then the lowest query position.
        if (best.score) {
            best.query = size+1;
            for (int k = 0; k < blocks; ++k) {
                unsigned bits = _mm_movemask_epi8(_mm_cmpeq_epi16(best_column[k].v, record));
                if (bits) best.query = std::min(best.query, k + 1 + blocks*(__builtin_ctz(bits)/2));
            }
        }
        return best;
    }
#endif

public:
    explicit LocalProfile(const Chemistry& chem) : chemistry(chem) {}
    void set(const char* q, int m, int direction) {
        sequence = q;
        size = m;
        step = direction;
#ifdef __SSE2__
        blocks = (size+7)/8;
        profile.resize(size_t(Chemistry::states)*blocks);
        h.resize(blocks); gap.resize(blocks); best_column.resize(blocks);
        for (int x = 0; x < Chemistry::states; ++x) {
            const auto& row = chemistry.value[x];
            for (int k = 0; k < blocks; ++k) {
                alignas(16) int16_t lane[8];
                for (int l = 0; l < 8; ++l) {
                    int pos = k + l*blocks;
                    lane[l] = pos < m ? row[int(q[pos*direction])] : -10;
                }
                profile[size_t(x)*blocks+k].v = _mm_load_si128(reinterpret_cast<const __m128i*>(lane));
            }
        }
#endif
    }

    Extension endpoint(const char* t, int n, int stride, int goal = std::numeric_limits<int>::max()) {
        if (!size || !n) return {};
#ifdef __SSE2__
        Extension best = striped(t, n, stride, goal);
        if (best.score < 32767) return best;
#endif
        return scalar(t, n, stride, goal);
    }
};

class FullAligner {
    const Chemistry& chem;
    LocalProfile forward, reverse;
    const Protein* current = nullptr;
public:
    explicit FullAligner(const Chemistry& c) : chem(c), forward(c), reverse(c) {}
    Region local(const Protein& q, const Protein& t, double minimum) {
        if (q.length() > 8192 && q.length() > 4ll*t.length()) {
            Region r = local(t,q,minimum);
            return {r.raw,r.target,r.query};
        }
        if (current != &q) {
            forward.set(q.seq.data(), q.length(), 1);
            current = &q;
        }
        Extension end = forward.endpoint(t.seq.data(), t.length(), 1);
        if (end.score <= 0 || end.score * chem.scale < q.log_length + t.log_length + minimum) return {};
        reverse.set(q.seq.data()+end.query-1, end.query, -1);
        Extension begin = reverse.endpoint(t.seq.data()+end.target-1, end.target, -1, end.score);
        return {end.score, begin.query, begin.target};
    }
};
