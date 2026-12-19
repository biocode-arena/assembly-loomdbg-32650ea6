#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace loom {

inline int8_t char_to_base(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline char base_to_char(uint8_t b) {
    static constexpr char tbl[4] = {'A', 'C', 'G', 'T'};
    return tbl[b & 3];
}

inline uint8_t comp_base(uint8_t b) { return (uint8_t)(3 - (b & 3)); }

inline std::string revcomp(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        int8_t b = char_to_base(s[s.size() - 1 - i]);
        r[i] = (b >= 0) ? base_to_char(comp_base((uint8_t)b)) : 'N';
    }
    return r;
}

inline uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline double elapsed_sec(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// Fixed-width 2-bit k-mer storing up to 32*W bases.
// Base 0 (leftmost) is at bit offset 2*(k-1), base k-1 (rightmost) is at bit offset 0.
template <int W>
struct Kmer {
    std::array<uint64_t, W> w{};

    bool operator==(const Kmer<W>& o) const {
        for (int i = 0; i < W; ++i) if (w[i] != o.w[i]) return false;
        return true;
    }
    bool operator!=(const Kmer<W>& o) const { return !(*this == o); }
    bool operator<(const Kmer<W>& o) const {
        for (int i = W - 1; i >= 0; --i) {
            if (w[i] != o.w[i]) return w[i] < o.w[i];
        }
        return false;
    }

    uint64_t hash() const {
        if constexpr (W == 1) {
            return mix64(w[0]);
        } else {
            uint64_t h = w[0] ^ 0x517cc1b727220a95ULL;
            for (int i = 1; i < W; ++i) {
                h = (h * 0x9e3779b97f4a7c15ULL) ^ (w[i] + (uint64_t)i * 0xbf58476d1ce4e5b9ULL);
            }
            return mix64(h);
        }
    }

    // Shift left by 2 bits, insert base b at LSB (rightmost), mask to k bases.
    inline void push_back(uint8_t b, int k) {
        if constexpr (W == 1) {
            uint64_t mask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1ULL);
            w[0] = ((w[0] << 2) | (b & 3)) & mask;
        } else {
            for (int i = W - 1; i > 0; --i) {
                w[i] = (w[i] << 2) | (w[i - 1] >> 62);
            }
            w[0] = (w[0] << 2) | (b & 3);
            int top_bits = 2 * k - 64 * (W - 1);
            if (top_bits <= 0) {
                w[W - 1] = 0;
            } else if (top_bits < 64) {
                w[W - 1] &= ((1ULL << top_bits) - 1ULL);
            }
            // Clear any higher words when k is much smaller than 32*W
            int top_word = (2 * k - 1) / 64;
            for (int i = top_word + 1; i < W; ++i) w[i] = 0;
            int rem = 2 * k - 64 * top_word;
            if (rem < 64) w[top_word] &= ((1ULL << rem) - 1ULL);
        }
    }

    // Shift right by 2 bits, insert base b at MSB (leftmost, position k-1).
    inline void push_front(uint8_t b, int k) {
        if constexpr (W == 1) {
            w[0] = (w[0] >> 2) | ((uint64_t)(b & 3) << (2 * (k - 1)));
        } else {
            for (int i = 0; i < W - 1; ++i) {
                w[i] = (w[i] >> 2) | (w[i + 1] << 62);
            }
            w[W - 1] >>= 2;
            int pos = 2 * (k - 1);
            int wi = pos / 64;
            int bi = pos % 64;
            w[wi] |= ((uint64_t)(b & 3) << bi);
        }
    }

    // Extract base at position i (0 = leftmost, k-1 = rightmost).
    inline uint8_t get(int i, int k) const {
        int pos = 2 * (k - 1 - i);
        return (uint8_t)((w[pos >> 6] >> (pos & 63)) & 3);
    }

    // Set base at position i (0 = leftmost, k-1 = rightmost) assuming cleared or overwriting.
    inline void set(int i, int k, uint8_t b) {
        int pos = 2 * (k - 1 - i);
        int wi = pos >> 6;
        int bi = pos & 63;
        w[wi] = (w[wi] & ~(3ULL << bi)) | ((uint64_t)(b & 3) << bi);
    }

    static inline uint16_t rc_lut16(uint16_t x) {
        static const std::array<uint16_t, 65536> lut = []() {
            std::array<uint16_t, 65536> t{};
            for (uint32_t v = 0; v < 65536; ++v) {
                uint16_t r = 0;
                uint32_t tmp = v;
                for (int j = 0; j < 8; ++j) {
                    uint16_t b = (uint16_t)(3 - (tmp & 3));
                    r = (uint16_t)((r << 2) | b);
                    tmp >>= 2;
                }
                t[v] = r;
            }
            return t;
        }();
        return lut[x];
    }

    static inline uint64_t rc_u64(uint64_t x) {
        return ((uint64_t)rc_lut16((uint16_t)(x & 0xFFFFULL)) << 48) |
               ((uint64_t)rc_lut16((uint16_t)((x >> 16) & 0xFFFFULL)) << 32) |
               ((uint64_t)rc_lut16((uint16_t)((x >> 32) & 0xFFFFULL)) << 16) |
               ((uint64_t)rc_lut16((uint16_t)((x >> 48) & 0xFFFFULL)));
    }

    inline Kmer<W> revcomp(int k) const {
        Kmer<W> rc;
        if constexpr (W == 1) {
            rc.w[0] = rc_u64(w[0]) >> (64 - 2 * k);
        } else {
            // Reverse all W words, then shift right by (64*W - 2*k) bits!
            for (int i = 0; i < W; ++i) {
                rc.w[W - 1 - i] = rc_u64(w[i]);
            }
            int shift = 64 * W - 2 * k;
            if (shift > 0) {
                int wshift = shift >> 6;
                int bshift = shift & 63;
                if (bshift == 0) {
                    for (int i = 0; i < W - wshift; ++i) rc.w[i] = rc.w[i + wshift];
                    for (int i = W - wshift; i < W; ++i) rc.w[i] = 0;
                } else {
                    for (int i = 0; i < W - wshift; ++i) {
                        uint64_t lo = rc.w[i + wshift] >> bshift;
                        uint64_t hi = (i + wshift + 1 < W) ? (rc.w[i + wshift + 1] << (64 - bshift)) : 0ULL;
                        rc.w[i] = lo | hi;
                    }
                    for (int i = W - wshift; i < W; ++i) rc.w[i] = 0;
                }
            }
        }
        return rc;
    }

    // Return canonical kmer and whether original is reverse-complemented (true = orig > rc).
    inline Kmer<W> canonical(int k, bool& is_rev) const {
        Kmer<W> rc = revcomp(k);
        if (rc < *this) {
            is_rev = true;
            return rc;
        }
        is_rev = false;
        return *this;
    }

    // Prefix of length k-1 (when this holds a k-mer).
    inline Kmer<W> prefix_drop1() const {
        Kmer<W> out;
        if constexpr (W == 1) {
            out.w[0] = w[0] >> 2;
        } else {
            for (int i = 0; i < W - 1; ++i) out.w[i] = (w[i] >> 2) | (w[i + 1] << 62);
            out.w[W - 1] = w[W - 1] >> 2;
        }
        return out;
    }

    // Suffix of length k-1 (when this holds a k-mer of length k).
    inline Kmer<W> suffix_drop1(int new_k) const {
        Kmer<W> out = *this;
        int top_word = (2 * new_k - 1) / 64;
        for (int i = top_word + 1; i < W; ++i) out.w[i] = 0;
        int rem = 2 * new_k - 64 * top_word;
        if (rem < 64) out.w[top_word] &= ((1ULL << rem) - 1ULL);
        return out;
    }

    // Append one base to a k-mer to produce a (k+1)-mer (Caller ensures k+1 <= 32*W).
    inline Kmer<W> append(uint8_t b) const {
        Kmer<W> out;
        if constexpr (W == 1) {
            out.w[0] = (w[0] << 2) | (b & 3);
        } else {
            for (int i = W - 1; i > 0; --i) out.w[i] = (w[i] << 2) | (w[i - 1] >> 62);
            out.w[0] = (w[0] << 2) | (b & 3);
        }
        return out;
    }

    // Prepend one base to a k-mer to produce a (k+1)-mer.
    inline Kmer<W> prepend(uint8_t b, int k) const {
        Kmer<W> out = *this;
        int pos = 2 * k;
        out.w[pos >> 6] |= ((uint64_t)(b & 3) << (pos & 63));
        return out;
    }

    // Faster update of reverse complement when forward shifts left by pushing b at right.
    inline void push_front_rc(uint8_t b, int k) {
        push_front(comp_base(b), k);
    }

    std::string to_string(int k) const {
        std::string s(k, 'A');
        for (int i = 0; i < k; ++i) s[i] = base_to_char(get(i, k));
        return s;
    }
};

// Fast open-addressing Kmer hash table helper for edge counting / vertex storage.
template <typename Key, typename Val>
struct FlatHashMap {
    struct Slot {
        Key key{};
        Val val{};
    };
    std::vector<Slot> slots;
    std::vector<uint8_t> used;
    size_t mask = 0;
    size_t count = 0;

    FlatHashMap() = default;
    explicit FlatHashMap(size_t init_cap) { reserve_pow2(init_cap); }

    void reserve_pow2(size_t n_expected) {
        size_t cap = 16;
        while (cap * 10 < n_expected * 16) cap <<= 1; // load <= 0.625
        if (cap <= slots.size()) return;
        rehash(cap);
    }

    void rehash(size_t new_cap) {
        std::vector<Slot> nslots(new_cap);
        std::vector<uint8_t> nused(new_cap, 0);
        size_t nmask = new_cap - 1;
        for (size_t i = 0; i < slots.size(); ++i) {
            if (!used[i]) continue;
            size_t idx = slots[i].key.hash() & nmask;
            while (nused[idx]) idx = (idx + 1) & nmask;
            nused[idx] = 1;
            nslots[idx] = slots[i];
        }
        slots.swap(nslots);
        used.swap(nused);
        mask = nmask;
    }

    // Returns pointer to value; sets inserted=true if newly inserted.
    inline Val* upsert(const Key& k, bool& inserted) {
        if (slots.empty()) rehash(16);
        else if ((count + 1) * 10 >= slots.size() * 7) rehash(slots.size() << 1);
        size_t idx = k.hash() & mask;
        while (used[idx]) {
            if (slots[idx].key == k) {
                inserted = false;
                return &slots[idx].val;
            }
            idx = (idx + 1) & mask;
        }
        used[idx] = 1;
        slots[idx].key = k;
        slots[idx].val = Val{};
        count++;
        inserted = true;
        return &slots[idx].val;
    }

    inline Val* find(const Key& k) {
        if (slots.empty()) return nullptr;
        size_t idx = k.hash() & mask;
        while (used[idx]) {
            if (slots[idx].key == k) return &slots[idx].val;
            idx = (idx + 1) & mask;
        }
        return nullptr;
    }

    inline const Val* find(const Key& k) const {
        if (slots.empty()) return nullptr;
        size_t idx = k.hash() & mask;
        while (used[idx]) {
            if (slots[idx].key == k) return &slots[idx].val;
            idx = (idx + 1) & mask;
        }
        return nullptr;
    }

    void clear_and_free() {
        std::vector<Slot>().swap(slots);
        std::vector<uint8_t>().swap(used);
        mask = 0;
        count = 0;
    }
};

// Compact read storage: 2-bit packed DNA + optional 1-bit high-Q flag (Q >= 25) + N handling
// Reads with internal N are split into N-free segments (except before merging, where raw strings are used).
enum ReadKind : uint8_t {
    RK_SINGLE = 0, // single-end or merged paired-end (treated as unpaired long read)
    RK_PE_R1  = 1, // unmerged R1; mate is index + 1
    RK_PE_R2  = 2, // unmerged R2; mate is index - 1
};

struct ReadEntry {
    uint64_t offset; // base offset in packed arrays
    uint32_t len;
    uint16_t lib_id;
    uint8_t kind;
    uint8_t flags; // bit 0: has_merged_overlap, bit 1: low_qual_warn
};

struct ReadStore {
    std::vector<uint8_t> bases; // 4 bases per byte (2 bits/base)
    std::vector<uint8_t> hq;    // 8 flags per byte (1 bit/base: 1 if Q >= 25)
    std::vector<uint8_t> q2;    // 4 bins per byte (0:<15, 1:15-24, 2:25-32, 3:>=33)
    std::vector<ReadEntry> reads;
    bool keep_q2 = true;
    uint64_t total_bases = 0;
    uint64_t n_merged = 0;
    uint64_t n_dovetail = 0;
    uint64_t n_unmerged_pairs = 0;
    uint64_t n_single = 0;

    void append_read(const uint8_t* bseq, const uint8_t* qbin, uint32_t len, uint16_t lib_id, uint8_t kind, uint8_t flags = 0) {
        if (len == 0) return;
        uint64_t off = total_bases;
        // Pack each read starting at byte boundary for fast thread-safe parallel decoding!
        // Actually align offset to multiples of 4 bases so bases[off/4] never shares a byte between reads.
        uint64_t byte_off = bases.size();
        uint64_t nbytes = (len + 3) / 4;
        bases.resize(byte_off + nbytes, 0);
        for (uint32_t i = 0; i < len; ++i) {
            bases[byte_off + (i >> 2)] |= (uint8_t)((bseq[i] & 3) << ((i & 3) * 2));
        }
        if (keep_q2) {
            q2.resize(byte_off + nbytes, 0);
            for (uint32_t i = 0; i < len; ++i) {
                q2[byte_off + (i >> 2)] |= (uint8_t)((qbin[i] & 3) << ((i & 3) * 2));
            }
        }
        reads.push_back({byte_off * 4, len, lib_id, kind, flags});
        total_bases = off + len;
    }

    // Fast decode into caller buffers
    inline void decode_bases(const ReadEntry& r, uint8_t* out) const {
        uint64_t bo = r.offset >> 2;
        for (uint32_t i = 0; i < r.len; ++i) {
            out[i] = (bases[bo + (i >> 2)] >> ((i & 3) * 2)) & 3;
        }
    }

    inline void decode_q2(const ReadEntry& r, uint8_t* out) const {
        if (!keep_q2) {
            std::fill_n(out, r.len, (uint8_t)2);
            return;
        }
        uint64_t bo = r.offset >> 2;
        for (uint32_t i = 0; i < r.len; ++i) {
            out[i] = (q2[bo + (i >> 2)] >> ((i & 3) * 2)) & 3;
        }
    }

    inline std::string decode_string(const ReadEntry& r) const {
        std::string s(r.len, 'A');
        uint64_t bo = r.offset >> 2;
        for (uint32_t i = 0; i < r.len; ++i) {
            s[i] = base_to_char((bases[bo + (i >> 2)] >> ((i & 3) * 2)) & 3);
        }
        return s;
    }

    void append_store(const ReadStore& other) {
        uint64_t base_shift = bases.size() * 4;
        bases.insert(bases.end(), other.bases.begin(), other.bases.end());
        if (keep_q2 && other.keep_q2) {
            q2.insert(q2.end(), other.q2.begin(), other.q2.end());
        }
        reads.reserve(reads.size() + other.reads.size());
        for (auto r : other.reads) {
            r.offset += base_shift;
            reads.push_back(r);
        }
        total_bases += other.total_bases;
        n_merged += other.n_merged;
        n_dovetail += other.n_dovetail;
        n_unmerged_pairs += other.n_unmerged_pairs;
        n_single += other.n_single;
    }

    void clear_q2() {
        std::vector<uint8_t>().swap(q2);
        std::vector<uint8_t>().swap(hq);
        keep_q2 = false;
    }
};

struct Unitig {
    std::string seq;
    float cov = 0.0f;           // mean (k+1)-mer edge coverage
    float from_prev_frac = 0.0f;
    bool circular = false;
    uint8_t alive = 1;
    // Outgoing neighbors from each end:
    // dir = 0: leaving 3' end of forward seq (suffix_k(seq))
    // dir = 1: leaving 3' end of revcomp(seq) (i.e. leaving 5' end of forward seq backwards)
    struct Edge {
        uint32_t to;      // target unitig id
        uint8_t to_dir;   // entry orientation of target: 0 = enter 5' end of fwd, 1 = enter 5' end of revcomp (i.e. 3' end of fwd)
        float cov = 0.0f; // transition (k+1)-mer coverage if known
    };
    std::vector<Edge> out[2];
};

struct UnitigGraph {
    int k = 0;
    std::vector<Unitig> unitigs;

    // Canonical edge helper: sort adjacency lists deterministically
    void sort_edges() {
        for (auto& u : unitigs) {
            for (int d = 0; d < 2; ++d) {
                auto& ev = u.out[d];
                std::sort(ev.begin(), ev.end(), [](const Unitig::Edge& a, const Unitig::Edge& b){
                    if (a.to != b.to) return a.to < b.to;
                    return a.to_dir < b.to_dir;
                });
                // Deduplicate identical parallel edges, keeping max cov
                size_t w = 0;
                for (size_t i = 0; i < ev.size(); ++i) {
                    if (w > 0 && ev[w - 1].to == ev[i].to && ev[w - 1].to_dir == ev[i].to_dir) {
                        ev[w - 1].cov = std::max(ev[w - 1].cov, ev[i].cov);
                    } else {
                        ev[w++] = ev[i];
                    }
                }
                ev.resize(w);
            }
        }
    }

    // Add directed edge (u, udir) -> (v, vdir) and its reverse complement (v, 1-vdir) -> (u, 1-udir)
    void add_edge(uint32_t u, uint8_t udir, uint32_t v, uint8_t vdir, float cov = 0.0f) {
        unitigs[u].out[udir].push_back({v, vdir, cov});
        if (!(u == v && (1 - vdir) == udir && (1 - udir) == vdir)) {
            unitigs[v].out[1 - vdir].push_back({u, (uint8_t)(1 - udir), cov});
        }
    }

    void remove_edge_one_way(uint32_t u, uint8_t udir, uint32_t v, uint8_t vdir) {
        auto& ev = unitigs[u].out[udir];
        ev.erase(std::remove_if(ev.begin(), ev.end(), [&](const Unitig::Edge& e){
            return e.to == v && e.to_dir == vdir;
        }), ev.end());
    }

    void remove_edge(uint32_t u, uint8_t udir, uint32_t v, uint8_t vdir) {
        remove_edge_one_way(u, udir, v, vdir);
        remove_edge_one_way(v, (uint8_t)(1 - vdir), u, (uint8_t)(1 - udir));
    }

    void kill_unitig(uint32_t u) {
        if (!unitigs[u].alive) return;
        for (int d = 0; d < 2; ++d) {
            auto copy = unitigs[u].out[d];
            for (const auto& e : copy) {
                remove_edge_one_way(e.to, (uint8_t)(1 - e.to_dir), u, (uint8_t)(1 - d));
            }
            unitigs[u].out[d].clear();
        }
        unitigs[u].alive = 0;
        unitigs[u].seq.clear();
    }

    void compact_dead_and_stats(uint64_t& n_alive, uint64_t& total_bp, uint64_t& n50, uint64_t& max_len) const {
        n_alive = 0; total_bp = 0; max_len = 0;
        std::vector<uint64_t> lens;
        lens.reserve(unitigs.size());
        for (const auto& u : unitigs) {
            if (!u.alive) continue;
            n_alive++;
            uint64_t l = u.seq.size();
            total_bp += l;
            if (l > max_len) max_len = l;
            lens.push_back(l);
        }
        std::sort(lens.begin(), lens.end(), std::greater<uint64_t>());
        n50 = 0;
        uint64_t cum = 0;
        for (uint64_t l : lens) {
            cum += l;
            if (cum * 2 >= total_bp) { n50 = l; break; }
        }
    }
};

} // namespace loom
