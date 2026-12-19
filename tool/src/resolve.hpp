#pragma once

#include "common.hpp"
#include "dbg.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <map>
#include <queue>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace loom {

struct InsertStats {
    bool valid = false;
    bool rf_orient = false;
    double med = 350.0;
    double mean = 350.0;
    double sd = 80.0;
    double p5 = 200.0;
    double p95 = 500.0;
    double ins_min = 100.0;
    double ins_max = 650.0;
    uint64_t n_pairs = 0;
};

struct AnchorHit {
    uint32_t uid = 0;
    uint32_t pos = 0; // start position of k-mer on forward unitig
    uint8_t is_rev = 0; // 1 if unitig k-mer matches rc(query k-mer)
};

// Sharded unique 31-mer index over UnitigGraph for fast read-to-unitig anchoring.
struct AnchorIndex {
    static constexpr int AK = 31;
    static constexpr int SHARDS = 32;
    struct Entry {
        uint32_t uid; // UINT32_MAX => non-unique (repeat)
        uint32_t pos; // bits 0..30 = pos, bit 31 = unitig_canonical_was_rev
    };
    std::vector<FlatHashMap<Kmer<1>, Entry>> shards;

    void build(const UnitigGraph& g, uint32_t min_unitig_len = 100) {
        shards.assign(SHARDS, FlatHashMap<Kmer<1>, Entry>{});
        size_t total_bp = 0;
        for (const auto& u : g.unitigs) {
            if (u.alive && u.seq.size() >= min_unitig_len && (int)u.seq.size() >= AK) {
                total_bp += u.seq.size();
            }
        }
        size_t per_shard = std::max<size_t>(64, (total_bp / 2) / SHARDS + 64);
        for (int s = 0; s < SHARDS; ++s) shards[s].reserve_pow2(per_shard);

        for (uint32_t uid = 0; uid < g.unitigs.size(); ++uid) {
            const auto& u = g.unitigs[uid];
            if (!u.alive || u.seq.size() < min_unitig_len || (int)u.seq.size() < AK) continue;
            const auto& seq = u.seq;
            Kmer<1> f{}, r{};
            for (int i = 0; i < AK; ++i) {
                int8_t b = char_to_base(seq[i]);
                if (b < 0) b = 0;
                f.push_back((uint8_t)b, AK);
                r.push_front(comp_base((uint8_t)b), AK);
            }
            auto put = [&](uint32_t pos) {
                bool urev = (r < f);
                const Kmer<1>& ck = urev ? r : f;
                bool ins = false;
                Entry* e = shards[ck.hash() & (SHARDS - 1)].upsert(ck, ins);
                if (ins) {
                    e->uid = uid;
                    e->pos = (pos & 0x7FFFFFFFU) | (urev ? 0x80000000U : 0U);
                } else {
                    e->uid = UINT32_MAX; // repetitive
                }
            };
            put(0);
            for (uint32_t i = AK; i < seq.size(); ++i) {
                int8_t b = char_to_base(seq[i]);
                if (b < 0) b = 0;
                f.push_back((uint8_t)b, AK);
                r.push_front(comp_base((uint8_t)b), AK);
                put(i - AK + 1);
            }
        }
    }

    // Map a decoded read to its unique agreeing unitig alignment.
    // Returns true if uniquely mapped:
    //   out_uid: unitig id
    //   out_start: estimated 0-based start of read on forward unitig
    //   out_rev: false if read matches forward strand of unitig, true if read matches rc(unitig)
    bool map_read(const uint8_t* bseq, uint32_t len, uint32_t& out_uid, int64_t& out_start, bool& out_rev, int step = 4) const {
        if ((int)len < AK) return false;
        Kmer<1> f{}, r{};
        for (int i = 0; i < AK; ++i) {
            f.push_back(bseq[i], AK);
            r.push_front(comp_base(bseq[i]), AK);
        }
        struct Vote { uint32_t uid; uint8_t rev; int64_t start; int cnt; };
        Vote votes[8];
        int nv = 0;
        int total_hits = 0;
        auto check = [&](uint32_t qpos) {
            bool qrev = (r < f);
            const Kmer<1>& ck = qrev ? r : f;
            const Entry* e = shards[ck.hash() & (SHARDS - 1)].find(ck);
            if (!e || e->uid == UINT32_MAX) return;
            total_hits++;
            bool urev = (e->pos & 0x80000000U) != 0;
            uint32_t upos = e->pos & 0x7FFFFFFFU;
            uint8_t r_is_rev = (qrev != urev) ? 1 : 0;
            // Read start on forward unitig:
            // if same strand (+): upos - qpos
            // if opp strand (-): (upos + AK) - (len - qpos)
            int64_t est_start = r_is_rev ? ((int64_t)upos + AK - (int64_t)(len - qpos)) : ((int64_t)upos - (int64_t)qpos);
            for (int i = 0; i < nv; ++i) {
                if (votes[i].uid == e->uid && votes[i].rev == r_is_rev && std::llabs(votes[i].start - est_start) <= 10) {
                    votes[i].cnt++;
                    return;
                }
            }
            if (nv < 8) votes[nv++] = {e->uid, r_is_rev, est_start, 1};
        };
        check(0);
        for (uint32_t i = AK; i < len; ++i) {
            f.push_back(bseq[i], AK);
            r.push_front(comp_base(bseq[i]), AK);
            uint32_t qpos = i - AK + 1;
            if ((qpos % (uint32_t)step) == 0 || i + 1 == len) check(qpos);
        }
        if (nv == 0) return false;
        int best = 0;
        for (int i = 1; i < nv; ++i) if (votes[i].cnt > votes[best].cnt) best = i;
        // Require strong majority (avoid chimeric/ambiguous anchor reads)
        if (votes[best].cnt * 5 < total_hits * 4) return false;
        if (nv > 1 && votes[best].cnt < 2) return false;
        out_uid = votes[best].uid;
        out_start = votes[best].start;
        out_rev = (votes[best].rev != 0);
        return true;
    }

    void clear() { std::vector<FlatHashMap<Kmer<1>, Entry>>().swap(shards); }
};

struct MappedPair {
    uint32_t r1_idx, r2_idx;
    uint32_t u1, u2;
    int64_t s1, s2;
    uint32_t l1, l2;
    uint8_t rev1, rev2;
    uint16_t lib_id;
};

// Map unmerged pairs to UnitigGraph and estimate per-library insert size distribution.
inline void map_pairs_and_estimate_inserts(
    const UnitigGraph& g,
    const ReadStore& reads,
    const AnchorIndex& idx,
    std::vector<MappedPair>& out_inter,
    std::vector<std::vector<std::pair<uint32_t, bool>>>& out_tip_reads, // (read_idx, needs_rc) per directed dead-end (2*uid + dir)
    std::vector<InsertStats>& out_stats,
    int threads)
{
    uint16_t max_lib = 0;
    for (const auto& r : reads.reads) if (r.lib_id > max_lib) max_lib = r.lib_id;
    size_t n_libs = (size_t)max_lib + 1;
    out_stats.assign(n_libs, InsertStats{});

    // Collect pair indices
    std::vector<uint32_t> pair_r1;
    pair_r1.reserve(reads.reads.size() / 2);
    for (size_t i = 0; i + 1 < reads.reads.size(); ++i) {
        if (reads.reads[i].kind == RK_PE_R1 && reads.reads[i + 1].kind == RK_PE_R2) {
            pair_r1.push_back((uint32_t)i);
            ++i;
        }
    }
    if (pair_r1.empty()) return;

    int nt = std::max(1, threads);
    std::vector<std::vector<std::vector<int64_t>>> t_ins_fr(nt, std::vector<std::vector<int64_t>>(n_libs));
    std::vector<std::vector<std::vector<int64_t>>> t_ins_rf(nt, std::vector<std::vector<int64_t>>(n_libs));
    std::vector<std::vector<MappedPair>> t_inter(nt);
    std::vector<std::vector<std::tuple<uint32_t, uint32_t, bool>>> t_tips(nt); // (end_id, read_idx, needs_rc)

    size_t chunk = (pair_r1.size() + nt - 1) / nt;
    auto worker = [&](int tid) {
        size_t lo = tid * chunk;
        size_t hi = std::min(pair_r1.size(), lo + chunk);
        std::vector<uint8_t> b1, b2;
        for (size_t pi = lo; pi < hi; ++pi) {
            uint32_t i1 = pair_r1[pi], i2 = i1 + 1;
            const auto& r1 = reads.reads[i1];
            const auto& r2 = reads.reads[i2];
            b1.resize(r1.len); b2.resize(r2.len);
            reads.decode_bases(r1, b1.data());
            reads.decode_bases(r2, b2.data());
            uint32_t u1 = 0, u2 = 0;
            int64_t s1 = 0, s2 = 0;
            bool rev1 = false, rev2 = false;
            bool m1 = idx.map_read(b1.data(), r1.len, u1, s1, rev1, 4);
            bool m2 = idx.map_read(b2.data(), r2.len, u2, s2, rev2, 4);
            if (m1 && m2) {
                if (u1 == u2) {
                    if (rev1 != rev2 && g.unitigs[u1].seq.size() >= 1000) {
                        if (!rev1 && rev2) {
                            int64_t ins = (s2 + (int64_t)r2.len) - s1;
                            if (ins >= 50 && ins <= 2500) {
                                t_ins_fr[tid][r1.lib_id].push_back(ins);
                            } else if (ins < 0 && -ins <= 2500) {
                                t_ins_rf[tid][r1.lib_id].push_back(-ins);
                            }
                        } else {
                            int64_t ins = (s1 + (int64_t)r1.len) - s2;
                            if (ins >= 50 && ins <= 2500) {
                                t_ins_fr[tid][r1.lib_id].push_back(ins);
                            } else if (ins < 0 && -ins <= 2500) {
                                t_ins_rf[tid][r1.lib_id].push_back(-ins);
                            }
                        }
                    }
                } else {
                    t_inter[tid].push_back({i1, i2, u1, u2, s1, s2, r1.len, r2.len, (uint8_t)rev1, (uint8_t)rev2, r1.lib_id});
                    // Also record mate as tip read if anchor points outward from a dead-end!
                    int64_t L1 = (int64_t)g.unitigs[u1].seq.size();
                    int64_t L2 = (int64_t)g.unitigs[u2].seq.size();
                    if (!rev1 && g.unitigs[u1].out[0].empty() && L1 - s1 <= 900) {
                        t_tips[tid].push_back({2 * u1 + 0, i2, true});
                    } else if (rev1 && g.unitigs[u1].out[1].empty() && s1 + (int64_t)r1.len <= 900) {
                        t_tips[tid].push_back({2 * u1 + 1, i2, false});
                    }
                    if (!rev2 && g.unitigs[u2].out[0].empty() && L2 - s2 <= 900) {
                        t_tips[tid].push_back({2 * u2 + 0, i1, true});
                    } else if (rev2 && g.unitigs[u2].out[1].empty() && s2 + (int64_t)r2.len <= 900) {
                        t_tips[tid].push_back({2 * u2 + 1, i1, false});
                    }
                }
            } else if (m1 && !m2) {
                int64_t L1 = (int64_t)g.unitigs[u1].seq.size();
                if (!rev1 && g.unitigs[u1].out[0].empty() && L1 - s1 <= 900) {
                    t_tips[tid].push_back({2 * u1 + 0, i2, true});
                } else if (rev1 && g.unitigs[u1].out[1].empty() && s1 + (int64_t)r1.len <= 900) {
                    t_tips[tid].push_back({2 * u1 + 1, i2, false});
                }
            } else if (!m1 && m2) {
                int64_t L2 = (int64_t)g.unitigs[u2].seq.size();
                if (!rev2 && g.unitigs[u2].out[0].empty() && L2 - s2 <= 900) {
                    t_tips[tid].push_back({2 * u2 + 0, i1, true});
                } else if (rev2 && g.unitigs[u2].out[1].empty() && s2 + (int64_t)r2.len <= 900) {
                    t_tips[tid].push_back({2 * u2 + 1, i1, false});
                }
            }
        }
    };
    if (nt == 1) worker(0);
    else {
        std::vector<std::thread> pool;
        for (int t = 0; t < nt; ++t) pool.emplace_back(worker, t);
        for (auto& th : pool) th.join();
    }

    for (size_t lib = 0; lib < n_libs; ++lib) {
        std::vector<int64_t> fr, rf;
        for (int t = 0; t < nt; ++t) {
            fr.insert(fr.end(), t_ins_fr[t][lib].begin(), t_ins_fr[t][lib].end());
            rf.insert(rf.end(), t_ins_rf[t][lib].begin(), t_ins_rf[t][lib].end());
        }
        bool use_rf = (rf.size() > fr.size() * 2);
        auto& v = use_rf ? rf : fr;
        if (v.size() >= 30) {
            std::sort(v.begin(), v.end());
            size_t n = v.size();
            InsertStats st;
            st.valid = true;
            st.rf_orient = use_rf;
            st.n_pairs = n;
            st.p5 = (double)v[n / 20];
            double p25 = (double)v[n / 4];
            st.med = (double)v[n / 2];
            double p75 = (double)v[(3 * n) / 4];
            st.p95 = (double)v[(19 * n) / 20];
            double p99 = (double)v[(99 * n) / 100];
            double iqr_sd = std::max(15.0, (p75 - p25) / 1.349);
            // Trimmed mean/sd within [p5, p95]
            size_t lo_i = n / 20, hi_i = (19 * n) / 20;
            double sum = 0.0;
            for (size_t i = lo_i; i < hi_i; ++i) sum += (double)v[i];
            st.mean = sum / (double)(hi_i - lo_i);
            double var = 0.0;
            for (size_t i = lo_i; i < hi_i; ++i) {
                double d = (double)v[i] - st.mean;
                var += d * d;
            }
            st.sd = std::max(iqr_sd, std::sqrt(var / (double)std::max<size_t>(1, hi_i - lo_i)));
            st.ins_min = std::max(50.0, std::min(st.p5 - 40.0, st.med - 3.5 * st.sd));
            st.ins_max = std::max(p99 + 80.0, st.med + 4.0 * st.sd);
            out_stats[lib] = st;
            std::cerr << "[resolve] lib=" << lib << " orient=" << (use_rf ? "RF" : "FR")
                      << " n=" << n << " med=" << (int)st.med << " p5=" << (int)st.p5
                      << " p95=" << (int)st.p95 << " sd=" << std::fixed << std::setprecision(1) << st.sd
                      << " range=[" << (int)st.ins_min << "," << (int)st.ins_max << "]\n";
        }
    }

    out_inter.clear();
    for (int t = 0; t < nt; ++t) {
        out_inter.insert(out_inter.end(), t_inter[t].begin(), t_inter[t].end());
    }
    out_tip_reads.assign(2 * g.unitigs.size(), {});
    for (int t = 0; t < nt; ++t) {
        for (const auto& tup : t_tips[t]) {
            out_tip_reads[std::get<0>(tup)].push_back({std::get<1>(tup), std::get<2>(tup)});
        }
    }
}

// Check exact/near-exact suffix(a) vs prefix(b) overlap for PE-confirmed gap closing.
inline int find_confirmed_overlap(const std::string& a, const std::string& b, int g_est, int max_ov) {
    int hi = std::min({max_ov, (int)a.size() - 1, (int)b.size() - 1});
    int lo = 10;
    if (g_est < 0) {
        // Expect overlap near -g_est
        hi = std::min(hi, -g_est + 120);
        lo = std::max(lo, -g_est - 120);
    }
    int best_ov = 0;
    int best_score = -1;
    for (int ov = hi; ov >= lo; --ov) {
        int lim = (ov < 18) ? 0 : (ov < 40 ? 1 : (ov / 30));
        int mm = 0;
        size_t sa = a.size() - (size_t)ov;
        for (int i = 0; i < ov; ++i) {
            if (a[sa + i] != b[i]) {
                if (++mm > lim) break;
            }
        }
        if (mm <= lim) {
            int sc = ov - 8 * mm;
            if (sc > best_score) {
                best_score = sc;
                best_ov = ov;
            }
        }
    }
    return best_ov;
}

// Tiny local k=21/31 DBG gap closer between oriented 3' end of a and 5' start of b.
// Returns gap sequence (empty if failed; sets closed=true even if 0-bp or negative overlap!).
inline bool local_gap_fill(
    const std::string& a, const std::string& b,
    const std::vector<std::string>& local_reads,
    int g_est, int ins_sd,
    std::string& out_merged)
{
    if (local_reads.empty() || g_est > 800 || g_est < -250) return false;
    int flank = std::min<int>(200, std::min<int>((int)a.size(), (int)b.size()));
    if (flank < 40) return false;
    std::string left = a.substr(a.size() - flank);
    std::string right = b.substr(0, flank);

    for (int lk : {25, 21, 31}) {
        if (flank < lk + 10) continue;
        // Build tiny local directed k-mer graph (both strands!)
        std::unordered_map<std::string, std::vector<std::string>> adj;
        auto add_seq = [&](const std::string& s) {
            if ((int)s.size() <= lk) return;
            for (size_t i = 0; i + (size_t)lk < s.size(); ++i) {
                std::string u = s.substr(i, lk);
                std::string v = s.substr(i + 1, lk);
                auto& vec = adj[u];
                if (std::find(vec.begin(), vec.end(), v) == vec.end()) vec.push_back(v);
            }
        };
        add_seq(left);
        add_seq(right);
        for (const auto& r : local_reads) {
            add_seq(r);
            add_seq(revcomp(r));
        }
        std::string start = left.substr(left.size() - lk);
        std::string goal = right.substr(0, lk);
        if (start == goal) {
            out_merged = a + b.substr(lk);
            return true;
        }
        // Bounded DFS/BFS allowing up to 2 valid simple paths to check UNIQUENESS!
        int max_steps = std::max(80, g_est + flank + std::max(180, 3 * ins_sd));
        if (max_steps > 1400) max_steps = 1400;
        std::vector<std::string> found_paths;
        // BFS from start keeping shortest paths up to max_steps; if >1 distinct path reaches goal, reject as ambiguous!
        struct State { std::string node; std::string added; int dist; };
        std::unordered_map<std::string, int> visited;
        std::queue<State> q;
        q.push({start, "", 0});
        visited[start] = 0;
        int explored = 0;
        while (!q.empty() && explored < 6000 && found_paths.size() < 2) {
            State cur = std::move(q.front()); q.pop();
            explored++;
            if (cur.dist >= max_steps) continue;
            auto it = adj.find(cur.node);
            if (it == adj.end()) continue;
            for (const auto& nxt : it->second) {
                std::string nadd = cur.added;
                nadd.push_back(nxt.back());
                if (nxt == goal) {
                    found_paths.push_back(nadd);
                    if (found_paths.size() >= 2) break;
                    continue;
                }
                auto vit = visited.find(nxt);
                if (vit != visited.end() && vit->second <= cur.dist + 1) continue;
                visited[nxt] = cur.dist + 1;
                q.push({nxt, std::move(nadd), cur.dist + 1});
            }
        }
        if (found_paths.size() == 1) {
            const std::string& p = found_paths[0];
            // p has length (dist) where dist == (gap_between_a_and_b + lk).
            // Check implied gap length against g_est!
            int gap_len = (int)p.size() - lk;
            int tol = std::max(180, 3 * ins_sd);
            if (gap_len >= -250 && std::abs(gap_len - g_est) <= tol) {
                // a + p + right_after_goal + rest of b
                out_merged = a;
                out_merged.append(p);
                out_merged.append(b.data() + lk, b.size() - lk);
                return true;
            }
        }
    }
    return false;
}

// Conservative paired-end repeat resolution on 2-in-2-out (and 1-in-2-out) repeat unitigs!
inline size_t resolve_repeats_pe(
    UnitigGraph& g,
    const std::vector<MappedPair>& inter,
    const std::vector<InsertStats>& stats)
{
    const int k = g.k;
    g.sort_edges();
    // Build link count map between oriented unitig pairs: ((u, u_out_dir), (v, v_in_dir)) -> count
    // An FR pair with R1 on u (fwd -> leaving u dir=0) and R2 on v (rev -> entering v dir=0) supports (u, 0) -> (v, 0)
    struct LinkKey {
        uint32_t u, v;
        uint8_t ud, vd;
        bool operator==(const LinkKey& o) const { return u == o.u && v == o.v && ud == o.ud && vd == o.vd; }
    };
    struct LinkKeyHash {
        size_t operator()(const LinkKey& x) const {
            return (size_t)mix64(((uint64_t)x.u << 32) ^ x.v ^ ((uint64_t)x.ud << 62) ^ ((uint64_t)x.vd << 63));
        }
    };
    struct LinkVal { int cnt = 0; double sum_dist = 0.0; };
    std::unordered_map<LinkKey, LinkVal, LinkKeyHash> links;

    for (const auto& mp : inter) {
        if (mp.lib_id >= stats.size() || !stats[mp.lib_id].valid) continue;
        const auto& st = stats[mp.lib_id];
        if (st.rf_orient) continue; // only FR for now
        // Determine outward exit directions on u1 and u2
        int64_t L1 = (int64_t)g.unitigs[mp.u1].seq.size();
        int64_t L2 = (int64_t)g.unitigs[mp.u2].seq.size();
        uint8_t d1 = mp.rev1 ? 1 : 0; // leaving u1 in direction of R1
        uint8_t d2 = mp.rev2 ? 1 : 0; // leaving u2 in direction of R2
        int64_t dist1 = (d1 == 0) ? (L1 - mp.s1) : (mp.s1 + (int64_t)mp.l1);
        int64_t dist2 = (d2 == 0) ? (L2 - mp.s2) : (mp.s2 + (int64_t)mp.l2);
        if (dist1 < 0 || dist2 < 0 || dist1 + dist2 > (int64_t)st.ins_max + 150) continue;
        // FR pair means entering u2 at (1 - d2) when leaving u1 at d1!
        uint8_t vd = (uint8_t)(1 - d2);
        LinkKey k1{mp.u1, mp.u2, d1, vd};
        links[k1].cnt++;
        links[k1].sum_dist += (double)(dist1 + dist2);
        // Symmetric reverse direction: leaving u2 at d2 enters u1 at (1 - d1)
        LinkKey k2{mp.u2, mp.u1, d2, (uint8_t)(1 - d1)};
        links[k2].cnt++;
        links[k2].sum_dist += (double)(dist1 + dist2);
    }

    auto get_link = [&](uint32_t a, uint8_t ad, uint32_t b, uint8_t bd) -> int {
        auto it = links.find({a, b, ad, bd});
        return it == links.end() ? 0 : it->second.cnt;
    };

    // Find clean 2-in-2-out repeat unitigs R where:
    //   out[1] = {(A1, A1_entry_dir_rev), (A2, A2_entry_dir_rev)}  (so A_i exits at 1-e.to_dir into R dir=0)
    //   out[0] = {(B1, B1_entry_dir),     (B2, B2_entry_dir)}      (so R exits at 0 into B_j at B_j_entry_dir)
    //   and A1, A2, B1, B2 are distinct alive non-R unitigs, and len(R) <= max_repeat_len!
    double max_ins = 600.0;
    for (const auto& st : stats) if (st.valid) max_ins = std::max(max_ins, st.ins_max);
    int max_rep_len = (int)max_ins - 20;

    size_t resolved = 0, cand_22 = 0;
    std::vector<uint8_t> touched(g.unitigs.size(), 0);
    for (uint32_t r = 0; r < g.unitigs.size(); ++r) {
        if (!g.unitigs[r].alive || g.unitigs[r].circular || touched[r]) continue;
        if ((int)g.unitigs[r].seq.size() > max_rep_len) continue;
        if (g.unitigs[r].out[0].size() != 2 || g.unitigs[r].out[1].size() != 2) continue;
        cand_22++;

        auto ia = g.unitigs[r].out[1][0];
        auto ib = g.unitigs[r].out[1][1];
        auto oa = g.unitigs[r].out[0][0];
        auto ob = g.unitigs[r].out[0][1];
        uint32_t A1 = ia.to, A2 = ib.to, B1 = oa.to, B2 = ob.to;
        if (A1 == r || A2 == r || B1 == r || B2 == r) continue;
        if (A1 == A2 || B1 == B2 || A1 == B1 || A1 == B2 || A2 == B1 || A2 == B2) continue;
        if (!g.unitigs[A1].alive || !g.unitigs[A2].alive || !g.unitigs[B1].alive || !g.unitigs[B2].alive) continue;
        if (touched[A1] || touched[A2] || touched[B1] || touched[B2]) continue;
        uint8_t A1d = (uint8_t)(1 - ia.to_dir), A2d = (uint8_t)(1 - ib.to_dir);
        uint8_t B1d = oa.to_dir, B2d = ob.to_dir;
        // Require each flank connects ONLY to R on this side (no extra branches!)
        if (g.unitigs[A1].out[A1d].size() != 1 || g.unitigs[A2].out[A2d].size() != 1 ||
            g.unitigs[B1].out[1 - B1d].size() != 1 || g.unitigs[B2].out[1 - B2d].size() != 1) continue;

        int c11 = get_link(A1, A1d, B1, B1d);
        int c22 = get_link(A2, A2d, B2, B2d);
        int c12 = get_link(A1, A1d, B2, B2d);
        int c21 = get_link(A2, A2d, B1, B1d);

        int diag = c11 + c22, anti = c12 + c21;
        bool pick_diag = false, pick_anti = false;
        if (anti == 0 && diag >= 3 && ((c11 >= 2 && c22 >= 1) || (c11 >= 1 && c22 >= 2))) pick_diag = true;
        else if (diag == 0 && anti >= 3 && ((c12 >= 2 && c21 >= 1) || (c12 >= 1 && c21 >= 2))) pick_anti = true;
        else if (anti == 0 && c11 >= 4 && c22 >= 1) pick_diag = true;
        else if (diag == 0 && c12 >= 4 && c21 >= 1) pick_anti = true;
        else if (anti == 0 && c11 == 1 && c22 == 1) pick_diag = true;
        else if (diag == 0 && c12 == 1 && c21 == 1) pick_anti = true;
        else if (c11 >= 2 && c22 >= 2 && c11 >= 5 * c12 && c22 >= 5 * c21) pick_diag = true;
        else if (c12 >= 2 && c21 >= 2 && c12 >= 5 * c11 && c21 >= 5 * c22) pick_anti = true;
        if (!pick_diag && !pick_anti) continue;

        // Verify implied path pairing matches coverages
        if (pick_anti) { std::swap(B1, B2); std::swap(B1d, B2d); }
        float max_ratio = (diag + anti == 2) ? 2.0f : 3.5f;
        auto cov_ok = [&](float a, float b) {
            if (a <= 0 || b <= 0) return true;
            float ratio = (a > b) ? (a / b) : (b / a);
            return ratio <= max_ratio;
        };
        if (!cov_ok(g.unitigs[A1].cov, g.unitigs[B1].cov) || !cov_ok(g.unitigs[A2].cov, g.unitigs[B2].cov)) continue;

        // Split R cleanly into two copies: insert R's sequence onto the end of A1 and A2, connect A1->B1 and A2->B2, kill R!
        std::string r_seq = g.unitigs[r].seq;
        if ((int)r_seq.size() <= k) continue;
        std::string r_tail = r_seq.substr(k); // length = len(R) - k
        std::string r_rc_tail = revcomp(r_seq).substr(k);

        auto attach_r_to_a = [&](uint32_t A, uint8_t Ad, uint32_t B, uint8_t Bd) {
            // Orient A so exit Ad is at 3' end, append r_tail, keep A's opposite-end edges, attach to (B, Bd)!
            auto in_edges = g.unitigs[A].out[1 - Ad];
            for (const auto& ie : in_edges) {
                g.remove_edge_one_way(ie.to, (uint8_t)(1 - ie.to_dir), A, Ad);
            }
            std::string sA = (Ad == 0) ? g.unitigs[A].seq : revcomp(g.unitigs[A].seq);
            sA.append(r_tail);
            g.unitigs[A].seq = std::move(sA);
            g.unitigs[A].out[0].clear();
            g.unitigs[A].out[1].clear();
            for (const auto& ie : in_edges) {
                g.unitigs[A].out[1].push_back(ie);
                g.unitigs[ie.to].out[1 - ie.to_dir].push_back({A, 0, ie.cov});
            }
            g.remove_edge_one_way(B, (uint8_t)(1 - Bd), r, 1);
            g.unitigs[A].out[0].push_back({B, Bd, std::min(g.unitigs[A].cov, g.unitigs[B].cov)});
            g.unitigs[B].out[1 - Bd].push_back({A, 1, std::min(g.unitigs[A].cov, g.unitigs[B].cov)});
        };

        // Detach R from all 4 flanks first? attach_r_to_a removes R from B; clean R cleanly below
        attach_r_to_a(A1, A1d, B1, B1d);
        attach_r_to_a(A2, A2d, B2, B2d);
        g.unitigs[r].out[0].clear();
        g.unitigs[r].out[1].clear();
        g.unitigs[r].alive = 0;
        g.unitigs[r].seq.clear();
        (void)r_rc_tail;
        touched[A1] = touched[A2] = touched[B1] = touched[B2] = touched[r] = 1;
        resolved++;
    }
    if (resolved > 0) {
        recompact_unitig_graph(g);
    }
    std::cerr << "[resolve] resolved 2-in-2-out repeats: " << resolved << " (cands=" << cand_22 << ")\n";
    return resolved;
}

// Close dead-end gaps using paired-end confirmed overlaps and tiny local DBG gap-filling.
inline size_t close_gaps_and_scaffold(
    UnitigGraph& g,
    const ReadStore& reads,
    const std::vector<MappedPair>& inter,
    const std::vector<std::vector<std::pair<uint32_t, bool>>>& tip_reads,
    const std::vector<InsertStats>& stats,
    bool enable_local_asm,
    bool enable_n_scaffold,
    int min_pe_gap_links = 2,
    int min_n_scaf_links = 4)
{
    g.sort_edges();
    struct GapKey {
        uint32_t u, v;
        uint8_t ud, vd;
        bool operator==(const GapKey& o) const { return u == o.u && v == o.v && ud == o.ud && vd == o.vd; }
    };
    struct GapKeyHash {
        size_t operator()(const GapKey& x) const {
            return (size_t)mix64(((uint64_t)x.u << 32) ^ x.v ^ ((uint64_t)x.ud << 62) ^ ((uint64_t)x.vd << 63));
        }
    };
    struct GapAgg {
        std::vector<double> gs;
        uint16_t lib_id = 0;
    };
    std::unordered_map<GapKey, GapAgg, GapKeyHash> gaps;

    for (const auto& mp : inter) {
        if (mp.lib_id >= stats.size() || !stats[mp.lib_id].valid) continue;
        const auto& st = stats[mp.lib_id];
        if (st.rf_orient) continue;
        if (!g.unitigs[mp.u1].alive || !g.unitigs[mp.u2].alive) continue;
        uint8_t d1 = mp.rev1 ? 1 : 0;
        uint8_t d2 = mp.rev2 ? 1 : 0;
        // Both must be dead-ends facing outward into the gap!
        if (!g.unitigs[mp.u1].out[d1].empty() || !g.unitigs[mp.u2].out[d2].empty()) continue;
        int64_t L1 = (int64_t)g.unitigs[mp.u1].seq.size();
        int64_t L2 = (int64_t)g.unitigs[mp.u2].seq.size();
        int64_t dist1 = (d1 == 0) ? (L1 - mp.s1) : (mp.s1 + (int64_t)mp.l1);
        int64_t dist2 = (d2 == 0) ? (L2 - mp.s2) : (mp.s2 + (int64_t)mp.l2);
        if (dist1 < 0 || dist2 < 0 || dist1 + dist2 > (int64_t)st.ins_max + 200) continue;
        double g_est = st.med - (double)(dist1 + dist2);
        if (g_est < -250.0 || g_est > st.ins_max) continue;

        // Canonicalize gap direction deterministically so (u, ud) -> (v, vd) is stored once!
        uint8_t vd = (uint8_t)(1 - d2); // entry dir of v
        GapKey k1{mp.u1, mp.u2, d1, vd};
        GapKey k2{mp.u2, mp.u1, d2, (uint8_t)(1 - d1)};
        bool pick1 = (k1.u < k2.u) || (k1.u == k2.u && k1.ud <= k2.ud);
        GapKey key = pick1 ? k1 : k2;
        auto& agg = gaps[key];
        agg.gs.push_back(g_est);
        agg.lib_id = mp.lib_id;
    }

    // Count outgoing links per dead-end to enforce STRICT mutual-best-zero-competitor!
    std::unordered_map<uint64_t, int> end_deg, end_deg_all;
    for (const auto& kv : gaps) {
        int cnt = (int)kv.second.gs.size();
        if (cnt < 1) continue;
        uint64_t e1 = ((uint64_t)kv.first.u << 1) | kv.first.ud;
        uint64_t e2 = ((uint64_t)kv.first.v << 1) | (1 - kv.first.vd);
        end_deg_all[e1]++;
        end_deg_all[e2]++;
        if (cnt >= 2) {
            end_deg[e1]++;
            end_deg[e2]++;
        }
    }

    struct Cand {
        GapKey key;
        int cnt;
        double g_med;
        double g_sd;
        uint16_t lib_id;
    };
    std::vector<Cand> cands;
    for (auto& kv : gaps) {
        int cnt = (int)kv.second.gs.size();
        if (cnt < 1) continue;
        uint64_t e1 = ((uint64_t)kv.first.u << 1) | kv.first.ud;
        uint64_t e2 = ((uint64_t)kv.first.v << 1) | (1 - kv.first.vd);
        if (cnt >= 2 && (end_deg[e1] > 1 || end_deg[e2] > 1)) continue;
        if (cnt == 1 && (end_deg_all[e1] > 1 || end_deg_all[e2] > 1)) continue;
        auto& gs = kv.second.gs;
        std::sort(gs.begin(), gs.end());
        double gmed = gs[gs.size() / 2];
        double mean = 0.0;
        for (double x : gs) mean += x;
        mean /= (double)gs.size();
        double var = 0.0;
        for (double x : gs) var += (x - mean) * (x - mean);
        double gsd = std::sqrt(var / (double)gs.size());
        cands.push_back({kv.first, cnt, gmed, gsd, kv.second.lib_id});
    }
    std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b){
        if (a.cnt != b.cnt) return a.cnt > b.cnt;
        if (a.key.u != b.key.u) return a.key.u < b.key.u;
        return a.key.v < b.key.v;
    });

    // Track union-find / active end replacement because merging u+v renames u!
    size_t n_ov = 0, n_local = 0, n_nscaf = 0;
    std::vector<uint8_t> used_end(2 * g.unitigs.size(), 0);
    for (const auto& c : cands) {
        uint32_t u = c.key.u, v = c.key.v;
        uint8_t ud = c.key.ud, vd = c.key.vd;
        if (!g.unitigs[u].alive || !g.unitigs[v].alive || u == v) continue;
        if (used_end[2 * u + ud] || used_end[2 * v + (1 - vd)]) continue;
        if (!g.unitigs[u].out[ud].empty() || !g.unitigs[v].out[1 - vd].empty()) continue;

        // Check moderate coverage consistency to avoid cross-species chimeras!
        float cu = g.unitigs[u].cov, cv = g.unitigs[v].cov;
        if (cu > 0 && cv > 0) {
            float ratio = cu > cv ? (cu / cv) : (cv / cu);
            if (ratio > 3.5f) continue;
        }
        // Only merge if opposite ends aren't changed (safe simple merge: keep remaining edges of u[1-ud] and v[vd])
        std::string su = (ud == 0) ? g.unitigs[u].seq : revcomp(g.unitigs[u].seq);
        std::string sv = (vd == 0) ? g.unitigs[v].seq : revcomp(g.unitigs[v].seq);

        std::string merged;
        bool ok = false;
        int mode = 0; // 1=overlap, 2=local_asm, 3=n_scaf

        // 1. Direct PE-confirmed end overlap (12+ bp for 1 link, 10+ bp for >=2 links)
        int min_req_ov = (c.cnt >= min_pe_gap_links) ? 10 : 12;
        int ov = find_confirmed_overlap(su, sv, (int)std::lround(c.g_med), std::max(g.k + 10, 220));
        if (ov >= min_req_ov) {
            merged = su;
            merged.append(sv.data() + ov, sv.size() - ov);
            ok = true; mode = 1;
        }

        // 2. Local DBG gap-filling assembly (unique DNA path is self-validating even for 1 link!)
        if (!ok && enable_local_asm && c.g_med >= -150.0 && c.g_med <= 600.0 &&
            (c.cnt >= min_pe_gap_links || (c.cnt == 1 && c.g_med <= 400.0))) {
            std::vector<std::string> lreads;
            auto add_tip = [&](uint32_t end_id, bool flip_for_gap) {
                if (end_id >= tip_reads.size()) return;
                for (const auto& pr : tip_reads[end_id]) {
                    std::string s = reads.decode_string(reads.reads[pr.first]);
                    if (pr.second ^ flip_for_gap) s = revcomp(s);
                    lreads.push_back(std::move(s));
                    if (lreads.size() >= 300) return;
                }
            };
            add_tip(2 * u + ud, false);
            add_tip(2 * v + (1 - vd), true);
            int isd = (c.lib_id < stats.size() && stats[c.lib_id].valid) ? (int)stats[c.lib_id].sd : 80;
            if (local_gap_fill(su, sv, lreads, (int)std::lround(c.g_med), isd, merged)) {
                ok = true; mode = 2;
            }
        }

        // 3. Ultra-conservative N-gap scaffolding (small accurate gaps with consistent coverage)
        if (!ok && enable_n_scaffold && c.cnt >= min_n_scaf_links &&
            c.g_med >= 1.0 && c.g_med <= 450.0 && c.g_sd <= 100.0) {
            float ratio = (cu > 0 && cv > 0) ? (cu > cv ? cu / cv : cv / cu) : 1.0f;
            if (ratio <= 2.5f) {
                int ng = std::max(1, (int)std::lround(c.g_med));
                merged = su;
                merged.append((size_t)ng, 'N');
                merged.append(sv);
                ok = true; mode = 3;
            }
        }

        if (!ok) continue;

        // Commit merge: replace u with merged string, migrate v's opposite-end edges onto u!
        // Note: only touch if neither u nor v has any already-used edge? Safe if we preserve u's 1-ud and v's vd!
        // To avoid corrupting cands referencing u or v by old id, mark both u and v ends as used in used_end!
        auto in_edges = g.unitigs[u].out[1 - ud];
        auto out_edges = g.unitigs[v].out[vd];
        for (const auto& ie : in_edges) g.remove_edge_one_way(ie.to, (uint8_t)(1 - ie.to_dir), u, ud);
        for (const auto& oe : out_edges) g.remove_edge_one_way(oe.to, (uint8_t)(1 - oe.to_dir), v, (uint8_t)(1 - vd));
        g.unitigs[v].out[0].clear();
        g.unitigs[v].out[1].clear();
        g.unitigs[v].alive = 0;
        g.unitigs[v].seq.clear();

        double lu = (double)su.size(), lv = (double)sv.size();
        g.unitigs[u].cov = (float)((cu * lu + cv * lv) / std::max(1.0, lu + lv));
        g.unitigs[u].seq = std::move(merged);
        g.unitigs[u].out[0].clear();
        g.unitigs[u].out[1].clear();
        for (const auto& ie : in_edges) {
            if (ie.to == v) continue;
            g.unitigs[u].out[1].push_back(ie);
            g.unitigs[ie.to].out[1 - ie.to_dir].push_back({u, 0, ie.cov});
        }
        for (const auto& oe : out_edges) {
            if (oe.to == u) continue;
            g.unitigs[u].out[0].push_back(oe);
            g.unitigs[oe.to].out[1 - oe.to_dir].push_back({u, 1, oe.cov});
        }
        // Mark all ends of u and v as touched for this round so no stale orientation is reused
        used_end[2 * u] = used_end[2 * u + 1] = used_end[2 * v] = used_end[2 * v + 1] = 1;
        if (mode == 1) n_ov++;
        else if (mode == 2) n_local++;
        else n_nscaf++;
    }
    std::cerr << "[resolve] gap-closing: pe_overlap=" << n_ov << " local_asm=" << n_local
              << " n_scaffold=" << n_nscaf << "\n";
    return n_ov + n_local + n_nscaf;
}

// Stitch unique dead-end pairs sharing an exact suffix-prefix overlap ov in [min_ov, max_ov].
// Indexes the first min_ov bases of every dead-end entry and scans the last max_ov bases of
// every dead-end exit; finds ALL exact overlap lengths in one O(dead_ends * max_ov) pass.
inline size_t stitch_unique_dead_end_overlaps(UnitigGraph& g, int min_ov = 35, int max_ov = 0) {
    if (max_ov <= 0) max_ov = std::max(min_ov, g.k - 1);
    if (min_ov < 25) min_ov = 25;
    if (max_ov < min_ov) return 0;
    g.sort_edges();

    auto hash_slice = [](const std::string& s, size_t off, size_t len) -> uint64_t {
        uint64_t h = 14695981039346656037ULL;
        for (size_t i = 0; i < len; ++i) {
            h ^= (uint64_t)(unsigned char)s[off + i];
            h *= 1099511628211ULL;
        }
        return h;
    };

    // Index all dead-end entries by their first min_ov bases (requiring uniqueness!)
    struct EndPos { uint32_t uid; uint8_t dir; };
    std::unordered_map<uint64_t, std::vector<EndPos>> pref_map;
    pref_map.reserve(g.unitigs.size());
    for (uint32_t v = 0; v < g.unitigs.size(); ++v) {
        const auto& uv = g.unitigs[v];
        if (!uv.alive || uv.circular || (int)uv.seq.size() < min_ov + 10) continue;
        if (uv.out[1].empty()) {
            pref_map[hash_slice(uv.seq, 0, (size_t)min_ov)].push_back({v, 0});
        }
        if (uv.out[0].empty()) {
            std::string rs = revcomp(uv.seq.substr(uv.seq.size() - (size_t)min_ov));
            pref_map[hash_slice(rs, 0, (size_t)min_ov)].push_back({v, 1});
        }
    }

    // Collect candidate exact overlaps (u, ud) -> (v, vd) of length ov in [min_ov, max_ov]
    struct Cand { uint32_t u, v; uint8_t ud, vd; int ov; };
    std::vector<Cand> cands;
    std::unordered_map<uint64_t, int> exit_hits, entry_hits;

    for (uint32_t u = 0; u < g.unitigs.size(); ++u) {
        const auto& uu = g.unitigs[u];
        if (!uu.alive || uu.circular || (int)uu.seq.size() < min_ov + 10) continue;
        for (uint8_t ud = 0; ud < 2; ++ud) {
            if (!uu.out[ud].empty()) continue;
            int tail_len = std::min<int>(max_ov, (int)uu.seq.size() - 10);
            std::string tail = (ud == 0) ? uu.seq.substr(uu.seq.size() - (size_t)tail_len)
                                         : revcomp(uu.seq.substr(0, (size_t)tail_len));
            for (int pos = 0; pos + min_ov <= tail_len; ++pos) {
                int ov = tail_len - pos;
                uint64_t h = hash_slice(tail, (size_t)pos, (size_t)min_ov);
                auto it = pref_map.find(h);
                if (it == pref_map.end() || it->second.size() != 1) continue;
                auto ep = it->second[0];
                if (ep.uid == u) continue;
                const auto& vv = g.unitigs[ep.uid];
                if ((int)vv.seq.size() < ov + 1) continue;
                std::string pref = (ep.dir == 0) ? vv.seq.substr(0, (size_t)ov)
                                                 : revcomp(vv.seq.substr(vv.seq.size() - (size_t)ov));
                if (tail.compare((size_t)pos, (size_t)ov, pref) != 0) continue;
                // Canonicalize pair so (u,ud)->(v,vd) and its rc are stored once
                Cand m1{u, ep.uid, ud, ep.dir, ov};
                Cand m2{ep.uid, u, (uint8_t)(1 - ep.dir), (uint8_t)(1 - ud), ov};
                bool take1 = (m1.u < m2.u) || (m1.u == m2.u && m1.ud <= m2.ud);
                if (take1) cands.push_back(m1);
                exit_hits[((uint64_t)m1.u << 1) | m1.ud]++;
                entry_hits[((uint64_t)m1.v << 1) | (1 - m1.vd)]++;
                break; // longest exact overlap for this exit
            }
        }
    }

    // Sort longest overlap first, then deterministic tie-break
    std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b){
        if (a.ov != b.ov) return a.ov > b.ov;
        if (a.u != b.u) return a.u < b.u;
        if (a.v != b.v) return a.v < b.v;
        return a.ud < b.ud;
    });

    // Global graph uniqueness filter: reject any candidate whose overlap start/end 31-mers
    // appear more than 2 times across the entire UnitigGraph (blocks stitching across repeats!).
    constexpr int UK = 31;
    std::unordered_map<uint64_t, uint8_t> cand_kmer_cnt;
    cand_kmer_cnt.reserve(cands.size() * 4 + 16);
    auto encode_k31 = [](const std::string& s, size_t off, Kmer<1>& out) -> bool {
        if (off + UK > s.size()) return false;
        out = Kmer<1>{};
        for (int i = 0; i < UK; ++i) {
            int8_t b = char_to_base(s[off + i]);
            if (b < 0) return false;
            out.push_back((uint8_t)b, UK);
        }
        return true;
    };
    struct CandEnds { uint64_t h_start = 0, h_end = 0; bool valid = false; };
    std::vector<CandEnds> cends(cands.size());
    for (size_t ci = 0; ci < cands.size(); ++ci) {
        const auto& m = cands[ci];
        if (m.ov < UK) continue;
        if (exit_hits[((uint64_t)m.u << 1) | m.ud] != 1) continue;
        if (entry_hits[((uint64_t)m.v << 1) | (1 - m.vd)] != 1) continue;
        const auto& uu = g.unitigs[m.u];
        std::string tail = (m.ud == 0) ? uu.seq.substr(uu.seq.size() - (size_t)m.ov)
                                       : revcomp(uu.seq.substr(0, (size_t)m.ov));
        Kmer<1> ks, ke;
        if (encode_k31(tail, 0, ks) && encode_k31(tail, (size_t)(m.ov - UK), ke)) {
            bool rev = false;
            uint64_t hs = ks.canonical(UK, rev).hash();
            uint64_t he = ke.canonical(UK, rev).hash();
            cand_kmer_cnt[hs] = 0;
            cand_kmer_cnt[he] = 0;
            cends[ci] = {hs, he, true};
        }
    }
    if (!cand_kmer_cnt.empty()) {
        for (const auto& u : g.unitigs) {
            if (!u.alive || (int)u.seq.size() < UK) continue;
            Kmer<1> f{}, r{};
            int valid = 0;
            for (size_t i = 0; i < u.seq.size(); ++i) {
                int8_t b = char_to_base(u.seq[i]);
                if (b < 0) { valid = 0; continue; }
                f.push_back((uint8_t)b, UK);
                r.push_front(comp_base((uint8_t)b), UK);
                if (++valid >= UK) {
                    uint64_t h = (r < f ? r : f).hash();
                    auto it = cand_kmer_cnt.find(h);
                    if (it != cand_kmer_cnt.end() && it->second < 250) it->second++;
                }
            }
        }
    }

    size_t total_stitched = 0, rejected_rep = 0;
    for (size_t ci = 0; ci < cands.size(); ++ci) {
        const auto& m = cands[ci];
        if (exit_hits[((uint64_t)m.u << 1) | m.ud] != 1) continue;
        if (entry_hits[((uint64_t)m.v << 1) | (1 - m.vd)] != 1) continue;
        if (cends[ci].valid) {
            if (cand_kmer_cnt[cends[ci].h_start] > 2 || cand_kmer_cnt[cends[ci].h_end] > 2) {
                rejected_rep++;
                continue;
            }
        }
        uint32_t u = m.u, v = m.v;
        uint8_t ud = m.ud, vd = m.vd;
        int ov = m.ov;
        if (!g.unitigs[u].alive || !g.unitigs[v].alive || u == v) continue;
        if (!g.unitigs[u].out[ud].empty() || !g.unitigs[v].out[1 - vd].empty()) continue;
        float cu = g.unitigs[u].cov, cv = g.unitigs[v].cov;
        if (ov < 50 && cu > 0 && cv > 0) {
            float ratio = cu > cv ? cu / cv : cv / cu;
            if (ratio > 4.0f) continue;
        }
        std::string su = (ud == 0) ? g.unitigs[u].seq : revcomp(g.unitigs[u].seq);
        std::string sv = (vd == 0) ? g.unitigs[v].seq : revcomp(g.unitigs[v].seq);
        if ((int)su.size() < ov + 1 || (int)sv.size() < ov + 1) continue;
        if (su.compare(su.size() - (size_t)ov, (size_t)ov, sv, 0, (size_t)ov) != 0) continue;

        auto in_edges = g.unitigs[u].out[1 - ud];
        auto out_edges = g.unitigs[v].out[vd];
        bool self_loop_uv = false;
        for (const auto& ie : in_edges) if (ie.to == u || ie.to == v) self_loop_uv = true;
        for (const auto& oe : out_edges) if (oe.to == u || oe.to == v) self_loop_uv = true;
        if (self_loop_uv) continue;

        for (const auto& ie : in_edges) g.remove_edge_one_way(ie.to, (uint8_t)(1 - ie.to_dir), u, ud);
        for (const auto& oe : out_edges) g.remove_edge_one_way(oe.to, (uint8_t)(1 - oe.to_dir), v, (uint8_t)(1 - vd));
        g.unitigs[v].out[0].clear();
        g.unitigs[v].out[1].clear();
        g.unitigs[v].alive = 0;
        g.unitigs[v].seq.clear();

        double lu = (double)su.size(), lv = (double)sv.size();
        g.unitigs[u].cov = (float)((cu * lu + cv * lv) / std::max(1.0, lu + lv));
        su.append(sv.data() + ov, sv.size() - (size_t)ov);
        g.unitigs[u].seq = std::move(su);
        g.unitigs[u].out[0].clear();
        g.unitigs[u].out[1].clear();
        for (const auto& ie : in_edges) {
            g.unitigs[u].out[1].push_back(ie);
            g.unitigs[ie.to].out[1 - ie.to_dir].push_back({u, 0, ie.cov});
        }
        for (const auto& oe : out_edges) {
            g.unitigs[u].out[0].push_back(oe);
            g.unitigs[oe.to].out[1 - oe.to_dir].push_back({u, 1, oe.cov});
        }
        total_stitched++;
    }
    if (total_stitched > 0) recompact_unitig_graph(g);
    std::cerr << "[stitch] exact unique dead-end overlaps merged (ov in [" << min_ov << "," << max_ov
              << "]): " << total_stitched << " (rejected_repeat=" << rejected_rep << ")\n";
    return total_stitched;
}

// Trim residual exact suffix-prefix self-overlap on circular contigs and drop near-duplicate contained contigs.
inline void deduplicate_and_circularize(std::vector<std::string>& contigs, size_t min_len = 500) {
    // 1. Check exact self-overlap (length 25 .. min(500, L/2)) on >= 1000 bp contigs
    size_t n_circ_trim = 0;
    for (auto& s : contigs) {
        if (s.size() < 1000) continue;
        size_t hi = std::min<size_t>(500, s.size() / 2);
        for (size_t ov = hi; ov >= 25; --ov) {
            if (std::memcmp(s.data(), s.data() + s.size() - ov, ov) == 0) {
                s.resize(s.size() - ov);
                n_circ_trim++;
                break;
            }
        }
    }

    // 2. Sort longest-first and drop any shorter contig whose 31-mers are >= 96% contained in a longer contig!
    std::sort(contigs.begin(), contigs.end(), [](const std::string& a, const std::string& b){
        if (a.size() != b.size()) return a.size() > b.size();
        return a < b;
    });
    constexpr int DK = 31;
    std::unordered_set<uint64_t> seen_hashes;
    seen_hashes.reserve(contigs.size() * 64);
    std::vector<std::string> out;
    out.reserve(contigs.size());
    size_t dropped = 0;

    auto sample_kmers = [&](const std::string& s, std::vector<uint64_t>& out_h) {
        out_h.clear();
        if ((int)s.size() < DK) return;
        Kmer<1> f{}, r{};
        int valid = 0;
        for (size_t i = 0; i < s.size(); ++i) {
            int8_t b = char_to_base(s[i]);
            if (b < 0) { valid = 0; continue; }
            f.push_back((uint8_t)b, DK);
            r.push_front(comp_base((uint8_t)b), DK);
            if (++valid >= DK) {
                // Use every 5th valid position to keep memory tiny? Actually sample all positions in shorter contigs
                // and hash-sampled (1/8) minimizer-like? Wait: if we sample by position mod 5, shifted contigs miss!
                // Sample by HASH: keep k-mers with (h & 7) == 0! Shift-invariant!!
                uint64_t h = (r < f ? r : f).hash();
                if ((h & 7ULL) == 0ULL) out_h.push_back(h);
            }
        }
    };

    std::vector<uint64_t> hs;
    for (auto& s : contigs) {
        if (s.size() < min_len) continue;
        sample_kmers(s, hs);
        if (hs.size() >= 15) {
            size_t hit = 0;
            for (uint64_t h : hs) if (seen_hashes.find(h) != seen_hashes.end()) hit++;
            if (hit * 100 >= hs.size() * 96) {
                dropped++;
                continue;
            }
        }
        for (uint64_t h : hs) seen_hashes.insert(h);
        out.push_back(std::move(s));
    }
    contigs.swap(out);
    std::cerr << "[dedup] circular_trimmed=" << n_circ_trim << " dropped_contained=" << dropped
              << " remaining=" << contigs.size() << "\n";
}

} // namespace loom
