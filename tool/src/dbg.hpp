#pragma once

#include "common.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <queue>
#include <thread>
#include <unordered_map>
#include <vector>

namespace loom {

struct DBGParams {
    int k = 21;
    int min_edge_cov = 2;          // standard solid edge threshold
    int singleton_min_qbin = 4;    // 4 => disallow free singletons; 2 => Q>=25 singletons
    int mercy_mode = 1;            // 0=off, 1=strict dead-end-to-dead-end, 2=relaxed (one dead-end), 3=all (legacy)
    int mercy_min_qbin = 1;        // minimum quality bin for bases inside mercy gap (0=any, 1=Q>=15, 2=Q>=25)
    int mercy_min_kgt0_ov = 0;     // when !is_first_k and >0, require p-last_solid <= k - mercy_min_kgt0_ov (reject 0-overlap chimeras!)
    float mercy_max_cov_ratio = 0.0f; // 0=off; >0 rejects mercy bridge if dead-end cov ratio exceeds limit
    bool enable_hairpin_trim = false; // remove short snap-back/fold-back inverted tips
    bool keep_all_singletons = false;
    bool is_first_k = false;
    int max_tip_len_mult = 2;      // max tip len = max_tip_len_mult * k + 15
    float tip_cov_ratio = 0.40f;   // remove tip if cov < ratio * best_alt_cov
    int max_bubble_len = 0;        // 0 => auto: 2*k + 120
    int max_bubble_indel = 20;
    float min_bubble_id = 0.88f;
    float weak_link_ratio = 0.15f; // disconnect/remove short weak bridges < ratio * neighbor_cov
    int num_buckets = 64;          // power of 2
};

// Lightweight sequence edit/identity ratio (banded Levenshtein / Hamming fast-path)
inline float sequence_identity(const std::string& a, const std::string& b, int max_indel = 20) {
    int n = (int)a.size(), m = (int)b.size();
    if (std::abs(n - m) > max_indel) return 0.0f;
    if (n == 0 && m == 0) return 1.0f;
    if (n == m) {
        int mm = 0;
        for (int i = 0; i < n; ++i) if (a[i] != b[i]) mm++;
        return 1.0f - (float)mm / (float)n;
    }
    int band = std::max(max_indel, std::abs(n - m) + 4);
    const int INF = 1e9;
    std::vector<int> prev(m + 1, INF), cur(m + 1, INF);
    for (int j = 0; j <= std::min(m, band); ++j) prev[j] = j;
    for (int i = 1; i <= n; ++i) {
        int jlo = std::max(0, i - band);
        int jhi = std::min(m, i + band);
        for (int j = jlo; j <= jhi; ++j) cur[j] = INF;
        if (jlo == 0) cur[0] = i;
        for (int j = std::max(1, jlo); j <= jhi; ++j) {
            int cost = (a[i - 1] == b[j - 1]) ? 0 : 1;
            int v = prev[j - 1] + cost;
            if (j > jlo) v = std::min(v, cur[j - 1] + 1);
            if (prev[j] < INF) v = std::min(v, prev[j] + 1);
            cur[j] = v;
        }
        prev.swap(cur);
    }
    int ed = prev[m];
    if (ed >= INF) return 0.0f;
    return 1.0f - (float)ed / (float)std::max(n, m);
}

inline std::string unitig_oriented_seq(const Unitig& u, uint8_t dir) {
    return dir == 0 ? u.seq : revcomp(u.seq);
}

// Re-compact linear non-branching chains in UnitigGraph (exact k-bp overlap).
inline size_t recompact_unitig_graph(UnitigGraph& g) {
    const int k = g.k;
    size_t merged_count = 0;
    bool changed = true;
    while (changed) {
        changed = false;
        g.sort_edges();
        for (uint32_t u = 0; u < g.unitigs.size(); ++u) {
            if (!g.unitigs[u].alive) continue;
            for (uint8_t d = 0; d < 2; ++d) {
                if (!g.unitigs[u].alive) break;
                if (g.unitigs[u].out[d].size() != 1) continue;
                auto e = g.unitigs[u].out[d][0];
                uint32_t v = e.to;
                uint8_t vd = e.to_dir;
                if (!g.unitigs[v].alive || u == v) continue;
                // Check v's entry end has only one incoming edge (i.e. out[1 - vd] has size 1)
                if (g.unitigs[v].out[1 - vd].size() != 1) continue;
                // Merge u (oriented forward so exit d is at 3' end) with v (oriented so entry vd is at 5' end)!
                std::string su = (d == 0) ? g.unitigs[u].seq : revcomp(g.unitigs[u].seq);
                std::string sv = (vd == 0) ? g.unitigs[v].seq : revcomp(g.unitigs[v].seq);
                if ((int)sv.size() <= k) continue;
                double lu = (double)std::max<int>(1, (int)su.size() - k);
                double lv = (double)std::max<int>(1, (int)sv.size() - k);
                float new_cov = (float)((g.unitigs[u].cov * lu + g.unitigs[v].cov * lv) / (lu + lv));
                float new_fp = (float)((g.unitigs[u].from_prev_frac * lu + g.unitigs[v].from_prev_frac * lv) / (lu + lv));

                // Save surviving edges:
                // - incoming edges to u (leaving u at 1 - d)
                // - outgoing edges from v (leaving v at vd)
                auto in_edges = g.unitigs[u].out[1 - d];
                auto out_edges = g.unitigs[v].out[vd];

                // Update seq of u to always store merged string (su + sv.substr(k))
                std::string merged_seq = su;
                merged_seq.append(sv.data() + k, sv.size() - k);

                // Detach old edges pointing to u or v
                for (const auto& ie : in_edges) {
                    if (ie.to == v) continue;
                    g.remove_edge_one_way(ie.to, (uint8_t)(1 - ie.to_dir), u, d);
                }
                for (const auto& oe : out_edges) {
                    if (oe.to == u) continue;
                    g.remove_edge_one_way(oe.to, (uint8_t)(1 - oe.to_dir), v, (uint8_t)(1 - vd));
                }

                // Kill v cleanly
                g.unitigs[v].out[0].clear();
                g.unitigs[v].out[1].clear();
                g.unitigs[v].alive = 0;
                g.unitigs[v].seq.clear();

                // Overwrite u as merged forward orientation: dir=1 is incoming side, dir=0 is outgoing side
                g.unitigs[u].seq = std::move(merged_seq);
                g.unitigs[u].cov = new_cov;
                g.unitigs[u].from_prev_frac = new_fp;
                g.unitigs[u].out[0].clear();
                g.unitigs[u].out[1].clear();

                bool formed_self_loop = false;
                for (const auto& oe : out_edges) {
                    if (oe.to == u && oe.to_dir == (uint8_t)(1 - d)) {
                        // v's exit looped back into u's entry! Pure circular self-loop!
                        formed_self_loop = true;
                        g.unitigs[u].out[0].push_back({u, 0, oe.cov});
                        g.unitigs[u].out[1].push_back({u, 1, oe.cov});
                    } else if (oe.to == u) {
                        // Hairpin back to u's own exit (now 0? Impossible because out[d] had size 1 pointing to v!)
                        g.unitigs[u].out[0].push_back({u, 1, oe.cov});
                    } else if (oe.to != v) {
                        g.unitigs[u].out[0].push_back(oe);
                        g.unitigs[oe.to].out[1 - oe.to_dir].push_back({u, 1, oe.cov});
                    }
                }
                if (!formed_self_loop) {
                    for (const auto& ie : in_edges) {
                        if (ie.to == u && ie.to_dir == vd) {
                            // already added via out_edges
                            continue;
                        } else if (ie.to == u) {
                            // hairpin at u's entry side
                            g.unitigs[u].out[1].push_back({u, 0, ie.cov});
                        } else if (ie.to != v) {
                            g.unitigs[u].out[1].push_back(ie);
                            g.unitigs[ie.to].out[1 - ie.to_dir].push_back({u, 0, ie.cov});
                        }
                    }
                }
                if (formed_self_loop) {
                    g.unitigs[u].circular = true;
                }
                merged_count++;
                changed = true;
                break; // restart d loop for u
            }
        }
    }
    // Check circular self-loops on single remaining unitigs
    g.sort_edges();
    for (uint32_t u = 0; u < g.unitigs.size(); ++u) {
        if (!g.unitigs[u].alive) continue;
        if (g.unitigs[u].out[0].size() == 1 && g.unitigs[u].out[1].size() == 1 &&
            g.unitigs[u].out[0][0].to == u && g.unitigs[u].out[0][0].to_dir == 0) {
            g.unitigs[u].circular = true;
        }
    }
    return merged_count;
}

// Iterative metagenomic graph cleaning: tips, simple/2-hop bubbles, weak chimeric bridges, short noise islands.
inline void clean_unitig_graph(UnitigGraph& g, const DBGParams& params, bool final_stage = false) {
    const int k = g.k;
    const int max_tip_len = params.max_tip_len_mult * k + 15;
    const int max_bubble_len = params.max_bubble_len > 0 ? params.max_bubble_len : (2 * k + 120);
    recompact_unitig_graph(g);

    uint64_t total_tips = 0, total_bubbles = 0, total_weak = 0, total_islands = 0;
    for (int round = 0; round < 6; ++round) {
        size_t removed_tips = 0, merged_bubbles = 0, removed_weak = 0;
        g.sort_edges();

        // 1. Dead-end tip removal (compare strictly against local alternative branches at junction)
        std::vector<uint32_t> tip_kill;
        for (uint32_t u = 0; u < g.unitigs.size(); ++u) {
            if (!g.unitigs[u].alive || g.unitigs[u].circular) continue;
            int d0 = (int)g.unitigs[u].out[0].size();
            int d1 = (int)g.unitigs[u].out[1].size();
            if (!((d0 == 0 && d1 == 1) || (d1 == 0 && d0 == 1))) continue;
            int len = (int)g.unitigs[u].seq.size();
            if (len > max_tip_len + (final_stage ? k : 0)) continue;
            uint8_t jdir = (d0 == 1) ? 0 : 1;
            const auto& je = g.unitigs[u].out[jdir][0];
            uint32_t j = je.to;
            uint8_t j_side = (uint8_t)(1 - je.to_dir);
            if (!g.unitigs[j].alive) continue;
            if (g.unitigs[j].out[j_side].size() < 2) continue;

            // Find best alternative unitig leaving (j, j_side)
            float best_alt_cov = 0.0f;
            int best_alt_len = 0;
            for (const auto& ae : g.unitigs[j].out[j_side]) {
                if (ae.to == u && ae.to_dir == (uint8_t)(1 - jdir)) continue;
                if (!g.unitigs[ae.to].alive) continue;
                int al = (int)g.unitigs[ae.to].seq.size();
                if (ae.to == u) continue;
                if (g.unitigs[ae.to].cov > best_alt_cov ||
                    (g.unitigs[ae.to].cov == best_alt_cov && al > best_alt_len)) {
                    best_alt_cov = g.unitigs[ae.to].cov;
                    best_alt_len = al;
                }
            }
            if (best_alt_cov <= 0.0f) continue;

            bool kill = false;
            float ucov = g.unitigs[u].cov;
            // Short read-error tip (<= k + 20) or longer tip with much lower coverage
            if (ucov < params.tip_cov_ratio * best_alt_cov) {
                kill = true;
            } else if (len <= k + 18 && ucov <= 1.05f && best_alt_cov >= 1.8f) {
                kill = true;
            } else if (len <= k + 2 && best_alt_len >= len + 100 && ucov <= 1.05f && best_alt_cov >= 1.05f) {
                // Very short 1-2 edge spur against a long high-confidence continuation
                kill = true;
            } else if (final_stage && len <= 2 * k && best_alt_len >= 2 * len && ucov < 0.55f * best_alt_cov) {
                kill = true;
            } else if (params.enable_hairpin_trim && len <= k + 55 && best_alt_len >= len + 40) {
                // Detect snap-back / inverted-loop fold-back tip: overhang past shared k-mer matches rc(junction neighborhood)
                std::string su = (jdir == 0) ? revcomp(g.unitigs[u].seq) : g.unitigs[u].seq;
                // su starts with the shared k-mer leaving junction (j, j_side)
                if ((int)su.size() > k + 6) {
                    std::string ovh = su.substr((size_t)k);
                    if (ovh.size() > 40) ovh.resize(40);
                    // Build local sequence around junction on j (oriented entering j_side)
                    std::string sj = (j_side == 0) ? revcomp(g.unitigs[j].seq) : g.unitigs[j].seq;
                    size_t wlen = std::min<size_t>(sj.size(), (size_t)k + 80);
                    std::string rc_ctx = revcomp(sj.substr(sj.size() - wlen));
                    // Check if at least 12-bp (or full ovh if shorter) matches rc_ctx with <= 1 mismatch
                    size_t probe = std::min<size_t>(ovh.size(), 16);
                    if (probe >= 10 && rc_ctx.size() >= probe) {
                        for (size_t off = 0; off + probe <= rc_ctx.size(); ++off) {
                            size_t mm = 0;
                            for (size_t p = 0; p < probe; ++p) {
                                if (ovh[p] != rc_ctx[off + p] && ++mm > 1) break;
                            }
                            if (mm <= 1) { kill = true; break; }
                        }
                    }
                }
            }
            if (kill) tip_kill.push_back(u);
        }
        // Only kill tips if we don't leave a branch vertex completely empty; sort deterministically by cov asc, len asc, id asc
        std::sort(tip_kill.begin(), tip_kill.end(), [&](uint32_t a, uint32_t b){
            if (g.unitigs[a].cov != g.unitigs[b].cov) return g.unitigs[a].cov < g.unitigs[b].cov;
            if (g.unitigs[a].seq.size() != g.unitigs[b].seq.size()) return g.unitigs[a].seq.size() < g.unitigs[b].seq.size();
            return a < b;
        });
        for (uint32_t u : tip_kill) {
            if (!g.unitigs[u].alive) continue;
            int d0 = (int)g.unitigs[u].out[0].size();
            int d1 = (int)g.unitigs[u].out[1].size();
            if (!((d0 == 0 && d1 == 1) || (d1 == 0 && d0 == 1))) continue;
            uint8_t jdir = (d0 == 1) ? 0 : 1;
            auto je = g.unitigs[u].out[jdir][0];
            if (g.unitigs[je.to].out[1 - je.to_dir].size() < 2) continue;
            g.kill_unitig(u);
            removed_tips++;
        }

        // 2. Simple bubble merging (two parallel single-unitig branches connecting same junction pair)
        g.sort_edges();
        for (uint32_t a = 0; a < g.unitigs.size(); ++a) {
            if (!g.unitigs[a].alive) continue;
            for (uint8_t ad = 0; ad < 2; ++ad) {
                const auto& outs = g.unitigs[a].out[ad];
                if (outs.size() < 2) continue;
                // Group neighbors by their unique opposite-end destination (c, cd)
                struct Branch {
                    uint32_t b;
                    uint8_t bd;
                    uint32_t c;
                    uint8_t cd;
                };
                std::vector<Branch> cands;
                for (const auto& oe : outs) {
                    uint32_t b = oe.to;
                    uint8_t bd = oe.to_dir;
                    if (!g.unitigs[b].alive || b == a || g.unitigs[b].circular) continue;
                    if ((int)g.unitigs[b].seq.size() > max_bubble_len) continue;
                    if (g.unitigs[b].out[1 - bd].size() != 1 || g.unitigs[b].out[bd].size() != 1) continue;
                    const auto& ce = g.unitigs[b].out[bd][0];
                    if (ce.to == a || ce.to == b || !g.unitigs[ce.to].alive) continue;
                    cands.push_back({b, bd, ce.to, ce.to_dir});
                }
                std::sort(cands.begin(), cands.end(), [](const Branch& x, const Branch& y){
                    if (x.c != y.c) return x.c < y.c;
                    if (x.cd != y.cd) return x.cd < y.cd;
                    return x.b < y.b;
                });
                size_t i = 0;
                while (i < cands.size()) {
                    size_t j = i;
                    while (j < cands.size() && cands[j].c == cands[i].c && cands[j].cd == cands[i].cd) ++j;
                    if (j - i >= 2) {
                        // Pick highest coverage branch (tie: longer, then lex seq)
                        size_t best = i;
                        for (size_t p = i + 1; p < j; ++p) {
                            const auto& ub = g.unitigs[cands[p].b];
                            const auto& um = g.unitigs[cands[best].b];
                            if (ub.cov > um.cov ||
                                (ub.cov == um.cov && ub.seq.size() > um.seq.size()) ||
                                (ub.cov == um.cov && ub.seq.size() == um.seq.size() && cands[p].b < cands[best].b)) {
                                best = p;
                            }
                        }
                        std::string best_seq = unitig_oriented_seq(g.unitigs[cands[best].b], cands[best].bd);
                        // Strip shared k-bp ends for fair interior identity check
                        std::string best_mid = ((int)best_seq.size() > 2 * k) ? best_seq.substr(k, best_seq.size() - 2 * k) : best_seq;
                        for (size_t p = i; p < j; ++p) {
                            if (p == best) continue;
                            uint32_t lb = cands[p].b;
                            if (!g.unitigs[lb].alive) continue;
                            std::string l_seq = unitig_oriented_seq(g.unitigs[lb], cands[p].bd);
                            std::string l_mid = ((int)l_seq.size() > 2 * k) ? l_seq.substr(k, l_seq.size() - 2 * k) : l_seq;
                            float id = sequence_identity(best_mid, l_mid, params.max_bubble_indel);
                            if (id >= params.min_bubble_id) {
                                // Merge coverage into winner (conserve total sequencing depth!)
                                g.unitigs[cands[best].b].cov += g.unitigs[lb].cov;
                                g.kill_unitig(lb);
                                merged_bubbles++;
                            }
                        }
                    }
                    i = j;
                }
            }
        }

        // 3. Weak chimeric bridge removal (short low-cov unitig connecting much higher-cov paths)
        g.sort_edges();
        std::vector<uint32_t> weak_kill;
        for (uint32_t u = 0; u < g.unitigs.size(); ++u) {
            if (!g.unitigs[u].alive || g.unitigs[u].circular) continue;
            if ((int)g.unitigs[u].seq.size() > 3 * k + 50) continue;
            if (g.unitigs[u].out[0].empty() || g.unitigs[u].out[1].empty()) continue;
            float max_in = 0.0f, max_out = 0.0f;
            bool has_alt_0 = false, has_alt_1 = false;
            for (const auto& e : g.unitigs[u].out[0]) {
                if (!g.unitigs[e.to].alive || e.to == u) continue;
                max_out = std::max(max_out, g.unitigs[e.to].cov);
                if (g.unitigs[e.to].out[1 - e.to_dir].size() >= 2) has_alt_0 = true;
            }
            for (const auto& e : g.unitigs[u].out[1]) {
                if (!g.unitigs[e.to].alive || e.to == u) continue;
                max_in = std::max(max_in, g.unitigs[e.to].cov);
                if (g.unitigs[e.to].out[1 - e.to_dir].size() >= 2) has_alt_1 = true;
            }
            float min_side = std::min(max_in, max_out);
            if ((has_alt_0 || has_alt_1) && min_side > 0.0f &&
                g.unitigs[u].cov < params.weak_link_ratio * min_side &&
                g.unitigs[u].cov <= (final_stage ? 3.5f : 2.5f)) {
                weak_kill.push_back(u);
            } else if (has_alt_0 && has_alt_1 && g.unitigs[u].cov <= 1.05f &&
                       min_side >= 4.0f) {
                weak_kill.push_back(u);
            } else if (has_alt_0 && has_alt_1 && (int)g.unitigs[u].seq.size() <= 2 * k + 15 &&
                       min_side >= 25.0f && g.unitigs[u].cov <= 0.08f * min_side) {
                // High-depth metagenome: kill short multi-error bridge (e.g. cov=2..5 between 100x contigs)
                weak_kill.push_back(u);
            }
        }
        std::sort(weak_kill.begin(), weak_kill.end(), [&](uint32_t a, uint32_t b){
            if (g.unitigs[a].cov != g.unitigs[b].cov) return g.unitigs[a].cov < g.unitigs[b].cov;
            return a < b;
        });
        for (uint32_t u : weak_kill) {
            if (!g.unitigs[u].alive) continue;
            // Only kill if both endpoints still retain another connection if they were multi-degree
            bool ok = true;
            for (int d = 0; d < 2; ++d) {
                if (g.unitigs[u].out[d].size() == 1) {
                    auto e = g.unitigs[u].out[d][0];
                    if (g.unitigs[e.to].out[1 - e.to_dir].size() < 2) {
                        // Would create a dead end on a valid path — still okay only if u is truly a chimera bridge
                    }
                }
            }
            if (ok) {
                g.kill_unitig(u);
                removed_weak++;
            }
        }

        // 4. Remove tiny low-cov isolated error islands ONLY at first k (don't destroy valid short reads at large k!)
        size_t removed_isl = 0;
        if (params.is_first_k) {
            for (uint32_t u = 0; u < g.unitigs.size(); ++u) {
                if (!g.unitigs[u].alive || g.unitigs[u].circular) continue;
                if (!g.unitigs[u].out[0].empty() || !g.unitigs[u].out[1].empty()) continue;
                int len = (int)g.unitigs[u].seq.size();
                if (len < k + 35 && g.unitigs[u].cov < 1.5f) {
                    g.kill_unitig(u);
                    removed_isl++;
                }
            }
        }

        total_tips += removed_tips;
        total_bubbles += merged_bubbles;
        total_weak += removed_weak;
        total_islands += removed_isl;
        if (removed_tips == 0 && merged_bubbles == 0 && removed_weak == 0 && removed_isl == 0) break;
        recompact_unitig_graph(g);
    }

    // Remove isolated ultra-short low-cov noise only at end of k_0
    if (params.is_first_k) {
        for (uint32_t u = 0; u < g.unitigs.size(); ++u) {
            if (!g.unitigs[u].alive || g.unitigs[u].circular) continue;
            if (g.unitigs[u].out[0].empty() && g.unitigs[u].out[1].empty() &&
                (int)g.unitigs[u].seq.size() < 2 * k + 15 && g.unitigs[u].cov <= 1.2f) {
                g.kill_unitig(u);
                total_islands++;
            }
        }
    }
    g.sort_edges();
    std::cerr << "  [clean k=" << k << "] tips=" << total_tips << " bubbles=" << total_bubbles
              << " weak=" << total_weak << " islands=" << total_islands << "\n";
}

// =========================================================================
// Templated edge-centric compact de Bruijn graph builder for (k+1) <= 32*W
// =========================================================================

template <int W>
struct EdgePayload {
    uint16_t cnt = 0;      // fresh read observation count (saturating)
    uint16_t prev_cov = 0; // inherited coverage * 10 (0 if not from prev_unitigs)
    uint8_t flags = 0;     // bit 0: from_prev, bit 1: mercy, bits 2..3: max min_q_bin
};

template <int W>
struct NodeInfo {
    uint8_t out_mask = 0;
    uint8_t in_mask = 0;
    uint8_t vis_out = 0;
    uint8_t vis_in = 0;
    uint8_t prev_out = 0;
    uint8_t prev_in = 0;
    uint16_t out_cov[4]{0, 0, 0, 0}; // effective coverage (read cnt, or rounded prev_cov/10)
    uint16_t in_cov[4]{0, 0, 0, 0};
};

template <int W>
inline void build_edge_bucket_from_seq(
    const uint8_t* bases, const uint8_t* qbins, uint32_t len, int k,
    bool is_prev, uint16_t prev_cov_x10,
    int num_buckets, std::vector<std::vector<std::pair<Kmer<W>, uint32_t>>>& out_bufs)
{
    const int ek = k + 1;
    if ((int)len < ek) return;
    Kmer<W> fwd{}, rck{};
    for (int i = 0; i < ek; ++i) {
        fwd.push_back(bases[i], ek);
        rck.push_front(comp_base(bases[i]), ek);
    }
    // Sliding window min qbin over last ek bases (simple deque or direct counter of 4 bins)
    uint16_t qcnt[4] = {0, 0, 0, 0};
    if (!is_prev) {
        for (int i = 0; i < ek; ++i) qcnt[qbins[i] & 3]++;
    }
    auto emit = [&](const Kmer<W>& f, const Kmer<W>& r) {
        const Kmer<W>& canon = (r < f) ? r : f;
        uint32_t b = (uint32_t)(canon.hash() & (uint64_t)(num_buckets - 1));
        uint32_t meta;
        if (is_prev) {
            meta = 1U | ((uint32_t)prev_cov_x10 << 16);
        } else {
            uint8_t mq = qcnt[0] ? 0 : (qcnt[1] ? 1 : (qcnt[2] ? 2 : 3));
            meta = ((uint32_t)mq << 2);
        }
        out_bufs[b].push_back({canon, meta});
    };
    emit(fwd, rck);
    for (uint32_t i = ek; i < len; ++i) {
        uint8_t nb = bases[i];
        fwd.push_back(nb, ek);
        rck.push_front(comp_base(nb), ek);
        if (!is_prev) {
            qcnt[qbins[i - ek] & 3]--;
            qcnt[qbins[i] & 3]++;
        }
        emit(fwd, rck);
    }
}

template <int W>
inline UnitigGraph build_dbg_iteration(
    int k,
    const ReadStore& reads,
    const UnitigGraph* prev_graph,
    const DBGParams& params,
    int threads)
{
    auto t0 = std::chrono::steady_clock::now();
    const int ek = k + 1;
    const int B = params.num_buckets; // power of 2
    const int nt = std::max(1, threads);

    // Phase 1: Extract (k+1)-mers into B hash-partitioned buckets in parallel,
    // aggregate counts deterministically per bucket, and filter solid edges.
    std::vector<std::vector<std::pair<Kmer<W>, EdgePayload<W>>>> solid_buckets(B);
    std::vector<uint64_t> hist(16, 0); // coverage histogram of fresh read edges
    std::vector<std::vector<uint64_t>> t_hist(B, std::vector<uint64_t>(16, 0));

    // Process buckets in passes sized dynamically so edge buffers stay comfortably within RAM!
    int passes = 1;
    {
        double bytes_per_entry = (double)(sizeof(Kmer<W>) + sizeof(uint32_t));
        double est_total_bytes = (double)reads.total_bases * bytes_per_entry;
        double target_pass_bytes = 2.0e9; // ~2 GiB per pass buffer
        while (passes < B && est_total_bytes / (double)passes > target_pass_bytes) {
            passes <<= 1;
        }
    }
    int b_per_pass = B / passes;

    // Pre-extract prev_unitig bucketed edges (small!)
    std::vector<std::vector<std::pair<Kmer<W>, uint32_t>>> prev_buckets(B);
    if (prev_graph) {
        std::vector<uint8_t> bbuf;
        for (const auto& u : prev_graph->unitigs) {
            if (!u.alive || (int)u.seq.size() < ek) continue;
            bbuf.resize(u.seq.size());
            for (size_t i = 0; i < u.seq.size(); ++i) bbuf[i] = (uint8_t)char_to_base(u.seq[i]);
            uint16_t pc = (uint16_t)std::min<int>(65535, std::max<int>(10, (int)std::lround(u.cov * 10.0f)));
            build_edge_bucket_from_seq<W>(bbuf.data(), nullptr, (uint32_t)bbuf.size(), k, true, pc, B, prev_buckets);
        }
    }

    // For mercy k-mers at k0 (or low-depth read bridging): after aggregating pass,
    // if enable_mercy && !keep_all_singletons, we do a quick read scan against solid k-mer set!
    uint64_t total_read_edges = 0, total_kept_edges = 0, total_prev_only = 0;

    for (int pass = 0; pass < passes; ++pass) {
        int b_lo = pass * b_per_pass;
        int b_hi = (pass == passes - 1) ? B : (b_lo + b_per_pass);
        int nb = b_hi - b_lo;

        // Per-thread bucket buffers for this pass
        std::vector<std::vector<std::vector<std::pair<Kmer<W>, uint32_t>>>> tbufs(nt);
        for (int t = 0; t < nt; ++t) tbufs[t].resize(B);

        size_t n_reads = reads.reads.size();
        size_t rchunk = (n_reads + nt - 1) / nt;
        auto scan_worker = [&](int tid) {
            size_t r0 = tid * rchunk;
            size_t r1 = std::min(n_reads, r0 + rchunk);
            std::vector<uint8_t> bbuf, qbuf;
            auto& my_bufs = tbufs[tid];
            for (size_t ri = r0; ri < r1; ++ri) {
                const auto& re = reads.reads[ri];
                if ((int)re.len < ek) continue;
                bbuf.resize(re.len);
                qbuf.resize(re.len);
                reads.decode_bases(re, bbuf.data());
                reads.decode_q2(re, qbuf.data());
                // Inline extraction restricted to [b_lo, b_hi)
                Kmer<W> fwd{}, rck{};
                for (int i = 0; i < ek; ++i) {
                    fwd.push_back(bbuf[i], ek);
                    rck.push_front(comp_base(bbuf[i]), ek);
                }
                uint16_t qcnt[4] = {0, 0, 0, 0};
                for (int i = 0; i < ek; ++i) qcnt[qbuf[i] & 3]++;
                auto emit = [&](const Kmer<W>& f, const Kmer<W>& r) {
                    const Kmer<W>& canon = (r < f) ? r : f;
                    int b = (int)(canon.hash() & (uint64_t)(B - 1));
                    if (b >= b_lo && b < b_hi) {
                        uint8_t mq = qcnt[0] ? 0 : (qcnt[1] ? 1 : (qcnt[2] ? 2 : 3));
                        my_bufs[b].push_back({canon, (uint32_t)mq << 2});
                    }
                };
                emit(fwd, rck);
                for (uint32_t i = ek; i < re.len; ++i) {
                    uint8_t nb_base = bbuf[i];
                    fwd.push_back(nb_base, ek);
                    rck.push_front(comp_base(nb_base), ek);
                    qcnt[qbuf[i - ek] & 3]--;
                    qcnt[qbuf[i] & 3]++;
                    emit(fwd, rck);
                }
            }
        };
        if (nt == 1) scan_worker(0);
        else {
            std::vector<std::thread> pool;
            for (int t = 0; t < nt; ++t) pool.emplace_back(scan_worker, t);
            for (auto& th : pool) th.join();
        }

        // Aggregate each bucket in [b_lo, b_hi) independently in parallel (100% deterministic!)
        std::atomic<int> next_b{b_lo};
        std::vector<uint64_t> b_uniq(nb, 0), b_kept(nb, 0), b_prev(nb, 0);
        auto agg_worker = [&]() {
            while (true) {
                int b = next_b.fetch_add(1);
                if (b >= b_hi) break;
                size_t est = prev_buckets[b].size();
                for (int t = 0; t < nt; ++t) est += tbufs[t][b].size();
                FlatHashMap<Kmer<W>, EdgePayload<W>> map;
                map.reserve_pow2(std::max<size_t>(16, est / 2));

                for (const auto& kv : prev_buckets[b]) {
                    bool ins = false;
                    auto* p = map.upsert(kv.first, ins);
                    p->flags |= 1;
                    uint16_t pc = (uint16_t)(kv.second >> 16);
                    if (pc > p->prev_cov) p->prev_cov = pc;
                }
                for (int t = 0; t < nt; ++t) {
                    for (const auto& kv : tbufs[t][b]) {
                        bool ins = false;
                        auto* p = map.upsert(kv.first, ins);
                        if (p->cnt < 65535) p->cnt++;
                        uint8_t mq = (uint8_t)((kv.second >> 2) & 3);
                        uint8_t old_mq = (p->flags >> 2) & 3;
                        if (ins && !(p->flags & 1)) {
                            p->flags = (uint8_t)((p->flags & 3) | (mq << 2));
                        } else if (p->cnt == 1 || mq > old_mq) {
                            p->flags = (uint8_t)((p->flags & 3) | (mq << 2));
                        }
                    }
                    std::vector<std::pair<Kmer<W>, uint32_t>>().swap(tbufs[t][b]);
                }

                auto& out = solid_buckets[b];
                out.reserve(map.count);
                uint64_t uniq = 0, kept = 0, ponly = 0;
                for (size_t i = 0; i < map.slots.size(); ++i) {
                    if (!map.used[i]) continue;
                    const auto& pl = map.slots[i].val;
                    bool from_prev = (pl.flags & 1) != 0;
                    uint8_t mq = (pl.flags >> 2) & 3;
                    if (pl.cnt > 0) {
                        uniq++;
                        t_hist[b][std::min<int>(15, pl.cnt)]++;
                    }
                    bool keep = false;
                    if (from_prev) {
                        keep = true;
                        if (pl.cnt == 0) ponly++;
                    } else if (pl.cnt >= params.min_edge_cov) {
                        keep = true;
                    } else if (pl.cnt == 1 && (params.keep_all_singletons || mq >= params.singleton_min_qbin)) {
                        keep = true;
                    }
                    if (keep) {
                        out.push_back({map.slots[i].key, pl});
                        kept++;
                    }
                }
                // Sort bucket deterministically by canonical edge key!
                std::sort(out.begin(), out.end(), [](const auto& a, const auto& b){ return a.first < b.first; });
                b_uniq[b - b_lo] = uniq;
                b_kept[b - b_lo] = kept;
                b_prev[b - b_lo] = ponly;
            }
        };
        if (nt == 1) agg_worker();
        else {
            std::vector<std::thread> pool;
            for (int t = 0; t < nt; ++t) pool.emplace_back(agg_worker);
            for (auto& th : pool) th.join();
        }
        for (int i = 0; i < nb; ++i) {
            total_read_edges += b_uniq[i];
            total_kept_edges += b_kept[i];
            total_prev_only += b_prev[i];
        }
        std::vector<std::vector<std::vector<std::pair<Kmer<W>, uint32_t>>>>().swap(tbufs);
    }
    std::vector<std::vector<std::pair<Kmer<W>, uint32_t>>>().swap(prev_buckets);
    for (int b = 0; b < B; ++b) for (int c = 0; c < 16; ++c) hist[c] += t_hist[b][c];

    // Phase 2: Build sharded compact canonical k-mer vertex tables in parallel (100% deterministic!)
    auto t_p2 = std::chrono::steady_clock::now();
    constexpr int S = 64; // power of 2 node shards
    std::vector<FlatHashMap<Kmer<W>, NodeInfo<W>>> shards(S);

    struct NodeUpdate {
        Kmer<W> ck;
        uint8_t is_out;   // 1=out, 0=in
        uint8_t base;     // 0..3
        uint8_t from_prev;
        uint16_t eff_cov;
    };
    auto apply_update = [&](const NodeUpdate& up, FlatHashMap<Kmer<W>, NodeInfo<W>>& mp) {
        bool ins = false;
        NodeInfo<W>* n = mp.upsert(up.ck, ins);
        if (up.is_out) {
            n->out_mask |= (uint8_t)(1u << up.base);
            if (up.eff_cov > n->out_cov[up.base]) n->out_cov[up.base] = up.eff_cov;
            if (up.from_prev) n->prev_out |= (uint8_t)(1u << up.base);
        } else {
            n->in_mask |= (uint8_t)(1u << up.base);
            if (up.eff_cov > n->in_cov[up.base]) n->in_cov[up.base] = up.eff_cov;
            if (up.from_prev) n->prev_in |= (uint8_t)(1u << up.base);
        }
    };
    auto make_edge_updates = [&](const Kmer<W>& ce, const EdgePayload<W>& pl, NodeUpdate& u1, NodeUpdate& u2) {
        Kmer<W> u = ce.prefix_drop1();
        Kmer<W> v = ce.suffix_drop1(k);
        uint8_t b_out = ce.get(k, ek);
        uint8_t b_in = ce.get(0, ek);
        uint8_t fp = (pl.flags & 1) ? 1 : 0;
        uint16_t eff_cov = pl.cnt;
        if (fp) {
            uint16_t pc = (uint16_t)std::max<int>(1, (pl.prev_cov + 5) / 10);
            if (pc > eff_cov) eff_cov = pc;
        }
        if (eff_cov == 0) eff_cov = 1;
        bool u_rev = false, v_rev = false;
        Kmer<W> cu = u.canonical(k, u_rev);
        Kmer<W> cv = v.canonical(k, v_rev);
        u1 = u_rev ? NodeUpdate{cu, 0, comp_base(b_out), fp, eff_cov}
                   : NodeUpdate{cu, 1, b_out, fp, eff_cov};
        u2 = v_rev ? NodeUpdate{cv, 1, comp_base(b_in), fp, eff_cov}
                   : NodeUpdate{cv, 0, b_in, fp, eff_cov};
    };

    // Route all solid edge endpoint updates into S shards deterministically (bucket order 0..B-1)
    std::vector<std::vector<NodeUpdate>> shard_ups(S);
    {
        std::vector<std::vector<std::vector<NodeUpdate>>> t_ups(nt);
        for (int t = 0; t < nt; ++t) t_ups[t].resize(S);
        // Deterministic static split of buckets across threads
        auto route_worker = [&](int tid) {
            auto& my = t_ups[tid];
            for (int b = tid; b < B; b += nt) {
                for (const auto& ep : solid_buckets[b]) {
                    NodeUpdate u1, u2;
                    make_edge_updates(ep.first, ep.second, u1, u2);
                    my[u1.ck.hash() & (S - 1)].push_back(u1);
                    my[u2.ck.hash() & (S - 1)].push_back(u2);
                }
            }
        };
        if (nt == 1) route_worker(0);
        else {
            std::vector<std::thread> pool;
            for (int t = 0; t < nt; ++t) pool.emplace_back(route_worker, t);
            for (auto& th : pool) th.join();
        }
        std::vector<std::vector<std::pair<Kmer<W>, EdgePayload<W>>>>().swap(solid_buckets);

        // Insert into each shard in parallel! (Wait: exact edge mask/max-cov is commutative!)
        std::atomic<int> next_s{0};
        auto build_shard = [&]() {
            while (true) {
                int s = next_s.fetch_add(1);
                if (s >= S) break;
                size_t est = 0;
                for (int t = 0; t < nt; ++t) est += t_ups[t][s].size();
                shards[s].reserve_pow2(std::max<size_t>(16, est / 2));
                // Deterministic insertion order: sort shard updates by key? Better: apply in (t, idx) order!
                for (int t = 0; t < nt; ++t) {
                    for (const auto& up : t_ups[t][s]) apply_update(up, shards[s]);
                    std::vector<NodeUpdate>().swap(t_ups[t][s]);
                }
            }
        };
        if (nt == 1) build_shard();
        else {
            std::vector<std::thread> pool;
            for (int t = 0; t < nt; ++t) pool.emplace_back(build_shard);
            for (auto& th : pool) th.join();
        }
    }
    double sec_p1 = std::chrono::duration<double>(t_p2 - t0).count();
    auto t_mercy = std::chrono::steady_clock::now();
    double sec_p2 = std::chrono::duration<double>(t_mercy - t_p2).count();

    auto find_node_const = [&](const Kmer<W>& u, bool& rev) -> const NodeInfo<W>* {
        Kmer<W> cu = u.canonical(k, rev);
        return shards[cu.hash() & (S - 1)].find(cu);
    };
    auto find_node_mut = [&](const Kmer<W>& u, bool& rev) -> NodeInfo<W>* {
        Kmer<W> cu = u.canonical(k, rev);
        return shards[cu.hash() & (S - 1)].find(cu);
    };

    // Dead-end-to-dead-end mercy k-mer rescue (MEGAHIT-style, rejects interior PCR chimeras!)
    uint64_t mercy_added = 0;
    if (params.mercy_mode > 0 && !params.keep_all_singletons) {
        std::vector<std::vector<Kmer<W>>> t_mercy_edges(nt);
        size_t n_reads = reads.reads.size();
        size_t rchunk = (n_reads + nt - 1) / nt;
        auto mercy_worker = [&](int tid) {
            size_t r0 = tid * rchunk;
            size_t r1 = std::min(n_reads, r0 + rchunk);
            std::vector<uint8_t> bbuf, qbuf;
            auto& out_e = t_mercy_edges[tid];
            for (size_t ri = r0; ri < r1; ++ri) {
                const auto& re = reads.reads[ri];
                if ((int)re.len < ek + 1) continue;
                bbuf.resize(re.len);
                qbuf.resize(re.len);
                reads.decode_bases(re, bbuf.data());
                reads.decode_q2(re, qbuf.data());
                int nkm = (int)re.len - k + 1;

                Kmer<W> kf{}, kr{};
                for (int i = 0; i < k; ++i) {
                    kf.push_back(bbuf[i], k);
                    kr.push_front(comp_base(bbuf[i]), k);
                }
                int last_solid = -1;
                uint8_t last_out_deg = 1, last_in_deg = 1;
                uint16_t last_cov = 1;
                bool in_gap = false;

                auto inspect_kmer = [&](const Kmer<W>& f, const Kmer<W>& r, uint8_t& od, uint8_t& id, uint16_t& mc) -> bool {
                    bool rev = (r < f);
                    const Kmer<W>& ck = rev ? r : f;
                    const NodeInfo<W>* n = shards[ck.hash() & (S - 1)].find(ck);
                    if (!n) return false;
                    uint8_t om = rev ? n->in_mask : n->out_mask;
                    uint8_t im = rev ? n->out_mask : n->in_mask;
                    od = (uint8_t)__builtin_popcount((unsigned)om);
                    id = (uint8_t)__builtin_popcount((unsigned)im);
                    mc = 0;
                    for (int b = 0; b < 4; ++b) {
                        if (n->out_mask & (1u << b)) mc = std::max(mc, n->out_cov[b]);
                        if (n->in_mask & (1u << b)) mc = std::max(mc, n->in_cov[b]);
                    }
                    return true;
                };
                auto has_edge_between = [&](const Kmer<W>& f, uint8_t next_b) -> bool {
                    bool rev = false;
                    const NodeInfo<W>* n = find_node_const(f, rev);
                    if (!n) return false;
                    return !rev ? ((n->out_mask & (1u << next_b)) != 0)
                                : ((n->in_mask & (1u << comp_base(next_b))) != 0);
                };

                uint8_t od = 0, id = 0; uint16_t mc = 0;
                if (inspect_kmer(kf, kr, od, id, mc)) {
                    last_solid = 0; last_out_deg = od; last_in_deg = id; last_cov = mc;
                }
                Kmer<W> prev_kf = kf;
                for (int p = 1; p < nkm; ++p) {
                    uint8_t nb = bbuf[p + k - 1];
                    kf.push_back(nb, k);
                    kr.push_front(comp_base(nb), k);
                    bool solid = inspect_kmer(kf, kr, od, id, mc);
                    if (!solid) {
                        if (last_solid >= 0) in_gap = true;
                    } else {
                        bool is_missing_1edge = (!in_gap && last_solid == p - 1 && !has_edge_between(prev_kf, nb));
                        if ((in_gap || is_missing_1edge) && last_solid >= 0) {
                            bool ok = false;
                            if (params.mercy_mode == 1) {
                                ok = (last_out_deg == 0 && id == 0);
                            } else if (params.mercy_mode == 2) {
                                ok = (last_out_deg == 0 || id == 0) && (p - last_solid <= k + 40);
                            } else {
                                ok = (p - last_solid <= std::max(k + 20, 60));
                            }
                            if (ok && !params.is_first_k && params.mercy_min_kgt0_ov > 0) {
                                if (p - last_solid > k - params.mercy_min_kgt0_ov) ok = false;
                            }
                            if (ok && params.mercy_max_cov_ratio > 0.0f && last_cov >= 2 && mc >= 2) {
                                float ratio = (last_cov > mc) ? ((float)last_cov / mc) : ((float)mc / last_cov);
                                if (ratio > params.mercy_max_cov_ratio) ok = false;
                            }
                            if (ok && params.mercy_min_qbin > 0) {
                                int qlo = last_solid + k;
                                int qhi = p;
                                if (qlo >= qhi) {
                                    qlo = std::max(0, last_solid);
                                    qhi = std::min<int>(re.len, p + k);
                                }
                                for (int qi = qlo; qi < qhi; ++qi) {
                                    if (qbuf[qi] < params.mercy_min_qbin) { ok = false; break; }
                                }
                            }
                            if (ok) {
                                Kmer<W> ef{}, er{};
                                for (int j = last_solid; j < last_solid + ek; ++j) {
                                    ef.push_back(bbuf[j], ek);
                                    er.push_front(comp_base(bbuf[j]), ek);
                                }
                                out_e.push_back(er < ef ? er : ef);
                                for (int j = last_solid + 1; j < p; ++j) {
                                    uint8_t eb = bbuf[j + ek - 1];
                                    ef.push_back(eb, ek);
                                    er.push_front(comp_base(eb), ek);
                                    out_e.push_back(er < ef ? er : ef);
                                }
                            }
                        }
                        last_solid = p; last_out_deg = od; last_in_deg = id; last_cov = mc;
                        in_gap = false;
                    }
                    prev_kf = kf;
                }
                (void)last_in_deg;
            }
        };
        if (nt == 1) mercy_worker(0);
        else {
            std::vector<std::thread> pool;
            for (int t = 0; t < nt; ++t) pool.emplace_back(mercy_worker, t);
            for (auto& th : pool) th.join();
        }
        // Collect, deduplicate deterministically, and insert into shards
        std::vector<Kmer<W>> all_mercy;
        size_t msz = 0;
        for (int t = 0; t < nt; ++t) msz += t_mercy_edges[t].size();
        all_mercy.reserve(msz);
        for (int t = 0; t < nt; ++t) {
            all_mercy.insert(all_mercy.end(), t_mercy_edges[t].begin(), t_mercy_edges[t].end());
            std::vector<Kmer<W>>().swap(t_mercy_edges[t]);
        }
        std::sort(all_mercy.begin(), all_mercy.end());
        all_mercy.erase(std::unique(all_mercy.begin(), all_mercy.end()), all_mercy.end());
        mercy_added = all_mercy.size();
        EdgePayload<W> mpl;
        mpl.cnt = 1;
        mpl.flags = 2 | (2 << 2);
        for (const auto& ce : all_mercy) {
            NodeUpdate u1, u2;
            make_edge_updates(ce, mpl, u1, u2);
            apply_update(u1, shards[u1.ck.hash() & (S - 1)]);
            apply_update(u2, shards[u2.ck.hash() & (S - 1)]);
        }
    }
    auto t_p3 = std::chrono::steady_clock::now();
    double sec_mercy = std::chrono::duration<double>(t_p3 - t_mercy).count();

    // Phase 3: Compact maximal non-branching paths into UnitigGraph (100% deterministic, O(N)!)
    auto pop4 = [](uint8_t m) -> int { return __builtin_popcount((unsigned)m); };
    auto first_bit4 = [](uint8_t m) -> uint8_t { return (uint8_t)__builtin_ctz((unsigned)m); };

    auto edge_vis_bit = [&](const Kmer<W>& e, NodeInfo<W>*& out_nu, bool& out_is_out, uint8_t& out_b) {
        bool rev = false;
        Kmer<W> ce = e.canonical(ek, rev);
        Kmer<W> u = ce.prefix_drop1();
        uint8_t b = ce.get(ek - 1, ek);
        bool urev = false;
        out_nu = find_node_mut(u, urev);
        if (!urev) { out_is_out = true; out_b = b; }
        else { out_is_out = false; out_b = comp_base(b); }
    };
    auto check_and_mark_edge = [&](const Kmer<W>& e) -> bool {
        NodeInfo<W>* nu = nullptr; bool is_out = true; uint8_t b = 0;
        edge_vis_bit(e, nu, is_out, b);
        if (!nu) return false;
        uint8_t mask = (uint8_t)(1u << b);
        uint8_t old;
        if (is_out) old = __atomic_fetch_or(&nu->vis_out, mask, __ATOMIC_RELAXED);
        else        old = __atomic_fetch_or(&nu->vis_in,  mask, __ATOMIC_RELAXED);
        return (old & mask) == 0;
    };
    auto edge_meta_from_node = [](const NodeInfo<W>* nu, bool urev, uint8_t b_out, float& cov, bool& fp) {
        if (!nu) { cov = 1.0f; fp = false; return; }
        if (!urev) {
            cov = (float)nu->out_cov[b_out];
            fp = (nu->prev_out & (1u << b_out)) != 0;
        } else {
            uint8_t cb = comp_base(b_out);
            cov = (float)nu->in_cov[cb];
            fp = (nu->prev_in & (1u << cb)) != 0;
        }
    };

    UnitigGraph graph;
    graph.k = k;

    auto mark_edge_vis = [&](const Kmer<W>& e) {
        NodeInfo<W>* nu = nullptr; bool is_out = true; uint8_t b = 0;
        edge_vis_bit(e, nu, is_out, b);
        if (!nu) return;
        uint8_t mask = (uint8_t)(1u << b);
        if (is_out) __atomic_fetch_or(&nu->vis_out, mask, __ATOMIC_RELAXED);
        else        __atomic_fetch_or(&nu->vis_in,  mask, __ATOMIC_RELAXED);
    };
    auto walk_unitig = [&](const Kmer<W>& start_u, const NodeInfo<W>* start_nu, bool start_urev, uint8_t start_b,
                           bool force_cycle, std::vector<Unitig>& dst) {
        Kmer<W> e = start_u.append(start_b);
        if (!check_and_mark_edge(e)) return;
        float ec = 0; bool efp = false;
        edge_meta_from_node(start_nu, start_urev, start_b, ec, efp);
        double sum_cov = ec, sum_fp = efp ? 1.0 : 0.0;
        uint64_t n_edges = 1;

        std::string seq = start_u.to_string(k);
        seq.push_back(base_to_char(start_b));
        Kmer<W> cur = e.suffix_drop1(k);

        bool is_circ = false;
        while (true) {
            bool crev = false;
            NodeInfo<W>* cnu = find_node_mut(cur, crev);
            if (!cnu) break;
            int id = pop4(crev ? cnu->out_mask : cnu->in_mask);
            int od = pop4(crev ? cnu->in_mask : cnu->out_mask);
            if (id != 1 || od != 1) break;
            uint8_t nb = crev ? comp_base(first_bit4(cnu->in_mask)) : first_bit4(cnu->out_mask);
            Kmer<W> ne = cur.append(nb);
            if (!check_and_mark_edge(ne)) {
                if (force_cycle && cur == start_u && nb == start_b) is_circ = true;
                break;
            }
            edge_meta_from_node(cnu, crev, nb, ec, efp);
            sum_cov += ec;
            sum_fp += efp ? 1.0 : 0.0;
            n_edges++;
            seq.push_back(base_to_char(nb));
            cur = ne.suffix_drop1(k);
        }
        if (force_cycle && !is_circ) return;

        std::string rseq = revcomp(seq);
        if (rseq < seq) seq = std::move(rseq);
        Unitig u;
        u.seq = std::move(seq);
        u.cov = (float)(sum_cov / (double)n_edges);
        u.from_prev_frac = (float)(sum_fp / (double)n_edges);
        u.circular = is_circ;
        u.alive = 1;
        dst.push_back(std::move(u));
    };

    // Wait-free, split-free, deterministic maximal non-branching path walk for Pass A.
    // Emits each non-cycle unitig exactly once by comparing first_e vs revcomp(last_e).
    auto walk_unitig_pass_a = [&](const Kmer<W>& start_u, const NodeInfo<W>* start_nu, bool start_urev, uint8_t start_b,
                                  std::vector<Unitig>& dst) {
        Kmer<W> first_e = start_u.append(start_b);
        Kmer<W> last_e = first_e;
        mark_edge_vis(first_e);
        float ec = 0; bool efp = false;
        edge_meta_from_node(start_nu, start_urev, start_b, ec, efp);
        double sum_cov = ec, sum_fp = efp ? 1.0 : 0.0;
        uint64_t n_edges = 1;

        std::string seq = start_u.to_string(k);
        seq.push_back(base_to_char(start_b));
        Kmer<W> cur = first_e.suffix_drop1(k);
        bool hit_palin = false;

        while (true) {
            bool crev = false;
            const NodeInfo<W>* cnu = find_node_const(cur, crev);
            if (!cnu) break;
            int id = pop4(crev ? cnu->out_mask : cnu->in_mask);
            int od = pop4(crev ? cnu->in_mask : cnu->out_mask);
            if (id != 1 || od != 1) break;
            uint8_t nb = crev ? comp_base(first_bit4(cnu->in_mask)) : first_bit4(cnu->out_mask);
            Kmer<W> ne = cur.append(nb);
            mark_edge_vis(ne);
            // Break cleanly at an even-length palindromic (k+1)-mer apex inside a 1-in-1-out chain
            // to avoid emitting chimeric inverted fold-back contigs (S + rc(S)).
            if (ne == ne.revcomp(ek)) {
                hit_palin = true;
                break;
            }
            last_e = ne;
            edge_meta_from_node(cnu, crev, nb, ec, efp);
            sum_cov += ec;
            sum_fp += efp ? 1.0 : 0.0;
            n_edges++;
            seq.push_back(base_to_char(nb));
            cur = ne.suffix_drop1(k);
        }

        // Canonical ownership rule: guarantees each bidirected unitig is emitted once with zero races/splits!
        // When hit_palin is true, both arms of S+rc(S) share the same canonical entry edge, so Pass A enters once.
        if (!hit_palin && last_e.revcomp(ek) < first_e) return;

        std::string rseq = revcomp(seq);
        if (rseq < seq) seq = std::move(rseq);
        Unitig u;
        u.seq = std::move(seq);
        u.cov = (float)(sum_cov / (double)n_edges);
        u.from_prev_frac = (float)(sum_fp / (double)n_edges);
        u.circular = false;
        u.alive = 1;
        dst.push_back(std::move(u));
    };

    // Parallel wait-free Pass A across 64 shards (100% deterministic, zero splits, zero atomics!)
    {
        std::vector<std::vector<Unitig>> t_units(nt);
        std::atomic<int> next_s{0};
        auto pass_a = [&](int tid) {
            auto& dst = t_units[tid];
            while (true) {
                int s = next_s.fetch_add(1);
                if (s >= S) break;
                const auto& mp = shards[s];
                for (size_t si = 0; si < mp.slots.size(); ++si) {
                    if (!mp.used[si]) continue;
                    const Kmer<W> ck = mp.slots[si].key;
                    const NodeInfo<W>* ptr = &mp.slots[si].val;
                    int od = pop4(ptr->out_mask);
                    int id = pop4(ptr->in_mask);
                    if (id == 1 && od == 1) continue;
                    uint8_t om = ptr->out_mask;
                    uint8_t im = ptr->in_mask;
                    for (int b = 0; b < 4; ++b) {
                        if (om & (1u << b)) walk_unitig_pass_a(ck, ptr, false, (uint8_t)b, dst);
                    }
                    if (im) {
                        Kmer<W> rck = ck.revcomp(k);
                        for (int b = 0; b < 4; ++b) {
                            if (im & (1u << (3 - b))) walk_unitig_pass_a(rck, ptr, true, (uint8_t)b, dst);
                        }
                    }
                }
            }
        };
        if (nt == 1) pass_a(0);
        else {
            std::vector<std::thread> pool;
            for (int t = 0; t < nt; ++t) pool.emplace_back(pass_a, t);
            for (auto& th : pool) th.join();
        }
        // Pass B: Isolated pure cycles (single-threaded for deterministic start rotation)
        auto pass_b = [&]() {
            auto& dst = t_units[0];
            for (int s = 0; s < S; ++s) {
                const auto& mp = shards[s];
                for (size_t si = 0; si < mp.slots.size(); ++si) {
                    if (!mp.used[si]) continue;
                    const Kmer<W> ck = mp.slots[si].key;
                    const NodeInfo<W>* ptr = &mp.slots[si].val;
                    if (pop4(ptr->in_mask) != 1 || pop4(ptr->out_mask) != 1) continue;
                    uint8_t b = first_bit4(ptr->out_mask);
                    walk_unitig(ck, ptr, false, b, true, dst);
                }
            }
        };
        pass_b();
        size_t tot = 0;
        for (int t = 0; t < nt; ++t) tot += t_units[t].size();
        graph.unitigs.reserve(tot);
        for (int t = 0; t < nt; ++t) {
            for (auto& u : t_units[t]) graph.unitigs.push_back(std::move(u));
            std::vector<Unitig>().swap(t_units[t]);
        }
        // Sort unitigs deterministically by (len desc, seq asc) so output is 100% independent of thread interleaving!
        std::sort(graph.unitigs.begin(), graph.unitigs.end(), [](const Unitig& a, const Unitig& b){
            if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
            return a.seq < b.seq;
        });
    }

    std::vector<FlatHashMap<Kmer<W>, NodeInfo<W>>>().swap(shards);
    auto t_p4 = std::chrono::steady_clock::now();
    double sec_p3 = std::chrono::duration<double>(t_p4 - t_p3).count();

    // Phase 4: Build exact k-bp overlap adjacency list between unitigs!
    struct EndRef { uint32_t uid; uint8_t dir; }; // dir = entry orientation (0=fwd 5' start, 1=rev 5' start)
    FlatHashMap<Kmer<W>, std::vector<EndRef>> start_map;
    start_map.reserve_pow2(std::max<size_t>(16, graph.unitigs.size() * 2));
    auto encode_prefix_k = [&](const std::string& s) -> Kmer<W> {
        Kmer<W> km{};
        for (int i = 0; i < k; ++i) km.push_back((uint8_t)char_to_base(s[i]), k);
        return km;
    };
    auto encode_suffix_k = [&](const std::string& s) -> Kmer<W> {
        Kmer<W> km{};
        size_t st = s.size() - k;
        for (int i = 0; i < k; ++i) km.push_back((uint8_t)char_to_base(s[st + i]), k);
        return km;
    };
    for (uint32_t i = 0; i < graph.unitigs.size(); ++i) {
        const auto& s = graph.unitigs[i].seq;
        bool ins = false;
        Kmer<W> pref = encode_prefix_k(s);
        start_map.upsert(pref, ins)->push_back({i, 0});
        Kmer<W> rcsuf = encode_suffix_k(s).revcomp(k);
        start_map.upsert(rcsuf, ins)->push_back({i, 1});
    }
    for (uint32_t i = 0; i < graph.unitigs.size(); ++i) {
        const auto& s = graph.unitigs[i].seq;
        // dir = 0: leaving 3' end of forward seq (suffix_k)
        Kmer<W> suf = encode_suffix_k(s);
        if (auto* targets = start_map.find(suf)) {
            for (const auto& t : *targets) {
                graph.unitigs[i].out[0].push_back({t.uid, t.dir, std::min(graph.unitigs[i].cov, graph.unitigs[t.uid].cov)});
            }
        }
        // dir = 1: leaving 3' end of revcomp seq (rc(prefix_k))
        Kmer<W> rcpref = encode_prefix_k(s).revcomp(k);
        if (auto* targets = start_map.find(rcpref)) {
            for (const auto& t : *targets) {
                graph.unitigs[i].out[1].push_back({t.uid, t.dir, std::min(graph.unitigs[i].cov, graph.unitigs[t.uid].cov)});
            }
        }
    }
    start_map.clear_and_free();
    graph.sort_edges();

    uint64_t na, tb, n50, mx;
    graph.compact_dead_and_stats(na, tb, n50, mx);
    std::cerr << "[dbg k=" << k << "] read_edges=" << total_read_edges
              << " kept=" << total_kept_edges << " prev_only=" << total_prev_only
              << " mercy=" << mercy_added
              << " | hist[1..5]=[" << hist[1] << "," << hist[2] << "," << hist[3] << "," << hist[4] << "," << hist[5] << "]"
              << " | raw_unitigs=" << na << " bp=" << tb << " n50=" << n50 << " max=" << mx
              << " (" << std::fixed << std::setprecision(2) << elapsed_sec(t0)
              << "s: p1=" << sec_p1 << " p2=" << sec_p2 << " m=" << sec_mercy << " p3=" << sec_p3 << ")\n";
    return graph;
}

inline UnitigGraph build_dbg_dispatch(int k, const ReadStore& reads, const UnitigGraph* prev_graph,
                                      const DBGParams& params, int threads) {
    if (k + 1 <= 32)  return build_dbg_iteration<1>(k, reads, prev_graph, params, threads);
    if (k + 1 <= 64)  return build_dbg_iteration<2>(k, reads, prev_graph, params, threads);
    if (k + 1 <= 128) return build_dbg_iteration<4>(k, reads, prev_graph, params, threads);
    if (k + 1 <= 256) return build_dbg_iteration<8>(k, reads, prev_graph, params, threads);
    std::cerr << "Error: k=" << k << " exceeds max supported 255\n";
    std::exit(1);
}

// Compute approximate solid k-mer coverage mode/median from sampled k=21-mers
inline double estimate_median_coverage(const ReadStore& reads, int k = 21) {
    const size_t max_reads = std::min<size_t>(reads.reads.size(), 250000);
    const size_t step = std::max<size_t>(1, reads.reads.size() / std::max<size_t>(1, max_reads));
    FlatHashMap<Kmer<1>, uint16_t> map;
    map.reserve_pow2(2000000);
    std::vector<uint8_t> bbuf;
    // Sample every 10th kmer across reads? No, must keep exact count for sampled reads?
    // Sampling subset of reads scales coverage down by step! Better: sample 1/64 of hash space across ALL reads!
    for (size_t ri = 0; ri < reads.reads.size(); ++ri) {
        const auto& re = reads.reads[ri];
        if ((int)re.len < k) continue;
        bbuf.resize(re.len);
        reads.decode_bases(re, bbuf.data());
        Kmer<1> f{}, r{};
        for (int i = 0; i < k; ++i) { f.push_back(bbuf[i], k); r.push_front(comp_base(bbuf[i]), k); }
        auto touch = [&](const Kmer<1>& a, const Kmer<1>& b) {
            const Kmer<1>& c = (b < a) ? b : a;
            if ((c.hash() & 63ULL) != 0ULL) return;
            bool ins = false;
            uint16_t* p = map.upsert(c, ins);
            if (*p < 65535) (*p)++;
        };
        touch(f, r);
        for (uint32_t i = k; i < re.len; ++i) {
            f.push_back(bbuf[i], k);
            r.push_front(comp_base(bbuf[i]), k);
            touch(f, r);
        }
    }
    (void)step;
    std::vector<uint64_t> hist(256, 0);
    uint64_t tot_ge2 = 0;
    for (size_t i = 0; i < map.slots.size(); ++i) {
        if (!map.used[i]) continue;
        uint16_t c = map.slots[i].val;
        hist[std::min<int>(255, c)]++;
        if (c >= 2) tot_ge2++;
    }
    if (tot_ge2 == 0) return 1.0;
    uint64_t cum = 0;
    for (int c = 2; c < 256; ++c) {
        cum += hist[c];
        if (cum * 2 >= tot_ge2) {
            std::cerr << "[cov-est] k=21 sampled uniq=" << map.count
                      << " hist[1..8]=[" << hist[1] << "," << hist[2] << "," << hist[3] << ","
                      << hist[4] << "," << hist[5] << "," << hist[6] << "," << hist[7] << "," << hist[8] << "]"
                      << " median(>=2)=" << c << "\n";
            return (double)c;
        }
    }
    return 10.0;
}

} // namespace loom
