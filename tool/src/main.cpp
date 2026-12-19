#include "common.hpp"
#include "io.hpp"
#include "preprocess.hpp"
#include "dbg.hpp"
#include "resolve.hpp"
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: loomdbg <manifest.tsv> <out.fa> <threads>\n";
        return 1;
    }
    auto t_start = std::chrono::steady_clock::now();
    std::string manifest_path = argv[1];
    std::string out_fa = argv[2];
    int threads = std::max(1, std::atoi(argv[3]));

    // Optional tuning env flags for clean ablation experiments (defaults are fixed production values)
    bool enable_merge = true;
    bool enable_adapter = true;
    int max_k_override = 0;
    int k0_override = 21;
    int singleton_q_override = -1;
    bool keep_all_sing = false;
    int mercy_mode = 1; // 1 = strict dead-end-to-dead-end (MEGAHIT-style)
    int mercy_qbin = 0; // allow all Q bins inside strict dead-end bridges (validated on dev/mini)
    float mercy_cov_ratio = 0.0f;
    bool mercy_k0_only = true;
    int mercy_max_k = 33; // >0 overrides mercy_k0_only; strict mercy at k<=33
    int mercy_kgt0_ov = 10; // require >=10 bp overlap for strict mercy when k>k0
    bool enable_hairpin = false;
    bool enable_stitch = true;
    int stitch_min_ov = 35;
    bool enable_resolve = true;
    bool enable_local_asm = true;
    bool enable_n_scaffold = true;
    int n_scaf_min = 2;
    bool enable_dedup = true;
    if (const char* s = std::getenv("LOOM_NO_MERGE")) if (s[0] == '1') enable_merge = false;
    if (const char* s = std::getenv("LOOM_NO_ADAPTER")) if (s[0] == '1') enable_adapter = false;
    if (const char* s = std::getenv("LOOM_K0")) k0_override = std::atoi(s);
    if (const char* s = std::getenv("LOOM_MAX_K")) max_k_override = std::atoi(s);
    if (const char* s = std::getenv("LOOM_SING_Q")) singleton_q_override = std::atoi(s);
    if (const char* s = std::getenv("LOOM_ALL_SING")) if (s[0] == '1') keep_all_sing = true;
    if (const char* s = std::getenv("LOOM_NO_MERCY")) if (s[0] == '1') mercy_mode = 0;
    if (const char* s = std::getenv("LOOM_MERCY_MODE")) mercy_mode = std::atoi(s);
    if (const char* s = std::getenv("LOOM_MERCY_Q")) mercy_qbin = std::atoi(s);
    if (const char* s = std::getenv("LOOM_MERCY_COV_RATIO")) mercy_cov_ratio = (float)std::atof(s);
    if (const char* s = std::getenv("LOOM_MERCY_K0")) mercy_k0_only = (s[0] == '1');
    if (const char* s = std::getenv("LOOM_MERCY_MAX_K")) mercy_max_k = std::atoi(s);
    if (const char* s = std::getenv("LOOM_MERCY_OV")) mercy_kgt0_ov = std::atoi(s);
    if (const char* s = std::getenv("LOOM_HAIRPIN")) if (s[0] == '1') enable_hairpin = true;
    if (const char* s = std::getenv("LOOM_NO_STITCH")) if (s[0] == '1') enable_stitch = false;
    if (const char* s = std::getenv("LOOM_STITCH_OV")) stitch_min_ov = std::atoi(s);
    if (const char* s = std::getenv("LOOM_NO_RESOLVE")) if (s[0] == '1') enable_resolve = false;
    if (const char* s = std::getenv("LOOM_NO_LOCAL")) if (s[0] == '1') enable_local_asm = false;
    if (const char* s = std::getenv("LOOM_NSCAF")) enable_n_scaffold = (s[0] == '1');
    if (const char* s = std::getenv("LOOM_NSCAF_MIN")) n_scaf_min = std::atoi(s);
    if (const char* s = std::getenv("LOOM_NO_DEDUP")) if (s[0] == '1') enable_dedup = false;

    auto manifest = loom::read_manifest(manifest_path);
    if (manifest.empty()) {
        std::cerr << "Error: empty manifest\n";
        return 1;
    }
    std::cerr << "[loomdbg] manifest rows=" << manifest.size() << " threads=" << threads << "\n";

    auto reads = loom::load_and_preprocess(manifest, threads, enable_merge, enable_adapter);
    if (reads.reads.empty()) {
        std::vector<std::string> empty;
        loom::write_fasta(out_fa, empty, 500);
        return 0;
    }

    // Read length distribution to select adaptive odd k-mer schedule
    std::vector<uint32_t> rlens;
    rlens.reserve(reads.reads.size());
    for (const auto& r : reads.reads) rlens.push_back(r.len);
    std::sort(rlens.begin(), rlens.end());
    uint32_t p50_len = rlens[rlens.size() / 2];
    uint32_t p90_len = rlens[(rlens.size() * 9) / 10];
    uint32_t p95_len = rlens[(rlens.size() * 95) / 100];
    uint32_t p99_len = rlens[(rlens.size() * 99) / 100];
    uint32_t max_len = rlens.back();
    std::cerr << "[lengths] p50=" << p50_len << " p90=" << p90_len
              << " p95=" << p95_len << " p99=" << p99_len << " max=" << max_len << "\n";

    // Estimate coverage spectrum at k=21
    double med_cov = loom::estimate_median_coverage(reads, 21);
    bool low_cov_mode = (med_cov <= 12.0 && reads.total_bases <= 2500000000ULL);
    std::cerr << "[mode] med_cov=" << med_cov << " low_cov_mode=" << (low_cov_mode ? "yes" : "no") << "\n";

    // Determine k schedule: start at 21, climb up toward max_k bounded by read length
    int target_max_k = (int)p95_len - 12;
    if (target_max_k < 51) target_max_k = std::max(21, (int)p90_len - 6);
    if (target_max_k > 195) target_max_k = 195;
    if (max_k_override > 0) target_max_k = max_k_override;
    if (target_max_k % 2 == 0) target_max_k--;

    std::vector<int> base_ks = {21, 33, 49, 71, 99, 131, 165, 195, 223};
    std::vector<int> ks;
    if (k0_override % 2 == 0) k0_override--;
    for (int k : base_ks) {
        if (k >= k0_override && k <= target_max_k) ks.push_back(k);
    }
    if (ks.empty()) ks.push_back(std::max(21, k0_override));
    else if (ks.front() > k0_override && k0_override >= 17) ks.insert(ks.begin(), k0_override);
    if (ks.back() + 14 <= target_max_k && target_max_k <= 251) ks.push_back(target_max_k);
    std::cerr << "[schedule] k:";
    for (int k : ks) std::cerr << " " << k;
    std::cerr << "\n";

    // Archive of long clean dead-end islands lost when k grows (prevents dropping low-cov islands)
    loom::UnitigGraph cur_graph;
    bool have_prev = false;

    for (size_t ki = 0; ki < ks.size(); ++ki) {
        int k = ks[ki];
        loom::DBGParams params;
        params.k = k;
        params.is_first_k = (ki == 0);
        if (mercy_max_k > 0) params.mercy_mode = (k <= mercy_max_k) ? mercy_mode : 0;
        else params.mercy_mode = (mercy_k0_only && ki > 0) ? 0 : mercy_mode;
        params.mercy_min_qbin = mercy_qbin;
        params.mercy_min_kgt0_ov = mercy_kgt0_ov;
        params.mercy_max_cov_ratio = mercy_cov_ratio;
        params.enable_hairpin_trim = enable_hairpin;
        params.keep_all_singletons = keep_all_sing;
        if (singleton_q_override >= 0) {
            params.singleton_min_qbin = singleton_q_override;
        } else {
            // Rely on cnt >= 2 + strict dead-end-to-dead-end mercy k-mers!
            // This avoids PCR chimera bridges and error branches while rescuing low-depth dropouts!
            params.singleton_min_qbin = 4;
        }
        // Slightly tighter min_edge_cov for very huge high-cov datasets? Stick to 2 + mercy.
        params.min_edge_cov = 2;

        auto next_graph = loom::build_dbg_dispatch(k, reads, have_prev ? &cur_graph : nullptr, params, threads);
        bool is_final = (ki + 1 == ks.size());
        loom::clean_unitig_graph(next_graph, params, is_final);

        uint64_t na, tb, n50, mx;
        next_graph.compact_dead_and_stats(na, tb, n50, mx);
        std::cerr << "  [after clean k=" << k << "] unitigs=" << na << " bp=" << tb
                  << " n50=" << n50 << " max=" << mx << "\n";

        cur_graph = std::move(next_graph);
        have_prev = true;
    }

    // Post-DBG resolution pipeline:
    // 1. Stitch unique exact dead-end overlaps broken across hairpin/branch k-steps
    if (enable_stitch) {
        loom::stitch_unique_dead_end_overlaps(cur_graph, stitch_min_ov, cur_graph.k - 1);
    }

    // 2. Paired-end repeat resolution and local gap-filling
    if (enable_resolve && reads.n_unmerged_pairs >= 50) {
        auto t_res = std::chrono::steady_clock::now();
        loom::AnchorIndex idx;
        idx.build(cur_graph, 100);
        std::vector<loom::MappedPair> inter;
        std::vector<std::vector<std::pair<uint32_t, bool>>> tip_reads;
        std::vector<loom::InsertStats> ins_stats;
        loom::map_pairs_and_estimate_inserts(cur_graph, reads, idx, inter, tip_reads, ins_stats, threads);
        idx.clear();

        size_t total_rr = 0;
        for (int riter = 0; riter < 3; ++riter) {
            size_t rr = loom::resolve_repeats_pe(cur_graph, inter, ins_stats);
            if (rr == 0) break;
            total_rr += rr;
            idx.build(cur_graph, 100);
            loom::map_pairs_and_estimate_inserts(cur_graph, reads, idx, inter, tip_reads, ins_stats, threads);
            idx.clear();
        }
        // Re-map after repeat resolution only if graph changed
        if (enable_local_asm || enable_n_scaffold) {
            if (total_rr > 0) {
                idx.build(cur_graph, 100);
                loom::map_pairs_and_estimate_inserts(cur_graph, reads, idx, inter, tip_reads, ins_stats, threads);
                idx.clear();
            }
            loom::close_gaps_and_scaffold(cur_graph, reads, inter, tip_reads, ins_stats,
                                          enable_local_asm, enable_n_scaffold, 2, n_scaf_min);
        }
        if (enable_stitch) {
            loom::stitch_unique_dead_end_overlaps(cur_graph, std::max(31, stitch_min_ov), cur_graph.k - 1);
        }
        uint64_t na, tb, n50, mx;
        cur_graph.compact_dead_and_stats(na, tb, n50, mx);
        std::cerr << "[after resolve] unitigs=" << na << " bp=" << tb
                  << " n50=" << n50 << " max=" << mx
                  << " (" << std::fixed << std::setprecision(2) << loom::elapsed_sec(t_res) << "s)\n";
    }

    // Extract final contigs (>= 500 bp); trim trailing k bp on pure circular self-loops
    std::vector<std::string> contigs;
    contigs.reserve(cur_graph.unitigs.size());
    size_t n_circ = 0;
    for (const auto& u : cur_graph.unitigs) {
        if (!u.alive) continue;
        std::string s = u.seq;
        if (u.circular && (int)s.size() > cur_graph.k) {
            s.resize(s.size() - cur_graph.k);
            n_circ++;
        }
        if (s.size() >= 500) contigs.push_back(std::move(s));
    }

    if (enable_dedup) {
        loom::deduplicate_and_circularize(contigs, 500);
    }

    loom::write_fasta(out_fa, contigs, 500);
    std::cerr << "[done] wrote " << contigs.size() << " contigs (>=500 bp, circular=" << n_circ
              << ") in " << std::fixed << std::setprecision(2) << loom::elapsed_sec(t_start) << "s\n";
    return 0;
}
