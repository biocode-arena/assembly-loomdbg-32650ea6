#pragma once

#include "common.hpp"
#include "io.hpp"
#include <algorithm>
#include <atomic>
#include <thread>
#include <unordered_map>
#include <vector>

namespace loom {

// Convert Phred+33 ASCII char to 0..41 integer score.
inline int qscore(char c) {
    int v = (int)(unsigned char)c - 33;
    if (v < 0) return 0;
    if (v > 41) return 41;
    return v;
}

// Quantize Phred Q score into 2 bits: 0 (<15 or N), 1 (15-24), 2 (25-32), 3 (>=33)
inline uint8_t q_to_bin(int q, bool is_n) {
    if (is_n || q < 15) return 0;
    if (q < 25) return 1;
    if (q < 33) return 2;
    return 3;
}

struct OverlapResult {
    enum Type : uint8_t { NONE = 0, INNIE = 1, DOVETAIL = 2 } type = NONE;
    int ov = 0;
    int mm = 0;
    int score = -1;
};

// Find best ungapped overlap between s1 and rc(s2).
// INNIE: suffix(s1) aligns to prefix(rs2), merged len = L1 + L2 - ov.
// DOVETAIL: prefix(s1) aligns to suffix(rs2), insert len = ov, adapter overhang on 3' of s1 and 3' of s2.
inline OverlapResult find_pair_overlap(const std::string& s1, const std::string& q1,
                                       const std::string& rs2, const std::string& rq2) {
    const int L1 = (int)s1.size();
    const int L2 = (int)rs2.size();
    const int Lmin = std::min(L1, L2);
    if (Lmin < 20) return {};

    OverlapResult best;
    int second_best = -1;

    // 1. Innie: suffix(s1) vs prefix(rs2), ov in [15, Lmin]
    for (int ov = Lmin; ov >= 15; --ov) {
        int lim = std::max(1, ov / 10);
        int mm = 0, valid = 0;
        int start1 = L1 - ov;
        for (int k = 0; k < ov; ++k) {
            char a = s1[start1 + k];
            char b = rs2[k];
            if (a == 'N' || b == 'N') continue;
            valid++;
            if (a != b) {
                mm++;
                if (mm > lim) break;
            }
        }
        if (mm <= lim && valid >= 15) {
            int sc = (valid - mm) - 6 * mm;
            // Require stricter match for very short overlaps (15..19 bp)
            if (ov < 20 && (mm > 0 || valid < 15)) continue;
            if (sc >= 18) {
                if (sc > best.score) {
                    if (best.score > second_best) second_best = best.score;
                    best = {OverlapResult::INNIE, ov, mm, sc};
                    // Early accept if very high confidence long overlap
                    if (ov >= 40 && mm <= 2) return best;
                } else if (sc > second_best) {
                    second_best = sc;
                }
            }
        }
    }

    // 2. Dovetail: prefix(s1) vs suffix(rs2), ov in [20, Lmin - 1]
    // (ov == Lmin is already checked as INNIE with 0 overhang!)
    for (int ov = Lmin - 1; ov >= 20; --ov) {
        int lim = std::max(1, ov / 10);
        int mm = 0, valid = 0;
        int start2 = L2 - ov;
        for (int k = 0; k < ov; ++k) {
            char a = s1[k];
            char b = rs2[start2 + k];
            if (a == 'N' || b == 'N') continue;
            valid++;
            if (a != b) {
                mm++;
                if (mm > lim) break;
            }
        }
        if (mm <= lim && valid >= 20) {
            int sc = (valid - mm) - 6 * mm;
            if (sc >= 22) {
                if (sc > best.score) {
                    if (best.score > second_best) second_best = best.score;
                    best = {OverlapResult::DOVETAIL, ov, mm, sc};
                    if (ov >= 40 && mm <= 2) return best;
                } else if (sc > second_best) {
                    second_best = sc;
                }
            }
        }
    }
    (void)q1;
    (void)rq2;
    // Reject ambiguous short overlap ties
    if (best.type != OverlapResult::NONE && best.ov < 30 && second_best >= best.score - 6) {
        return {};
    }
    return best;
}

// Trim trailing/leading Ns and trailing very-low-Q (<=2) junk bases. Split internal Ns into >= min_seg pieces.
inline void emit_clean_segments(ReadStore& dst, const std::string& seq, const std::vector<uint8_t>& qb,
                                uint16_t lib_id, uint8_t kind, uint8_t flags, uint32_t min_seg = 35) {
    size_t n = seq.size();
    size_t i = 0;
    while (i < n) {
        while (i < n && char_to_base(seq[i]) < 0) ++i;
        size_t j = i;
        while (j < n && char_to_base(seq[j]) >= 0) ++j;
        if (j - i >= min_seg) {
            std::vector<uint8_t> bbuf(j - i);
            for (size_t p = 0; p < j - i; ++p) bbuf[p] = (uint8_t)char_to_base(seq[i + p]);
            dst.append_read(bbuf.data(), qb.data() + i, (uint32_t)(j - i), lib_id, kind, flags);
        }
        i = j;
    }
}

// Trim 3' end of seq where a discovered adapter prefix matches (length >= 6 exact at 3' end, or >= 10 with <=1 mm anywhere).
inline size_t trim_adapter_3p(const std::string& seq, const std::string& adapter) {
    if (adapter.size() < 10 || seq.size() < 10) return seq.size();
    const size_t L = seq.size();
    const size_t A = adapter.size();
    // 1. Check full-seed (>=10 bp) hit inside seq with at most 1 mismatch
    size_t seed_len = std::min<size_t>(12, A);
    for (size_t pos = 0; pos + seed_len <= L; ++pos) {
        int mm = 0;
        for (size_t k = 0; k < seed_len; ++k) {
            if (seq[pos + k] != adapter[k]) {
                if (++mm > 1) break;
            }
        }
        if (mm <= 1) return pos;
    }
    // 2. Check exact suffix-prefix overlap of length 9 down to 6
    for (size_t ov = std::min<size_t>(seed_len - 1, L); ov >= 6; --ov) {
        bool ok = true;
        for (size_t k = 0; k < ov; ++k) {
            if (seq[L - ov + k] != adapter[k]) { ok = false; break; }
        }
        if (ok) return L - ov;
    }
    return L;
}

inline void trim_lowq_tails(std::string& seq, std::string& qual) {
    // Only trim trailing Q <= 2 (NextSeq/NovaSeq dark-cycle G or uncalled tails) and trailing N.
    size_t end = seq.size();
    while (end > 0 && (seq[end - 1] == 'N' || seq[end - 1] == 'n' || qscore(qual[end - 1]) <= 2)) {
        end--;
    }
    size_t start = 0;
    while (start < end && (seq[start] == 'N' || seq[start] == 'n' || qscore(qual[start]) <= 2)) {
        start++;
    }
    if (start > 0 || end < seq.size()) {
        seq = seq.substr(start, end - start);
        qual = qual.substr(start, end - start);
    }
}

inline std::string find_consensus_adapter(const std::unordered_map<uint64_t, uint64_t>& counts12,
                                          uint64_t min_count) {
    uint64_t best_k = 0, best_c = 0;
    for (const auto& kv : counts12) {
        if (kv.second > best_c || (kv.second == best_c && kv.first < best_k)) {
            best_c = kv.second;
            best_k = kv.first;
        }
    }
    if (best_c < min_count) return "";
    std::string s(12, 'A');
    for (int i = 0; i < 12; ++i) {
        s[11 - i] = base_to_char((uint8_t)((best_k >> (2 * i)) & 3));
    }
    return s;
}

inline bool encode_12mer(const std::string& s, size_t off, uint64_t& out) {
    if (off + 12 > s.size()) return false;
    uint64_t v = 0;
    for (int i = 0; i < 12; ++i) {
        int8_t b = char_to_base(s[off + i]);
        if (b < 0) return false;
        v = (v << 2) | (uint64_t)b;
    }
    out = v;
    return true;
}

// Load and preprocess all libraries in the manifest into ReadStore.
inline ReadStore load_and_preprocess(const std::vector<ManifestRow>& manifest, int threads,
                                     bool enable_merge = true, bool enable_adapter_trim = true) {
    auto t0 = std::chrono::steady_clock::now();
    ReadStore store;
    const size_t BATCH = 8192;
    int nt = std::max(1, threads);

    for (size_t lib_i = 0; lib_i < manifest.size(); ++lib_i) {
        const auto& row = manifest[lib_i];
        uint16_t lib_id = (uint16_t)lib_i;
        if (row.files.size() == 2) {
            FastqReader r1, r2;
            if (!r1.open(row.files[0]) || !r2.open(row.files[1])) {
                std::exit(1);
            }
            // Buffer unmerged pairs temporarily in raw form ONLY if we need de novo adapter trimming;
            // actually keeping raw unmerged reads takes ~2*L bytes — only ~200 MB/Gbp, or apply adapter trim in 2nd mini-pass!
            // Store unmerged pairs in a separate temporary ReadStore with 2-bit bases + q2, then trim discovered adapter directly!
            std::vector<std::unordered_map<uint64_t, uint64_t>> ad1_maps(nt), ad2_maps(nt);
            ReadStore lib_unmerged;
            ReadStore lib_merged;
            uint64_t lib_pairs = 0, lib_m = 0, lib_d = 0, lib_u = 0;

            std::vector<RawPair> batch;
            batch.reserve(BATCH);
            while (true) {
                batch.clear();
                for (size_t bi = 0; bi < BATCH; ++bi) {
                    RawPair p;
                    bool ok1 = r1.next_record(p.s1, p.q1);
                    bool ok2 = r2.next_record(p.s2, p.q2);
                    if (!ok1 && !ok2) break;
                    if (ok1 != ok2) {
                        std::cerr << "Warning: mismatched R1/R2 read counts in " << row.sample << "\n";
                        break;
                    }
                    batch.push_back(std::move(p));
                }
                if (batch.empty()) break;
                lib_pairs += batch.size();

                // Deterministic per-thread chunks merged in order
                std::vector<ReadStore> t_merged(nt), t_unmerged(nt);
                std::vector<uint64_t> tm(nt, 0), td(nt, 0), tu(nt, 0);
                size_t chunk = (batch.size() + nt - 1) / nt;

                auto worker = [&](int tid) {
                    size_t lo = tid * chunk;
                    size_t hi = std::min(batch.size(), lo + chunk);
                    std::string rs2, rq2, out_s;
                    std::vector<uint8_t> out_qb, qb1, qb2;
                    for (size_t idx = lo; idx < hi; ++idx) {
                        auto& p = batch[idx];
                        for (char& c : p.s1) if (c >= 'a' && c <= 'z') c = (char)(c - 'a' + 'A');
                        for (char& c : p.s2) if (c >= 'a' && c <= 'z') c = (char)(c - 'a' + 'A');

                        if (enable_merge) {
                            rs2.resize(p.s2.size());
                            rq2.resize(p.q2.size());
                            for (size_t i = 0; i < p.s2.size(); ++i) {
                                int8_t b = char_to_base(p.s2[p.s2.size() - 1 - i]);
                                rs2[i] = (b >= 0) ? base_to_char(comp_base((uint8_t)b)) : 'N';
                                rq2[i] = p.q2[p.q2.size() - 1 - i];
                            }
                            OverlapResult ov = find_pair_overlap(p.s1, p.q1, rs2, rq2);
                            if (ov.type == OverlapResult::INNIE) {
                                int L1 = (int)p.s1.size();
                                int L2 = (int)rs2.size();
                                int mlen = L1 + L2 - ov.ov;
                                int start1 = L1 - ov.ov;
                                out_s.resize(mlen);
                                out_qb.resize(mlen);
                                for (int i = 0; i < start1; ++i) {
                                    out_s[i] = p.s1[i];
                                    out_qb[i] = q_to_bin(qscore(p.q1[i]), p.s1[i] == 'N');
                                }
                                for (int k = 0; k < ov.ov; ++k) {
                                    char a = p.s1[start1 + k], b = rs2[k];
                                    int qa = qscore(p.q1[start1 + k]), qb = qscore(rq2[k]);
                                    if (a == 'N' && b == 'N') { out_s[start1 + k] = 'N'; out_qb[start1 + k] = 0; }
                                    else if (a == 'N') { out_s[start1 + k] = b; out_qb[start1 + k] = q_to_bin(qb, false); }
                                    else if (b == 'N') { out_s[start1 + k] = a; out_qb[start1 + k] = q_to_bin(qa, false); }
                                    else if (a == b) {
                                        out_s[start1 + k] = a;
                                        out_qb[start1 + k] = q_to_bin(std::min(41, qa + qb), false);
                                    } else {
                                        if (qa >= qb) {
                                            out_s[start1 + k] = a;
                                            out_qb[start1 + k] = q_to_bin(qa - qb, false);
                                        } else {
                                            out_s[start1 + k] = b;
                                            out_qb[start1 + k] = q_to_bin(qb - qa, false);
                                        }
                                    }
                                }
                                for (int i = ov.ov; i < L2; ++i) {
                                    out_s[start1 + i] = rs2[i];
                                    out_qb[start1 + i] = q_to_bin(qscore(rq2[i]), rs2[i] == 'N');
                                }
                                // Trim leading/trailing very-low-Q tails inside out_s? Skip if merged overlap already good; only split Ns.
                                emit_clean_segments(t_merged[tid], out_s, out_qb, lib_id, RK_SINGLE, 1, 35);
                                tm[tid]++;
                                continue;
                            } else if (ov.type == OverlapResult::DOVETAIL) {
                                // Record 3' adapter overhangs from R1 and R2!
                                if (enable_adapter_trim) {
                                    uint64_t code = 0;
                                    if (encode_12mer(p.s1, (size_t)ov.ov, code)) ad1_maps[tid][code]++;
                                    if (encode_12mer(p.s2, (size_t)ov.ov, code)) ad2_maps[tid][code]++;
                                }
                                // Emit clean error-corrected insert of length ov.ov
                                if (ov.ov >= 35) {
                                    int L2 = (int)rs2.size();
                                    int start2 = L2 - ov.ov;
                                    out_s.resize(ov.ov);
                                    out_qb.resize(ov.ov);
                                    for (int k = 0; k < ov.ov; ++k) {
                                        char a = p.s1[k], b = rs2[start2 + k];
                                        int qa = qscore(p.q1[k]), qb = qscore(rq2[start2 + k]);
                                        if (a == 'N' && b == 'N') { out_s[k] = 'N'; out_qb[k] = 0; }
                                        else if (a == 'N') { out_s[k] = b; out_qb[k] = q_to_bin(qb, false); }
                                        else if (b == 'N') { out_s[k] = a; out_qb[k] = q_to_bin(qa, false); }
                                        else if (a == b) {
                                            out_s[k] = a;
                                            out_qb[k] = q_to_bin(std::min(41, qa + qb), false);
                                        } else {
                                            if (qa >= qb) { out_s[k] = a; out_qb[k] = q_to_bin(qa - qb, false); }
                                            else { out_s[k] = b; out_qb[k] = q_to_bin(qb - qa, false); }
                                        }
                                    }
                                    emit_clean_segments(t_merged[tid], out_s, out_qb, lib_id, RK_SINGLE, 1, 35);
                                }
                                td[tid]++;
                                continue;
                            }
                        }

                        // Unmerged pair
                        trim_lowq_tails(p.s1, p.q1);
                        trim_lowq_tails(p.s2, p.q2);
                        bool has_n1 = p.s1.find('N') != std::string::npos;
                        bool has_n2 = p.s2.find('N') != std::string::npos;
                        if (!has_n1 && !has_n2 && p.s1.size() >= 35 && p.s2.size() >= 35) {
                            std::vector<uint8_t> b1(p.s1.size()), b2(p.s2.size());
                            qb1.resize(p.s1.size()); qb2.resize(p.s2.size());
                            bool ok = true;
                            for (size_t i = 0; i < p.s1.size(); ++i) {
                                int8_t b = char_to_base(p.s1[i]);
                                if (b < 0) { ok = false; break; }
                                b1[i] = (uint8_t)b;
                                qb1[i] = q_to_bin(qscore(p.q1[i]), false);
                            }
                            if (ok) {
                                for (size_t i = 0; i < p.s2.size(); ++i) {
                                    int8_t b = char_to_base(p.s2[i]);
                                    if (b < 0) { ok = false; break; }
                                    b2[i] = (uint8_t)b;
                                    qb2[i] = q_to_bin(qscore(p.q2[i]), false);
                                }
                            }
                            if (ok) {
                                t_unmerged[tid].append_read(b1.data(), qb1.data(), (uint32_t)b1.size(), lib_id, RK_PE_R1, 0);
                                t_unmerged[tid].append_read(b2.data(), qb2.data(), (uint32_t)b2.size(), lib_id, RK_PE_R2, 0);
                                tu[tid]++;
                                continue;
                            }
                        }
                        // Fallback if one mate has internal N or is short
                        qb1.resize(p.s1.size());
                        for (size_t i = 0; i < p.s1.size(); ++i) qb1[i] = q_to_bin(qscore(p.q1[i]), p.s1[i] == 'N');
                        emit_clean_segments(t_merged[tid], p.s1, qb1, lib_id, RK_SINGLE, 0, 35);
                        qb2.resize(p.s2.size());
                        for (size_t i = 0; i < p.s2.size(); ++i) qb2[i] = q_to_bin(qscore(p.q2[i]), p.s2[i] == 'N');
                        emit_clean_segments(t_merged[tid], p.s2, qb2, lib_id, RK_SINGLE, 0, 35);
                    }
                };

                if (nt == 1) {
                    worker(0);
                } else {
                    std::vector<std::thread> pool;
                    pool.reserve(nt);
                    for (int t = 0; t < nt; ++t) pool.emplace_back(worker, t);
                    for (auto& th : pool) th.join();
                }

                for (int t = 0; t < nt; ++t) {
                    lib_merged.append_store(t_merged[t]);
                    lib_unmerged.append_store(t_unmerged[t]);
                    lib_m += tm[t]; lib_d += td[t]; lib_u += tu[t];
                }
            }

            // Aggregate de novo discovered adapter 12-mers from dovetail overhangs
            std::string ad1, ad2;
            if (enable_adapter_trim && lib_d >= 50) {
                std::unordered_map<uint64_t, uint64_t> m1, m2;
                for (int t = 0; t < nt; ++t) {
                    for (const auto& kv : ad1_maps[t]) m1[kv.first] += kv.second;
                    for (const auto& kv : ad2_maps[t]) m2[kv.first] += kv.second;
                }
                uint64_t min_cnt = std::max<uint64_t>(50, lib_pairs / 1000);
                ad1 = find_consensus_adapter(m1, min_cnt);
                ad2 = find_consensus_adapter(m2, min_cnt);
            }

            if (!ad1.empty() || !ad2.empty()) {
                std::cerr << "[preprocess] " << row.sample << " de novo adapters: R1="
                          << (ad1.empty() ? "none" : ad1) << " R2=" << (ad2.empty() ? "none" : ad2) << "\n";
                // Trim discovered adapter from unmerged pairs
                ReadStore trimmed_unmerged;
                size_t trimmed_cnt = 0;
                for (size_t i = 0; i + 1 < lib_unmerged.reads.size(); i += 2) {
                    const auto& e1 = lib_unmerged.reads[i];
                    const auto& e2 = lib_unmerged.reads[i + 1];
                    std::string s1 = lib_unmerged.decode_string(e1);
                    std::string s2 = lib_unmerged.decode_string(e2);
                    size_t n1 = ad1.empty() ? s1.size() : trim_adapter_3p(s1, ad1);
                    size_t n2 = ad2.empty() ? s2.size() : trim_adapter_3p(s2, ad2);
                    if (n1 < s1.size() || n2 < s2.size()) trimmed_cnt++;
                    std::vector<uint8_t> b1(n1), q1b(e1.len), b2(n2), q2b(e2.len);
                    lib_unmerged.decode_q2(e1, q1b.data());
                    lib_unmerged.decode_q2(e2, q2b.data());
                    for (size_t p = 0; p < n1; ++p) b1[p] = (uint8_t)char_to_base(s1[p]);
                    for (size_t p = 0; p < n2; ++p) b2[p] = (uint8_t)char_to_base(s2[p]);
                    if (n1 >= 35 && n2 >= 35) {
                        trimmed_unmerged.append_read(b1.data(), q1b.data(), (uint32_t)n1, lib_id, RK_PE_R1, 0);
                        trimmed_unmerged.append_read(b2.data(), q2b.data(), (uint32_t)n2, lib_id, RK_PE_R2, 0);
                    } else {
                        if (n1 >= 35) lib_merged.append_read(b1.data(), q1b.data(), (uint32_t)n1, lib_id, RK_SINGLE, 0);
                        if (n2 >= 35) lib_merged.append_read(b2.data(), q2b.data(), (uint32_t)n2, lib_id, RK_SINGLE, 0);
                    }
                }
                std::cerr << "[preprocess] trimmed adapters on " << trimmed_cnt << " unmerged pairs\n";
                lib_unmerged = std::move(trimmed_unmerged);
            }

            store.append_store(lib_merged);
            store.append_store(lib_unmerged);
            store.n_merged += lib_m;
            store.n_dovetail += lib_d;
            store.n_unmerged_pairs += lib_u;

            std::cerr << "[preprocess] " << row.sample << ": pairs=" << lib_pairs
                      << " merged_innie=" << lib_m << " (" << std::fixed << std::setprecision(1)
                      << (lib_pairs ? 100.0 * lib_m / lib_pairs : 0.0) << "%)"
                      << " dovetail_insert=" << lib_d << " ("
                      << (lib_pairs ? 100.0 * lib_d / lib_pairs : 0.0) << "%)"
                      << " unmerged_pairs=" << lib_u << " ("
                      << (lib_pairs ? 100.0 * lib_u / lib_pairs : 0.0) << "%)\n";
        } else if (row.files.size() == 1) {
            FastqReader r1;
            if (!r1.open(row.files[0])) std::exit(1);
            std::string seq, qual;
            std::vector<uint8_t> qb;
            uint64_t ns = 0;
            while (r1.next_record(seq, qual)) {
                for (char& c : seq) if (c >= 'a' && c <= 'z') c = (char)(c - 'a' + 'A');
                trim_lowq_tails(seq, qual);
                qb.resize(seq.size());
                for (size_t i = 0; i < seq.size(); ++i) qb[i] = q_to_bin(qscore(qual[i]), seq[i] == 'N');
                emit_clean_segments(store, seq, qb, lib_id, RK_SINGLE, 0, 35);
                ns++;
            }
            store.n_single += ns;
        }
    }

    // If huge dataset (> 4 Gbp), drop q2 array to save RAM
    std::cerr << "[preprocess] done in " << std::fixed << std::setprecision(2) << elapsed_sec(t0)
              << "s | reads=" << store.reads.size() << " total_bases=" << store.total_bases
              << " (" << (store.bases.size() / (1024 * 1024)) << " MiB packed)\n";
    return store;
}

} // namespace loom
