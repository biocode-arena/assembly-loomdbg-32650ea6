#pragma once

#include "common.hpp"
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <fcntl.h>
#include <fstream>
#include <sstream>
#include <string>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

namespace loom {

struct ManifestRow {
    std::string sample;
    std::string tech;
    std::vector<std::string> files;
};

inline std::string dirname_path(const std::string& p) {
    size_t pos = p.find_last_of('/');
    if (pos == std::string::npos) return ".";
    if (pos == 0) return "/";
    return p.substr(0, pos);
}

inline std::vector<ManifestRow> read_manifest(const std::string& manifest_path) {
    std::ifstream in(manifest_path);
    if (!in) {
        std::cerr << "Error: cannot open manifest: " << manifest_path << "\n";
        std::exit(1);
    }
    std::string base_dir = dirname_path(manifest_path);
    std::vector<ManifestRow> rows;
    std::string line;
    bool header_seen = false;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        std::vector<std::string> cols;
        size_t start = 0;
        while (true) {
            size_t tab = line.find('\t', start);
            if (tab == std::string::npos) {
                cols.push_back(line.substr(start));
                break;
            }
            cols.push_back(line.substr(start, tab - start));
            start = tab + 1;
        }
        if (!header_seen) {
            header_seen = true;
            if (cols.size() >= 3 && cols[0] == "sample" && cols[1] == "tech" && cols[2] == "files") {
                continue;
            }
        }
        if (cols.size() < 3) {
            std::cerr << "Error: malformed manifest row: " << line << "\n";
            std::exit(1);
        }
        ManifestRow row;
        row.sample = cols[0];
        row.tech = cols[1];
        size_t fs = 0;
        while (true) {
            size_t comma = cols[2].find(',', fs);
            std::string f = (comma == std::string::npos) ? cols[2].substr(fs) : cols[2].substr(fs, comma - fs);
            if (!f.empty()) {
                if (f[0] != '/') row.files.push_back(base_dir + "/" + f);
                else row.files.push_back(f);
            }
            if (comma == std::string::npos) break;
            fs = comma + 1;
        }
        rows.push_back(std::move(row));
    }
    return rows;
}

inline bool ends_with(const std::string& s, const std::string& suf) {
    return s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}

// Buffered FASTQ reader supporting plain and gzip-compressed (.gz) files via fork/execvp gzip -dc.
struct FastqReader {
    int fd = -1;
    pid_t child = -1;
    std::vector<char> buf;
    size_t pos = 0, len = 0;
    bool eof = false;
    bool error = false;
    std::string path;

    FastqReader() : buf(1 << 20) {}
    ~FastqReader() { close(); }

    FastqReader(const FastqReader&) = delete;
    FastqReader& operator=(const FastqReader&) = delete;

    bool open(const std::string& p) {
        close();
        path = p;
        eof = false;
        error = false;
        pos = len = 0;
        if (ends_with(p, ".gz")) {
            // Check file exists first
            if (access(p.c_str(), R_OK) != 0) {
                std::cerr << "Error: cannot access FASTQ: " << p << "\n";
                error = true;
                return false;
            }
            int pipefd[2];
            if (pipe(pipefd) != 0) {
                std::cerr << "Error: pipe() failed for " << p << "\n";
                error = true;
                return false;
            }
            pid_t pid = fork();
            if (pid < 0) {
                ::close(pipefd[0]);
                ::close(pipefd[1]);
                std::cerr << "Error: fork() failed for " << p << "\n";
                error = true;
                return false;
            }
            if (pid == 0) {
                ::close(pipefd[0]);
                if (dup2(pipefd[1], STDOUT_FILENO) < 0) _exit(127);
                ::close(pipefd[1]);
                // Prefer gzip in PATH, fall back to /usr/bin/gzip
                char* args[] = {const_cast<char*>("gzip"), const_cast<char*>("-dc"), const_cast<char*>(p.c_str()), nullptr};
                execvp("gzip", args);
                execv("/usr/bin/gzip", args);
                _exit(127);
            }
            ::close(pipefd[1]);
            fd = pipefd[0];
            child = pid;
            return true;
        } else {
            fd = ::open(p.c_str(), O_RDONLY);
            if (fd < 0) {
                std::cerr << "Error: cannot open FASTQ: " << p << "\n";
                error = true;
                return false;
            }
            return true;
        }
    }

    void close() {
        if (fd >= 0) {
            ::close(fd);
            fd = -1;
        }
        if (child > 0) {
            int status = 0;
            while (waitpid(child, &status, 0) < 0 && errno == EINTR) {}
            if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
                // Only treat as fatal if caller expected full read (not early close)
            }
            child = -1;
        }
    }

    bool read_line(std::string& out) {
        out.clear();
        while (true) {
            if (pos < len) {
                const char* start = buf.data() + pos;
                const char* nl = static_cast<const char*>(std::memchr(start, '\n', len - pos));
                if (nl) {
                    size_t n = (size_t)(nl - start);
                    out.append(start, n);
                    pos += n + 1;
                    if (!out.empty() && out.back() == '\r') out.pop_back();
                    return true;
                }
                out.append(start, len - pos);
                pos = len;
            }
            if (eof) return !out.empty();
            ssize_t r;
            do {
                r = ::read(fd, buf.data(), buf.size());
            } while (r < 0 && errno == EINTR);
            if (r < 0) {
                error = true;
                eof = true;
                return false;
            }
            if (r == 0) {
                eof = true;
                if (!out.empty() && out.back() == '\r') out.pop_back();
                return !out.empty();
            }
            pos = 0;
            len = (size_t)r;
        }
    }

    bool next_record(std::string& seq, std::string& qual) {
        std::string hdr, plus;
        while (read_line(hdr)) {
            if (hdr.empty()) continue;
            if (!read_line(seq)) { error = true; return false; }
            if (!read_line(plus)) { error = true; return false; }
            if (!read_line(qual)) { error = true; return false; }
            if (seq.size() != qual.size()) {
                // Truncate/pad safeguard
                if (qual.size() < seq.size()) qual.resize(seq.size(), 'I');
                else seq.resize(qual.size(), 'N');
            }
            return true;
        }
        return false;
    }
};

struct RawPair {
    std::string s1, q1, s2, q2;
};

inline void write_fasta(const std::string& out_path, std::vector<std::string>& contigs, size_t min_len = 500) {
    // Filter >= min_len and sort deterministically by length desc, then sequence lex asc.
    std::vector<std::string> filtered;
    filtered.reserve(contigs.size());
    for (auto& c : contigs) {
        if (c.size() >= min_len) filtered.push_back(std::move(c));
    }
    std::sort(filtered.begin(), filtered.end(), [](const std::string& a, const std::string& b){
        if (a.size() != b.size()) return a.size() > b.size();
        return a < b;
    });
    std::ofstream out(out_path, std::ios::binary);
    if (!out) {
        std::cerr << "Error: cannot open output FASTA: " << out_path << "\n";
        std::exit(1);
    }
    std::string buf;
    buf.reserve(1 << 20);
    for (size_t i = 0; i < filtered.size(); ++i) {
        const auto& s = filtered[i];
        buf += ">contig_";
        buf += std::to_string(i + 1);
        buf += " len=";
        buf += std::to_string(s.size());
        buf += '\n';
        for (size_t p = 0; p < s.size(); p += 80) {
            size_t chunk = std::min<size_t>(80, s.size() - p);
            buf.append(s.data() + p, chunk);
            buf += '\n';
        }
        if (buf.size() >= (1 << 20)) {
            out.write(buf.data(), (std::streamsize)buf.size());
            buf.clear();
        }
    }
    if (!buf.empty()) out.write(buf.data(), (std::streamsize)buf.size());
    out.flush();
    if (!out) {
        std::cerr << "Error: write failed for output FASTA: " << out_path << "\n";
        std::exit(1);
    }
}

} // namespace loom
