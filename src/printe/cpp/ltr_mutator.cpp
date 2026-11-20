/**********************************************************************
 * ltr_mutator.cpp - point-mutation simulator with BED-aware segments.
 *
 * Modes (-mode); BED rows are 0-based half-open [start, end), and column 7 is
 * the element ID e<G>.<K> (G: generation of the step that inserted it, K: its
 * insertion order on the sequence in that step):
 *   0  every base mutates for G generations.
 *   1  each sequence mutates for one decay-sampled g in [0, G].
 *   2  BED genes (no '#' in the name before its first ';') and unannotated
 *      bases mutate for G, every other BED row for a decay-sampled g of its own.
 *   3  BED rows whose column 7 is exactly new_TE mutate for a decay-sampled g of
 *      their own, all other bases for G.
 *   4  only the TEs inserted in step -new_gen mutate: the rows whose element ID
 *      is e<new_gen>.<K>, TE K. Per sequence, max K + 1 decay-sampled values
 *      are sorted from largest to smallest and TE K takes the K-th, so the
 *      earliest insertion gets the longest window; the pieces of one TE share
 *      its value. A row flagged by a bare new_TE (a BED from an earlier
 *      PrinTE) is a TE of its own with a draw of its own. The report lists
 *      every new TE.
 *
 * Decay-sampled generations follow an exponential distribution
 * (lambda = 1.4e-6) truncated to [0, G].
 *
 * Every sequence draws from its own random stream, seeded from the step
 * seed, a purpose ("mutate" in modes 0-3, "partial" in mode 4) and the
 * sequence name (the header up to its first whitespace):
 *     stream_seed = mix64(seed ^ fnv1a64(purpose + "\x1f" + name))
 * as printe.rng.stream_seed defines it. The output therefore depends neither
 * on the thread count nor on the order of the sequences.
 *
 * Built on demand by the Makefile ('make ltr-mutator'), which carries the
 * Linux and macOS recipes; PrinTE.sh builds it on first use if it is absent.
 * Needs C++17 and OpenMP.
 *********************************************************************/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <filesystem>

namespace fs = std::filesystem;

static const char *const API_VERSION = "ltr_mutator api 3";

// ────────────────────────────────────────────────────────────────────
// Random streams
// ────────────────────────────────────────────────────────────────────
static uint64_t fnv1a64(const std::string &bytes) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (unsigned char c : bytes) {
        h ^= c;
        h *= 0x100000001b3ULL;
    }
    return h;
}

// SplitMix64 finalizer, a bijection on 64-bit integers.
static uint64_t mix64(uint64_t z) {
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static uint64_t stream_seed(uint64_t step_seed, const std::string &purpose,
                            const std::string &key) {
    return mix64(step_seed ^ fnv1a64(purpose + '\x1f' + key));
}

// One engine per (step seed, purpose, sequence), seeded with the stream seed's 32-bit halves.
static std::mt19937_64 make_stream(uint64_t step_seed, const std::string &purpose,
                                   const std::string &key) {
    const uint64_t s = stream_seed(step_seed, purpose, key);
    std::seed_seq seq{static_cast<uint32_t>(s & 0xffffffffULL), static_cast<uint32_t>(s >> 32)};
    return std::mt19937_64(seq);
}

// Stream seeds for fixed inputs, for comparison with printe.rng.
static void selftest() {
    for (const char *text : {"", "a", "foobar"})
        std::cout << "fnv1a64\t" << text << '\t' << fnv1a64(text) << '\n';
    for (uint64_t z : {0ULL, 1ULL, 0x9e3779b97f4a7c15ULL, 0xffffffffffffffffULL})
        std::cout << "mix64\t" << z << '\t' << mix64(z) << '\n';
    for (uint64_t s : {0ULL, 1ULL, 42ULL, 2147483646ULL, 0xffffffffffffffffULL})
        for (const char *purpose : {"mutate", "partial"})
            for (const char *key : {"", "chr1", "chr11", "chr20", "Chr01", "Chr10", "chr12", "chr21"})
                std::cout << "stream_seed\t" << s << '\t' << purpose << '\t' << key << '\t'
                          << stream_seed(s, purpose, key) << '\n';
}

// ────────────────────────────────────────────────────────────────────
// Data structures
// ────────────────────────────────────────────────────────────────────
struct BedRegion {
    size_t start = 0, end = 0;
    size_t line = 0;    // line number in the BED file
    std::string name;   // column 4
    std::string extra;  // columns 7 onwards, tab-separated; empty when absent
    long long te = -1;  // mode 4: the new TE this row belongs to, -1 for none
    bool legacy = false;  // mode 4: flagged by a bare new_TE
};

using BedMap = std::unordered_map<std::string, std::vector<BedRegion>>;

struct Segment {
    size_t start, end;
    int generations;
    Segment(size_t s, size_t e, int g) : start(s), end(e), generations(g) {}
};

struct Options {
    std::string fasta, prefix, bedfile;
    double mu = -1.0, tsTv = 1.0;
    int G = -1, mode = -1, threads = 1;
    uint64_t seed = 0, new_gen = 0;
    bool have_seed = false, have_new_gen = false;
};

// ────────────────────────────────────────────────────────────────────
// Command line
// ────────────────────────────────────────────────────────────────────
void print_usage() {
    std::cerr <<
        "Usage: ltr_mutator -fasta <in.fa> -rate <u> -generations <G> -mode <0-4>\n"
        "                   -seed <S> -out_prefix <P> [-threads <T>] [-bed <regions.bed>]\n"
        "                   [-new_gen <g>] [-TsTv <ratio>]\n"
        "       ltr_mutator -version | -selftest\n"
        "  -rate        substitutions per bp per generation\n"
        "  -mode 0      every base mutates for G generations\n"
        "  -mode 1      each sequence mutates for one decay-sampled g in [0, G]\n"
        "  -mode 2      BED genes (names without '#') and unannotated bases mutate for G,\n"
        "               other BED rows for a decay-sampled g each\n"
        "  -mode 3      BED rows with new_TE in column 7 mutate for a decay-sampled g each,\n"
        "               the rest for G\n"
        "  -mode 4      only the TEs inserted in step -new_gen mutate: BED rows whose element\n"
        "               ID (column 7) is e<new_gen>.<K>; per sequence, max K + 1 decay-sampled\n"
        "               g sorted from largest, TE K takes the K-th and its pieces share it;\n"
        "               a row flagged by a bare new_TE is a TE of its own\n"
        "  -new_gen     mode 4: generation of the step whose TEs mutate\n"
        "  -seed        step seed, a decimal integer in [0, 2^64)\n"
        "  -threads     worker threads (default 1), capped at the CPUs this process may use;\n"
        "               OMP_NUM_THREADS does not lower it. The output does not depend on it\n"
        "  -TsTv        transition/transversion ratio (default 1.0)\n"
        "  -version     print the interface version and exit\n"
        "  -selftest    print stream seeds for fixed inputs and exit\n"
        "Writes <P>.fa and the report <P>.txt.\n";
}

static bool parse_u64(const std::string &s, uint64_t &out) {
    if (s.empty()) return false;
    for (unsigned char c : s)
        if (!std::isdigit(c)) return false;
    try {
        size_t pos = 0;
        const unsigned long long v = std::stoull(s, &pos, 10);
        if (pos != s.size()) return false;
        out = static_cast<uint64_t>(v);
        return true;
    } catch (const std::exception &) {
        return false;
    }
}

static bool parse_int(const std::string &s, int &out) {
    try {
        size_t pos = 0;
        const int v = std::stoi(s, &pos, 10);
        if (pos != s.size()) return false;
        out = v;
        return true;
    } catch (const std::exception &) {
        return false;
    }
}

static bool parse_double(const std::string &s, double &out) {
    try {
        size_t pos = 0;
        const double v = std::stod(s, &pos);
        if (pos != s.size() || !std::isfinite(v)) return false;
        out = v;
        return true;
    } catch (const std::exception &) {
        return false;
    }
}

bool parse_args(int argc, char *argv[], Options &o) {
    if (argc < 2) {
        print_usage();
        return false;
    }
    for (int i = 1; i < argc; i += 2) {
        const std::string a = argv[i];
        if (i + 1 >= argc) {
            std::cerr << "Error: " << a << " needs a value\n";
            print_usage();
            return false;
        }
        const std::string v = argv[i + 1];
        bool ok = true;
        if      (a == "-fasta")       o.fasta = v;
        else if (a == "-rate")        ok = parse_double(v, o.mu) && o.mu >= 0.0;
        else if (a == "-generations") ok = parse_int(v, o.G) && o.G >= 0;
        else if (a == "-mode")        ok = parse_int(v, o.mode) && o.mode >= 0 && o.mode <= 4;
        else if (a == "-threads")     ok = parse_int(v, o.threads);
        else if (a == "-seed")        ok = o.have_seed = parse_u64(v, o.seed);
        else if (a == "-out_prefix")  o.prefix = v;
        else if (a == "-bed")         o.bedfile = v;
        else if (a == "-new_gen")     ok = o.have_new_gen = parse_u64(v, o.new_gen);
        else if (a == "-TsTv")        ok = parse_double(v, o.tsTv) && o.tsTv >= 0.0;
        else {
            std::cerr << "Unknown argument: " << a << '\n';
            print_usage();
            return false;
        }
        if (!ok) {
            std::cerr << "Error: bad value for " << a << ": '" << v << "'";
            if (a == "-seed" || a == "-new_gen") std::cerr << " (a decimal integer in [0, 2^64))";
            if (a == "-mode") std::cerr << " (0, 1, 2, 3 or 4)";
            std::cerr << '\n';
            return false;
        }
    }
    std::string missing;
    if (o.fasta.empty())  missing += " -fasta";
    if (o.mu < 0.0)       missing += " -rate";
    if (o.G < 0)          missing += " -generations";
    if (o.mode < 0)       missing += " -mode";
    if (!o.have_seed)     missing += " -seed";
    if (o.prefix.empty()) missing += " -out_prefix";
    if (o.mode >= 2 && o.bedfile.empty()) missing += " -bed (modes 2-4)";
    if (o.mode == 4 && !o.have_new_gen)   missing += " -new_gen (mode 4)";
    if (!missing.empty()) {
        std::cerr << "Error: missing" << missing << '\n';
        print_usage();
        return false;
    }
    return true;
}

// ────────────────────────────────────────────────────────────────────
// BED loader
// ────────────────────────────────────────────────────────────────────
static std::vector<std::string> split_tabs(const std::string &line) {
    std::vector<std::string> f;
    size_t b = 0;
    for (;;) {
        const size_t e = line.find('\t', b);
        if (e == std::string::npos) {
            f.push_back(line.substr(b));
            return f;
        }
        f.push_back(line.substr(b, e - b));
        b = e + 1;
    }
}

bool load_bed(const std::string &bedfile, BedMap &bed_map) {
    std::ifstream in(bedfile);
    if (!in) { std::cerr << "Error: cannot open BED file: " << bedfile << '\n'; return false; }
    std::string line;
    size_t lineno = 0;
    while (std::getline(in, line)) {
        ++lineno;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        const auto f = split_tabs(line);
        uint64_t s = 0, e = 0;
        if (f.size() < 6 || f[0].empty() || !parse_u64(f[1], s) || !parse_u64(f[2], e) || e <= s) {
            std::cerr << "Error: " << bedfile << ':' << lineno << ": expected a tab-separated row "
                      << "'chrom start end name TSD strand' with integers start < end: "
                      << line << '\n';
            return false;
        }
        BedRegion r;
        r.start = static_cast<size_t>(s);
        r.end = static_cast<size_t>(e);
        r.line = lineno;
        r.name = f[3];
        for (size_t k = 6; k < f.size(); ++k) {
            if (k > 6) r.extra += '\t';
            r.extra += f[k];
        }
        bed_map[f[0]].push_back(std::move(r));
    }
    for (auto &kv : bed_map)
        std::stable_sort(kv.second.begin(), kv.second.end(),
                         [](const BedRegion &a, const BedRegion &b) { return a.start < b.start; });
    return true;
}

// A gene's name has no '#' before its first ';' (TE names carry #class/superfamily).
static bool is_gene(const std::string &name) {
    return name.substr(0, name.find(';')).find('#') == std::string::npos;
}

// A decimal number as element IDs write it: 0, or digits without a leading zero.
static bool is_eid_number(const std::string &d) {
    if (d.empty() || (d.size() > 1 && d[0] == '0')) return false;
    for (unsigned char c : d)
        if (!std::isdigit(c)) return false;
    return true;
}

// A bare new_TE flag: column 7 is exactly new_TE (extra holds columns 7 onwards).
static bool is_bare_new_te(const std::string &extra) {
    return extra.substr(0, extra.find('\t')) == "new_TE";
}

// Column 7 of a BED row in mode 4: the element ID e<G>.<K> with G == new_gen -> 2 (sets k
// to K, or to UINT64_MAX when K overflows), a bare new_TE -> 1, anything else -> 0.
static int new_te_flag(const std::string &extra, uint64_t new_gen, uint64_t &k) {
    if (is_bare_new_te(extra)) return 1;
    const std::string col7 = extra.substr(0, extra.find('\t'));
    const size_t dot = col7.find('.');
    if (col7.empty() || col7[0] != 'e' || dot == std::string::npos) return 0;
    const std::string gen = col7.substr(1, dot - 1), idx = col7.substr(dot + 1);
    uint64_t g = 0;
    if (!is_eid_number(gen) || !is_eid_number(idx) || !parse_u64(gen, g) || g != new_gen)
        return 0;
    if (!parse_u64(idx, k)) k = UINT64_MAX;
    return 2;
}

// Mode 4: the rows whose element ID is e<new_gen>.<K> are the TEs inserted in step new_gen,
// TE K (pieces of one TE share it); on each sequence K must run 0, 1, ..., max K with none
// missing. Each row flagged by a bare new_TE is a TE of its own, numbered after the largest
// K in coordinate order. Other rows belong to no new TE.
static bool number_new_tes(const std::string &bedfile, uint64_t new_gen, BedMap &bed_map) {
    for (auto &kv : bed_map) {
        std::vector<std::pair<BedRegion *, uint64_t>> numbered;  // rows of new TEs, with K
        const BedRegion *top = nullptr;     // the first row with the largest K
        uint64_t top_k = 0;
        for (auto &r : kv.second) {
            uint64_t k = 0;
            const int flag = new_te_flag(r.extra, new_gen, k);
            if (flag == 2) {
                numbered.emplace_back(&r, k);
                if (!top || k > top_k) { top = &r; top_k = k; }
            }
            r.legacy = (flag == 1);
        }
        std::vector<uint64_t> ks;
        for (const auto &n : numbered) ks.push_back(n.second);
        std::sort(ks.begin(), ks.end());
        ks.erase(std::unique(ks.begin(), ks.end()), ks.end());
        for (size_t j = 0; j < ks.size(); ++j) {
            if (ks[j] != j) {
                std::cerr << "Error: " << bedfile << ':' << top->line << ": " << kv.first
                          << " has rows up to " << top->extra.substr(0, top->extra.find('\t'))
                          << " but none with e" << new_gen << '.' << j << "; K numbers the TEs"
                          << " inserted on a sequence in step " << new_gen << ", from 0\n";
                return false;
            }
        }
        for (const auto &n : numbered) n.first->te = static_cast<long long>(n.second);
        long long next = static_cast<long long>(ks.size());
        for (auto &r : kv.second)
            if (r.legacy) r.te = next++;
    }
    return true;
}

// ────────────────────────────────────────────────────────────────────
// FASTA helpers
// ────────────────────────────────────────────────────────────────────
bool load_fasta(const std::string &fasta,
                std::vector<std::pair<std::string,std::string>> &seqs)
{
    std::ifstream in(fasta);
    if (!in) { std::cerr << "Cannot open FASTA file: " << fasta << '\n'; return false; }
    std::string line, hdr, seq;
    bool in_record = false;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0]=='>') {
            if (in_record) seqs.emplace_back(hdr, seq);
            hdr = line.substr(1); seq.clear();
            in_record = true;
        } else if (in_record) {
            seq += line;
        } else {
            std::cerr << "Error: " << fasta << " has sequence before its first '>' header\n";
            return false;
        }
    }
    if (in_record) seqs.emplace_back(hdr, seq);
    return true;
}

bool write_fasta(const std::string &out,
                 const std::vector<std::pair<std::string,std::string>> &seqs)
{
    std::ofstream o(out);
    if (!o) { std::cerr << "Cannot write FASTA file: " << out << '\n'; return false; }
    for (auto &p : seqs) {
        o << '>' << p.first << '\n';
        auto &s = p.second;
        for (size_t i = 0; i < s.size(); i += 60)
            o << s.substr(i, 60) << '\n';
    }
    o.close();
    if (!o) { std::cerr << "Error: writing FASTA file failed: " << out << '\n'; return false; }
    return true;
}

// Sequence name: the header up to its first whitespace (the BED's chrom column).
static std::string seq_name(const std::string &hdr) {
    size_t b = 0;
    while (b < hdr.size() && std::isspace(static_cast<unsigned char>(hdr[b]))) ++b;
    size_t e = b;
    while (e < hdr.size() && !std::isspace(static_cast<unsigned char>(hdr[e]))) ++e;
    return hdr.substr(b, e - b);
}

// ────────────────────────────────────────────────────────────────────
// Substitution map
// ────────────────────────────────────────────────────────────────────
const std::unordered_map<char,std::vector<char>>& get_subs() {
    static const std::unordered_map<char,std::vector<char>> m = {
        {'A',{'C','G','T'}}, {'C',{'A','G','T'}},
        {'G',{'A','C','T'}}, {'T',{'A','C','G'}},
        {'a',{'c','g','t'}}, {'c',{'a','g','t'}},
        {'g',{'a','c','t'}}, {'t',{'a','c','g'}}
    };
    return m;
}

// Transition helper (case-insensitive compare, but preserve case in output)
inline bool is_transition(char a, char b) {
    a = std::toupper(static_cast<unsigned char>(a));
    b = std::toupper(static_cast<unsigned char>(b));
    return (a=='A'&&b=='G')||(a=='G'&&b=='A')||(a=='C'&&b=='T')||(a=='T'&&b=='C');
}

// For deterministic transition choice preserving case
inline char transition_of(char base) {
    switch (base) {
        case 'A': return 'G';
        case 'G': return 'A';
        case 'C': return 'T';
        case 'T': return 'C';
        case 'a': return 'g';
        case 'g': return 'a';
        case 'c': return 't';
        case 't': return 'c';
        default:  return base;
    }
}

// ────────────────────────────────────────────────────────────────────
// Decay-distributed generation sampler
// ────────────────────────────────────────────────────────────────────
inline int sample_decayG(int G_user, std::mt19937_64 &rng) {
    static constexpr double LAMBDA = 1.4e-6;
    static constexpr int MAX_DECAY = 3'000'000;
    int G = std::clamp(G_user, 0, MAX_DECAY);
    if (G==0) return 0;
    std::uniform_real_distribution<> U(0.0,1.0);
    double u = U(rng);
    double denom = 1.0 - std::exp(-LAMBDA*G);
    double x = -std::log(1.0 - u*denom)/LAMBDA;
    return static_cast<int>(std::round(x));
}

// ────────────────────────────────────────────────────────────────────
// Point mutation
// ────────────────────────────────────────────────────────────────────
struct Tally { unsigned long long muts = 0, ts = 0, tv = 0; };

// Poisson(generations * mu * length) substitutions at uniform positions of the segment.
// A drawn position that holds no A/C/G/T (either case) is left as it is and not counted.
// Returns the number of substitutions made; their positions are appended to hits.
static unsigned long long mutate_segment(std::string &seq, const Segment &S, double mu,
                                         double p_ts, std::mt19937_64 &rng,
                                         std::vector<size_t> &hits, Tally &t)
{
    if (S.end <= S.start || S.generations <= 0 || mu <= 0.0) return 0;
    const double lambda = double(S.generations) * mu * double(S.end - S.start);
    std::poisson_distribution<long long> pd(lambda);
    const long long mcount = pd(rng);
    const auto &subs = get_subs();
    std::uniform_int_distribution<size_t> pickPos(S.start, S.end - 1);
    std::uniform_real_distribution<> U(0.0, 1.0);
    std::uniform_int_distribution<int> pickTv(0, 1);
    unsigned long long made = 0;
    for (long long m = 0; m < mcount; ++m) {
        const size_t pos = pickPos(rng);
        const char orig = seq[pos];
        const auto it = subs.find(orig);
        if (it == subs.end()) continue;
        char nb;
        if (U(rng) < p_ts) {
            nb = transition_of(orig);
            ++t.ts;
        } else {
            // transversion: pick uniformly among the two non-transition candidates
            char tvs[2]; int idx = 0;
            for (char c : it->second)
                if (!is_transition(orig, c)) tvs[idx++] = c;
            nb = tvs[pickTv(rng)];
            ++t.tv;
        }
        seq[pos] = nb;
        hits.push_back(pos);
        ++made;
    }
    t.muts += made;
    return made;
}

struct NewTe {
    long long te = -1;
    int generations = 0;
    unsigned long long pieces = 0, bases = 0, muts = 0;
};

// ────────────────────────────────────────────────────────────────────
// Helpers for accumulated metric (portable, no regex)
// ────────────────────────────────────────────────────────────────────
static inline std::string trim_copy(const std::string &s) {
    size_t b = 0, e = s.size();
    while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(s[e-1]))) --e;
    return s.substr(b, e-b);
}

static inline bool starts_with(const std::string &s, const std::string &pfx) {
    return s.size() >= pfx.size() && std::equal(pfx.begin(), pfx.end(), s.begin());
}
static inline bool ends_with(const std::string &s, const std::string &sfx) {
    return s.size() >= sfx.size() && std::equal(sfx.rbegin(), sfx.rend(), s.rbegin());
}

// Extract the first (and assumed only) run of digits in a string.
// Returns {start_index, end_index_inclusive}. If none, returns {npos, npos}.
static inline std::pair<size_t,size_t> find_digit_run(const std::string &name) {
    size_t i = 0, n = name.size();
    while (i < n && !std::isdigit(static_cast<unsigned char>(name[i]))) ++i;
    if (i == n) return {std::string::npos, std::string::npos};
    size_t j = i;
    while (j+1 < n && std::isdigit(static_cast<unsigned char>(name[j+1]))) ++j;
    return {i, j};
}

// Read a report's own "Mutations / site:" value (older reports spell it "Mutions / site:").
// Returns true and sets out if found; otherwise false.
static bool read_mutations_per_site(const fs::path &txt_path, double &out) {
    std::ifstream in(txt_path);
    if (!in) return false;
    std::string line;
    while (std::getline(in, line)) {
        const std::string t = trim_copy(line);
        if (starts_with(t, "Mutations / site:") || starts_with(t, "Mutions / site:"))
            return parse_double(trim_copy(t.substr(t.find(':') + 1)), out);
    }
    return false;
}

// Split out_prefix's basename around its generation number ("gen300_mut" -> "gen", 300,
// "_mut"). Returns false if it has none (then we won't accumulate).
static bool get_generation_from_prefix(const std::string &basename, std::string &pre,
                                       uint64_t &gen, std::string &post) {
    auto [i, j] = find_digit_run(basename);
    if (i == std::string::npos || !parse_u64(basename.substr(i, j - i + 1), gen)) return false;
    pre  = basename.substr(0, i);
    post = basename.substr(j+1);
    return true;
}

// Sum the "Mutations / site:" values of the reports <pre><N><post>.txt in dir with N < gen,
// added in increasing N.
static double sum_prior_reports(const fs::path &dir, const std::string &pre, uint64_t gen,
                                const std::string &post)
{
    std::vector<std::pair<uint64_t, fs::path>> prior;
    std::error_code ec;
    if (!fs::is_directory(dir, ec)) return 0.0;
    for (const auto &entry : fs::directory_iterator(dir, ec)) {
        if (!entry.is_regular_file(ec)) continue;
        const auto fname = entry.path().filename().string();
        if (!ends_with(fname, ".txt")) continue;
        const std::string stem = fname.substr(0, fname.size() - 4);
        if (stem.size() <= pre.size() + post.size() ||
            !starts_with(stem, pre) || !ends_with(stem, post))
            continue;
        uint64_t n = 0;
        if (!parse_u64(stem.substr(pre.size(), stem.size() - pre.size() - post.size()), n) ||
            n >= gen)
            continue;
        prior.emplace_back(n, entry.path());
    }
    std::sort(prior.begin(), prior.end());
    double sum = 0.0;
    for (const auto &p : prior) {
        double val = 0.0;
        if (read_mutations_per_site(p.second, val)) sum += val;
    }
    return sum;
}

// ────────────────────────────────────────────────────────────────────
// Main
// ────────────────────────────────────────────────────────────────────
int main(int argc, char* argv[]) {
    if (argc == 2 && std::string(argv[1]) == "-version") {
        std::cout << API_VERSION << '\n';
        return EXIT_SUCCESS;
    }
    if (argc == 2 && std::string(argv[1]) == "-selftest") {
        selftest();
        return EXIT_SUCCESS;
    }
    Options o;
    if (!parse_args(argc, argv, o))
        return EXIT_FAILURE;
    const int G = o.G, mode = o.mode;
    const double mu = o.mu, tsTv = o.tsTv;

    std::cout << "Using Ts/Tv ratio: " << tsTv << "\n";

    // -threads is used as given. An OMP_NUM_THREADS from the shell (some servers set one
    // for every login) does not lower it; only the CPUs this process may run on (its
    // affinity, which Slurm and taskset set) cap it.
    int threads = std::max(1, o.threads);
    const int procs = omp_get_num_procs();
    if (threads>procs) {
        std::cerr<<"Requested "<<threads<<" threads, but only "
                 <<procs<<" available. Using "<<procs<<".\n";
        threads = procs;
    }
    omp_set_dynamic(0);
    omp_set_num_threads(threads);
    std::cout << "Threads: " << threads << "\n";

    BedMap bed_map;
    if (mode>=2) {
        std::cout<<"Loading BED "<<o.bedfile<<" …\n";
        if (!load_bed(o.bedfile, bed_map)) return EXIT_FAILURE;
        if (mode == 4 && !number_new_tes(o.bedfile, o.new_gen, bed_map)) return EXIT_FAILURE;
        std::cout<<"  "<<bed_map.size()<<" chromosomes indexed\n";
    }

    std::cout<<"Loading FASTA "<<o.fasta<<" …\n";
    auto t0 = std::chrono::high_resolution_clock::now();
    std::vector<std::pair<std::string,std::string>> seqs;
    if (!load_fasta(o.fasta, seqs)) return EXIT_FAILURE;
    size_t N = seqs.size();
    if (N==0) { std::cerr<<"No sequences loaded.\n"; return EXIT_FAILURE; }
    std::cout<<"  "<<N<<" sequences\n";

    std::vector<std::string> names(N);
    std::unordered_map<std::string, size_t> index_of;
    for (size_t i = 0; i < N; ++i) {
        names[i] = seq_name(seqs[i].first);
        if (names[i].empty()) {
            std::cerr << "Error: record " << i + 1 << " of " << o.fasta << " has no name\n";
            return EXIT_FAILURE;
        }
        const auto ins = index_of.emplace(names[i], i);
        if (!ins.second) {
            std::cerr << "Error: sequence name '" << names[i] << "' occurs twice in " << o.fasta
                      << " (records " << ins.first->second + 1 << " and " << i + 1
                      << "); names up to the first whitespace must be unique\n";
            return EXIT_FAILURE;
        }
    }
    if (mode >= 2) {
        size_t unknown = 0, beyond = 0, clipped = 0;
        for (const auto &kv : bed_map) {
            const auto it = index_of.find(kv.first);
            if (it == index_of.end()) { unknown += kv.second.size(); continue; }
            const size_t L = seqs[it->second].second.size();
            for (const auto &r : kv.second) {
                if (r.start >= L) ++beyond;        // nothing of the row is on the sequence
                else if (r.end > L) ++clipped;     // the row overhangs the end
            }
        }
        if (unknown)
            std::cerr << "Warning: " << unknown << " BED rows name sequences that are not in "
                      << o.fasta << "; they are ignored\n";
        if (beyond)
            std::cerr << "Warning: " << beyond << " BED rows start at or past the end of their"
                      << " sequence; they are ignored\n";
        if (clipped)
            std::cerr << "Warning: " << clipped << " BED rows end past their sequence; they are"
                      << " clipped to it\n";
    }

    unsigned long long genome_size = 0;
    for (auto &p: seqs) genome_size += p.second.size();

    // Outputs and counters
    unsigned long long total_muts = 0, total_ts = 0, total_tv = 0;
    unsigned long long total_unique_sites_hit = 0; // sites with >=1 successful mutation
    unsigned long long total_recurrent_hits   = 0; // sum over sites of (hits - 1) when hits>=1
    const std::string purpose = (mode == 4) ? "partial" : "mutate";
    const double p_ts = tsTv/(tsTv+1.0);
    std::vector<std::vector<NewTe>> new_tes(N);  // mode 4: the new TEs of each sequence

    // ───────── parallel mutator ─────────
    #pragma omp parallel reduction(+:total_muts,total_ts,total_tv,total_unique_sites_hit,total_recurrent_hits)
    {
        // One stream per sequence and sequences mutated in place, so neither the thread
        // count nor the schedule changes the result.
        #pragma omp for schedule(dynamic,1)
        for (size_t i=0; i<N; ++i) {
            std::string &seq = seqs[i].second;
            size_t L  = seq.size();
            std::mt19937_64 rng = make_stream(o.seed, purpose, names[i]);

            // build segments
            std::vector<Segment> segs;
            std::vector<long long> seg_te;  // mode 4: the new TE of each segment
            std::vector<int> g_of_te;       // mode 4: partial generations of each new TE
            if (mode<2) {
                int g = (mode==0)?G:sample_decayG(G, rng);
                if (L) segs.emplace_back(0,L,g);
            } else if (mode<4) {
                size_t prev = 0;
                auto it = bed_map.find(names[i]);
                if (it!=bed_map.end()) {
                    for (auto &r: it->second) {
                        if (r.start>prev && prev<L)
                            segs.emplace_back(prev, std::min(r.start,L), G);
                        int g = (mode==2)
                              ? (is_gene(r.name)?G:sample_decayG(G,rng))
                              : (is_bare_new_te(r.extra) ? sample_decayG(G,rng) : G);
                        if (r.start<L && r.end>r.start)
                            segs.emplace_back(r.start, std::min(r.end,L), g);
                        prev = std::min(r.end,L);
                    }
                }
                if (prev<L) segs.emplace_back(prev,L,G);
            } else {
                auto it = bed_map.find(names[i]);
                if (it!=bed_map.end()) {
                    // TE k (insertion order) takes the k-th largest of max k + 1 draws;
                    // each bare new_TE row draws its own after them
                    long long numbered = 0;
                    for (auto &r: it->second)
                        if (r.te >= 0 && !r.legacy) numbered = std::max(numbered, r.te + 1);
                    g_of_te.resize(static_cast<size_t>(numbered));
                    for (auto &g: g_of_te) g = sample_decayG(G, rng);
                    std::sort(g_of_te.begin(), g_of_te.end(), std::greater<int>());
                    for (auto &r: it->second)
                        if (r.legacy) g_of_te.push_back(sample_decayG(G, rng));
                    for (auto &r: it->second) {
                        if (r.te < 0 || r.start >= L) continue;
                        segs.emplace_back(r.start, std::min(r.end,L), g_of_te[r.te]);
                        seg_te.push_back(r.te);
                    }
                }
            }

            Tally t;
            std::vector<size_t> hits;  // positions of the substitutions made
            std::vector<NewTe> per_te(g_of_te.size());
            for (size_t k = 0; k < segs.size(); ++k) {
                const unsigned long long made = mutate_segment(seq, segs[k], mu, p_ts, rng, hits, t);
                if (mode == 4) {
                    NewTe &n = per_te[seg_te[k]];
                    n.te = seg_te[k];
                    n.generations = segs[k].generations;
                    n.pieces += 1;
                    n.bases += segs[k].end - segs[k].start;
                    n.muts += made;
                }
            }
            for (auto &n : per_te)
                if (n.pieces) new_tes[i].push_back(n);

            // tally unique and recurrent hits for this sequence
            std::sort(hits.begin(), hits.end());
            const unsigned long long unique_sites =
                static_cast<unsigned long long>(std::unique(hits.begin(), hits.end()) - hits.begin());

            total_unique_sites_hit += unique_sites;
            total_recurrent_hits   += t.muts - unique_sites;
            total_muts             += t.muts;
            total_ts               += t.ts;
            total_tv               += t.tv;
        }
    }

    // ───────── compute metrics ─────────
    const double muts_per_site_exact_nonrec = (genome_size > 0)
        ? static_cast<double>(total_unique_sites_hit) / static_cast<double>(genome_size)
        : 0.0;
    const double muts_per_site_total = (genome_size > 0)
        ? static_cast<double>(total_muts) / static_cast<double>(genome_size)
        : 0.0;

    // ───────── prepare accumulation (scan BEFORE we write) ─────────
    fs::path out_prefix_path(o.prefix);
    fs::path out_dir = out_prefix_path.parent_path();
    if (out_dir.empty()) out_dir = fs::path(".");
    const std::string base_name = out_prefix_path.filename().string(); // e.g., "gen40000_mut"

    std::string pre, post;
    uint64_t gen = 0;
    double prior_sum = 0.0;
    if (mode != 4 && get_generation_from_prefix(base_name, pre, gen, post))
        prior_sum = sum_prior_reports(out_dir, pre, gen, post);
    const double accumulated_muts_per_site = prior_sum + muts_per_site_total;

    // ───────── write outputs ─────────
    std::string outfa = o.prefix + ".fa";
    std::cout<<"Writing "<<outfa<<" …\n";
    if (!write_fasta(outfa, seqs)) return EXIT_FAILURE;

    std::string outtxt = o.prefix + ".txt";
    std::ofstream ot(outtxt);
    if (!ot) { std::cerr<<"Cannot write metrics file: "<<outtxt<<"\n"; return EXIT_FAILURE; }

    if (mode != 4) {
        ot << "Genome size:  " << genome_size << "\n"
           << "Total mutations: " << total_muts << "\n"
           << "Recurrent mutations: " << total_recurrent_hits << "\n"
           << "Mutations / site:    " << std::setprecision(10) << muts_per_site_total << "\n"
           << "Mutations / site * 2:    " << std::setprecision(10) << (muts_per_site_total * 2.0) << "\n"
           << "Non-recurrent Mutations / site:    " << std::setprecision(10) << muts_per_site_exact_nonrec << "\n"
           << "Non-recurrent Mutations / site * 2:    " << std::setprecision(10) << (muts_per_site_exact_nonrec * 2.0) << "\n"
           // sum of the earlier steps' reports + this step
           << "Accumulated Mutations / site:    " << std::setprecision(10) << accumulated_muts_per_site << "\n";
    } else {
        unsigned long long n_te = 0, n_pieces = 0, te_bases = 0;
        double sum_g = 0.0;
        for (const auto &v : new_tes)
            for (const auto &n : v) {
                ++n_te;
                n_pieces += n.pieces;
                te_bases += n.bases;
                sum_g += n.generations;
            }
        ot << "Genome size:  " << genome_size << "\n"
           << "New TEs:  " << n_te << "\n"
           << "New TE pieces:  " << n_pieces << "\n"
           << "New TE bases:  " << te_bases << "\n"
           << "Total mutations: " << total_muts << "\n"
           << "Recurrent mutations: " << total_recurrent_hits << "\n"
           << "Mutations / new-TE site:    " << std::setprecision(10)
           << (te_bases ? static_cast<double>(total_muts) / static_cast<double>(te_bases) : 0.0) << "\n"
           << "Mean partial generations:    " << std::setprecision(10)
           << (n_te ? sum_g / static_cast<double>(n_te) : 0.0) << "\n"
           << "#chrom\tTE\tpartial_generations\tpieces\tbases\tmutations\n";
        for (size_t i = 0; i < N; ++i)
            for (const auto &n : new_tes[i])
                ot << names[i] << '\t' << n.te << '\t' << n.generations << '\t' << n.pieces
                   << '\t' << n.bases << '\t' << n.muts << '\n';
        std::cout << "New TEs: " << n_te << " (" << n_pieces << " pieces, " << te_bases
                  << " bp)\n";
    }
    ot.close();
    if (!ot) { std::cerr << "Error: writing metrics file failed: " << outtxt << '\n'; return EXIT_FAILURE; }

    // Debug prints
    std::cout<<"Transition count:      "<<total_ts<<"\n";
    std::cout<<"Transversion count:    "<<total_tv<<"\n";
    std::cout<<"Ts + Tv = "<<(total_ts+total_tv)
             <<" (should equal Total mutations: "<<total_muts<<")\n";
    std::cout<<"Unique sites hit:      "<<total_unique_sites_hit<<"\n";
    std::cout<<"Recurrent mutations:   "<<total_recurrent_hits<<"\n";

    auto t1 = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> dt = t1 - t0;
    std::cout<<"Done in "<<dt.count()<<" s\n";
    return EXIT_SUCCESS;
}
