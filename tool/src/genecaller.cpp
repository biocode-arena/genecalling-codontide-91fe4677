// genecaller: a self-trained prokaryotic gene finder (CPU, OpenMP).
//
// Pipeline:
//   1. read FASTA into byte-encoded sequences
//   2. enumerate maximal ORF windows between in-frame stops (both strands),
//      first under the standard stop set
//   3. train an interpolated codon Markov model (orders 0..3) on long windows
//      against a 2nd-order nucleotide background; score windows
//   4. detect reassigned stops structurally: if the sequence following
//      in-frame X stops is coding like gene bodies (unlike following TAA),
//      X is sense (X=TGA: codes 4/11/25; X=TAG: some phages); decide per
//      contig, pooled per GC bin, or pooled per file
//   5. re-enumerate windows under the chosen codes, train per model group
//      (GC bin x code), self-train twice, pick the best start per stop by
//      suffix sums, call by length + log-odds thresholds, resolve overlaps
//
// Coordinates are 1-based inclusive; the stop codon lies inside every interval.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#else
static double omp_get_wtime() { return 0.0; }
static int omp_get_num_procs() { return 1; }
#endif

// codon packing (pack3): b0<<4 | b1<<2 | b2 with A=0,C=1,G=2,T=3
static const int C_TAA = (3 << 4) | (0 << 2) | 0;
static const int C_TAG = (3 << 4) | (0 << 2) | 2;
static const int C_TGA = (3 << 4) | (2 << 2) | 0;
static const int C_ATG = (0 << 4) | (3 << 2) | 2;
static const int C_GTG = (2 << 4) | (3 << 2) | 2;
static const int C_TTG = (3 << 4) | (3 << 2) | 2;
static inline bool is_start(int cd) {
  return cd == C_ATG || cd == C_GTG || cd == C_TTG;
}

struct Params {
  int minlen = 90;         // shortest called gene (nt, incl. stop)
  double initmin = 390;    // bootstrap training window length (nt)
  double initcap = 3e6;    // bp cap for bootstrap training set (per model)
  double traincap = 5e6;   // bp cap for refined training set (per model)
  double tsum1 = 10, tmean1 = 0.15;   // stage-1 (order-1) call thresholds
  double tsum2 = 14, tmean2 = 0.22;   // stage-2 (order-2) call thresholds
  double ftsum = 20, fmean = 0.55;    // final: sum threshold and rho x corpus mean
  double rho = 0.72;                  // final mean threshold = rho * corpus mean D
  double scorr = 0.9;                 // winner-curse: subtract scorr*sqrt(K) bits
  double beta[4] = {0, 1, 4, 16};      // ICM backoff strength per order
  double alpha = 0.03;     // multinomial smoothing
  double ovs = 0.90;       // drop call if this fraction covered by kept calls
  double dmin = 0.55;      // max sense/stop dip ratio for reassignment
  int nevid = 25;          // min calls per stop type
  int longcontig = 20000;  // per-contig code detection above this length
  double bincut = 6.2e6;   // files above this many bp use GC-bin models
  int binwidth = 5;        // GC bin width in percent
  int nul = 0;             // background: 20=nt-Markov2, 10=nt1, 0=nt0, 1=codon1RC, 2=codon0RC
  int wholewin = 0;        // train corpora on full ORF windows of called genes
};

struct Contig {
  std::string name;
  std::vector<uint8_t> seq;
  std::vector<uint8_t> rc;
  double gc = 0.5;
  int flags = 0;  // bit1 TGA sense, bit2 TAG sense
  int model = 0;  // model-group index
  std::vector<uint32_t> wa[2], ws[2];  // window start / stop pos per strand
};

static int char2base(int c) {
  switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return 0;
  }
}

static void read_fasta(const char* path, std::vector<Contig>& cs) {
  FILE* f = fopen(path, "rb");
  if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(2); }
  const size_t BUFSZ = 1 << 22;
  std::vector<char> buf(BUFSZ);
  Contig* cur = nullptr;
  bool inhdr = false;
  std::string hdr;
  size_t got;
  auto flush_hdr = [&]() {
    if (!inhdr) return;
    size_t st = hdr.find_first_not_of(" \t\r\n");
    std::string nm = "unnamed";
    if (st != std::string::npos) {
      size_t e = hdr.find_first_of(" \t\r\n", st);
      nm = hdr.substr(st, e == std::string::npos ? std::string::npos : e - st);
      if (nm.empty()) nm = "unnamed";
    }
    cs.push_back(Contig());
    cs.back().name = nm;
    cur = &cs.back();
    inhdr = false;
  };
  while ((got = fread(buf.data(), 1, BUFSZ, f)) > 0) {
    size_t i = 0;
    while (i < got) {
      char c = buf[i];
      if (c == '>') {
        flush_hdr();
        hdr.clear();
        inhdr = true;
        i++;
      } else if (inhdr) {
        if (c == '\n' || c == '\r') flush_hdr();
        else if (hdr.size() < 65536) hdr.push_back(c);
        i++;
      } else if (c == '\n' || c == '\r' || c == ' ' || c == '\t') {
        i++;
      } else if (cur) {
        size_t j = i;
        while (j < got) {
          char d = buf[j];
          if (d == '\n' || d == '\r' || d == ' ' || d == '\t' || d == '>') break;
          cur->seq.push_back((uint8_t)char2base(d));
          j++;
        }
        i = j;
      } else {
        i++;
      }
    }
  }
  flush_hdr();
  fclose(f);
  if (cs.empty()) { fprintf(stderr, "empty fasta\n"); exit(2); }
}

static inline int pack3(const uint8_t* s, size_t i) {
  return (s[i] << 4) | (s[i + 1] << 2) | s[i + 2];
}

static void prepare(Contig& c) {
  size_t L = c.seq.size();
  c.rc.resize(L);
  static const uint8_t comp[4] = {3, 2, 1, 0};
  for (size_t i = 0; i < L; i++) c.rc[i] = comp[c.seq[L - 1 - i]];
  size_t gc = 0;
  for (uint8_t b : c.seq) gc += (b == 1 || b == 2);
  c.gc = L ? (double)gc / L : 0.5;
}

// ---------------- windows ----------------
static void enumerate_windows(Contig& c) {
  bool tgaSense = c.flags & 1, tagSense = c.flags & 2;
  bool stop[64] = {false};
  stop[C_TAA] = true;
  if (!tagSense) stop[C_TAG] = true;
  if (!tgaSense) stop[C_TGA] = true;
  for (int st = 0; st < 2; st++) {
    const std::vector<uint8_t>& s = st ? c.rc : c.seq;
    size_t L = s.size();
    std::vector<uint32_t>& A = c.wa[st];
    std::vector<uint32_t>& S = c.ws[st];
    A.clear(); S.clear();
    if (L < 6) return;
    for (int f = 0; f < 3; f++) {
      size_t n = (L >= f + 3) ? (L - f) / 3 : 0;
      if (n == 0) continue;
      size_t start = f;
      for (size_t j = 0; j < n; j++) {
        size_t pos = f + 3 * j;
        if (stop[pack3(s.data(), pos)]) {
          if (pos + 3 > start) {
            A.push_back((uint32_t)start);
            S.push_back((uint32_t)pos);
          }
          start = pos + 3;
        }
      }
    }
  }
}

// ---------------- model ----------------
static uint8_t g_rc64[64];
struct RcInit {
  RcInit() {
    static const int comp[4] = {3, 2, 1, 0};
    for (int c = 0; c < 64; c++) {
      int b0 = (c >> 4) & 3, b1 = (c >> 2) & 3, b2 = c & 3;
      g_rc64[c] = (uint8_t)((comp[b2] << 4) | (comp[b1] << 2) | comp[b0]);
    }
  }
} g_rcinit;

struct Model {
  int maxorder = 3;
  std::vector<float> L0;   // 64
  std::vector<float> L1;   // 64*64 (ctx c1)
  std::vector<float> L2;   // 64^3 (ctx c1c2)
  std::vector<float> L3;   // nparents*64 (ctx c1c2c3)
  std::vector<int32_t> P3; // 64^3 -> slot or -1
  std::vector<float> nnull1; // 64*64 log2 P(codon | prev codon)
  std::vector<float> nnull0; // 64
  std::vector<float> nt2;    // 16*4 log2 P(nt|2nt) whole genome
  std::vector<float> nt1;    // 4*4
  std::array<float,4> nt0{};
};

struct Trainer {
  std::vector<uint8_t> C;  // codon stream, 255 = restart marker
  size_t ncod = 0;
  void add(const std::vector<uint8_t>& s, size_t st, size_t stop) {
    C.push_back(255);
    for (size_t p = st; p + 3 <= stop; p += 3)
      C.push_back((uint8_t)pack3(s.data(), p));
    ncod += (stop - st) / 3;
  }
};

static void fit_null(Model& m, const std::vector<const Contig*>& cs,
                     const Params& P) {
  // orientation-balanced codon background: counts over codon streams from all
  // frames/strands, each codon merged with its complement; plus plain
  // nucleotide Markov backgrounds (orders 0-2) for an alternative null
  std::vector<double> cnt1(64 * 64, 0.0), cnt0(64, 0.0);
  std::vector<double> n3(64, 0.0), n2(16, 0.0), n1(4, 0.0);
  for (auto* c : cs) {
    for (int strand = 0; strand < 2; strand++) {
      const std::vector<uint8_t>& s = strand ? c->rc : c->seq;
      size_t L = s.size();
      if (!strand) {
        for (size_t i = 0; i < L; i++) {
          n1[s[i]] += 1;
          if (i >= 1) n2[s[i - 1] * 4 + s[i]] += 1;
          if (i >= 2) n3[(size_t)(s[i - 2] * 4 + s[i - 1]) * 4 + s[i]] += 1;
        }
      }
      for (size_t f = 0; f < 3; f++) {
        size_t n = (L >= f + 3) ? (L - f) / 3 : 0;
        uint32_t p1 = 0;
        int av = 0;
        for (size_t j = 0; j < n; j++) {
          int cd = pack3(s.data(), f + 3 * j);
          int cc[2] = {cd, (int)g_rc64[cd]};
          for (int q = 0; q < 2; q++) {
            int cx = cc[q];
            cnt0[cx] += 0.5;
            if (av >= 1) cnt1[p1 * 64 + cx] += 0.5;
            p1 = cx;
          }
          if (av < 1) av++;
        }
      }
    }
  }
  const double al = 0.25;
  double t0 = 0;
  for (int i = 0; i < 64; i++) t0 += cnt0[i];
  std::vector<double> P0(64);
  for (int i = 0; i < 64; i++) P0[i] = (cnt0[i] + al) / (t0 + 64 * al);
  std::vector<double> P1(64 * 64);
  for (int p = 0; p < 64; p++) {
    double tot = 0;
    for (int c = 0; c < 64; c++) tot += cnt1[p * 64 + c];
    double lam = 2.0 / (tot + 2.0);
    for (int c = 0; c < 64; c++)
      P1[p * 64 + c] = (1 - lam) * (tot ? cnt1[p * 64 + c] / tot : 0.0) + lam * P0[c];
  }
  m.nnull1.assign(64 * 64, 0.f);
  for (int p1 = 0; p1 < 64; p1++) {
    for (int c = 0; c < 64; c++)
      m.nnull1[p1 * 64 + c] = (float)std::log2(P1[p1 * 64 + c]);
  }
  m.nnull0.resize(64);
  for (int c = 0; c < 64; c++) m.nnull0[c] = (float)std::log2(P0[c]);
  m.nt2.assign(64, 0.f);
  m.nt1.assign(16, 0.f);
  {
    double t = n1[0] + n1[1] + n1[2] + n1[3];
    if (t <= 0) t = 1;
    for (int b = 0; b < 4; b++) m.nt0[b] = (float)std::log2((n1[b] + .25) / (t + .999));
    for (int p = 0; p < 4; p++) {
      double tot = n2[p * 4] + n2[p * 4 + 1] + n2[p * 4 + 2] + n2[p * 4 + 3];
      for (int b = 0; b < 4; b++)
        m.nt1[p * 4 + b] = (float)std::log2((n2[p * 4 + b] + .2) / (tot + .8));
    }
    for (int ctx = 0; ctx < 16; ctx++) {
      double tot = 0;
      for (int b = 0; b < 4; b++) tot += n3[ctx * 4 + b];
      for (int b = 0; b < 4; b++)
        m.nt2[ctx * 4 + b] = (float)std::log2((n3[ctx * 4 + b] + .2) / (tot + .8));
    }
  }
}

static void fit_icm(Model& m, const Trainer& T, const Params& P, int cap = 3) {
  const uint8_t* C = T.C.data();
  size_t N = T.C.size();
  std::vector<float> c0(64, 0.f), c1(64 * 64, 0.f), c2(64 * 64 * 64, 0.f), c3;
  std::vector<float> s3;
  std::unordered_map<uint32_t, uint32_t> idx3;
  idx3.reserve(1 << 18);
  uint8_t pc[3] = {0, 0, 0};
  int avail = 0;
  size_t ncod = 0;
  for (size_t i = 0; i < N; i++) {
    uint8_t cd = C[i];
    if (cd == 255) { avail = 0; continue; }
    ncod++;
    c0[cd] += 1;
    if (avail >= 1) c1[pc[2] * 64 + cd] += 1;
    if (avail >= 2) c2[(pc[1] * 64 + pc[2]) * 64 + cd] += 1;
    if (avail >= 3) {
      uint32_t key = (uint32_t)pc[0] * 4096 + (uint32_t)pc[1] * 64 + pc[2];
      auto it = idx3.find(key);
      uint32_t slot;
      if (it == idx3.end()) {
        slot = (uint32_t)s3.size();
        idx3.emplace(key, slot);
        c3.resize(c3.size() + 64, 0.f);
        s3.push_back(0.f);
      } else slot = it->second;
      c3[slot * 64 + cd] += 1;
      s3[slot] += 1;
    }
    pc[0] = pc[1]; pc[1] = pc[2]; pc[2] = cd;
    if (avail < 3) avail++;
  }
  m.maxorder = ncod < 400 ? 1 : (ncod < 3000 ? 2 : 3);
  if (m.maxorder > cap) m.maxorder = cap;
  const double al = P.alpha;
  // probability-space interpolation (ICM style): Pk_mix = (1-lam_k) Pk + lam_k P(k-1)
  std::vector<double> p0(64), P1(64 * 64), P2(64 * 64 * 64);
  double tot0 = 0;
  for (int i = 0; i < 64; i++) tot0 += c0[i];
  for (int i = 0; i < 64; i++) p0[i] = (c0[i] + al) / (tot0 + 64 * al);
  m.L0.assign(64, 0.f);
  for (int i = 0; i < 64; i++) m.L0[i] = (float)std::log2(p0[i]);
  m.L1.assign(64 * 64, 0.f);
  for (int p1 = 0; p1 < 64; p1++) {
    double tot = 0;
    for (int c = 0; c < 64; c++) tot += c1[p1 * 64 + c];
    double lam = P.beta[1] / (tot + P.beta[1]);
    for (int c = 0; c < 64; c++) {
      double pk = (tot > 0) ? (double)c1[p1 * 64 + c] / tot : 0.0;
      P1[p1 * 64 + c] = (1 - lam) * pk + lam * p0[c];
      m.L1[p1 * 64 + c] = (float)std::log2(P1[p1 * 64 + c]);
    }
  }
  m.L2.assign(64 * 64 * 64, 0.f);
  for (int p2 = 0; p2 < 64 * 64; p2++) {
    double tot = 0;
    for (int c = 0; c < 64; c++) tot += c2[p2 * 64 + c];
    double lam = P.beta[2] / (tot + P.beta[2]);
    int p1 = p2 & 63;
    for (int c = 0; c < 64; c++) {
      double pk = (tot > 0) ? (double)c2[p2 * 64 + c] / tot : 0.0;
      P2[p2 * 64 + c] = (1 - lam) * pk + lam * P1[p1 * 64 + c];
      m.L2[p2 * 64 + c] = (float)std::log2(P2[p2 * 64 + c]);
    }
  }
  m.P3.assign(64 * 64 * 64, -1);
  m.L3.assign(c3.size(), 0.f);
  for (auto& kv : idx3) {
    uint32_t key = kv.first, slot = kv.second;
    double tot = s3[slot];
    double lam = P.beta[3] / (tot + P.beta[3]);
    uint32_t p2 = key & 4095;
    for (int c = 0; c < 64; c++) {
      double pk = (tot > 0) ? (double)c3[slot * 64 + c] / tot : 0.0;
      double pm = (1 - lam) * pk + lam * P2[p2 * 64 + c];
      m.L3[slot * 64 + c] = (float)std::log2(pm);
    }
    m.P3[key] = (int32_t)slot;
  }
}

// ---------------- scoring ----------------
struct Call {
  int ci;
  int strand;
  uint32_t st, stop;  // oriented coords of chosen start and stop codons
  uint32_t a0;        // window start (ORF-window left edge)
  float sum, mean;
  uint8_t edge;
};

// Fragmentation statistic: lengths of calls terminated by each stop codon
// type (0=TAA 1=TAG 2=TGA). If X is truly a stop, X-terminated calls are
// full genes: median length comparable to the TAA control. If X is a
// reassigned sense codon (standard-code hypothesis), X-terminated calls are
// truncated 5' fragments of real genes: median length collapses.
struct DetectStat {
  double n[3] = {0, 0, 0};
  double s[3] = {0, 0, 0};
  DetectStat& operator+=(const DetectStat& o) {
    for (int i = 0; i < 3; i++) { n[i] += o.n[i]; s[i] += o.s[i]; }
    return *this;
  }
};

static double median_of(std::vector<int> v) {
  if (v.empty()) return 0.0;
  size_t m = v.size() / 2;
  std::nth_element(v.begin(), v.begin() + m, v.end());
  return (double)v[m];
}

static int g_debug = 0;
static int g_nul = 20;
static int g_dump = 0;

struct ThreadWS {
  std::vector<float> pfx;
  std::vector<float> scr;
  std::vector<float> nl[3];
};

struct Group {
  std::vector<int> contigs;
  Model model;
  std::vector<Call> calls;
};


static void score_strand(const Contig& c, int ci, int strand, const Model& m,
                         const Params& P, double tsum, double tmean,
                         ThreadWS& ws, std::vector<Call>* out) {
  const std::vector<uint8_t>& s = strand ? c.rc : c.seq;
  size_t L = s.size();
  if (L < 6) return;
  // per-frame background log-probs
  if (P.nul >= 10) {  // nt Markov prefix
    std::vector<float>& pf = ws.pfx;
    pf.resize(L + 1);
    pf[0] = 0.f;
    const uint8_t* d = s.data();
    for (size_t i = 0; i < L; i++) {
      double lp;
      if (P.nul == 20)
        lp = i < 2 ? (m.nt1[(i ? d[i - 1] : 0) * 4 + d[i]] + 0.0)
                   : m.nt2[(d[i - 2] * 4 + d[i - 1]) * 4 + d[i]];
      else if (P.nul == 10)
        lp = i < 1 ? m.nt0[d[i]] : m.nt1[d[i - 1] * 4 + d[i]];
      else
        lp = m.nt0[d[i]];
      pf[i + 1] = pf[i] + (float)lp;
    }
    for (int f = 0; f < 3; f++) {
      size_t n = (L >= f + 3) ? (L - f) / 3 : 0;
      ws.nl[f].resize(n);
      for (size_t j = 0; j < n; j++)
        ws.nl[f][j] = -(pf[f + 3 * j + 3] - pf[f + 3 * j]);  // store NEGATIVE
    }
  } else {
    for (int f = 0; f < 3; f++) {
      size_t n = (L >= f + 3) ? (L - f) / 3 : 0;
      ws.nl[f].resize(n);
      uint32_t p1 = 0;
      int av = 0;
      const uint8_t* d = s.data();
      for (size_t j = 0; j < n; j++) {
        int cd = pack3(d, f + 3 * j);
        float nl;
        if (P.nul == 1) nl = av >= 1 ? m.nnull1[p1 * 64 + cd] : m.nnull0[cd];
        else nl = m.nnull0[cd];  // nul 0: codon order-0
        ws.nl[f][j] = -nl;
        p1 = cd;
        if (av < 1) av++;
      }
    }
  }
  const int f_of[64] = {0}; (void)f_of;
  const uint32_t* A = c.wa[strand].data();
  const uint32_t* S = c.ws[strand].data();
  size_t nw = c.wa[strand].size();
  const int mo = m.maxorder;
  for (size_t wi = 0; wi < nw; wi++) {
    size_t a = A[wi], stop = S[wi];
    size_t K = (stop - a) / 3 + 1;  // codons incl. stop
    if (K < 2) continue;
    int f = a % 3;
    size_t j0 = (a - f) / 3;
    ws.scr.resize(K);
    uint8_t pc[3] = {0, 0, 0};
    int avail = 0;  // context restarts at each window
    for (size_t t = 0; t + 1 < K; t++) {
      size_t pos = a + 3 * t;
      int cd = pack3(s.data(), pos);
      float lp;
      if (mo >= 3 && avail >= 3) {
        uint32_t key = (uint32_t)pc[0] * 4096 + (uint32_t)pc[1] * 64 + pc[2];
        int32_t slot = m.P3[key];
        lp = slot >= 0 ? m.L3[slot * 64 + cd] : m.L2[(pc[1] * 64 + pc[2]) * 64 + cd];
      } else if (mo >= 2 && avail >= 2) {
        lp = m.L2[(pc[1] * 64 + pc[2]) * 64 + cd];
      } else if (mo >= 1 && avail >= 1) {
        lp = m.L1[pc[2] * 64 + cd];
      } else {
        lp = m.L0[cd];
      }
      pc[0] = pc[1]; pc[1] = pc[2]; pc[2] = (uint8_t)cd;
      if (avail < 3) avail++;
      ws.scr[t] = (float)(lp + ws.nl[f][j0 + t]);
    }
    double scur = 0, best = -1e30;
    size_t bt = (size_t)-1;
    for (size_t t = K - 1; t-- > 0;) {
      scur += ws.scr[t];
      if (is_start(pack3(s.data(), a + 3 * t)) && scur > best) {
        best = scur;
        bt = a + 3 * t;
      }
    }
    bool edge = false;
    if (bt == (size_t)-1) {
      if (a != 0) continue;  // only contig-edge windows may lack a start codon
      bt = 0;
      edge = true;
      best = scur;  // sum over all sense codons
    }
    size_t len = stop + 3 - bt;
    double sel = best - P.scorr * std::sqrt((double)(len / 3));
    double mean = sel / (len / 3.0);
    if (g_debug > 2 && out) {
      fprintf(stderr, "W\t%d\t%d\t%zu\t%zu\t%.3f\t%.3f\t%d\n", ci, strand,
              bt, stop, sel, mean, (int)edge);
    }
    if ((int)len >= P.minlen && sel >= tsum && mean >= tmean && out)
      out->push_back({ci, strand, (uint32_t)bt, (uint32_t)stop, (uint32_t)a,
                      (float)sel, (float)mean, (uint8_t)(edge ? 1 : 0)});
  }
}
// score a set of contigs with one model; optionally collect calls and stats
static void run_pass(std::vector<Contig>& cs, const std::vector<int>& subset,
                     const Model& m, const Params& P, double tsum, double tmean,
                     std::vector<Call>* calls) {
#ifdef _OPENMP
#pragma omp parallel
  {
    ThreadWS ws;
    std::vector<Call> loc;
#pragma omp for schedule(dynamic, 2)
    for (size_t k = 0; k < subset.size(); k++) {
      int ci = subset[k];
      score_strand(cs[ci], ci, 0, m, P, tsum, tmean, ws, &loc);
      score_strand(cs[ci], ci, 1, m, P, tsum, tmean, ws, &loc);
    }
#pragma omp critical
    calls->insert(calls->end(), loc.begin(), loc.end());
  }
#else
  ThreadWS ws;
  for (int ci : subset) {
    score_strand(cs[ci], ci, 0, m, P, tsum, tmean, ws, calls);
    score_strand(cs[ci], ci, 1, m, P, tsum, tmean, ws, calls);
  }
#endif
}

// ---------------- trainer assembly ----------------
static Trainer make_init_trainer(std::vector<Contig>& cs,
                                 const std::vector<int>& subset,
                                 const Params& P, size_t cap) {
  std::vector<std::pair<size_t, std::array<int, 3>>> cand;
  for (int ci : subset) {
    const Contig& c = cs[ci];
    for (int st = 0; st < 2; st++)
      for (size_t w = 0; w < c.wa[st].size(); w++) {
        size_t len = c.ws[st][w] + 3 - c.wa[st][w];
        if (len >= (size_t)P.initmin) cand.push_back({len, {ci, st, (int)w}});
      }
  }
  std::sort(cand.begin(), cand.end(),
            [](const std::pair<size_t, std::array<int, 3>>& x,
               const std::pair<size_t, std::array<int, 3>>& y) {
              return x.first > y.first;
            });
  Trainer tr;
  size_t bp = 0;
  for (auto& cd : cand) {
    if (bp > cap) break;
    const Contig& c = cs[cd.second[0]];
    tr.add(cd.second[1] ? c.rc : c.seq, c.wa[cd.second[1]][cd.second[2]],
           c.ws[cd.second[1]][cd.second[2]]);
    bp += cd.first;
  }
  return tr;
}


static double region_meanD(const std::vector<uint8_t>& s, size_t a0, size_t nc,
                           const Model& m, const std::vector<float>* pfx) {
  size_t L = s.size();
  if (a0 < 9) return 0;
  uint8_t pc[3];
  pc[0] = pack3(s.data(), a0 - 9);
  pc[1] = pack3(s.data(), a0 - 6);
  pc[2] = pack3(s.data(), a0 - 3);
  int avail = 3;
  double tot = 0;
  size_t n = 0;
  const int mo = m.maxorder;
  for (size_t t = 0; t < nc; t++) {
    size_t pos = a0 + 3 * t;
    if (pos + 3 > L) break;
    int cd = pack3(s.data(), pos);
    float lp;
    if (mo >= 3 && avail >= 3) {
      uint32_t key = (uint32_t)pc[0] * 4096 + (uint32_t)pc[1] * 64 + pc[2];
      int32_t slot = m.P3[key];
      lp = slot >= 0 ? m.L3[slot * 64 + cd] : m.L2[(pc[1] * 64 + pc[2]) * 64 + cd];
    } else if (mo >= 2 && avail >= 2) {
      lp = m.L2[(pc[1] * 64 + pc[2]) * 64 + cd];
    } else if (mo >= 1 && avail >= 1) {
      lp = m.L1[pc[2] * 64 + cd];
    } else {
      lp = m.L0[cd];
    }
    float nl;
    if (g_nul >= 10) nl = (*pfx)[pos + 3] - (*pfx)[pos];
    else if (g_nul == 1) nl = avail >= 1 ? m.nnull1[pc[2] * 64 + cd] : m.nnull0[cd];
    else nl = m.nnull0[cd];
    bool isstop = cd == C_TAA || cd == C_TAG || cd == C_TGA;
    if (isstop) {
      avail = 0; pc[0] = pc[1] = pc[2] = 0;
    } else {
      pc[0] = pc[1]; pc[1] = pc[2]; pc[2] = (uint8_t)cd;
      if (avail < 3) avail++;
    }
    if (isstop) continue;  // stops are never training children: unscorable
    tot += lp - nl;
    if (g_dump) fprintf(stderr, "%.2f ", lp - nl);
    n++;
  }
  if (g_dump) { fprintf(stderr, "| "); g_dump = 2 - g_dump; }
  if (false) {
  }
  return n ? tot / (double)n : 0.0;
}

static void nt_prefix(const std::vector<uint8_t>& s, const Model& m,
                      std::vector<float>& pf) {
  size_t L = s.size();
  pf.resize(L + 1);
  pf[0] = 0.f;
  for (size_t i = 0; i < L; i++) {
    double lp;
    if (g_nul == 20)
      lp = i < 2 ? m.nt1[(i ? s[i - 1] : 0) * 4 + s[i]]
                 : m.nt2[(s[i - 2] * 4 + s[i - 1]) * 4 + s[i]];
    else if (g_nul == 10)
      lp = i < 1 ? m.nt0[s[i]] : m.nt1[s[i - 1] * 4 + s[i]];
    else
      lp = m.nt0[s[i]];
    pf[i + 1] = pf[i] + (float)lp;
  }
}

static void nt_prefix(const std::vector<uint8_t>& s, const Model& m,
                      std::vector<float>& pf);
static double region_meanD(const std::vector<uint8_t>& s, size_t a0, size_t nc,
                           const Model& m, const std::vector<float>* pfx);

// greedy overlap resolution: keep calls sorted by mean desc unless >ovs of
// their length is already covered by kept calls
static std::vector<Call> resolve_calls(std::vector<Contig>& cs, const Params& P,
                                       const std::vector<Call>& calls) {
  std::vector<Call> v = calls;
  std::sort(v.begin(), v.end(),
            [](const Call& x, const Call& y) { return x.mean > y.mean; });
  std::vector<Call> kept;
  std::vector<std::vector<std::array<int, 2>>> iv(cs.size());
  for (auto& cl : v) {
    const Contig& c = cs[cl.ci];
    size_t L = c.seq.size();
    long left, right;
    if (cl.strand == 0) { left = cl.st + 1; right = (long)cl.stop + 3; }
    else { left = (long)L - cl.stop - 2; right = (long)L - cl.st; }
    if (left < 1 || right > (long)L || left > right) continue;
    long cov = 0;
    for (auto& x : iv[cl.ci])
      cov += std::max(0L, std::min(right, (long)x[1]) - std::max(left, (long)x[0]) + 1);
    if (cov > P.ovs * (right - left + 1)) continue;
    iv[cl.ci].push_back({(int)left, (int)right});
    kept.push_back(cl);
  }
  return kept;
}

static void frag_stats(std::vector<Contig>& cs, const Model& m,
                       const std::vector<Call>& calls, double qmean,
                       std::vector<DetectStat>& dstat) {
  std::vector<Call> cc = calls;
  std::sort(cc.begin(), cc.end(),
            [](const Call& x, const Call& y) { return x.ci < y.ci; });
  int have = -1;
  std::vector<float> pf0, pf1;
  for (auto& cl : cc) {
    const Contig& c = cs[cl.ci];
    const std::vector<uint8_t>& s = cl.strand ? c.rc : c.seq;
    size_t L = s.size();
    if (cl.ci != have) {
      have = cl.ci;
      if (g_nul >= 10) { nt_prefix(c.seq, m, pf0); nt_prefix(c.rc, m, pf1); }
    }
    if (cl.mean < qmean) continue;                  // confident calls only
    if ((int)(cl.stop + 3 - cl.st) < 150) continue;
    if (cl.stop < cl.st + 48) continue;             // 12 codons before stop
    int cd = pack3(s.data(), cl.stop);
    int b = cd == C_TAA ? 0 : (cd == C_TAG ? 1 : (cd == C_TGA ? 2 : -1));
    if (b < 0) continue;
    size_t nAfter = (L - (cl.stop + 3)) / 3;
    if (nAfter < 10) continue;
    const std::vector<float>* pf = cl.strand ? &pf1 : &pf0;
    g_dump = (g_debug > 3 && b == 2 && dstat[cl.ci].n[2] < 6) ? 1 : 0;
    if (g_dump) fprintf(stderr, "EV st%d %d..%d len%d pre: ", cl.strand, cl.st, cl.stop, (int)(cl.stop+3-cl.st));
    double pre = region_meanD(s, cl.stop - 36, 12, m, pf);
    if (g_dump) fprintf(stderr, "post: ");
    size_t poststart = cl.stop + 3 + 9;             // skip 3 cold codons
    double post =
        region_meanD(s, poststart, std::min<size_t>(12, (L - poststart) / 3), m, pf);
    if (g_dump) { fprintf(stderr, "\n  pre=%.2f post=%.2f\n", pre, post); g_dump = 0; }
    dstat[cl.ci].n[b] += 1;
    dstat[cl.ci].s[b] += pre - post;
  }
}

static void run_group(std::vector<Contig>& cs, const std::vector<int>& contigs,
                      const Params& P, const Trainer& gtr2, Model& M,
                      std::vector<Call>& outcalls,
                      std::vector<DetectStat>* dstat_out, int dbg) {
  Trainer tr = make_init_trainer(cs, contigs, P, (size_t)P.initcap);
  if (tr.ncod < 3000) tr = gtr2;
  std::vector<const Contig*> gcs;
  for (int ci : contigs) gcs.push_back(&cs[ci]);
  fit_null(M, gcs, P);
  fit_icm(M, tr, P, 1);  // bootstrap stage: order-1

  std::vector<Call> calls1;
  run_pass(cs, contigs, M, P, P.tsum1, P.tmean1, &calls1);
  if (dbg) fprintf(stderr, "  pass1 calls: %zu\n", calls1.size());
  std::sort(calls1.begin(), calls1.end(),
            [](const Call& x, const Call& y) { return x.mean > y.mean; });
  Trainer tr2;
  size_t bp2 = 0;
  for (auto& cl : calls1) {
    if (bp2 > (size_t)P.traincap) break;
    const Contig& c = cs[cl.ci];
    uint32_t lft = P.wholewin ? cl.a0 : cl.st;
    tr2.add(cl.strand ? c.rc : c.seq, lft, cl.stop);
    bp2 += cl.stop + 3 - lft;
  }
  if (tr2.ncod >= 1500) fit_icm(M, tr2, P, 2);
  else fit_icm(M, tr, P, 2);
  std::vector<Call> calls1b;
  run_pass(cs, contigs, M, P, P.tsum2, P.tmean2, &calls1b);
  if (dbg) fprintf(stderr, "  pass2 calls: %zu\n", calls1b.size());
  std::sort(calls1b.begin(), calls1b.end(),
            [](const Call& x, const Call& y) { return x.mean > y.mean; });
  Trainer tr3;
  bp2 = 0;
  for (auto& cl : calls1b) {
    if (bp2 > (size_t)P.traincap) break;
    const Contig& c = cs[cl.ci];
    uint32_t lft = P.wholewin ? cl.a0 : cl.st;
    tr3.add(cl.strand ? c.rc : c.seq, lft, cl.stop);
    bp2 += cl.stop + 3 - lft;
  }
  if (tr3.ncod >= 1500) fit_icm(M, tr3, P, 3);
  else fit_icm(M, tr2.ncod ? tr2 : tr, P, 3);
  double cmean = 1.0;
  if (!calls1b.empty()) {
    double sum = 0;
    for (auto& cl : calls1b) sum += cl.mean;
    cmean = sum / (double)calls1b.size();
  }
  double fmean = std::max(P.fmean, P.rho * cmean);
  if (dbg) fprintf(stderr, "  corpus mean %.3f -> final tmean %.3f\n", cmean, fmean);
  // 4th round: re-estimate corpus with the order-3 model, refit, then final
  std::vector<Call> calls1c;
  run_pass(cs, contigs, M, P, P.ftsum, fmean, &calls1c);
  std::sort(calls1c.begin(), calls1c.end(),
            [](const Call& x, const Call& y) { return x.mean > y.mean; });
  Trainer tr4;
  size_t bp4 = 0;
  for (auto& cl : calls1c) {
    if (bp4 > (size_t)P.traincap) break;
    const Contig& c = cs[cl.ci];
    uint32_t lft = P.wholewin ? cl.a0 : cl.st;
    tr4.add(cl.strand ? c.rc : c.seq, lft, cl.stop);
    bp4 += cl.stop + 3 - lft;
  }
  if (tr4.ncod >= 1500) {
    fit_icm(M, tr4, P, 3);
    double sum = 0;
    for (auto& cl : calls1c) sum += cl.mean;
    cmean = calls1c.empty() ? cmean : sum / (double)calls1c.size();
    fmean = std::max(P.fmean, P.rho * cmean);
    if (dbg) fprintf(stderr, "  round4 corpus %.3f -> tmean %.3f\n", cmean, fmean);
  }
  run_pass(cs, contigs, M, P, P.ftsum, fmean, &outcalls);
  if (dstat_out) {
    double q = 0;
    size_t nq = 0;
    for (auto& cl : outcalls) { q += cl.mean; nq++; }
    q = nq ? 0.85 * q / (double)nq : 0.0;
    std::vector<Call> res = resolve_calls(cs, P, outcalls);
    frag_stats(cs, M, res, q, *dstat_out);
  }
}


int main(int argc, char** argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: genecaller <in.fna> <out.gff3> [threads] [k=v...]\n");
    return 1;
  }
  Params P;
  g_debug = getenv("GCDEBUG") ? atoi(getenv("GCDEBUG")) : 0;
  int th = argc > 3 ? atoi(argv[3]) : 0;
#ifdef _OPENMP
  if (th <= 0) th = omp_get_num_procs();
  omp_set_num_threads(th);
#else
  (void)th;
#endif
  for (int i = 4; i < argc; i++) {
    char* a = argv[i];
    char* eq = strchr(a, '=');
    if (!eq) continue;
    *eq = 0;
    double v = atof(eq + 1);
    const char* k = a;
    if (!strcmp(k, "minlen")) P.minlen = (int)v;
    else if (!strcmp(k, "initmin")) P.initmin = v;
    else if (!strcmp(k, "initcap")) P.initcap = v;
    else if (!strcmp(k, "traincap")) P.traincap = v;
    else if (!strcmp(k, "tsum1")) P.tsum1 = v;
    else if (!strcmp(k, "tmean1")) P.tmean1 = v;
    else if (!strcmp(k, "tsum2")) P.tsum2 = v;
    else if (!strcmp(k, "tmean2")) P.tmean2 = v;
    else if (!strcmp(k, "beta1")) P.beta[1] = v;
    else if (!strcmp(k, "beta2")) P.beta[2] = v;
    else if (!strcmp(k, "beta3")) P.beta[3] = v;
    else if (!strcmp(k, "alpha")) P.alpha = v;
    else if (!strcmp(k, "ovs")) P.ovs = v;
    else if (!strcmp(k, "dmin")) P.dmin = v;
    else if (!strcmp(k, "rho")) P.rho = v;
    else if (!strcmp(k, "scorr")) P.scorr = v;
    else if (!strcmp(k, "ftsum")) P.ftsum = v;
    else if (!strcmp(k, "fmean")) P.fmean = v;
    else if (!strcmp(k, "nevid")) P.nevid = (int)v;
    else if (!strcmp(k, "longcontig")) P.longcontig = (int)v;
    else if (!strcmp(k, "bincut")) P.bincut = v;
    else if (!strcmp(k, "binwidth")) P.binwidth = (int)v;
    else if (!strcmp(k, "nul")) P.nul = (int)v;
    else if (!strcmp(k, "wholewin")) P.wholewin = (int)v;
  }

  g_nul = P.nul;
  double t0 = omp_get_wtime();
  std::vector<Contig> cs;
  read_fasta(argv[1], cs);
  size_t total = 0;
  std::vector<int> allidx;
  for (size_t i = 0; i < cs.size(); i++) { total += cs[i].seq.size(); allidx.push_back((int)i); }

#pragma omp parallel for schedule(dynamic, 4)
  for (size_t i = 0; i < cs.size(); i++) prepare(cs[i]);

  // ---- detection pass under the standard code ----
#pragma omp parallel for schedule(dynamic, 4)
  for (size_t i = 0; i < cs.size(); i++) enumerate_windows(cs[i]);

  Trainer gtr = make_init_trainer(cs, allidx, P, (size_t)(P.initcap * 1.5));
  Model gm;
  std::vector<Call> dcal;
  std::vector<DetectStat> dstat(cs.size());
  {
    Params Pd = P;
    Pd.nul = 20;   // richer background sharpens the dip contrast
    Pd.wholewin = 1;
    int saved = g_nul;
    g_nul = Pd.nul;
    run_group(cs, allidx, Pd, gtr, gm, dcal, &dstat, g_debug ? 1 : 0);
    g_nul = saved;
  }
  if (g_debug > 1) {
    DetectStat a;
    for (auto& d : dstat) a += d;
    for (int b = 0; b < 3; b++)
      fprintf(stderr, "dip %s: %.3f (n=%g)\n",
              b == 0 ? "TAA" : (b == 1 ? "TAG" : "TGA"),
              a.n[b] ? a.s[b] / a.n[b] : 0.0, a.n[b]);
  }

  // ---- decide flags: per contig, per GC bin (pooled), or global ----
  auto flag_of = [&](const DetectStat& d, int base) {
    int fl = base;
    double ma = d.n[0] ? d.s[0] / d.n[0] : 0;
    double mt = d.n[2] ? d.s[2] / d.n[2] : 0;
    double mg = d.n[1] ? d.s[1] / d.n[1] : 0;
    if (d.n[0] >= P.nevid && d.n[2] >= P.nevid && ma >= 1.2 &&
        mt <= P.dmin * ma)
      fl |= 1;
    if (d.n[0] >= P.nevid && d.n[1] >= P.nevid && ma >= 1.2 &&
        mg <= P.dmin * ma)
      fl |= 2;
    return fl;
  };
  {
    DetectStat all;
    for (auto& d : dstat) all += d;
    int gflags = flag_of(all, 0);
    std::map<int, std::pair<DetectStat, double>> bins;  // stat, bp
    for (size_t i = 0; i < cs.size(); i++) {
      if ((int)cs[i].seq.size() >= P.longcontig) {
        cs[i].flags = flag_of(dstat[i], 0);
      } else {
        int b = (int)(cs[i].gc * 100 / P.binwidth);
        bins[b].first += dstat[i];
        bins[b].second += cs[i].seq.size();
        cs[i].flags = -1;
      }
    }
    std::map<int, int> binflags;
    for (auto& kv : bins) binflags[kv.first] = flag_of(kv.second.first, 0);
    for (auto& c : cs)
      if (c.flags == -1) {
        int b = (int)(c.gc * 100 / P.binwidth);
        if (bins[b].second >= 30000) c.flags = binflags[b];
        else c.flags = gflags;
      }
    if (g_debug)
      for (size_t i = 0; i < std::min<size_t>(cs.size(), 8); i++) {
        DetectStat& d = dstat[i];
        fprintf(stderr,
                "contig %s len %zu gc %.3f flags %d | dip TAA %.3f(%g) TAG "
                "%.3f(%g) TGA %.3f(%g)\n",
                cs[i].name.c_str(), cs[i].seq.size(), cs[i].gc, cs[i].flags,
                d.n[0] ? d.s[0] / d.n[0] : 0, d.n[0],
                d.n[1] ? d.s[1] / d.n[1] : 0, d.n[1],
                d.n[2] ? d.s[2] / d.n[2] : 0, d.n[2]);
      }
  }

  // ---- model groups ----
  bool useBins = total > (size_t)P.bincut;
  std::map<std::pair<int, int>, int> gkey;
  std::vector<Group> groups;
  for (size_t i = 0; i < cs.size(); i++) {
    int b = useBins ? (int)(cs[i].gc * 100 / P.binwidth) : 0;
    auto key = std::make_pair(b, cs[i].flags);
    auto it = gkey.find(key);
    if (it == gkey.end()) {
      it = gkey.emplace(key, (int)groups.size()).first;
      groups.emplace_back();
    }
    cs[i].model = it->second;
  }
  for (size_t i = 0; i < cs.size(); i++)
    groups[cs[i].model].contigs.push_back((int)i);

#pragma omp parallel for schedule(dynamic, 4)
  for (size_t i = 0; i < cs.size(); i++)
    if (cs[i].seq.size() >= 6) enumerate_windows(cs[i]);

  Trainer gtr2 = make_init_trainer(cs, allidx, P, (size_t)(P.initcap * 1.5));

  // ---- train, score, retrain, rescore per group ----
  for (size_t gi = 0; gi < groups.size(); gi++) {
    Group& G = groups[gi];
    run_group(cs, G.contigs, P, gtr2, G.model, G.calls, nullptr, g_debug);
  }

  // ---- overlap resolution + output ----
  std::vector<std::vector<Call>> byc(cs.size());
  for (auto& G : groups)
    for (auto& cl : G.calls) byc[cl.ci].push_back(cl);

  FILE* out = fopen(argv[2], "wb");
  if (!out) { fprintf(stderr, "cannot write %s\n", argv[2]); return 2; }
  fprintf(out, "##gff-version 3\n");
  size_t ngene = 0;
  for (size_t i = 0; i < cs.size(); i++) {
    auto& v = byc[i];
    std::sort(v.begin(), v.end(), [](const Call& x, const Call& y) {
      return x.mean > y.mean;
    });
    std::vector<std::array<int, 2>> keptiv;
    std::vector<std::array<long, 4>> rows;  // left,right,strand,mean*100
    const Contig& c = cs[i];
    size_t L = c.seq.size();
    for (auto& cl : v) {
      long left, right;
      if (cl.strand == 0) { left = cl.st + 1; right = (long)cl.stop + 3; }
      else { left = (long)L - cl.stop - 2; right = (long)L - cl.st; }
      if (left < 1 || right > (long)L || left > right) continue;
      if ((right - left + 1) % 3) continue;
      long cov = 0;
      for (auto& iv : keptiv)
        cov += std::max(0L, std::min(right, (long)iv[1]) - std::max(left, (long)iv[0]) + 1);
      if (cov > P.ovs * (right - left + 1)) continue;
      keptiv.push_back({(int)left, (int)right});
      rows.push_back({left, right, (long)cl.strand, (long)std::lround(cl.mean * 100)});
    }
    std::sort(rows.begin(), rows.end(),
              [](const std::array<long, 4>& x, const std::array<long, 4>& y) {
                return x[0] < y[0];
              });
    for (auto& r : rows) {
      fprintf(out, "%s\tgenecaller\tCDS\t%ld\t%ld\t%ld\t%c\t0\tID=g%zu\n",
              c.name.c_str(), r[0], r[1], std::min<long>(r[3], 9999),
              r[2] ? '-' : '+', ngene + 1);
      ngene++;
    }
  }
  fclose(out);
  fprintf(stderr, "genecaller: %zu bp, %zu contigs, %zu genes, %.2f s\n", total,
          cs.size(), ngene, omp_get_wtime() - t0);
  return 0;
}
