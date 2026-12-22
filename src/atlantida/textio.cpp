// Fast reading of the large text tables.
//
// glibc's fscanf("%Lf") converts a token with strtold, so reading the whole
// file and converting the whitespace separated tokens like strtold gives the
// same bits.  strtold itself is slow for the coefficients of the ocean models
// (exponents down to 1e-1300: multiple precision arithmetic, ~1.3 us per
// number, which was most of the run time); the conversion below is exact and
// falls back to strtold only where it cannot decide the rounding.
// x86 80-bit long double is assumed (checked below).
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <vector>

#include "internal.hpp"

static_assert(sizeof(long double) >= 10 && __LDBL_MANT_DIG__ == 64,
              "x86 extended precision long double expected");

namespace atlantida {

File open_file(const fs::path& path, const char* mode) {
#ifdef _WIN32
    // path is wchar_t there; the ANSI fopen would lose non-Latin names
    std::FILE* f = _wfopen(path.c_str(), std::wstring(mode, mode + std::strlen(mode)).c_str());
#else
    std::FILE* f = std::fopen(path.c_str(), mode);
#endif
    if (!f)
        throw Error("cannot open " + path.string() + ": " + std::strerror(errno));
    return File(f);
}

TokenReader::TokenReader(const fs::path& path) : path_(path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw Error("cannot open " + path.string() + ": " + std::strerror(errno));
    in.seekg(0, std::ios::end);
    const auto size = static_cast<size_t>(in.tellg());
    in.seekg(0);
    buf_.resize(size);
    in.read(buf_.data(), static_cast<std::streamsize>(size));
    if (!in) throw Error("cannot read " + path.string());
    pos_ = buf_.c_str();
}

void TokenReader::fail(const char* what) const {
    throw Error("error reading " + path_.string() + ": " + what + " expected at byte " +
                std::to_string(pos_ - buf_.c_str()));
}

namespace {

// Exact powers of ten: 10^k = 5^k * 2^k is representable in the 64-bit
// significand of long double for k <= 27.
struct Pow10 {
    long double v[28];
    Pow10() {
        v[0] = 1.0L;
        for (int k = 1; k < 28; ++k) v[k] = v[k - 1] * 10.0L;
    }
};
const Pow10 POW10;

// Truncated 128-bit significands of the powers of ten 10^e, E_MIN <= e <= E_MAX:
// 10^e = (hi*2^64 + lo + d) * 2^bexp with 0 <= d < 1 and the top bit of hi set.
// Computed once with exact big integer arithmetic.
struct Pow10Wide {
    static constexpr int E_MIN = -5000, E_MAX = 5000;
    struct Entry {
        unsigned long long hi, lo;
        int bexp;
    };
    std::vector<Entry> table;  // index e - E_MIN

    using Big = std::vector<unsigned long long>;  // little endian limbs

    static int bit_length(const Big& b) {
        for (size_t i = b.size(); i-- > 0;)
            if (b[i]) return int(i * 64) + 64 - __builtin_clzll(b[i]);
        return 0;
    }
    // top 128 bits of b (bit length L >= 1), shifted left if L < 128
    static void top128(const Big& b, int L, unsigned long long& hi, unsigned long long& lo) {
        auto bit = [&](int k) -> unsigned long long {
            return k < 0 ? 0 : (b[size_t(k) / 64] >> (k % 64)) & 1ULL;
        };
        hi = lo = 0;
        for (int j = 0; j < 128; ++j) {
            const unsigned long long x = bit(L - 1 - j);
            if (j < 64) hi |= x << (63 - j);
            else lo |= x << (127 - j);
        }
    }

    Pow10Wide() : table(size_t(E_MAX - E_MIN + 1)) {
        // e >= 0: 10^e = 5^e * 2^e
        Big five{1};
        for (int e = 0; e <= E_MAX; ++e) {
            if (e > 0) {
                unsigned long long carry = 0;
                for (auto& limb : five) {
                    const unsigned __int128 x = (unsigned __int128)limb * 5 + carry;
                    limb = (unsigned long long)x;
                    carry = (unsigned long long)(x >> 64);
                }
                if (carry) five.push_back(carry);
            }
            const int L = bit_length(five);
            Entry& t = table[size_t(e - E_MIN)];
            top128(five, L, t.hi, t.lo);
            t.bexp = e + L - 128;
        }
        // e < 0: R_q = floor(2^K / 5^q), obtained by repeated exact division
        const int K = 12000;  // 5^5000 < 2^11610, leaves > 300 bits
        Big r(size_t(K / 64 + 1), 0);
        r[size_t(K / 64)] = 1ULL << (K % 64);
        for (int q = 1; q <= -E_MIN; ++q) {
            unsigned long long rem = 0;
            for (size_t i = r.size(); i-- > 0;) {
                const unsigned __int128 x = ((unsigned __int128)rem << 64) | r[i];
                r[i] = (unsigned long long)(x / 5);
                rem = (unsigned long long)(x % 5);
            }
            const int L = bit_length(r);
            Entry& t = table[size_t(-q - E_MIN)];
            top128(r, L, t.hi, t.lo);
            t.bexp = L - 128 - K - q;
        }
    }
    static const Pow10Wide& get() {
        static const Pow10Wide instance;
        return instance;
    }
};

// m * 10^e for any m > 0 and E_MIN <= e <= E_MAX, correctly rounded to the
// 64-bit significand of long double: a 64x128-bit product whose error is less
// than 2^64 units of its last bit; when that uncertainty could change the
// rounding (probability ~2^-62) false is returned and strtold decides.
bool wide_exponent(unsigned long long m, int e, long double& out) {
    if (e < Pow10Wide::E_MIN || e > Pow10Wide::E_MAX) return false;
    const auto& t = Pow10Wide::get().table[size_t(e - Pow10Wide::E_MIN)];
    const int lz = __builtin_clzll(m);
    const unsigned long long mn = m << lz;
    const unsigned __int128 plo = (unsigned __int128)mn * t.lo;
    const unsigned __int128 phi = (unsigned __int128)mn * t.hi;
    const unsigned __int128 mid = (plo >> 64) + (unsigned long long)phi;
    const unsigned long long w0 = (unsigned long long)plo;
    const unsigned long long w1 = (unsigned long long)mid;
    const unsigned long long w2 = (unsigned long long)(phi >> 64) + (unsigned long long)(mid >> 64);
    unsigned long long sig;
    unsigned __int128 rest, half;
    int bexp;
    if (w2 >> 63) {
        sig = w2;
        rest = ((unsigned __int128)w1 << 64) | w0;
        half = (unsigned __int128)1 << 127;
        bexp = t.bexp - lz + 128;
    } else {
        sig = (w2 << 1) | (w1 >> 63);
        rest = ((unsigned __int128)(w1 & 0x7FFFFFFFFFFFFFFFULL) << 64) | w0;
        half = (unsigned __int128)1 << 126;
        bexp = t.bexp - lz + 127;
    }
    const unsigned __int128 slack = (unsigned __int128)1 << 64;
    bool up;
    if (rest <= half - slack) up = false;
    else if (rest > half) up = true;
    else return false;
    if (up && ++sig == 0) {
        sig = 1ULL << 63;
        ++bexp;
    }
    const int biased = bexp + 63 + 16383;
    if (biased < 1 || biased > 32766) return false;
    union {
        long double v;
        struct {
            unsigned long long mantissa;
            unsigned short sign_exp;
        } bits;
    } u{};
    u.bits.mantissa = sig;
    u.bits.sign_exp = (unsigned short)biased;
    out = u.v;
    return true;
}

inline bool is_space(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\v' || c == '\f'; }

// Clinger's fast path: a decimal number with at most 19 significant digits
// and a decimal exponent of at most 27 in magnitude is M * 10^e with M and
// 10^|e| exact in long double, so a single (correctly rounded) multiplication
// or division gives the correctly rounded value, i.e. exactly what strtold
// returns.  Anything else (more digits, nan, inf, hex ...) returns false and is
// left to strtold.
bool fast_strtold(const char* p, long double& out, const char*& end) {
    while (is_space(*p)) ++p;
    bool neg = false;
    if (*p == '+' || *p == '-') neg = *p++ == '-';
    unsigned long long m = 0;
    int digits = 0, exp10 = 0;
    bool any = false;
    while (*p == '0') ++p, any = true;
    for (; *p >= '0' && *p <= '9'; ++p, any = true) {
        if (++digits > 19) return false;
        m = m * 10 + unsigned(*p - '0');
    }
    if (*p == '.') {
        ++p;
        if (m == 0)
            for (; *p == '0'; ++p, any = true) --exp10;
        for (; *p >= '0' && *p <= '9'; ++p, any = true) {
            if (++digits > 19) return false;
            m = m * 10 + unsigned(*p - '0');
            --exp10;
        }
    }
    if (!any) return false;
    if (*p == 'e' || *p == 'E') {
        const char* q = p + 1;
        bool eneg = false;
        if (*q == '+' || *q == '-') eneg = *q++ == '-';
        if (*q >= '0' && *q <= '9') {
            int e = 0;
            for (; *q >= '0' && *q <= '9'; ++q)
                if (e < 100000) e = e * 10 + (*q - '0');
            exp10 += eneg ? -e : e;
            p = q;
        }
    }
    if (std::isalpha(static_cast<unsigned char>(*p)) || *p == '.') return false;
    long double v;
    if (m == 0) v = 0.0L;
    else if (exp10 == 0) v = static_cast<long double>(m);
    else if (exp10 > 0 && exp10 <= 27) v = static_cast<long double>(m) * POW10.v[exp10];
    else if (exp10 < 0 && exp10 >= -27) v = static_cast<long double>(m) / POW10.v[-exp10];
    else if (!wide_exponent(m, exp10, v)) return false;
    out = neg ? -v : v;
    end = p;
    return true;
}

}  // namespace

real TokenReader::real_value() {
    long double v;
    const char* end;
    if (fast_strtold(pos_, v, end)) {
        pos_ = end;
        return v;
    }
    char* e;
    v = std::strtold(pos_, &e);
    if (e == pos_) fail("a number");
    pos_ = e;
    return v;
}

long double parse_real(const char* text) {
    long double v;
    const char* end;
    if (fast_strtold(text, v, end)) return v;
    return std::strtold(text, nullptr);
}

float TokenReader::float_value() {
    char* end;
    const float v = std::strtof(pos_, &end);
    if (end == pos_) fail("a number");
    pos_ = end;
    return v;
}

long TokenReader::int_value() {
    char* end;
    const long v = std::strtol(pos_, &end, 10);
    if (end == pos_) fail("an integer");
    pos_ = end;
    return v;
}

std::string TokenReader::word() {
    while (*pos_ && std::isspace(static_cast<unsigned char>(*pos_))) ++pos_;
    const char* begin = pos_;
    while (*pos_ && !std::isspace(static_cast<unsigned char>(*pos_))) ++pos_;
    if (begin == pos_) fail("a word");
    return std::string(begin, pos_);
}

bool TokenReader::at_end() {
    while (*pos_ && std::isspace(static_cast<unsigned char>(*pos_))) ++pos_;
    return *pos_ == '\0';
}

}  // namespace atlantida
