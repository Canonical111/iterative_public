// Directed endpoints. No native floating-point arithmetic discharges a proof.
#pragma once
#include <gmpxx.h>
#include <mpfr.h>
#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace torus {
using Q = mpq_class;
using Z = mpz_class;
using std::string;
using std::vector;
constexpr auto down = MPFR_RNDD, up = MPFR_RNDU;

inline void need(bool cond, const string& text) {
    if (!cond)
        throw std::runtime_error(text);
}

struct R {
    mpfr_t x;
    R() {
        mpfr_init(x);
        mpfr_set_zero(x, 1);
    }
    explicit R(long k) { mpfr_init_set_si(x, k, down); }
    explicit R(const Q& q, mpfr_rnd_t mode) {
        mpfr_init(x);
        mpfr_set_q(x, q.get_mpq_t(), mode);
    }
    R(const R& r) { mpfr_init_set(x, r.x, down); }
    R(R&& r) noexcept : R() { mpfr_swap(x, r.x); }
    R& operator=(const R& r) {
        mpfr_set(x, r.x, down);
        return *this;
    }
    R& operator=(R&& r) noexcept {
        mpfr_swap(x, r.x);
        return *this;
    }
    ~R() { mpfr_clear(x); }
    string str(int digits = 11) const {
        char* p = nullptr;
        need(mpfr_asprintf(&p, "%.*Re", digits, x) > 0, "printing a number failed");
        string s(p);
        mpfr_free_str(p);
        return s;
    }
    bool ok() const { return mpfr_number_p(x); }
    int sign() const { return mpfr_sgn(x); }
    R neg() const {
        R y;
        mpfr_neg(y.x, x, down);
        return y;
    }
    R half() const {
        R y;
        mpfr_div_2ui(y.x, x, 1, down);
        return y;
    }
    friend bool operator<(const R& a, const R& b) { return mpfr_less_p(a.x, b.x); }
    friend bool operator<=(const R& a, const R& b) { return mpfr_lessequal_p(a.x, b.x); }
};
inline R plus(const R& a, const R& b, mpfr_rnd_t m) {
    R t;
    mpfr_add(t.x, a.x, b.x, m);
    return t;
}
inline R minus(const R& a, const R& b, mpfr_rnd_t m) {
    R t;
    mpfr_sub(t.x, a.x, b.x, m);
    return t;
}
inline R times(const R& a, const R& b, mpfr_rnd_t m) {
    R t;
    mpfr_mul(t.x, a.x, b.x, m);
    return t;
}
inline R expval(const R& a, mpfr_rnd_t m) {
    R t;
    mpfr_exp(t.x, a.x, m);
    return t;
}
inline void addto(R& a, const R& b, mpfr_rnd_t m) {
    mpfr_add(a.x, a.x, b.x, m);
}
inline void clean_flags() {
    need(!mpfr_overflow_p() && !mpfr_underflow_p() && !mpfr_nanflag_p() && !mpfr_divby0_p() &&
             !mpfr_erangeflag_p(),
         "invalid MPFR operation or exponent range");
}

struct I {
    R l, h;
    I() = default;
    I(long k) : l(k), h(k) {}
    explicit I(const Q& v) : l(v, down), h(v, up) {}
    explicit I(const R& v) : l(v), h(v) {}
    I(R a, R b) : l(std::move(a)), h(std::move(b)) {}
    bool zero() const { return l.sign() == 0 && h.sign() == 0; }
    bool valid() const { return l.ok() && h.ok() && l <= h; }
    string str() const { return "[" + l.str() + "," + h.str() + "]"; }
    R absmax() const {
        R r;
        mpfr_abs(r.x, mpfr_cmpabs(l.x, h.x) > 0 ? l.x : h.x, up);
        return r;
    }
    I operator-() const { return I(h.neg(), l.neg()); }
    I& operator+=(const I& a) {
        addto(l, a.l, down);
        addto(h, a.h, up);
        return *this;
    }
    I& operator-=(const I& a) {
        *this = *this - a;
        return *this;
    }
    friend I operator+(const I& a, const I& b) {
        return I(plus(a.l, b.l, down), plus(a.h, b.h, up));
    }
    friend I operator-(const I& a, const I& b) {
        return I(minus(a.l, b.h, down), minus(a.h, b.l, up));
    }
    friend I operator*(const I& a, const I& b) {
        if (a.l.sign() >= 0) {
            if (b.l.sign() >= 0)
                return I(times(a.l, b.l, down), times(a.h, b.h, up));
            if (b.h.sign() <= 0)
                return I(times(a.h, b.l, down), times(a.l, b.h, up));
            return I(times(a.h, b.l, down), times(a.h, b.h, up));
        }
        if (a.h.sign() <= 0) {
            if (b.l.sign() >= 0)
                return I(times(a.l, b.h, down), times(a.h, b.l, up));
            if (b.h.sign() <= 0)
                return I(times(a.h, b.h, down), times(a.l, b.l, up));
            return I(times(a.l, b.h, down), times(a.l, b.l, up));
        }
        if (b.l.sign() >= 0)
            return I(times(a.l, b.h, down), times(a.h, b.h, up));
        if (b.h.sign() <= 0)
            return I(times(a.h, b.l, down), times(a.l, b.l, up));
        return I(std::min(times(a.h, b.l, down), times(a.l, b.h, down)),
                 std::max(times(a.h, b.h, up), times(a.l, b.l, up)));
    }
    friend I operator*(const I& a, long k) {
        I r;
        mpfr_mul_si(r.l.x, k < 0 ? a.h.x : a.l.x, k, down);
        mpfr_mul_si(r.h.x, k < 0 ? a.l.x : a.h.x, k, up);
        return r;
    }
    friend I operator/(const I& a, unsigned long k) {
        need(k > 0, "zero divisor");
        I r;
        mpfr_div_ui(r.l.x, a.l.x, k, down);
        mpfr_div_ui(r.h.x, a.h.x, k, up);
        return r;
    }
    friend I operator/(const I& a, const I& b) {
        need(b.l.sign() > 0, "nonpositive divisor");
        I r;
        mpfr_ui_div(r.l.x, 1, b.h.x, down);
        mpfr_ui_div(r.h.x, 1, b.l.x, up);
        return a * r;
    }
};
inline I ex(const I& v) {
    return I(expval(v.l, down), expval(v.h, up));
}
inline I pi() {
    I p;
    mpfr_const_pi(p.l.x, down);
    mpfr_const_pi(p.h.x, up);
    return p;
}
inline I sqrt3() {
    I p;
    mpfr_sqrt_ui(p.l.x, 3, down);
    mpfr_sqrt_ui(p.h.x, 3, up);
    return p;
}
// Trig argument is a rational multiple of pi. Use the lower endpoint
// and a Lipschitz error to avoid assuming monotonicity across quadrants.
inline I trigpi(const Q& arg, bool sine = false) {
    I t = pi() * I(arg), y;
    if (sine) {
        mpfr_sin(y.l.x, t.l.x, down);
        mpfr_sin(y.h.x, t.l.x, up);
    } else {
        mpfr_cos(y.l.x, t.l.x, down);
        mpfr_cos(y.h.x, t.l.x, up);
    }
    R err = minus(t.h, t.l, up);
    return I(minus(y.l, err, down), plus(y.h, err, up));
}
using Poly = vector<I>;
inline I evaluate(const Poly& p, const I& x) {
    I r;
    for (auto j = p.rbegin(); j != p.rend(); ++j)
        r = r * x + *j;
    return r;
}
// Binomial translation by Horner composition, with optional scaling later.
inline Poly translated(Poly p, const I& c) {
    if (!c.zero())
        for (int i = int(p.size()) - 2; i >= 0; --i)
            for (int j = i; j + 1 < int(p.size()); ++j)
                p[j] += p[j + 1] * c;
    return p;
}
inline I span(const Q& a, const Q& b) {
    return I(R(a, down), R(b, up));
}
inline Q frac(long a, long b) {
    need(b > 0, "bad fraction");
    Q v(a);
    v /= b;
    return v;
}
inline int odd_sign(long k) {
    return k % 2 ? -1 : 1;
}
} // namespace torus
