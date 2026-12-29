#pragma once
#include "characters.hpp"

namespace torus {
struct Work {
    long models = 0, chords = 0, covers = 0, short_count = 0, long_count = 0;
    void cell() { need(++models <= 500000, "cell limit"); }
    void chord() { need(++chords <= 5000000, "curvature limit"); }
};

// On a nonnegative coordinate x, a polynomial with coefficients rounded
// downward is a pointwise lower bound. This class minimizes that lower
// polynomial on [0,1], using only straight chords and curvature bounds.
class Chords {
    const vector<R>& p;
    vector<R> second;
    Work& cost;
    const R* tolerance; // null = sign test only
    R eval(const R& x) const {
        R y;
        for (auto k = p.rbegin(); k != p.rend(); ++k)
            mpfr_fma(y.x, y.x, x.x, k->x, down);
        return y;
    }
    R lower(const R& left, const R& right, const R& a, const R& b, int depth) {
        cost.chord();
        R small = std::min(a, b);
        if (!tolerance && small.sign() < 0)
            return small;
        R m;
        // Upper endpoint of p''([left,right]) by directed Horner.
        for (auto k = second.rbegin(); k != second.rend(); ++k)
            mpfr_fma(m.x, m.x, m.sign() < 0 ? left.x : right.x, k->x, up);
        if (m.sign() <= 0)
            return small;
        R w = minus(right, left, up);
        R c = times(times(m, w, up), w, up).half();
        R d = minus(c, minus(std::max(a, b), small, down), up);
        if (d.sign() <= 0)
            return small;
        // p >= a(1-t) + b*t - c*t*(1-t), t=(x-left)/w.
        R drop = times(d, d, up);
        mpfr_div(drop.x, drop.x, c.x, up);
        drop = drop.half().half();
        R coarse = minus(small, drop, down);
        if ((!tolerance && coarse.sign() >= 0) || (tolerance && drop <= *tolerance) || depth >= 100)
            return coarse;
        R mid = plus(left, right, down).half();
        if (!(left < mid && mid < right))
            return coarse;
        R y = eval(mid);
        if (!tolerance && y.sign() < 0)
            return y;
        R l = lower(left, mid, a, y, depth + 1);
        if (!tolerance && l.sign() < 0)
            return l;
        R r = lower(mid, right, y, b, depth + 1);
        return std::max(coarse, std::min(l, r));
    }

  public:
    Chords(const vector<R>& poly, Work& w, const R* tol) : p(poly), cost(w), tolerance(tol) {
        for (size_t i = 2; i < p.size(); ++i) {
            R a;
            mpfr_mul_ui(a.x, p[i].x, i * (i - 1), up);
            second.push_back(std::move(a));
        }
    }
    R minimum() {
        R zero, one(1);
        return lower(zero, one, p.front(), eval(one), 0);
    }
};

struct Series {
    Poly c;
    R omitted;
    explicit Series(int degree) : c(degree + 1) {}
    void add(const Poly& p, const I& scale, const I& step) {
        // The exact term is scale * p(t) * exp(step*t).
        // Tail = sum |p_i| sum_{k+i>D} M^k/k!, M >= |step|.
        int D = int(c.size()) - 1;
        if (step.zero()) {
            for (int i = 0; i < int(p.size()); ++i) {
                I a = scale * p[i];
                if (i > D)
                    addto(omitted, a.absmax(), up);
                else
                    c[i] += a;
            }
            return;
        }
        R M = step.absmax(), exM = expval(M, up);
        Poly coeff{I(1)};
        vector<R> remain;
        R partial(1), mag(1);
        remain.push_back(minus(exM, partial, up));
        for (int k = 1; k <= D; ++k) {
            coeff.push_back((coeff.back() * step) / k);
            mpfr_mul(mag.x, mag.x, M.x, down);
            mpfr_div_ui(mag.x, mag.x, k, down);
            addto(partial, mag, down);
            remain.push_back(minus(exM, partial, up));
        }
        for (int i = 0; i < int(p.size()); ++i) {
            I a = scale * p[i];
            if (a.zero())
                continue;
            const R& e = i > D ? exM : remain[D - i];
            R m = a.absmax();
            mpfr_fma(omitted.x, m.x, e.x, omitted.x, up);
            for (int j = i; j <= D; ++j)
                c[j] += a * coeff[j - i];
        }
    }
    // Both halves use a nonnegative t. The tail vanishes at least as
    // t^(D+1). For known slots the polynomial is minimized to tolerance.
    R lower(Work& cost, const R* tol) const {
        need(omitted.sign() >= 0 && omitted.ok(), "invalid remainder");
        R answer = c[0].l;
        for (bool left : {false, true}) {
            vector<R> p;
            for (size_t k = 0; k < c.size(); ++k)
                p.push_back(left && k % 2 ? c[k].h.neg() : c[k].l);
            p.push_back(omitted.neg());
            // A nonnegative sequence of partial sums suffices on [0,1]
            // by summation by parts.
            if (!tol) {
                R run;
                bool pass = true;
                for (const R& x : p) {
                    addto(run, x, down);
                    if (run.sign() < 0) {
                        pass = false;
                        break;
                    }
                }
                if (pass)
                    continue;
            }
            R low = Chords(p, cost, tol).minimum();
            if (!tol && low.sign() < 0)
                return low;
            answer = std::min(answer, low);
        }
        return answer;
    }
};

struct Continuum {
    const Poly& rate;
    Work stats;
    explicit Continuum(const Poly& x) : rate(x) {}
    // Enclose exp(s*h*t)*F(m+h*t), |t|<=1. We can factor an exponential
    // out of a sign test. We must not do this for a numerical lower bound.
    Series build(const Form& f, const Q& middle, const Q& radius, int degree, bool sign) {
        stats.cell();
        I m(middle), h(radius), s = sign ? rate[1] : I(0);
        Poly powers{I(1)};
        Series result(degree);
        for (size_t i = 0; i < f.parts.size(); ++i)
            if (!f.parts[i].empty()) {
                Poly p = translated(f.parts[i], m);
                while (powers.size() < p.size())
                    powers.push_back(powers.back() * h);
                for (size_t q = 1; q < p.size(); ++q)
                    p[q] = p[q] * powers[q];
                result.add(p, ex(-rate[i] * m), (s - rate[i]) * h);
            }
        return result;
    }
    R support(const Form& f, const Q& a, const Q& b, const R& tol, int depth = 0) {
        need(a <= b && depth <= 100, "unresolved known interval");
        if (a == b)
            return f.at(rate, I(a)).l;
        Q h = (b - a) / 2, m = a + h;
        if (h <= 1) {
            int d = h < frac(1, 10000) ? 13
                    : h < frac(1, 100) ? 23
                    : h < frac(1, 8)   ? 36
                    : h < frac(1, 3)   ? 52
                                       : 76;
            auto model = build(f, m, h, d, false);
            if (model.omitted <= tol)
                return model.lower(stats, &tol);
        }
        R lo = support(f, a, m, tol, depth + 1), hi = support(f, m, b, tol, depth + 1);
        return std::min(lo, hi);
    }
    void positive(const Form& f, const Q& a, const Q& b, int depth = 0) {
        need(a <= b, "reversed test interval");
        if (++stats.covers > 1000000)
            throw std::runtime_error("residual test limit");
        if (a == b) {
            need(f.at(rate, I(a)).l.sign() >= 0, "cannot certify at border");
            return;
        }
        Q h = (b - a) / 2, m = a + h;
        if (h > frac(1, 2)) {
            // Cheap first pass, often enough for large spin and energy.
            if (f.at(rate, span(a, b)).l.sign() >= 0)
                return;
        } else {
            int degree = h < frac(1, 400) ? 9 : h < frac(1, 12) ? 14 : 22;
            Series model = build(f, m, h, degree, true);
            if (model.c[0].h.sign() < 0 || depth >= 100)
                throw std::runtime_error("uncertified residual near z=" + I(m).str() + " value=" +
                                         model.c[0].str() + " depth=" + std::to_string(depth));
            if (model.lower(stats, nullptr).sign() >= 0)
                return;
        }
        positive(f, a, m, depth + 1);
        positive(f, m, b, depth + 1);
    }
};
} // namespace torus
