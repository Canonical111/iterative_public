#pragma once
#include "characters.hpp"

namespace torus {
// L_n^(-1/2) is dominated coefficientwise in absolute value by L_n^0(-x).
// For x,y >= 0 the product of these majorants is <= L_{n+m}^0(-x-y),
// term by term, by Vandermonde's identity.
inline I majorant(int degree, const I& x) {
    I term(1), sum(1);
    for (int k = 1; k <= degree; ++k) {
        term = ((term * x) * (degree - k + 1)) / (k * k);
        sum += term;
    }
    return sum;
}
struct Tail {
    Functional& f;
    R margin;
    vector<R> fast;
    long R0 = 1;
    explicit Tail(Functional& a) : f(a), fast(a.rate.size()) {
        // After division by exp(-beta_0 u), the first thermal term is
        // positive even after a short character's level-one subtraction.
        const I& slow = f.rate[3];
        for (size_t i = 0; i < f.heat.size(); ++i) {
            int p = f.T.ch[i].conjugate;
            // A level-one null can lie in the original or reflected sector.
            R null_upper = std::max(f.heat[i][3].h, f.heat[p][3].h);
            I gap = f.heat[i][3] - I(null_upper) * ex(-slow);
            if (i == 0 || gap.l < margin)
                margin = gap.l;
            for (size_t k = 4; k < f.rate.size(); ++k)
                fast[k] = std::max(fast[k], f.heat[i][k].absmax());
        }
        need(margin.sign() > 0, "first thermal row cannot control short states");
        for (size_t k = 4; k < f.rate.size(); ++k)
            need(slow.h < f.rate[k].l, "unseparated exponents");
        if (f.w.type == "current")
            R0 = 2 + f.w.key / f.T.den;
        if (f.w.type == "count")
            while (R0 <= f.w.edge) {
                ++R0;
                need(R0 < 2048, "border too large");
            }
    }
    bool valid(int radius) const {
        I r(radius), slow = f.rate[3], loss;
        // Degree <= d. (u/R)^d exp(-(b-mu)(u-R)) <= 1 by the test below.
        for (int site = 0; site < 2; ++site) {
            I b = f.rate[1 + site], gap = (b - slow) * r;
            int d = f.w.orders[site];
            if (mpfr_cmp_si(gap.l.x, d) < 0)
                return false;
            // |u+J|+|u-J|=2 max(u,|J|) <= 2(u+1/12) from c < 2.
            loss += f.amplitude[site] * majorant(d, b * 2 * (r + I(frac(1, 12)))) * ex(-gap) * 2;
        }
        // At most two orientations for each of the primary and its null.
        for (size_t k = 4; k < f.rate.size(); ++k)
            loss += I(fast[k]) * ex((slow - f.rate[k]) * r) * 4;
        need(loss.valid(), "undefined tail estimate");
        return loss.h < margin;
    }
    int radius() const {
        int a = int(R0) - 1, b = a + 1;
        while (!valid(b)) {
            a = b;
            b *= 2;
            need(b <= 2048, "unable to bound the infinite tail");
        }
        while (a + 1 < b) {
            int t = (a + b) / 2;
            if (valid(t))
                b = t;
            else
                a = t;
        }
        return b;
    }
};
} // namespace torus
