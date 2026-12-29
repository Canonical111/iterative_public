// Build the signed-spin response from normalized Hermite coefficients and
// the modular representations. All matrix operations are interval valued.
#pragma once
#include "interval.hpp"
#include <set>

namespace torus {
using Matrix = vector<Poly>;
struct Channel {
    int id, a, b; // file label and the two topological quantum numbers
    int lift;     // a lift of den * (h - hbar) modulo den
    int conjugate;
    I mult;
    vector<std::pair<int, int>> orbit;
    Channel(int g, int x, int y, int v) : id(g), a(x), b(y), lift(v), conjugate(-1), mult(1) {}
};

struct Theory {
    string name;
    int den = 1;
    vector<Channel> ch;
    Matrix s;
    I dual{1};
    vector<Matrix> project;
    bool invariant() const { return name == "ordinary"; }
    int index(int id) const {
        for (int i = 0; i < int(ch.size()); ++i)
            if (ch[i].id == id)
                return i;
        throw std::runtime_error("bad sector label " + std::to_string(id));
    }
    bool legal(int j, int i) const { return j >= 0 && (j - ch[i].lift) % den == 0; }
    static I su(int a, int b) { return trigpi(frac((2 * a + 1) * (2 * b + 1), 9), true) * 2 / 3; }
    explicit Theory(const string& family) : name(family) {
        if (invariant()) {
            ch.emplace_back(1, 0, 0, 0);
            ch[0].conjugate = 0;
            s = {{I(1)}};
            return;
        }
        if (name == "so37") {
            den = 9;
            int label = 1;
            for (bool same : {true, false})
                for (int a : {0, 3, 1, 2})
                    for (int b : {0, 3, 1, 2})
                        if ((a == b) == same)
                            ch.emplace_back(label++, a, b, a * (a + 1) - b * (b + 1));
            dual = I(1) / (su(0, 0) * su(0, 0));
            for (auto& z : ch) {
                Poly row;
                for (int i = 0; i < int(ch.size()); ++i) {
                    auto& w = ch[i];
                    if (w.a == z.b && w.b == z.a)
                        z.conjugate = i;
                    row.push_back(su(z.a, w.a) * su(z.b, w.b));
                }
                z.mult = row[0] * dual;
                s.push_back(std::move(row));
            }
        } else {
            need(name == "zpair" || name == "z2" || name == "pf5", "unsupported symmetry");
            den = name == "pf5" ? 5 : 2;
            dual = I(den);
            auto add = [&](int label, int a, int b) {
                ch.emplace_back(label, a, b, a * b);
                auto& z = ch.back();
                using Pair = std::pair<int, int>;
                std::set<Pair> members;
                for (int k : {1, -1}) {
                    int i = (den + k * a) % den, j = (den + k * b) % den;
                    members.insert({i, j});
                    if (name != "zpair")
                        members.insert({j, i});
                }
                z.orbit.assign(members.begin(), members.end());
                z.mult = I(long(members.size()));
            };
            add(1, 0, 0);
            if (den == 2) {
                add(-1, 0, 1);
                if (name == "zpair")
                    add(3, 1, 0);
                add(2, 1, 1);
            } else {
                add(2, 0, 1);
                add(3, 0, 2);
                add(4, 1, 1);
                add(5, 1, -1);
                add(6, 2, 2);
                add(7, 2, -2);
                add(8, 1, 2);
                add(9, 1, -2);
            }
            // Finite Fourier transform in flux and charge. Sum over
            // identified *columns*. The row is a single representative.
            for (auto& z : ch) {
                Poly row;
                for (int i = 0; i < int(ch.size()); ++i) {
                    auto& w = ch[i];
                    I sum;
                    for (auto [a, b] : w.orbit) {
                        if (a == (den + z.a) % den && b == (den - z.b) % den)
                            z.conjugate = i;
                        int residue = z.a * b + z.b * a;
                        if (den == 2)
                            sum += I(odd_sign(residue));
                        else
                            sum += trigpi(frac(2 * residue, den));
                    }
                    row.push_back(sum / den);
                }
                s.push_back(std::move(row));
            }
        }
        int n = int(ch.size());
        for (int i = 0; i < n; ++i) {
            int p = ch[i].conjugate;
            need(0 <= p && p < n && ch[p].conjugate == i && (ch[p].lift + ch[i].lift) % den == 0,
                 "bad parity orbit");
            need(ch[i].mult.l.sign() > 0, "nonpositive modular weight");
        }
        // At rho use half T phases on both sides of S.
        for (int code = 0; code < 5; ++code) {
            Matrix a(n, Poly(n));
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) {
                    I phase =
                        code < 2
                            ? I(odd_sign(code))
                            : trigpi(frac(ch[i].lift + ch[j].lift, den) + frac(2 * (code - 2), 3));
                    a[i][j] = I(i == j) - s[i][j] * phase;
                }
            project.push_back(std::move(a));
        }
    }
};

struct Witness {
    string type;
    int dir = 0, key = 0, other = 0, power = 0;
    std::array<int, 2> orders{};
    std::array<vector<int>, 5> selection;
    Q upper, edge;
    vector<Q> beta, weights, link;
};

inline Z factorial(int n) {
    Z r;
    mpz_fac_ui(r.get_mpz_t(), n);
    return r;
}
inline Z choose(int n, int k) {
    Z r;
    mpz_bin_uiui(r.get_mpz_t(), n, k);
    return r;
}
inline Matrix triangular(int order) {
    Matrix p(order + 1);
    for (int i = 0; i <= order; i++)
        p[i].resize(order + 1 - i);
    return p;
}
struct Basis {
    int L;
    Matrix oscillator, bin;
    explicit Basis(int n, const I& b) : L(n) {
        Poly powers{I(1)};
        for (int k = 1; k <= n; ++k)
            powers.push_back(powers.back() * b);
        for (int r = 0; r <= n; ++r) {
            Poly a, bn;
            // (-1)^r H_{2r}(sqrt(x)) / (4^r r!), via the signed
            // involution counts of the even Hermite polynomial.
            for (int k = 0; k <= r; ++k) {
                Z numerator = factorial(2 * r) * odd_sign(k);
                Z denominator = (factorial(r) * factorial(r - k) * factorial(2 * k))
                                << (2 * (r - k));
                Q v(numerator, denominator);
                v.canonicalize();
                a.push_back(I(v) * powers[k]);
                bn.push_back(I(Q(choose(r, k))));
            }
            oscillator.push_back(std::move(a));
            bin.push_back(std::move(bn));
        }
    }
    // The two chiral arguments are z+2|J| and z with z=u-|J|.
    // First change both bases. Only then introduce spin.
    Matrix change(const Matrix& a) const {
        Matrix left = triangular(L), both = triangular(L), result = triangular(L);
        for (int l = 0; l <= L; ++l)
            for (int r = 0; r <= L - l; ++r)
                if (!a[l][r].zero())
                    for (int i = 0; i <= l; ++i)
                        left[i][r] += oscillator[l][i] * a[l][r];
        for (int i = 0; i <= L; ++i)
            for (int r = 0; r <= L - i; ++r)
                if (!left[i][r].zero())
                    for (int j = 0; j <= r; ++j)
                        both[i][j] += oscillator[r][j] * left[i][r];
        for (int i = 0; i <= L; ++i)
            for (int j = 0; j <= L - i; ++j)
                if (!both[i][j].zero())
                    for (int k = 0; k <= i; ++k)
                        result[i + j - k][k] += both[i][j] * bin[i][k];
        return result;
    }
};

struct Form {
    // sum p_i(z) exp(-rate_i*z), with a rate zero for the objective.
    vector<Poly> parts;
    explicit Form(int size) : parts(size) {}
    void add(size_t rate, int degree, const I& v) {
        auto& p = parts.at(rate);
        if (int(p.size()) <= degree)
            p.resize(degree + 1);
        p[degree] += v;
    }
    void offset(const Form& other, const Poly& rate, const Q& shift, long count) {
        for (size_t i = 0; i < parts.size(); ++i)
            if (!other.parts[i].empty()) {
                I scale = ex(-rate[i] * I(shift)) * count;
                auto p = translated(other.parts[i], I(shift));
                for (size_t k = 0; k < p.size(); ++k)
                    add(i, int(k), p[k] * scale);
            }
    }
    I at(const Poly& rate, const I& z) const {
        I y;
        for (size_t i = 0; i < parts.size(); ++i)
            if (!parts[i].empty())
                y += evaluate(parts[i], z) * ex(-rate[i] * z);
        return y;
    }
};
struct Functional {
    const Theory& T;
    const Witness& w;
    Poly rate{I(0), pi() * 2, pi() * sqrt3()};
    vector<Poly> heat;
    vector<vector<Matrix>> tensor;
    std::map<std::pair<int, int>, Form> cache;
    std::map<int, Poly> decay;
    std::array<I, 2> amplitude{};
    int position = 0;
    I next() {
        need(position < int(w.weights.size()), "too few functional coefficients");
        return I(w.weights[position++]);
    }
    explicit Functional(const Theory& theory, const Witness& witness) : T(theory), w(witness) {
        const int N = int(T.ch.size());
        for (int site = 0; site <= 1; ++site) {
            const int L = w.orders[site];
            const Basis basis(L, rate[site + 1]);
            vector<Matrix> raw(N, triangular(L));
            for (int total = 0; total <= L; ++total)
                for (int r = 0; 2 * r <= total; ++r) {
                    int l = total - r;
                    int code = site == 0 ? total % 2 : 2 + (l - r) % 3;
                    if (T.invariant()) {
                        if (code != 0 && code != 2)
                            raw[0][l][r] = next();
                    } else {
                        for (int label : w.selection[code]) {
                            if (site == 1 && l == r && label == 2 && T.den == 2)
                                continue;
                            int y = T.index(label);
                            I alpha = next();
                            if (!alpha.zero())
                                for (int i = 0; i < N; ++i)
                                    raw[i][l][r] += T.project[code][y][i] * alpha;
                        }
                    }
                }
            I envelope;
            vector<Matrix> polynomials;
            for (int i = 0; i < N; ++i) {
                int partner = T.ch[i].conjugate;
                int flip = site ? odd_sign((T.ch[i].lift + T.ch[partner].lift) / T.den) : 1;
                auto pair = raw[i];
                I abs_sum;
                for (int l = 0; l <= L; ++l)
                    for (int r = 0; r <= L - l; ++r) {
                        pair[l][r] += raw[partner][r][l] * flip;
                        // Count absolute values before possible spin signs or
                        // cancellations, including the second orientation.
                        abs_sum += I(raw[i][l][r].absmax()) + I(raw[partner][r][l].absmax());
                    }
                if (envelope.h < abs_sum.h)
                    envelope = abs_sum;
                polynomials.push_back(basis.change(pair));
            }
            amplitude[site] = envelope;
            tensor.push_back(std::move(polynomials));
        }
        heat.assign(N, Poly(3));
        need(!w.beta.empty(), "no thermal term");
        for (size_t q = 0; q < w.beta.size(); ++q) {
            I mu(w.beta[q]), coeff = next();
            need(mu.l.sign() > 0 && mu.h < rate[1].l && (q == 0 || w.beta[q] > w.beta[q - 1]),
                 "temperatures must be increasing inside (0,2*pi)");
            if (q == 0)
                need(coeff.l.sign() > 0, "nonpositive first thermal coefficient");
            I inverse = rate[1] / mu;
            rate.push_back(mu);
            rate.push_back(inverse * rate[1]);
            for (int i = 0; i < N; i++) {
                heat[i].push_back(T.ch[i].mult * coeff);
                heat[i].push_back(i ? I(0) : -(T.dual * inverse * coeff));
            }
        }
        need(position == int(w.weights.size()), "unused functional coefficients");
    }
    const Poly& at_spin(int j) {
        auto found = decay.find(j);
        if (found != decay.end())
            return found->second;
        Poly p;
        I spin(frac(j, T.den));
        for (auto& x : rate)
            p.push_back(ex(-x * spin));
        return decay.emplace(j, std::move(p)).first->second;
    }
    const Form& state(int j, int i) {
        auto key = std::make_pair(j, i);
        auto it = cache.find(key);
        if (it != cache.end())
            return it->second;
        need(T.legal(j, i), "forbidden spin/sector");
        Form out(int(rate.size()));
        I axis(frac(2 * j, T.den));
        const auto& factor = at_spin(j);
        for (int site = 0; site < 2; ++site) {
            int sign = site ? odd_sign((j - T.ch[i].lift) / T.den) : 1;
            I scale = factor[site + 1] * sign;
            if (!j)
                scale = scale / 2;
            for (auto& p : tensor[site][i])
                out.parts[site + 1].push_back(evaluate(p, axis) * scale);
        }
        for (size_t k = 3; k < rate.size(); ++k)
            if (!heat[i][k].zero())
                out.parts[k].push_back(heat[i][k] * factor[k] * (j ? 2 : 1));
        return cache.emplace(key, std::move(out)).first->second;
    }
    // Multiply by (1 - qbar) on positive chiral spin and (1 - q)
    // on the reflected state. At J=1 the two nulls are both scalars.
    Form current(int j, int i) {
        need(j > 0, "zero-spin current");
        Form f = state(j, i);
        int nullspin = j - T.den;
        int nullsector = nullspin < 0 ? T.ch[i].conjugate : i;
        int k = std::abs(nullspin);
        f.offset(state(k, nullsector), rate, 1 + frac(j - k, T.den), k ? -1 : -2);
        return f;
    }
    Form vacuum() {
        Form f = state(0, 0);
        f.offset(state(T.den, 0), rate, Q(0), -1);
        f.offset(state(0, 0), rate, Q(2), 1);
        return f;
    }
};
} // namespace torus
