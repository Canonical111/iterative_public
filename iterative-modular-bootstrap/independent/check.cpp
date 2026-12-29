// Independent inequality verifier. Only the Python front end reads JSON.
#include "continuum.hpp"
#include "tail.hpp"
#include <chrono>

namespace torus {
struct Band {
    Q lo, hi;
    Band(Q a, Q b) : lo(a), hi(b) { need(a <= b, "empty band"); }
    Q mid() const { return (lo + hi) / 2; }
    Q rad() const { return (hi - lo) / 2; }
};
struct Slot {
    int j, g;
    Band u;
};
using Key = std::pair<int, int>;
struct State {
    Theory T;
    vector<Slot> known;
    vector<Band> deltas;
    std::map<Key, Q> base;
    std::map<int, Q> cut;
    std::map<Key, int> fixed;
    explicit State(const string& family) : T(family) {}
    const Band& vacuum() const { return known.at(0).u; }
    Q floor(int j, int g) const {
        Q lo = vacuum().lo + (j ? frac(j, T.den) : cut.at(g));
        auto it = base.find({j, g});
        return it == base.end() ? lo : std::max(lo, it->second);
    }
};

struct Verdict {
    const State& st;
    const Witness& w;
    Functional f;
    Continuum range;
    int radius = 0;
    string phase = "basis";
    Verdict(const State& state, const Witness& obs)
        : st(state), w(obs), f(st.T, w), range(f.rate) {}
    void apply(Form& a, const Q& linear, const Q& constant = 0, const Q& square = 0) {
        if (linear != 0)
            a.add(0, 1, I(linear));
        if (constant != 0)
            a.add(0, 0, I(constant));
        if (square != 0)
            a.add(0, 2, I(square));
    }
    // Add -objective to the functional. Work entirely in z = u - |J|.
    void objective(Form& a, int i, const Q& J) {
        if (w.type == "move" && i == w.key) {
            const auto& b = st.known.at(i).u;
            need(b.rad() > 0, "fixed slot has no movement objective");
            Q l = -w.dir / b.rad();
            apply(a, l, l * (J - b.mid()));
        }
        if (w.type == "moment" && (i == w.key || i == w.other)) {
            const Band& x = st.known.at(w.key).u;
            const Band& y = st.known.at(w.other).u;
            Band hull(std::min(x.lo, y.lo), std::max(x.hi, y.hi));
            Q r = hull.rad(), c = J - hull.mid();
            need(r > 0, "zero-width pair");
            Q k = frac(-w.dir, 2) / r;
            if (w.power == 1)
                apply(a, k, k * c);
            else {
                k /= r;
                apply(a, 2 * c * k, c * c * k, k);
            }
        }
    }
    R known(const R& tol) {
        // Add sum lambda (u - v - Delta), identical to zero. Maximize
        // the terms on Delta analytically over unshifted endpoints.
        Q support = 0, vac_slope = 0;
        for (size_t k = 0; k < st.deltas.size(); ++k) {
            const Band& b = st.deltas[k];
            int d = w.type == "delta" && int(k) + 1 == w.key ? w.dir : 0;
            need(!d || b.rad() > 0, "fixed dimension target");
            Q l = w.link.at(k);
            support += std::max(Q(l * b.lo - d), Q(l * b.hi + d));
            vac_slope -= l;
        }
        R total(support, up);
        for (size_t k = 0; k < st.known.size(); ++k) {
            const auto& x = st.known[k];
            Q J = frac(x.j, st.T.den);
            Form form = k ? f.state(x.j, x.g) : f.vacuum();
            if (!k) {
                for (auto [channel, n] : st.fixed)
                    if (n)
                        form.offset(f.current(channel.first, channel.second), f.rate, Q(0), n);
                apply(form, vac_slope);
            } else if (k <= w.link.size())
                apply(form, w.link[k - 1], w.link[k - 1] * J);
            objective(form, int(k), J);
            R low = range.support(form, x.u.lo - J, x.u.hi - J, tol);
            mpfr_sub(total.x, total.x, low.x, up);
        }
        return total;
    }
    void segment(const Form& a, const Q& l, const Q& h, int goal) {
        if (goal) {
            Form sub = a;
            sub.add(0, 0, I(-goal));
            range.positive(sub, l, h);
        } else
            range.positive(a, l, h);
    }
    void channel(const Q& from, const Q& to, int j, int g, bool short_form) {
        Q J = frac(j, st.T.den);
        phase = string(short_form ? "current" : "long") + " spin=" + J.get_str() +
                " label=" + std::to_string(st.T.ch[g].id);
        bool target = w.key == j && w.other == st.T.ch[g].id;
        const Form& a = short_form ? f.current(j, g) : f.state(j, g);
        if (short_form)
            ++range.stats.short_count;
        else
            ++range.stats.long_count;
        if (w.type == "count" && target) {
            // Impose both inequalities on the border. The count upper
            // applies to a closed prefix, the lower to an open prefix.
            if (from <= w.edge)
                segment(a, from - J, std::min(to, w.edge) - J, w.dir);
            if (w.edge <= to)
                segment(a, std::max(w.edge, from) - J, to - J, 0);
        } else
            segment(a, from - J, to - J, (target && short_form && w.type == "current") ? w.dir : 0);
    }
    void cone() {
        phase = "tail";
        radius = Tail(f).radius();
        for (int j = 0; frac(j, st.T.den) + st.vacuum().lo <= radius; ++j)
            for (int g = 0; g < int(st.T.ch.size()); ++g)
                if (st.T.legal(j, g)) {
                    Q lo = st.floor(j, g), max_short = frac(j, st.T.den) + st.vacuum().hi;
                    if (lo <= radius)
                        channel(lo, radius, j, g, false);
                    if (j && lo <= max_short && lo <= radius && !st.fixed.count({j, g}))
                        channel(lo, std::min(Q(radius), max_short), j, g, true);
                }
    }
    R check() {
        phase = "known";
        R upper(w.upper, down);
        Z ten;
        mpz_ui_pow_ui(ten.get_mpz_t(), 10, 29);
        R value = known(R(Q(1, ten), down));
        if (!(value <= upper)) {
            mpz_ui_pow_ui(ten.get_mpz_t(), 10, 43);
            value = known(R(Q(1, ten), down));
        }
        need(value.ok(), "unknown support");
        if (!(value <= upper))
            throw std::runtime_error("upper bound not justified, recomputed " + value.str(26) +
                                     " > " + upper.str(26) + " excess " +
                                     minus(value, upper, up).str());
        cone();
        R slack = minus(upper, value, down);
        clean_flags();
        return slack;
    }
};

template <class X> X read() {
    X x;
    need(bool(std::cin >> x), "incomplete input stream");
    return x;
}
int integer(int low, int high) {
    int n = read<int>();
    need(n >= low && n <= high, "integer outside protocol limits");
    return n;
}
Q rational() {
    string x = read<string>();
    Q q(x, 10);
    need(q.get_den() > 0, "bad denominator");
    q.canonicalize();
    return q;
}
Band band() {
    Q a = rational(), b = rational();
    return Band(a, b);
}
vector<Q> numbers() {
    vector<Q> v(integer(0, 250000));
    for (auto& q : v)
        q = rational();
    return v;
}
State read_state() {
    State s(read<string>());
    for (int n = integer(0, 16); n; --n) {
        int i = s.T.index(read<int>());
        need(!s.cut.count(i), "duplicate cutoff");
        s.cut[i] = rational();
        need(s.cut[i] >= 0, "negative cutoff");
    }
    for (int n = integer(1, 10000); n; --n) {
        int j = integer(0, 200000), i = s.T.index(read<int>());
        need(s.T.legal(j, i), "bad known sector");
        s.known.push_back({j, i, band()});
    }
    need(s.known[0].j == 0 && s.known[0].g == 0 && s.vacuum().lo > frac(-1, 12) &&
             s.vacuum().hi < 0,
         "invalid vacuum");
    for (int n = integer(0, int(s.known.size()) - 1); n; --n)
        s.deltas.push_back(band());
    for (int n = integer(0, 10000); n; --n) {
        int j = integer(0, 200000), i = s.T.index(read<int>());
        need(s.T.legal(j, i), "invalid base label");
        need(s.base.emplace(Key{j, i}, rational()).second, "duplicate floor");
    }
    for (int n = integer(0, 10000); n; --n) {
        int j = integer(1, 200000), i = s.T.index(read<int>());
        need(s.T.legal(j, i), "invalid resolved-current label");
        need(s.fixed.emplace(Key{j, i}, integer(0, 1000000000)).second, "duplicate current");
    }
    return s;
}
Witness read_witness(const State& s) {
    Witness w;
    w.type = read<string>();
    w.dir = integer(-1, 1);
    need(w.dir != 0, "bad sign");
    w.key = integer(0, 200000);
    w.other = integer(-1, 200000);
    w.power = integer(0, 2);
    w.edge = rational();
    w.upper = rational();
    for (auto& n : w.orders)
        n = integer(1, 128);
    for (auto& a : w.selection)
        for (int n = integer(0, 16); n; --n)
            a.push_back(read<int>());
    w.beta = numbers();
    w.weights = numbers();
    w.link = numbers();
    if (w.link.empty())
        w.link.resize(s.deltas.size(), Q(0));
    need(w.link.size() == s.deltas.size(), "wrong multiplier count");
    if (w.type == "count" || w.type == "current") {
        int i = s.T.index(w.other);
        need(s.T.legal(w.key, i), "bad target");
        if (w.type == "current")
            need(w.key > 0 && !s.fixed.count({w.key, i}), "bad current");
    } else if (w.type == "delta")
        need(w.key > 0 && w.key <= int(s.deltas.size()), "bad coupled target");
    else if (w.type == "move")
        need(w.key < int(s.known.size()), "bad movement target");
    else if (w.type == "moment") {
        need(w.key > 0 && w.key < w.other && w.other < int(s.known.size()) && w.power,
             "bad moment");
        auto& a = s.known.at(w.key);
        auto& b = s.known.at(w.other);
        need(a.j == b.j && a.g == b.g, "unrelated pair");
    } else
        throw std::runtime_error("unknown objective");
    return w;
}

int run() {
    need(read<string>() == "Torus1", "wrong protocol");
    mpfr_set_default_prec(integer(192, 4096));
    mpfr_clear_flags();
    State state = read_state();
    clean_flags();
    int failed = 0;
    int size = integer(1, 100000);
    for (int i = 0; i < size; ++i) {
        mpfr_clear_flags();
        auto start = std::chrono::steady_clock::now();
        Witness proof = read_witness(state);
        Verdict verdict(state, proof);
        try {
            R slack = verdict.check();
            auto used = std::chrono::duration<double>(std::chrono::steady_clock::now() - start);
            const auto& work = verdict.range.stats;
            std::cout << "OK " << i << " " << slack.str(6) << " " << verdict.radius << " "
                      << work.models << " " << work.chords << " " << work.long_count << " "
                      << work.short_count << " " << used.count() << std::endl;
        } catch (const std::exception& e) {
            std::cout << "FAIL " << i << " " << proof.type << " " << verdict.phase << " "
                      << e.what() << std::endl;
            ++failed;
        }
    }
    std::cin >> std::ws;
    need(std::cin.eof(), "trailing data");
    return failed ? 1 : 0;
}
} // namespace torus

int main() {
    std::ios_base::sync_with_stdio(false);
    std::cin.tie(nullptr);
    try {
        return torus::run();
    } catch (const std::exception& err) {
        std::cerr << "Verification unavailable. " << err.what() << "\n";
        return 2;
    }
}
