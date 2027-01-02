// SPDX-License-Identifier: MIT
#include "complement.hpp"

#include <cryptominisat5/cryptominisat.h>

#include <algorithm>
#include <fstream>
#include <random>
#include <unordered_map>

namespace GanakInt::complement {
namespace {
using ArjunNS::AIG;
using ArjunNS::AIGT;
using ArjunNS::aig_lit;
using ArjunNS::SimplifiedCNF;
using CMSat::l_False;
using CMSat::l_True;
using CMSat::l_Undef;
using CMSat::lbool;
using CMSat::Lit;
using std::vector;

struct OutOfWork {};

// A SAT solver whose calls are charged to one shared allowance.
struct Solver {
    CMSat::SATSolver s;
    uint64_t *used;
    uint64_t limit;
    uint64_t calls = 0;

    Solver(uint64_t *_used, uint64_t _limit) : used(_used), limit(_limit) {
        s.set_verbosity(0);
        s.set_find_xors(false);
    }
    // A call that cannot end within the allowance is a decline. With a cap,
    // a call that would pass the cap gives l_Undef instead.
    lbool solve(const vector<Lit> &assumps, uint64_t cap = UINT64_MAX) {
        if (*used >= limit) throw OutOfWork();
        calls++;
        const uint64_t left = limit - *used;
        s.set_max_confl(1 + std::min(left, cap) / 64);
        auto a = assumps;
        const lbool r = s.solve(&a);
        *used += s.get_last_propagations() + assumps.size() + 1;
        if (*used >= limit || (r == l_Undef && cap >= left)) throw OutOfWork();
        return r;
    }
};

// Tseitin encoding of Arjun's definitions. A visible variable and a hidden
// one with no definition keep their own variable.
struct Encoder {
    const SimplifiedCNF &defs;
    const vector<char> &visible;
    CMSat::SATSolver &out;
    std::unordered_map<const AIG *, Lit> node; // of the positive node
    vector<Lit> of_var;
    vector<char> state; // 0 new, 1 open, 2 done
    Lit truth = CMSat::lit_Undef;
    bool cyclic = false;

    Encoder(const SimplifiedCNF &_defs, const vector<char> &_visible, CMSat::SATSolver &_out)
        : defs(_defs), visible(_visible), out(_out), of_var(_visible.size(), CMSat::lit_Undef),
          state(_visible.size(), 0) {}

    mutable uint64_t remaining = 0;
    void tick() const {
        if (!remaining) throw OutOfWork();
        --remaining;
    }
    Lit fresh() {
        tick();
        out.new_var();
        return Lit(out.nVars() - 1, false);
    }
    bool input(uint32_t v) const { return visible[v] || v >= defs.num_defs() || !defs.defined(v); }

    // Every variable under `v`, definitions first.
    void variable(uint32_t root) {
        if (state[root] == 2) return;
        vector<uint32_t> stack{root};
        while (!stack.empty()) {
            tick();
            const uint32_t v = stack.back();
            if (state[v] == 2) {
                stack.pop_back();
                continue;
            }
            if (input(v)) {
                of_var[v] = Lit(v, false);
                state[v] = 2;
                stack.pop_back();
                continue;
            }
            if (state[v] == 0) {
                state[v] = 1;
                bool waits = false;
                for (uint32_t u : leaves(defs.get_def(v))) {
                    if (u >= state.size() || state[u] == 1) {
                        cyclic = true;
                        return;
                    }
                    if (state[u] == 0) {
                        stack.push_back(u);
                        waits = true;
                    }
                }
                if (waits) continue;
            }
            of_var[v] = edge(defs.get_def(v));
            state[v] = 2;
            stack.pop_back();
        }
    }

    vector<uint32_t> leaves(const aig_lit &root) const {
        vector<uint32_t> ret;
        std::unordered_map<const AIG *, char> seen;
        vector<const AIG *> stack{root.get()};
        while (!stack.empty()) {
            tick();
            const AIG *n = stack.back();
            stack.pop_back();
            if (!seen.emplace(n, 1).second) continue;
            if (n->type == AIGT::t_lit) ret.push_back(n->var);
            else if (n->type == AIGT::t_and) {
                stack.push_back(n->l.get());
                stack.push_back(n->r.get());
            }
        }
        return ret;
    }

    // All leaves of `root` are encoded.
    Lit edge(const aig_lit &root) {
        vector<const AIG *> stack{root.get()};
        while (!stack.empty()) {
            tick();
            const AIG *n = stack.back();
            if (node.count(n)) {
                stack.pop_back();
                continue;
            }
            if (n->type == AIGT::t_const) {
                if (truth == CMSat::lit_Undef) {
                    truth = fresh();
                    out.add_clause({truth});
                }
                node[n] = truth;
            } else if (n->type == AIGT::t_lit) {
                node[n] = of_var[n->var];
            } else {
                const auto l = node.find(n->l.get()), r = node.find(n->r.get());
                if (l == node.end() || r == node.end()) {
                    if (l == node.end()) stack.push_back(n->l.get());
                    if (r == node.end()) stack.push_back(n->r.get());
                    continue;
                }
                const Lit a = l->second ^ n->l.neg, b = r->second ^ n->r.neg, o = fresh();
                out.add_clause({~o, a});
                out.add_clause({~o, b});
                out.add_clause({o, ~a, ~b});
                node[n] = o;
            }
            stack.pop_back();
        }
        return node.at(root.get()) ^ root.neg;
    }
};

struct Route {
    const SimplifiedCNF &f;
    const Options &options;
    const CounterConfiguration &conf;
    uint64_t used = 0;
    vector<char> visible;
    vector<uint32_t> show;
    Solver extend; // the clauses: does a visible assignment have an extension?
    Solver miss;   // hidden variables follow their functions, and a clause is false
    std::string detail;

    Route(const SimplifiedCNF &_f, const Options &_options, const CounterConfiguration &_conf)
        : f(_f), options(_options), conf(_conf), extend(&used, _options.work), miss(&used, _options.work) {}

    uint64_t volume = 0;
    void charge(uint64_t amount) {
        if (amount >= options.work - used) throw OutOfWork();
        used += amount;
    }
    bool gate() {
        volume = uint64_t(f.nVars()) + f.get_clauses().size();
        if (volume > 2000000) return decline("input size");
        for (const auto &cl : f.get_clauses()) {
            volume += cl.size();
            if (volume > 2000000) return decline("input size");
        }
        charge(volume);
        const uint32_t n = f.nVars();
        visible.assign(n, 0);
        for (uint32_t v : f.get_sampl_vars()) visible[v] = 1;
        for (uint32_t v = 0; v < n; v++)
            if (visible[v]) show.push_back(v);
        bool hidden = false;
        for (const auto &cl : f.get_clauses())
            for (Lit l : cl) hidden |= !visible[l.var()];
        if (!hidden) return decline("no hidden variable");
        extend.s.new_vars(n);
        for (const auto &cl : f.get_clauses()) extend.s.add_clause(cl);
        if (try_all()) return true;
        // Count the smaller side: most visible assignments must extend.
        uint32_t extended = sample_gate();
        if (extended < options.samples && drop_defined()) {
            if (try_all()) return true;
            extended = sample_gate();
        }
        if (2 * (options.samples - extended) > options.samples)
            return decline("most sampled visible assignments have no extension");
        detail = std::to_string(extended) + " of " + std::to_string(options.samples) + " samples extend";
        if (dropped) detail += " | " + std::to_string(dropped) + " defined visible variables hidden";
        return true;
    }

    // No more visible assignments than samples: decide them all.
    bool enumerated = false;
    vector<vector<Lit>> all_rejected;
    bool try_all() {
        if (show.size() >= 32 || (1ULL << show.size()) > options.samples) return false;
        vector<Lit> x;
        for (uint64_t a = 0; a < (1ULL << show.size()); a++) {
            x.clear();
            for (uint32_t k = 0; k < show.size(); k++) x.emplace_back(show[k], !((a >> k) & 1));
            if (extend.solve(x) != l_True) all_rejected.push_back(x);
        }
        detail = "all " + std::to_string(1ULL << show.size()) + " visible assignments tried";
        if (dropped) detail += " | " + std::to_string(dropped) + " defined visible variables hidden";
        enumerated = true;
        return true;
    }

    uint32_t sample_gate() {
        std::mt19937_64 rng(conf.seed * 0x9E3779B97F4A7C15ULL + 12345);
        uint32_t extended = 0;
        vector<Lit> x;
        for (uint32_t i = 0; i < options.samples; i++) {
            x.clear();
            for (uint32_t v : show) x.emplace_back(v, rng() & 1);
            extended += extend.solve(x) == l_True;
        }
        return extended;
    }

    // A visible variable that the others define in every model halves the
    // visible assignments with an extension, and its cubes are as many as the
    // prime implicants of its definition. Hiding it keeps the count. Arjun's
    // support search may leave such a variable when its own budget runs out,
    // depending on the order of the variables. Padoa: two copies of the
    // clauses that agree on the other visible variables cannot differ on it.
    uint32_t dropped = 0;
    bool drop_defined() {
        const uint32_t n = f.nVars();
        charge(3 * volume);
        Solver two(&used, options.work);
        two.s.new_vars(3 * n);
        auto copy = [n](Lit l) { return Lit(l.var() + n, l.sign()); };
        vector<Lit> cl;
        for (const auto &c : f.get_clauses()) {
            two.s.add_clause(c);
            cl.clear();
            for (Lit l : c) cl.push_back(copy(l));
            two.s.add_clause(cl);
        }
        // Variable 2n + v: v is the same in both copies.
        for (uint32_t v : show) {
            const Lit e(2 * n + v, false), a(v, false), b = copy(a);
            two.s.add_clause({~e, ~a, b});
            two.s.add_clause({~e, a, ~b});
        }
        const uint64_t cap = options.work / (4 * show.size() + 4);
        vector<Lit> assumps;
        for (uint32_t v : show) {
            assumps.clear();
            for (uint32_t u : show)
                if (u != v && visible[u]) assumps.emplace_back(2 * n + u, false);
            assumps.emplace_back(v, false);
            assumps.push_back(~copy(Lit(v, false)));
            if (two.solve(assumps, cap) == l_False) {
                visible[v] = 0;
                dropped++;
            }
        }
        if (!dropped) return false;
        vector<uint32_t> kept;
        for (uint32_t v : show)
            if (visible[v]) kept.push_back(v);
        show.swap(kept);
        return true;
    }

    bool decline(const std::string &why) {
        detail = why;
        return false;
    }

    // Arjun's Skolem functions: a function per hidden variable that gives an
    // extension whenever there is one. They are only a guide here: every cube
    // is checked against the clauses, and the end of the loop is a proof that
    // the functions extend everything else.
    bool functions(SimplifiedCNF &s) {
        // Arjun has per-variable conflict caps, no global synthesis interrupt.
        // Reserve the entire interpolation allowance before entering each pass.
        if (volume > 250000) return decline("synthesis size");
        charge(volume);
        s.set_need_aig();
        s.new_vars(f.nVars());
        for (const auto &cl : f.get_clauses()) s.add_clause(cl);
        s.set_sampl_vars(show);
        s.set_orig_clauses(s.get_clauses());
        s.set_orig_sampl_vars(s.get_sampl_vars());
        ArjunNS::Arjun arjun;
        arjun.set_verb(conf.verb >= 3 ? 1 : 0);
        ArjunNS::Arjun::InterpConf iconf;
        const uint64_t hidden = f.nVars() - show.size();
        const uint64_t reserve = hidden * iconf.interp_max_confl + volume;
        if (options.puura) {
            charge(volume * 8);
            ArjunNS::SimpConf simp;
            s = arjun.standalone_get_simplified_cnf(s, simp);
        }
        if (!s.all_ys_defined()) {
            charge(reserve);
            arjun.standalone_autarky(s);
        }
        if (!s.all_ys_defined()) {
            charge(reserve);
            arjun.standalone_extend_synth(s, iconf);
        }
        if (!s.all_ys_defined()) {
            charge(reserve);
            arjun.standalone_backward_round_synth(s, iconf);
        }
        if (!s.all_ys_defined()) {
            // A few models of the clauses may extend every visible assignment
            // that the functions so far leave open.
            ArjunNS::Arjun::CoverConf cover;
            if (!options.cover_ticks) throw OutOfWork();
            charge(options.cover_ticks);
            cover.max_ticks = options.cover_ticks;
            vector<lbool> unused;
            arjun.standalone_cover(s, cover, unused);
        }
        if (!s.all_ys_defined() && options.repairs) {
            ArjunNS::Arjun::CegrConf cegr;
            cegr.cegr_base = 1; // start from constants: the learnt start is not in every Arjun build
            if (options.repairs < 0) throw OutOfWork();
            charge(volume * uint64_t(options.repairs));
            cegr.max_repairs = options.repairs;
            cegr.seed = conf.seed;
            s = arjun.standalone_cegr(std::move(s), cegr);
        }
        if (!s.all_ys_defined()) return decline("hidden variables without a function");
        return true;
    }

    bool encode(const SimplifiedCNF &s) {
        charge(volume * 3);
        miss.s.new_vars(f.nVars());
        Encoder enc(s, visible, miss.s);
        const uint64_t allowance = std::min<uint64_t>(options.work - used, 8000000);
        enc.remaining = allowance;
        vector<Lit> some_false;
        for (const auto &cl : f.get_clauses()) {
            vector<Lit> mapped;
            for (Lit l : cl) {
                enc.variable(l.var());
                if (enc.cyclic) return decline("functions are not over the input variables");
                mapped.push_back(enc.of_var[l.var()] ^ l.sign());
            }
            const Lit t = enc.fresh();
            for (Lit l : mapped) miss.s.add_clause({~t, ~l});
            some_false.push_back(t);
        }
        charge(allowance - enc.remaining);
        miss.s.add_clause(some_false);
        return true;
    }

    // Random visible assignments with no extension, drawn inside the cube of
    // the literals that all cubes so far share. They measure how much of
    // that part the cover has reached.
    vector<vector<lbool>> rejected; // by variable
    vector<char> covered;
    size_t seen_cubes = 0;

    void sample(const vector<char> &fixed, const vector<Lit> &shared) {
        std::mt19937_64 rng(conf.seed * 0x9E3779B97F4A7C15ULL + 54321);
        vector<char> in_shared(f.nVars(), 0);
        for (Lit l : shared) in_shared[l.var()] = 1;
        vector<Lit> x;
        rejected.clear();
        for (uint32_t i = 0; i < 64 * options.samples && rejected.size() < 4 * options.samples; i++) {
            x = shared;
            for (uint32_t v : show)
                if (!fixed[v] && !in_shared[v]) x.emplace_back(v, rng() & 1);
            if (extend.solve(x) != l_False) continue;
            rejected.emplace_back(f.nVars(), l_Undef);
            for (Lit l : x) rejected.back()[l.var()] = l.sign() ? l_False : l_True;
        }
        covered.assign(rejected.size(), 0);
        seen_cubes = 0;
    }

    // The cubes so far all lie in the sampled part and come in no order of
    // size, so its covered share grows at most linearly with the work: stop
    // when that line ends beyond the allowance.
    bool affordable(const vector<vector<Lit>> &cubes, const vector<char> &fixed, const vector<Lit> &shared) {
        if (rejected.size() < options.samples / 4) sample(fixed, shared);
        if (rejected.size() < options.samples / 4) return true; // too few to measure
        size_t hit = 0;
        for (size_t i = 0; i < rejected.size(); i++) {
            for (size_t c = seen_cubes; c < cubes.size() && !covered[i]; c++) {
                bool inside = true;
                for (Lit l : cubes[c]) inside &= rejected[i][l.var()] == (l.sign() ? l_False : l_True);
                covered[i] = inside;
                charge(cubes[c].size() / 8 + 1);
            }
            hit += covered[i];
        }
        seen_cubes = cubes.size();
        const long double projected = (long double)used * rejected.size() / std::max<size_t>(hit, 1);
        if (projected <= (long double)options.work) return true;
        return decline("cover too large: " + std::to_string(cubes.size()) + " cubes cover " + std::to_string(hit) +
                       " of " + std::to_string(rejected.size()) + " sampled assignments with no extension");
    }

    // A minimal subset of the literals of x with no extension; nullopt: x extends.
    std::optional<vector<Lit>> reject(const vector<Lit> &x) {
        if (extend.solve(x) != l_False) return std::nullopt;
        auto core = [&] {
            vector<Lit> ret;
            for (Lit l : extend.s.get_conflict()) ret.push_back(~l);
            std::sort(ret.begin(), ret.end());
            return ret;
        };
        vector<Lit> cube = core(), trial;
        for (size_t i = 0; i < cube.size();) {
            trial.clear();
            for (size_t j = 0; j < cube.size(); j++)
                if (j != i) trial.push_back(cube[j]);
            if (extend.solve(trial) == l_False) {
                // Literals before i were each needed with a superset of this core.
                const vector<Lit> smaller = core();
                size_t kept = 0;
                for (size_t j = 0; j < i; j++) kept += std::binary_search(smaller.begin(), smaller.end(), cube[j]);
                cube = smaller;
                i = kept;
            } else i++;
        }
        return cube;
    }

    Result run(SimplifiedCNF &cnf) {
        if (!gate()) return {};
        if (enumerated) {
            // Each visible assignment was decided by a SAT call.
            mpz_class all = 1;
            all <<= show.size();
            write_cert({}, all_rejected);
            detail += " | " + std::to_string(all_rejected.size()) + " without an extension";
            return {Result::Kind::counted, all - (unsigned long)all_rejected.size()};
        }
        verb_print(2, "[complement] " << detail << " | work " << used);
        SimplifiedCNF s(f.fg);
        if (!functions(s)) return {};
        verb_print(2, "[complement] every hidden variable has a function");
        if (!encode(s)) return {};
        verb_print(2, "[complement] functions encoded in " << miss.s.nVars() << " variables");
        s = SimplifiedCNF(f.fg);

        // The literals that every visible assignment with no extension has.
        vector<Lit> common;
        vector<char> fixed(f.nVars(), 0);
        vector<vector<Lit>> cubes;
        vector<Lit> x, clause, shared, both;
        bool empty = false;
        uint64_t lits = 0;
        while (!empty && miss.solve({}) == l_True) {
            x.clear();
            for (uint32_t v : show)
                if (!fixed[v]) x.emplace_back(v, miss.s.get_model()[v] == l_False);
            auto cube = reject(x);
            if (!cube) return decline("a function misses an extension"), Result{};
            if (cubes.empty()) {
                vector<Lit> rest;
                for (Lit l : *cube) {
                    if (miss.solve({~l}) == l_False) {
                        common.push_back(l);
                        fixed[l.var()] = 1;
                    } else rest.push_back(l);
                }
                for (Lit l : common) {
                    miss.s.add_clause({l});
                    extend.s.add_clause({l});
                }
                *cube = rest;
            }
            clause.clear();
            for (Lit l : *cube) clause.push_back(~l);
            empty = cube->empty();
            if (!empty) miss.s.add_clause(clause);
            lits += cube->size();
            cubes.push_back(std::move(*cube));
            // The counter has to read the cover.
            charge(lits / 64);
            if (cubes.size() == 1) shared = cubes[0];
            else {
                both.clear();
                std::set_intersection(shared.begin(), shared.end(), cubes.back().begin(), cubes.back().end(),
                                      std::back_inserter(both));
                shared.swap(both);
            }
            if (cubes.size() >= options.samples && (cubes.size() & (cubes.size() - 1)) == 0) {
                verb_print(2, "[complement] cubes " << cubes.size() << " common literals " << common.size()
                                                    << " shared so far " << shared.size() << " | work " << used);
                if (!affordable(cubes, fixed, shared)) return {};
            }
        }

        // Visible assignments: 2^n. Without an extension: those with `common`
        // and one of the cubes.
        const uint32_t n = show.size();
        mpz_class all = 1, in_common = 1;
        all <<= n;
        in_common <<= n - common.size();
        write_cert(common, cubes);
        detail += " | common literals " + std::to_string(common.size()) + " cubes " + std::to_string(cubes.size()) +
                  " literals " + std::to_string(lits) + " | calls " + std::to_string(extend.calls + miss.calls) +
                  " conflicts " + std::to_string(extend.s.get_sum_conflicts() + miss.s.get_sum_conflicts());
        if (cubes.empty()) return {Result::Kind::counted, all};
        if (empty) return {Result::Kind::counted, all - in_common};

        vector<uint32_t> renumber(f.nVars(), 0);
        uint32_t next = 0;
        for (uint32_t v : show)
            if (!fixed[v]) renumber[v] = next++;
        SimplifiedCNF out(f.fg);
        out.new_vars(next);
        for (const auto &cube : cubes) {
            clause.clear();
            for (Lit l : cube) clause.emplace_back(renumber[l.var()], !l.sign());
            out.add_clause(clause);
        }
        vector<uint32_t> every(next);
        for (uint32_t v = 0; v < next; v++) every[v] = v;
        out.set_sampl_vars(every);
        out.set_multiplier_weight(f.get_multiplier_weight());
        cnf = out;
        return {Result::Kind::replaced, all - in_common};
    }

    void write_cert(const vector<Lit> &common, const vector<vector<Lit>> &cubes) const {
        if (options.cert.empty()) return;
        {
            // The CNF after Arjun, which the cover is about.
            std::ofstream c(options.cert + ".cnf");
            c.exceptions(std::ios::failbit | std::ios::badbit);
            c << "p cnf " << f.nVars() << " " << f.get_clauses().size() << "\nc p show ";
            for (uint32_t v : f.get_sampl_vars()) c << v + 1 << " ";
            c << "0\n";
            for (const auto &cl : f.get_clauses()) {
                for (Lit l : cl) c << (l.sign() ? "-" : "") << l.var() + 1 << " ";
                c << "0\n";
            }
            c.close();
        }
        std::ofstream o(options.cert);
        o.exceptions(std::ios::failbit | std::ios::badbit);
        auto put = [&](const vector<Lit> &c) {
            for (Lit l : c) o << (l.sign() ? "-" : "") << l.var() + 1 << " ";
            o << "0\n";
        };
        o << "c count = multiplier * (2^|support| - #(assignments of the support with all 'common' literals and one "
             "of the cubes))\n";
        o << "multiplier " << *f.get_multiplier_weight() << "\n";
        o << "support ";
        for (uint32_t v : show) o << v + 1 << " ";
        o << "0\ncommon ";
        put(common);
        for (const auto &c : cubes) put(c);
        o.close();
    }
};

} // namespace

Result rewrite(SimplifiedCNF &cnf, const Options &options, const CounterConfiguration &conf) {
    // Redundant clauses follow from the others: the route reads only these.
    if (!options.work || cnf.get_weighted() || cnf.get_num_no_touch() || cnf.get_num_quant_blocks() ||
        cnf.get_sampl_vars().empty() || cnf.get_sampl_vars().size() >= cnf.nVars())
        return {};
    Route route(cnf, options, conf);
    Result result;
    try {
        result = route.run(cnf);
    } catch (const OutOfWork &) {
        route.detail += (route.detail.empty() ? "" : " | ") + std::string("work limit");
    }
    const bool done = result.kind != Result::Kind::declined;
    verb_print((done ? 1 : 2), "[complement] " << (result.kind == Result::Kind::counted    ? "counted "
                                                    : result.kind == Result::Kind::replaced ? "cover "
                                                                                            : "declined ")
                                                << route.detail << " | work " << route.used);
    return result;
}

} // namespace GanakInt::complement
