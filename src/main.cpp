/******************************************
Copyright (C) 2023 Authors of GANAK, see AUTHORS file

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
***********************************************/

#include <cryptominisat5/cryptominisat.h>
#include <cryptominisat5/dimacsparser.h>
#include <cryptominisat5/streambuffer.h>
#include <cryptominisat5/solvertypesmini.h>
#include <cstdlib>

#include "ganak.hpp"
#include "GitSHA1.hpp"
#include "common.hpp"
#include "utils/time_mem.hpp"

#include <cstdio>
#include <new>
#include <fstream>
#include <iostream>
#include <memory>
#include <vector>
#include <map>
#include <set>
#include <string>
#include <iomanip>
#include <gmpxx.h>
#include <mpfr.h>
#include <charconv>
#include <random>
#include <type_traits>
#include <arjun/arjun.h>
#include "src/utils/argparse.hpp"
#include "modes/mpoly.hpp"
#include "modes/mparity.hpp"
#include <approxmc/approxmc.h>
#include <treedecomp/treedecomp_version.hpp>
#include "utils/file_read_helper.hpp"
#include "proof/proof_write.hpp"
#include "proof/unicert.hpp"
#include "direct_count/root_count.hpp"
#include "modes/weight_scale.hpp"
#include "modes/mgauss.hpp"

using namespace GanakInt;
using std::setprecision;

#if defined(__GNUC__) && defined(__linux__)
#include <cfenv>
#endif

template<class T> static T parse_opt(const std::string& s) {
    if constexpr (std::is_same_v<T, std::string>) {
        return s;
    } else if constexpr (std::is_same_v<T, bool>) {
        return parse_opt<int>(s) != 0;
    } else if constexpr (std::is_floating_point_v<T>) {
        size_t pos = 0;
        double val;
        try { val = std::stod(s, &pos); }
        catch (const std::exception&) { throw std::invalid_argument("not a number: " + s); }
        if (pos != s.size()) throw std::invalid_argument("trailing characters in number: " + s);
        return val;
    } else if constexpr (std::is_integral_v<T>) {
        T val{};
        auto [ptr, ec] = std::from_chars(s.data(), s.data() + s.size(), val);
        if (ec == std::errc::result_out_of_range) throw std::invalid_argument("integer out of range: " + s);
        if (ec != std::errc{}) throw std::invalid_argument("not an integer: " + s);
        if (ptr != s.data() + s.size()) throw std::invalid_argument("trailing characters in integer: " + s);
        return val;
    } else {
        static_assert(sizeof(T) == 0, "parse_opt: unsupported option type");
    }
}

template<class T> static T parse_named(const char* name, const std::string& s) {
    try { return parse_opt<T>(s); }
    catch (const std::invalid_argument& e) { throw std::invalid_argument(std::string(name) + ": " + e.what()); }
}

using std::string;
using std::vector;
argparse::ArgumentParser program = argparse::ArgumentParser("ganak",
        GANAK::get_version_sha1(),
        argparse::default_arguments::help);

template<typename T>
void add_arg(const char* name, T& var, const char* hhelp) {
    program.add_argument(name)
        .action([&var, name](const std::string& a) { var = parse_named<T>(name, a); })
        .default_value(var)
        .help(hhelp);
}
template<typename T>
void add_arg2(const char* name1, const char* name2, T& var, const char* hhelp) {
    program.add_argument(name1, name2)
        .action([&var, name2](const std::string& a) { var = parse_named<T>(name2, a); })
        .default_value(var)
        .help(hhelp);
}

CounterConfiguration conf;
int arjun_verb = 1;
int do_arjun = 1;
int do_weight_scale = 1;
int arjun_gates = 1;
int arjun_extend_max_confl = 30000;
int do_pre_backbone = 0;
int64_t pre_backbone_max_confl = 20000;
int do_probe_based = 1;
int arjun_simp_level = 2;
int arjun_backw_maxc = 20000;
uint32_t arjun_skip_dup_min_vars = 0;
ArjunNS::Arjun::ElimToFileConf etof_conf;
ArjunNS::SimpConf simp_conf;
string debug_arjun_cnf;
int compile_check_thorough = 0;
string certify_fname;
bool certify_count = false; // --certify without a circuit
bool certify_197 = false; // count 2 (independent direct-route checker)
std::unique_ptr<UniCert> unicert;
std::unique_ptr<RouteCert> route_cert;  // of unicert, for the direct routes
std::unique_ptr<RouteCert> route_cert_input;  // after Arjun, for a route that counts the input
int unicert_strict = 0;
uint32_t unicert_nvars = 0;  // the variables of the problem that the certificate starts from
bool uncertified = false;  // --unicert, but a direct route counted without a proof
int arjun_oracle_find_bins = 6;
double arjun_cms_glob_mult = -1.0;
int arjun_cms_abs_budget = 1;
int arjun_cms_sweep = 0;
string arjun_cms_oracle_dump;

// Arjun's master branch lacks the oracle dump API available on develop.
template<class T>
concept HasOracleDump = requires(T& a) { a.set_cms_oracle_dump(arjun_cms_oracle_dump); };

static void configure_oracle_dump(auto& arjun) {
  if constexpr (HasOracleDump<decltype(arjun)>)
    arjun.set_cms_oracle_dump(arjun_cms_oracle_dump);
}

int do_puura = 1;
bool disconnected_allowed = false;
uint32_t arjun_further_min_cutoff = 10;
int arjun_extend_ccnr = 0;
int poly_nvars = -1;
int prime_field = -1;
int strip_opt_indep = 0;
root::Options direct;
uint32_t shuffle_vars_seed = 0;
FG fg = nullptr;

// threads
int num_threads = 1;
int bits_jobs = 10;
int debug_threads = 0;

// mode
int mode = 0;
int mpfr_precision = 128;

string print_version()
{
    std::stringstream ss;
    ss << "c o Ganak SHA1: " << GANAK::get_version_sha1() << endl;
    ss << "c o Arjun SHA1: " << ArjunNS::Arjun::get_version_sha1() << endl;
    ss << "c o SBVA SHA1: " << ArjunNS::Arjun::get_sbva_version_sha1() << endl;
    ss << "c o CMS SHA1: " << CMSat::SATSolver::get_version_sha1() << endl;
    ss << "c o CaDiCaL SHA1: " << CMSat::SATSolver::get_cadical_version_sha1() << endl;
    ss << "c o CadiBack SHA1: " << CMSat::SATSolver::get_cadiback_version_sha1() << endl;
    ss << "c o ApproxMC SHA1: " << ApproxMC::AppMC::get_version_sha1() << endl;
    ss << "c o TreeDecomp SHA1: " << TWD::get_version_sha1() << endl;
    ss << "c o KaHyPar SHA1: " << GANAK::get_kahypar_version_sha1() << endl;
    ss << "c o BuDDy: " << (GANAK::buddy_enabled() ? "enabled" : "not compiled in") << endl;
    ss << ArjunNS::Arjun::get_thanks_info("c o ") << endl;
    ss << CMSat::SATSolver::get_thanks_info("c o ") << endl;
    ss << "c o Using Graph library by Tuukka Korhonen and Matti Jarvisalo" << endl;
    ss << "c o Using Flowcutter by Ben Strasser" << endl;
    ss << "c o Using dynamic blocked clause elimination by Lagniez, Marquis and Biere, SAT'24" << endl;
    ss << "c o Using vivification by Piette, Hamadi and Sais, ECAI'08" << endl;
    ss << "c o Ganak compilation env " << GANAK::get_compilation_env() << endl;
    return ss.str();
}

void add_ganak_options()
{
    etof_conf.cover_drop_mticks = 10000;
    etof_conf.cover_drop_max_cubes = 1000000;
    std::ostringstream my_delta;
    my_delta << setprecision(8) << conf.delta;

    add_arg2("-v", "--verb", conf.verb, "Verbosity");
    add_arg2("-s", "--seed", conf.seed, "Seed");
    program.add_argument("-v", "--version")
        .action([&](const auto&) {cout << print_version(); exit(EXIT_SUCCESS);})
        .flag()
        .help("Print version and exit");
    add_arg("--mode", mode , R"delimiter(0=integer counting,
1=weighted counting over the rationals,
2=complex rational numbers,
3=multivariate polynomials over the rational field,
4=parity counting,
5=counting over a prime field (see --prime),
6=mpfr floating point complex numbers (see --mpfrprec),
7=mpfr floating point real numbers (see --mpfrprec),
13=multivariate Laurent polynomials over the rational field (see --npolyvars)
)delimiter");
    add_arg("--prime", prime_field, "Prime for prime field counting");
    add_arg("--npolyvars", poly_nvars, "Number of variables in the polynomial field");
    add_arg("--delta", conf.delta, "Delta");
    add_arg("--appmct", conf.appmc_timeout, "after K seconds");
    add_arg("--epsilon", conf.appmc_epsilon, "AppMC epsilon");
    add_arg("--prob", conf.do_probabilistic_hashing, "Use probabilistic hashing. When set to 0, we are not running in probabilistic mode, but in deterministic mode, i.e. delta is 0 in Ganak mode (not in case we switch to ApproxMC mode via --appmct)");
    program.add_argument("--fast")
        .action([&](const auto&) {
          arjun_cms_glob_mult = 0.1;
          simp_conf.oracle_mult = 0.1;
          arjun_backw_maxc = 50;
        })
        .flag()
        .help("Optimize for quick/easy instances (<5 mins)");

    // d-DNNF compilation
    add_arg("--compilecheck", conf.compile_check, "With --compile, check every node of the circuit as it is written (decomposable, deterministic, smooth if unprojected, and counting what was counted for its level), and abort at the first wrong one");
    add_arg("--compilestates", conf.compile_states, "With --compile, compile residual components of at most 62 independent vars from a clause-frontier sweep of at most this many states per variable. 0 = off");
    add_arg("--compileframe", conf.compile_frame, "With --compile, start a new node frame after this many bytes of node records (a test knob: small frames exercise the frame index)");
    program.add_argument("--uncompressed")
        .action([&](const auto&) { conf.compile_uncompressed = true; })
        .flag()
        .help("With --compile, write the circuit without zstd compression, so that the checker in lean/ can read it");
    add_arg("--compilecheckthorough", compile_check_thorough, "With --compile, also check by SAT calls that Arjun's definitions extend every model of the CNF the circuit is compiled from to a model of the input, and that the vars the circuit branches on outside the projection are defined by it");
    add_arg("--prover", direct.prover, "For --certify without --compile: use only this one of sat (CryptoMiniSat, if there is no solution), blocks, domains, labels, placement, circuit, control, parity, inputs, join, relations, solutions (few of them), pr197 (count 2)");
    add_arg("--certify", certify_fname, "Write a proof to this file. With --compile: a Lean-checkable circuit proof. Without --compile, needs --arjun 0: of the count, if a direct counter can prove it. With --prover pr197 (no --arjun 0 needed): a count 2 proof for the supported integer/rational direct routes, checked by scripts/certify197.py, not by lean/ (scripts/count-proof-v2.md). If the route cannot prove its count this is an error");
    add_arg("--unicert", conf.unicert_fname, "Write one certificate of the count to this file, also for what Arjun did, for the generic checker in https://github.com/chris-ai1/model-counting-proof-language. Only for unweighted counting. The search is as with --compile");
    add_arg("--unicertwidth", direct.tables.width, "With --unicert: a direct route proves its count by tables if no table needs more than this many variables. The checker computes 2^width numbers for such a table. 0 = no such proofs");
    add_arg("--unicertcells", direct.tables.cells, "With --unicert: and if all tables of such a proof together have at most this many numbers");
    add_arg("--unicertsteps", direct.diagrams.steps, "With --unicert: without a proof by tables, a direct route proves its count by decision diagrams, if the problem is one for the polarity counter and the certificate needs at most this many nodes and steps. 0 = no such proofs");
    add_arg("--unicerthorn", direct.diagrams.horn, "With --unicert, for measurements only: 1 = the proof of a count of the polarity counter uses the libraries horn and layers (one list of facts for all diagrams, and a count layer by layer), which have no proof yet, so the certificate proves nothing (check says ACCEPTED, not PROVEN)");
    add_arg("--unicertstrict", unicert_strict, "With --unicert: 1 = a direct route that cannot prove its count does not run, the search counts and writes the certificate. 0 = it runs, and if it counts, no certificate is written and the output says UNCERTIFIED");
    add_arg("--compile", conf.compile_fname, "Compile the search trace into a (Decision-)d-DNNF circuit and write it to this file (BDNNF binary format, see spec-bdnnf.md). Forces a clean single-threaded search (no restarts, exact cache, no vivify/BCE). Arjun only runs steps that keep every model, and never eliminates a projection var; the circuit is over the input's vars, with AIG (Skolem) definitions for the eliminated non-projection vars.");

    // Arjun options
    add_arg("--arjun", do_arjun, "Use arjun");
    add_arg("--weightscale", do_weight_scale, "Exact rational/complex weights: scale the two weights of each variable to coprime integers, divide the count once at the end");
    add_arg("--arjunverb", arjun_verb, "Arjun verb");
    add_arg("--arjungates", arjun_gates, "Use arjun's gate detection");
    add_arg("--arjunextend", etof_conf.do_extend_indep, "Extend the independent support with Arjun. An explicit setting overrides --skipdupminvars for extension");
    add_arg("--coverdrop", etof_conf.cover_drop_mticks, "After Puura, remove the clauses of non-sampling vars that every allowed sampling assignment can satisfy, checked by model covering (2QBF). Its budget in millions of SAT solver ticks, 0 = off");
    add_arg("--coverdropcubes", etof_conf.cover_drop_max_cubes, "With --coverdrop, also replace the clauses by at most this many clauses over the sampling vars that rule out the assignments with no model of them. 0 = only remove");
    add_arg("--coverdropw", etof_conf.cover_drop_weighted_as_x, "With --coverdrop, take the weighted defined vars as sampling ones, so that the parts with them can also be removed or replaced");
    add_arg("--coverdropminimsat", etof_conf.cover_drop_sat_minim, "With --coverdrop, shorten a refinement by SAT calls for a model of the same input whose existentials satisfy more clauses");
    add_arg("--coverdropsls", etof_conf.cover_drop_sls_flips, "With --coverdrop, shorten a refinement by local search before --coverdropminimsat: at most this many flips per round. 0 = off");
    add_arg("--coverdropslsstall", etof_conf.cover_drop_sls_stall, "--coverdropsls stops after this many flips that find no better model");
    add_arg("--coverdropminimcubes", etof_conf.cover_drop_minim_cubes, "With --coverdropcubes, shorten each kept cube by SAT calls");
    add_arg("--prebackbone", do_pre_backbone, "Perform backbone before other things");
    add_arg("--prebackbonemaxconfl", pre_backbone_max_confl, "Max conflicts for --prebackbone (-1 = unlimited)");
    add_arg("--puura", do_puura, "Run Puura");
    add_arg("--puurabackbone", simp_conf.do_backbone_puura, "Perform backbone in Puura");
    add_arg("--puurabackbonemaxconfl", simp_conf.backbone_max_confl, "Max conflicts for backbone in Puura (-1 = unlimited)");
    add_arg("--puurabackbonelucky", conf.backbone_lucky, "CaDiCaL's lucky phases in cadiback's backbone in Puura");
    add_arg("--puuraautarky", etof_conf.do_autarky, "Do autarky in Puura");
    add_arg("--arjuniter1", simp_conf.iter1, "Arjun's iter1");
    add_arg("--arjuniter2", simp_conf.iter2, "Arjun's iter2");
    add_arg("--arjunprobe", do_probe_based, "Probe based arjun");
    add_arg("--arjunsimplev", arjun_simp_level, "Arjun simp level");
    add_arg("--arjunbackwmaxc", arjun_backw_maxc, "Arjun backw max confl");
    add_arg("--skipdupminvars", arjun_skip_dup_min_vars, "Skip Arjun support minimization and automatic extension at or above this variable count in modes 0 and 1 with 1 to 256 projected variables (0 = off)");
    add_arg("--arjunoraclefindbins", arjun_oracle_find_bins, "Arjun's oracle should find bins or not");
    add_arg("--arjunoraclemult", simp_conf.oracle_mult, "Multiplier for Arjun's oracle timeout when it is called from Puura");
    add_arg("--arjunoraclemult2", simp_conf.oracle_mult_pass2, "Extra multiplier for Arjun's oracle timeout in Puura's second pass (after cover-drop)");
    add_arg("--puuraoraclevivif", simp_conf.oracle_vivify, "Run Puura's main oracle vivification pass");
    add_arg("--puuraoraclesparsify", simp_conf.oracle_sparsify, "Run Puura's main oracle sparsification pass");
    add_arg("--puurabve", simp_conf.do_bve, "Run BVE in Puura");
    add_arg("--bveresolvmaxsz", simp_conf.bve_too_large_resolvent, "Puura BVE max resolvent size in literals. -1 == no limit");
    add_arg("--bveresolvmaxsz2", simp_conf.bve_too_large_resolvent2, "Like --bveresolvmaxsz, for the 2nd elim pass");
    add_arg("--xorgatemaxsize", simp_conf.xor_gate_find_maxsize, "Max clause size for XOR-gate finding");
    add_arg("--bvegrowiter1", simp_conf.bve_grow_iter1, "Puura BVE growth allowance iter1");
    add_arg("--iter2grow", simp_conf.bve_grow_iter2, "Puura BVE growth allowance iter2");
    add_arg("--iter2growlarge", simp_conf.bve_grow_iter2_large, "If >= 0: used instead of --iter2grow when more than --iter2growlargevars vars are left before iter2");
    add_arg("--iter2growlargevars", simp_conf.bve_grow_iter2_large_vars, "Vars-left threshold for --iter2growlarge");
    add_arg("--bveocclim", simp_conf.bve_occ_cutoff, "BVE: refuse a var whose more frequent polarity occurs more than this often (CaDiCaL's elimocclim). 0 = no such limit");
    add_arg("--bvetieminocc", simp_conf.bve_tie_min_occ, "BVE: among equal-size clauses, take first the one whose rarest var occurs the least. 0 = order them by clause ID");
    add_arg("--bveclsmaxsz", simp_conf.bve_cls_max_size, "BVE: refuse a var that occurs in a clause longer than this. 0 = no limit");
    add_arg("--distillremlevel", simp_conf.distill_rem_level, "Clause removal during Puura's distillation. 0 = never, 1 = only on a real conflict, 2 = also when a literal is positively implied. Levels below 2 keep gate clauses that BVE needs to recover definitions");
    add_arg("--extraoracle", simp_conf.oracle_extra, "Extra oracle at the end of puura");
    add_arg("--resolvsub", simp_conf.do_subs_with_resolvent_clauses, "Sets relevant CMS option: subsume other clauses with resolvent clauses");
    add_arg("--arjunoraclegetlearnt", simp_conf.oracle_vivify_get_learnts, "Arjun's oracle should get learnts");
    add_arg("--arjundebugcnf", debug_arjun_cnf, "Write debug arjun CNF into this file. With --compile: the CNF the circuit is compiled from, over the input's vars");
    add_arg("--arjuncmsmult", arjun_cms_glob_mult,  "Pass this multiplier to CMSat through Arjun");
    add_arg("--arjuncmsabsbudget", arjun_cms_abs_budget, "CMSat inside Arjun: absolute intree/distill budgets instead of search-relative ones");
    add_arg("--arjuncmssweep", arjun_cms_sweep, "CMSat inside Arjun: SAT sweeping (occ-sweep)");
    if constexpr (HasOracleDump<ArjunNS::Arjun>)
      add_arg("--arjunoracledump", arjun_cms_oracle_dump, "CMSat inside Arjun: write the CNF of every oracle-vivif/oracle-sparsify call to PREFIX-<n>-<token>.cnf, replayable with cryptominisat5 --oraclerun");
    add_arg("--arjunsamplcutoff", arjun_further_min_cutoff,  "Only perform further arjun-based minimization in case the minimized indep support is larger or equal to this");
    add_arg("--arjunextendccnr", arjun_extend_ccnr,  "Filter extend of ccnr gates via CCNR mems, in the millions");
    add_arg("--arjunweakenlim", simp_conf.weaken_limit,  "Arjun's weaken limitation");

    // TD options
    add_arg("--hc", conf.do_hyper, "Hypergraph nested dissection branching score (KaHyPar). 0 = off, 2 = when the TD does not guide branching (or did not run), 4 = also on top of a guiding TD");
    add_arg("--hcw", conf.hc_weight, "Weight of the hyper-cut score (in place of the TD weight)");
    add_arg("--hcconf", conf.hc_conf, "KaHyPar preset: 0 = quality, 1 = fast");
    add_arg("--hcdepth", conf.hc_max_depth, "Max nested dissection depth");
    add_arg("--hcmincls", conf.hc_min_cls, "Don't bisect parts with fewer clauses than this");
    add_arg("--hcimb", conf.hc_imbalance, "KaHyPar imbalance of each bisection");
    add_arg("--hcnonindw", conf.hc_nonind_w, "Hyperedge weight of vars that are not branched on (--hcdual 0)");
    add_arg("--hcflatpct", conf.hc_flat_pct, "Top cut >= this % of the hyperedges: HC does not guide branching. 0 = off");
    add_arg("--hcdump", conf.hc_dump_fname, "Write the toplevel hypergraph in hMetis format to this file");
    add_arg("--hcdual", conf.hc_dual, "Hypergraph model: 0 = vertex = clause, net = var; 1 = vertex = var, net = clause");
    add_arg("--hcpins", conf.hc_pin_budget, "Total pins handed to KaHyPar, over all bisections");
    add_arg("--hcsq", conf.hc_sq_budget, "Total sum of squared hyperedge sizes handed to KaHyPar, over all bisections");
    add_arg("--hcmaxnet", conf.hc_max_net, "Vars in more clauses than this go into the separator without partitioning; with --hcdual 1, longer clauses are left out");
    add_arg("--td", conf.do_td, "Run TD decompose");
    add_arg("--tdmaxw", conf.td_maxweight, "TD max weight");
    add_arg("--tdminw", conf.td_minweight, "TD min weight");
    add_arg("--tddiv", conf.td_divider, "TD divider");
    add_arg("--tdexpmult", conf.td_exp_mult, "TD exponential multiplier");
    add_arg("--tditers", conf.td_iters, "TD flowcutter iterations (restarts)");
    add_arg("--tdsteps", conf.td_steps, "TD flowcutter number of steps at most");
    add_arg("--tdbandpct", conf.td_band_pct, "TD: a candidate up to this % wider than the narrowest TD seen can still win, by splitting better");
    add_arg("--tdflatpct", conf.td_flat_pct, "TD: if the TD's width is at least this % of the graph's nodes, the graph is too dense for the TD to say anything, and it does not guide the branching. 0 = off");
    add_arg("--tdsepwpct", conf.td_sep_weight_pct, "TD: within one level of the TD, prefer vars that do more separating work (small adhesion in front of a large subtree). In % of one TD level. 0 = off");
    add_arg("--tdsplitwpct", conf.td_split_weight_pct, "TD: scale the TD branching weight by how well the TD splits the graph, by up to this %. 0 = off");
    add_arg("--tddensepct", conf.td_dense_pct, "TD: the split only decides when the width is over this % of the graph's nodes, below it the width alone does. 100 = never");
    add_arg("--tdcontract", conf.do_td_contract, "TD contract over opt indep set");
    add_arg("--tdlimit", conf.td_limit, "If TD is over this, reduce weight to 0.1");
    add_arg("--tdoptindep", conf.do_td_use_opt_indep, "Use opt indep for TD computation");
    add_arg("--tdmaxdensity", conf.td_max_density, "Max density for TD computation");
    add_arg("--tdmaxedges", conf.td_max_edges, "Max primal graph edges for TD computation");
    add_arg("--tdmaxedgeratio", conf.td_max_edge_var_ratio, "Max edge to var ratio for TD computation");
    add_arg("--tduseadj", conf.td_do_use_adj, "TD should use adjacency matrix for computing TD scores");
    add_arg("--tdreadfile", conf.td_read_file, "Read TD scores from this file");
    add_arg("--tdvis", conf.td_visualize_dot_file, "Visualize the TD into this file in DOT format");
    add_arg("--tddumpcnf", conf.td_dump_cnf_file, "Dump the CNF used to build the primal graph for TD computation, one DIMACS file per component: FILE.0, FILE.1, ...");

    // Clause DB options
    add_arg("--rdbclstarget", conf.rdb_cls_target, "RDB clauses target size (added to this are LBD 3 or lower)");
    add_arg("--rdbeveryn", conf.reduce_db_everyN, "Reduce the clause DB every N conflicts");
    add_arg("--rdbkeepused", conf.rdb_keep_used, "RDB keeps clauses that are used");
    add_arg("--consolidateeveryn", conf.consolidate_every_n, "Consolidate memory after every N learnt clause");
    add_arg("--lbd", conf.base_lbd_cutoff, "Initial LBD cutoff");
    add_arg("--updatelbdcutoff", conf.do_update_lbd_cutoff, "Update lbd cutoff");

    // Decision options
    add_arg("--polar", conf.polar_type, "0=standard_polarity, 1=polar cache, 2=false, 3=true");
    add_arg("--decide", conf.decide, "ignore or not ignore TD");
    add_arg("--initact", conf.do_init_activity_scores, "Init activity scores to var freq");
    add_arg("--vsadsadjust", conf.vsads_readjust_every, "VSADS ajust activity every N");
    add_arg("--actscorediv", conf.act_score_divisor, "Activity score divisor");
    add_arg("--freqscorediv", conf.freq_score_divisor, "Component frequency score divisor");

    // Cache options
    add_arg("--cache", conf.do_use_cache, "Use (i.e. store and retrieve) cache");
    add_arg("--maxcache", conf.maximum_cache_size_MB, "Max cache size in MB, can be a fraction");
    add_arg("--cachetime", conf.cache_time_update, "2 = set to mid-point");
    add_arg("--lru", conf.lru_eviction, "Cache eviction: 2 = LRU, where an entry lives longer the more work its count took and the more hits it had, 1 = LRU (evict oldest), 0 = reverse-LRU (evict newest)");

    // Bounded table counters
    add_arg("--frontierstates", conf.frontier_states, "Count residual components of at most 62 independent vars with bounded table methods (word table, bucket elimination, clause-frontier sweep); the max states or table entries per step. 0 = off");
    add_arg("--frontierminvars", conf.frontier_min_vars, "Smallest residual component (in vars) that --frontierstates tries to count");
    add_arg("--frontierbucket", conf.frontier_bucket, "Try bucket elimination on residual components of at least 20 vars, or more than 64 clauses");
    add_arg("--frontierfieldstates", conf.frontier_field_states, "Weighted counting: the --frontierstates budget of the table counters, which then recount in the field. 0 = weighted comps are never counted by them");
    add_arg("--frontiercostmargin", conf.frontier_cost_margin, "Weighted counting: a cost model sends a comp to the table counters only if they measured this many times cheaper than branching for its size");
    add_arg("--groupedsweep", conf.grouped_sweep, "Count the whole input, and residuals with more than 64 clauses, by a table sweep over groups of clauses with equal scope, or over selector blocks. 0 = off");

    add_arg("--bce", conf.do_bce, "Dynamic blocked clause elimination on non-indep vars during search");
    add_arg("--bceocclim", conf.bce_occ_lim, "BCE: skip a literal as blocking literal if |occ(l)|*|occ(~l)| is above this");
    add_arg("--bcecandlim", conf.bce_cand_lim, "BCE: stop setting up blocking literals once this many resolution candidates are stored");
    // BuDDy options
    add_arg("--buddy", conf.do_buddy, "Count small components with BuDDy BDDs, weighted too (needs cmake -DBUDDY=ON)");
    add_arg("--buddymaxcls", conf.buddy_max_cls, "BuDDy: max long clauses in a component");
    add_arg("--buddymaxnodes", conf.buddy_max_nodes, "BuDDy: max live BDD nodes; above it, give up and branch");
    add_arg("--buddymaxwork", conf.buddy_max_work, "BuDDy: give a comp up after this many op cache misses (0 = never)");
    add_arg("--buddyorder", conf.buddy_order, "BuDDy: 0 = var id order, clauses as found; 1 = var id order, clauses bottom-up; 2 = min-degree order, clauses bottom-up; 3 = gravity order (vars at their clauses' mean position) from var id order, clauses bottom-up; 4 = the gravity or a greedy small-frontier order, whichever scores better, clauses bottom-up");
    add_arg("--buddygravityiters", conf.buddy_gravity_iters, "BuDDy: max gravity order iterations (--buddyorder 3 and 4)");
    add_arg("--buddyorderminvars", conf.buddy_order_min_vars, "BuDDy: --buddyorder 4 tries the greedy order only on comps of at least this many vars");
    add_arg("--buddycache", conf.buddy_cache, "BuDDy: operator cache entries (every GC clears it)");
    add_arg("--buddyglobal", conf.buddy_global, "BuDDy: one level per var for the whole run (shared nodes and cache across comps) instead of renumbering each comp: 0 = off, 1 = var id order, 2 = the gravity order over the whole formula");
    add_arg("--buddymaxcut", conf.buddy_max_cut, "BuDDy: skip comps whose var order has a wider cut (vars above a cut sharing a clause with one below)");
    add_arg("--buddycostmodel", conf.buddy_cost_model, "BuDDy: per comp size, measure the cost of BuDDy and of branching (in work units), and use the cheaper");
    add_arg("--buddyexplorecost", conf.buddy_explore_cost, "BuDDy: explore the cost model's loser only so often that it costs at most this many per mille of the bucket's work (0: every 256th pick)");
    add_arg("--buddyquant", conf.buddy_quant, "BuDDy: quantify each non-indep var away right after the last clause it is in");
    add_arg("--buddybackoff", conf.buddy_backoff, "BuDDy: after a give-up, skip exponentially many attempts on comps of that size bucket");

    // Shrinking options
    add_arg("--shrink", conf.do_shrink, "Block-wise secondary UIP shrinking (CaDiCaL-style)");
    add_arg("--bumpreason", conf.do_bump_reason, "Bump reason clause literals during conflict analysis (CaDiCaL-style)");

    // Vivif options -- inprocessing during Ganak
    add_arg("--vivif", conf.do_vivify, "Vivify clauses");
    add_arg("--vivifsubs", conf.vivif_subs, "Vivification: delete the clause if a clause of the derivation subsumes it (a red subsumer of an irred clause becomes irred)");
    add_arg("--vivifevery", conf.vivif_every, "Vivify every N conflicts");
    add_arg("--vivifmult", conf.vivif_mult, "How much to multiply timeout for vivif");
    add_arg("--vivifoutern", conf.vivif_outer_every_n, "How many restarts between outer vivif");
    add_arg("--totusedcutoffvivif", conf.tot_used_cutoff_vivif, "Total used vivif cutoff");

    // SBVA options
    add_arg("--sbvasteps", etof_conf.num_sbva_steps, "SBVA steps. 0 = no SBVA");
    add_arg("--sbvaclcut", etof_conf.sbva_cls_cutoff, "SBVA cls cutoff");
    add_arg("--sbvalitcut", etof_conf.sbva_lits_cutoff, "SBVA lits cutoff");
    add_arg("--sbvabreak", etof_conf.sbva_tiebreak, "1 = sbva");
    add_arg("--sbvamaxnewvars", etof_conf.sbva_max_new_vars, "Max number of new variables SBVA may add. 0 = no limit");

    // SAT solver options
    add_arg("--satrst", conf.do_sat_restart, "Inside SAT solver, perform restarts");
    add_arg("--satrstmult", conf.sat_restart_mult, "SAT restart multiplier");
    add_arg("--satpolarcache", conf.do_sat_polar_cache, "Inside SAT solver, use polarity cache");
    add_arg("--satvsids", conf.do_sat_vsids, "Inside SAT solver, use VSIDS, not VSADS");

    // Opt independent set options
    add_arg("--allindep", etof_conf.all_indep, "All variables can be made part of the indepedent support. Indep support is given ONLY to help the solver.");
    add_arg("--arjunextendmaxconfl", arjun_extend_max_confl, "Max number of conflicts per extend operation in Arjun");
    add_arg("--stripoptindep", strip_opt_indep, "Strip optional indep support");
    add_arg("--normalizework", direct.normalize_work, "Work limit for a temporary normalized CNF before direct counting, 0 = off");
    add_arg("--viewwork", direct.view_work, "Total work the direct counters may spend on the normalized CNF before they return to the input");
    add_arg("--composework", direct.compose_work, "Deterministic allowance for dense remapping, component reuse and clause cuts, 0 = off");
    add_arg("--labelwork", direct.limits.labels, "Work limit for interchangeable labels and signed exclusion matrices, 0 = off");
    add_arg("--comparisonwork", direct.comparison_work, "Work limit for signed comparison classes read from the whole input, 0 = off");
    add_arg("--controlwork", direct.limits.control, "Work limit for guarded counting, 0 = off");
    add_arg("--conditionwork", direct.condition_work, "Work per control route for choices, shared guards, prefixes and residual diagrams, 0 = off");
    add_arg("--elimwork", direct.limits.elimination, "Work limit for stand-alone factor elimination and circuit support joins, 0 = off");
    add_arg("--relationwork", direct.limits.relations, "Work limit for verified label sets and symmetry counting, 0 = off");
    add_arg("--pricedwork", direct.priced_work, "Work limit for exact rational and complex weighted factors, 0 = off");
    add_arg("--simpelimquick", direct.simplified_quick, "Part of --simpelimwork for the greedy elimination order alone; over it, the order of a tree decomposition is tried as well");
    add_arg("--simpelimfirst", direct.simplified_first, "An elimination after Arjun estimated above this many units waits until the counter has had a head start of as many of its own work units (about a CPU cycle each)");
    add_arg("--simpelimhead", direct.simplified_head, "Cap of that head start. 0 = the elimination always goes first");
    add_arg("--simpelimwork", direct.simplified_work, "Work limit for exact elimination on the formula after Arjun (modes 0, 1, 2), about 1 ns per unit, 0 = off; also off with --pricedwork 0 (--circuitwork 0 in mode 0)");
    add_arg("--affinepricework", direct.affine_price_work, "Integer work for weighted parity elimination, 0 = off");
    add_arg("--pricedslicework", direct.priced_slice_work, "Additional work for slices and Walsh transforms of weighted factors, 0 = off");
    add_arg("--tensorwork", direct.tensor_work, "Work limit for integer tensor contraction after weighted factors, 0 = off");
    add_arg("--finitework", direct.limits.finite, "Work budget for counting a recognized finite-domain input (graph coloring, CSP over small domains) directly, in deterministic units of about 10 ns, 0 = off. Over budget: fall back to normal counting");
    add_arg("--witnesswork", direct.witness_work, "Work limit for compiling projected witnesses and sweeping visible inputs (mode 0), 0 = off");
    add_arg("--exclusionwork", direct.exclusion_work, "Work limit for positive clauses over pairwise exclusions within --groupedsweep, 0 = off");
    add_arg("--coveragework", direct.limits.coverage, "Work limit for guarded blocks and clause separators within --groupedsweep, 0 = off");
    add_arg("--polaritywork", direct.polarity_work, "Deterministic work limit for the first, short attempt at projected counting of hidden variables that clauses force one way only, as in encodings of pseudo-Boolean constraints (mode 0, or mode 1 with positive visible prices), 0 = off. Over the limit: normal counting");
    add_arg("--polarityjoinwork", direct.polarity_join_work, "Maximum predicted polynomial join work on the short polarity attempt, 0 = only the remaining budget. Above this, keep the remaining budget for the sweep. The long attempt is unaffected");
    add_arg("--polaritylaterwork", direct.polarity_later_work, "Work limit for the long attempt of the same counter, made if the search passes --polaritydec decisions without finishing. Over the limit: the search starts again, without the decision limit. At or below --polaritywork: no long attempt");
    add_arg("--polaritydec", direct.polarity_decisions, "Decisions of the search before the long attempt of the polarity counter, 0 = no long attempt");
    add_arg("--thresholdwork", direct.threshold_work, "Deterministic work limit for projected counting through a small set of threshold outputs (modes 0 and 1), 0 = off. Over the limit: fall back to normal counting");
    add_arg("--projcspwork", direct.projected_csp_work, "Work limit for counting a projected formula that decodes as a constraint problem over small finite domains, by search over the domains (modes 0 and 1), 0 = off. Over the limit: fall back to normal counting");
    add_arg("--hammingwork", direct.hamming_work, "Deterministic work limit for counting a certified Hamming domain of projected inputs (modes 0 and 1), 0 = off. Over the limit: fall back to normal counting");
    add_arg("--guarded", direct.guarded, "Count projections with guarded SAT witnesses or certified schedules, and ordinary schedules with unique extensions (0 = off)");
    add_arg("--guardedreverse", direct.guarded_reverse, "Reverse operand search and schedule order in guarded counting");
    add_arg("--projectwork", direct.project_work, "Work limit for enumerating up to 8192 projected models before Arjun (modes 0 and 1, at most 128 shown variables), 0 = off");
    add_arg("--circuitwork", direct.limits.circuit, "Shared deterministic work budget for unweighted parity, circuit and projected constraints, 0 = off. Over budget, fall back to normal counting");
    add_arg("--placementcnt", direct.placement, "If the whole (unweighted, unprojected) input CNF is a labeled exact cover (Sudoku, Latin square, ...), count by branching on whole placements of a label");
    add_arg("--placementbudget", direct.placement_budget, "Work budget of the placement counter, in placement comparisons. Over budget: fall back to normal counting");
    add_arg("--placementdomain", direct.placement_max_domain, "Maximum placements per label in the placement counter. More: fall back to normal counting");
    add_arg("--shufflevars", shuffle_vars_seed, "After Arjun, randomly renumber vars (within the no-touch/indep/opt-indep/rest blocks) and shuffle clause order, with this seed. The count is unchanged: measures how much solve time depends on presentation. 0 = off");

    // Analyze candidates options
    add_arg("--analyzecand", conf.analyze_cand_update, "Update analyze candidates if more than N vars are still undecided from opt indep set");

    // Restart options
    add_arg("--rstfirst", conf.first_restart, "Run restarts");
    add_arg("--restart", conf.do_restart, "Run restarts");
    add_arg("--rstmintw", conf.rst_min_tw, "No restarts if the TD width is below this");
    add_arg("--satguide", conf.sat_guide, "Check with the SAT search that a branch has a model before counting it. 0 = off, 1 = when it pays, 2 = always");
    add_arg("--satguidewin", conf.guard_window, "--satguide 1: counting decisions per measuring window");
    add_arg("--satguidepct", conf.guard_on_pct, "--satguide 1: the check goes on when at least this % of a window's counting decisions were made in branches later found UNSAT");
    add_arg("--satguideunsat", conf.guard_unsat_pct, "--satguide 1: the check goes off when fewer than this % of the finished checks of an on phase found no model");
    add_arg("--satguidemincalls", conf.guard_min_calls, "--satguide 1: ... once the on phase has made this many checks");
    add_arg("--satguideconfl", conf.guard_confl, "Conflict budget of one such check");
    add_arg("--rstsatconfl", conf.rst_sat_confl, "Conflict budget of the SAT call that checks the trail extends to a model before a restart");
    add_arg("--bjdefer", conf.bj_defer, "A backjump keeps the finished comps of the level it jumps to, and they are only dropped if that level's branch turns out UNSAT");
    add_arg("--rsttype", conf.restart_type, "Check count at every step");
    add_arg("--rstcheckcnt", conf.do_cube_check_count, "Check the count of each cube. 1 = use ganak itself without restart. 2 = use CMS one-by-one counting");
    add_arg("--rstreadjust", conf.do_readjust_for_restart, "Readjust params for restart");
    add_arg("--maxrst", conf.max_num_rst, "Max number of restarts");
    add_arg("--maxcubesperrst", conf.max_num_cubes_per_restart,  "Max number of cubes per restart");
    add_arg("--extendcubes", conf.do_extend_cubes,  "Extend cubes");
    add_arg("--cuberesolve", conf.do_cube_resolve, "Resolution-merge cubes that differ in exactly one blocking literal");
    add_arg("--cubeflp", conf.do_cube_flp, "Failed-literal probing to remove forced blocking literals from cubes");
    add_arg("--smallcubedisable", conf.do_small_cube_disable, "Disable cubes beyond max-num-cubes-per-restart (sorted by LBD)");
    add_arg("--tdwrstdecay", conf.td_weight_restart_decay, "Multiply td_weight by this after each restart (1.0=no decay, 0.5=halve)");

    // Multi-threading options
    add_arg("--threads", num_threads, "Number of threads to use. -1 = all available cores");
    add_arg("--bitsjobs", bits_jobs, "Number of variables to multi-thread on (8 = 256 jobs)");
    add_arg("--debugthreads", debug_threads, "Debug threads -- use thread system, even though only one thread is allowed");
    program.add_argument("inputfile").nargs(argparse::nargs_pattern::optional).help("input CNF, standard input if not given");

    // Minor options
    add_arg("--mpfrprec", mpfr_precision, "MPFR precision in bits");
}

void parse_supported_options(int argc, char** argv) {
    add_ganak_options();
    try {
        program.parse_args(argc, argv);
        if (program.is_used("--help")) {
            cout << "Flexible Weighted Model Counter" << endl << endl
            << "ganak [options] inputfile" << endl;
            cout << program << endl;
            exit(EXIT_SUCCESS);
        }
    }
    catch (const std::exception& err) {
        std::string msg = err.what();
        if (msg == "Duplicate argument") {
            std::map<std::string, int> seen;
            for (int i = 1; i < argc; i++)
                if (argv[i][0] == '-') seen[argv[i]]++;
            for (auto& [k, v] : seen)
                if (v > 1) msg += ": " + k;
        }
        if (const string old = "Maximum number of positional arguments exceeded, failed to parse "; msg.starts_with(old))
            msg = "only one CNF can be given, there is also " + msg.substr(old.size());
        std::cerr << "ERROR: " << msg << std::endl;
        exit(EXIT_FAILURE);
    }
    if (unicert_strict && conf.unicert_fname.empty()) {
      cerr << "ERROR: --unicertstrict needs --unicert" << endl;
      exit(EXIT_FAILURE);
    }
    if (!conf.unicert_fname.empty()) {
      const char* why = !conf.compile_fname.empty() ? "cannot be used with --compile" : !certify_fname.empty() ? "cannot be used with --certify"
        : mode != 0 ? "is only for unweighted counting, --mode 0" : conf.compile_states > 0 ? "cannot be used with --compilestates" : nullptr;
      if (why) {
        cerr << "ERROR: --unicert " << why << endl;
        exit(EXIT_FAILURE);
      }
    }
    if (conf.compiling()) {
      // d-DNNF needs a single clean DPLL tree: no restarts, exact cache, no
      // no clause rewriting (vivify), original var
      // numbering (Arjun/Puura off), one thread. SAT oracle stays on; it
      // witnesses synthesized vars on projected inputs and never fires otherwise.
      conf.do_restart = 0;
      conf.bj_defer = 0;
      conf.do_probabilistic_hashing = 0;
      conf.do_vivify = 0;
      // BCE removes clauses: a SAT witness could violate one
      conf.do_bce = 0;
      if (shuffle_vars_seed) {
        cout << "c o [compile] --shufflevars is ignored with --compile" << endl;
        shuffle_vars_seed = 0;
      }
      num_threads = 1;
      if (conf.verb && !conf.compile_fname.empty()) cout << "c o [compile] d-DNNF compilation mode -> " << conf.compile_fname << endl;
    }
    // Count 2 (scripts/certify197.py, not the Lean checker) only on request:
    // --certify keeps its meaning for every other --prover. No preprocessing
    // in the count-2 path.
    certify_197 = !certify_fname.empty() && conf.compile_fname.empty() && direct.prover == "pr197";
    if (!certify_fname.empty() && do_arjun && conf.compile_fname.empty() && !certify_197) {
      cerr << "ERROR: the selected Lean count prover needs --arjun 0" << endl;
      exit(EXIT_FAILURE);
    }
    if (conf.compile_uncompressed && conf.compile_fname.empty()) {
      cerr << "ERROR: --uncompressed needs --compile" << endl;
      exit(EXIT_FAILURE);
    }
    if (!direct.prover.empty() && (certify_fname.empty() || !conf.compile_fname.empty())) {
      cerr << "ERROR: --prover needs --certify, without --compile" << endl;
      exit(EXIT_FAILURE);
    }
    certify_count = !certify_fname.empty() && conf.compile_fname.empty();
    if (!certify_count) conf.certify_fname = certify_fname;
    if (bits_jobs < 0 || bits_jobs > 20) {
      cerr << "ERROR: bitsjobs must be between 0 and 20, inclusive" << endl;
      exit(EXIT_FAILURE);
    }
    // dropped: 1 (only when the TD did not run; 2 does that and more), 3 (in place of the TD)
    if (!(conf.maximum_cache_size_MB >= 0 && conf.maximum_cache_size_MB <= 1e9)) {
      cerr << "ERROR: --maxcache must be between 0 and 1e9 MB" << endl;
      exit(EXIT_FAILURE);
    }
    if (conf.do_hyper != 0 && conf.do_hyper != 2 && conf.do_hyper != 4) {
      cerr << "ERROR: --hc must be 0, 2 or 4" << endl;
      exit(EXIT_FAILURE);
    }
    if (conf.hc_imbalance <= 0) {
      cerr << "ERROR: --hcimb must be larger than 0" << endl;
      exit(EXIT_FAILURE);
    }
    if (num_threads < -1) {
      cerr << "ERROR: number of threads must not be less than -1" << endl;
      exit(EXIT_FAILURE);
    }
    if (num_threads > 1024) {
      cerr << "ERROR: number of threads must not be more than 1024" << endl;
      exit(EXIT_FAILURE);
    }
    if (num_threads == 0) {
      cerr << "ERROR: number of threads must not be 0" << endl;
      exit(EXIT_FAILURE);
    }
    if (debug_threads > 0 && num_threads > 1) {
      cerr << "ERROR: threads cannot be debugged when num_threads is more than 1" << endl;
      exit(EXIT_FAILURE);
    }
    if (mpfr_precision > 256) {
      cerr << "ERROR: mpfr precision must not be more than 256 bits" << endl;
      exit(EXIT_FAILURE);
    }
    if (mpfr_precision < 2) {
      cerr << "ERROR: mpfr precision must be at least 2 bits" << endl;
      exit(EXIT_FAILURE);
    }
}

void print_vars(vector<uint32_t> vars) {
  std::sort(vars.begin(), vars.end());
  for(const auto& v: vars) cout << v+1 << " ";
}

// Ganak expects no-touch vars, then indep, then opt-indep, then the rest: permute within each
static void shuffle_vars(ArjunNS::SimplifiedCNF& cnf, uint32_t seed) {
  std::mt19937 rnd(seed);
  const uint32_t nv = cnf.nVars();
  std::vector<int> cls(nv, 3);
  for(const auto& v: cnf.get_opt_sampl_vars()) cls[v] = 2;
  for(const auto& v: cnf.get_sampl_vars()) cls[v] = 1;
  for(const auto& v: cnf.get_no_touch_cur()) cls[v] = 0;
  std::vector<uint32_t> map_here_to_there(nv);
  for(int c = 0; c <= 3; c++) {
    std::vector<uint32_t> vs;
    for(uint32_t v = 0; v < nv; v++) if (cls[v] == c) vs.push_back(v);
    auto to = vs;
    if (c != 0) std::shuffle(to.begin(), to.end(), rnd);
    for(size_t i = 0; i < vs.size(); i++) map_here_to_there[vs[i]] = to[i];
  }
  cnf.renumber_vars(map_here_to_there, nv);
  auto irred = cnf.get_clauses();
  auto red = cnf.get_red_clauses();
  std::shuffle(irred.begin(), irred.end(), rnd);
  std::shuffle(red.begin(), red.end(), rnd);
  cnf.set_all_clauses(std::move(irred), std::move(red));
  verb_print(1, "[shuffle] renumbered " << nv << " vars and shuffled clauses, seed " << seed);
}

// A projection is already a support for its own assignments. Minimizing it
// and extending it can each duplicate the entire formula before SAT budgets
// take effect. Keep Puura's simplification and weight accounting in place.
static bool skip_support_search(const ArjunNS::SimplifiedCNF& cnf) {
  const auto& show = cnf.get_sampl_vars();
  // Arjun's backward support minimization exits the program whenever an
  // optshow line differs from show, in every mode. Keep the given support,
  // and with it any prices on optshow variables. Same test as Arjun's.
  if (cnf.get_opt_sampl_vars_set() && cnf.get_opt_sampl_vars() != show) return true;
  return arjun_skip_dup_min_vars && cnf.nVars() >= arjun_skip_dup_min_vars &&
         (mode == 0 || mode == 1) && !etof_conf.all_indep &&
         !show.empty() && show.size() <= 256 && show.size() < cnf.nVars() &&
         show == cnf.get_opt_sampl_vars() && !cnf.get_num_no_touch() &&
         !cnf.get_num_quant_blocks() && cnf.get_red_clauses().empty();
}

void run_arjun(ArjunNS::SimplifiedCNF& cnf) {
  double const my_time = cpu_time();
  uint64_t lits_before = 0;
  for(const auto& cl: cnf.get_clauses()) lits_before += cl.size();
  ArjunNS::Arjun arjun;
  ArjunNS::Arjun::InterpConf iconf;
  if (conf.verb == 0) arjun_verb = 0;
  arjun.set_verb(arjun_verb);
  arjun.set_or_gate_based(arjun_gates);
  arjun.set_xor_gates_based(arjun_gates);
  arjun.set_ite_gate_based(arjun_gates);
  arjun.set_irreg_gate_based(arjun_gates);
  arjun.set_extend_max_confl(arjun_extend_max_confl);
  arjun.set_probe_based(do_probe_based);
  arjun.set_simp(arjun_simp_level);
  arjun.set_backw_max_confl(arjun_backw_maxc);
  arjun.set_oracle_find_bins(arjun_oracle_find_bins);
  arjun.set_cms_glob_mult(arjun_cms_glob_mult);
  arjun.set_cms_abs_budget(arjun_cms_abs_budget);
  arjun.set_cms_sweep(arjun_cms_sweep);
  configure_oracle_dump(arjun);
  if (do_pre_backbone) arjun.standalone_backbone(cnf, pre_backbone_max_confl);
  auto elim = etof_conf;
  if (skip_support_search(cnf)) {
    if (!program.is_used("--arjunextend")) elim.do_extend_indep = false;
    verb_print(1, "[arjun] keeping projection of " << cnf.get_sampl_vars().size()
                  << " out of " << cnf.nVars() << " variables");
  } else {
    arjun.standalone_minimize_indep(cnf, iconf, elim.all_indep);
  }
  arjun.set_extend_ccnr(arjun_extend_ccnr);
  if (cnf.get_sampl_vars().size() >= arjun_further_min_cutoff && do_puura) {
    simp_conf.backbone_lucky = conf.backbone_lucky;
    arjun.standalone_elim_to_file(cnf, elim, simp_conf, iconf);
  } else {
    disconnected_allowed = true;
    verb_print(1, "WARNING. Not performing puura.  "
        << "Number of sampling variables: " << cnf.get_sampl_vars().size()
        << " vs " << arjun_further_min_cutoff
        << " and  --puura is: " << do_puura
        << " components may be disconnected, which will interfere with proper TD weight calculation");
    cnf.renumber_sampling_vars_for_ganak();
  }
  // Preprocessing that hands the counter a much bigger formula is a bug
  uint64_t lits_after = 0;
  for(const auto& cl: cnf.get_clauses()) lits_after += cl.size();
  assert(lits_after <= 10 * lits_before + 100000);
  (void)lits_before; (void)lits_after;
  verb_print(1, "Arjun T: " << (cpu_time()-my_time));
}

string arjun_proof_fname() { return (unicert ? conf.unicert_fname : conf.certify_fname) + ".arjun"; }

// Compile-safe simplification: only steps whose effect on the models Arjun
// records (need_aig) and that never take an input projection var out. No
// independent-support minimisation, SBVA or cover drop. Extension is safe: it
// only lets ganak branch on vars defined by the projection, which splits the
// projected models disjointly.
void run_arjun_compile(ArjunNS::Arjun& arjun, ArjunNS::SimplifiedCNF& cnf) {
  double const my_time = cpu_time();
  ArjunNS::Arjun::InterpConf iconf;
  if (conf.verb == 0) arjun_verb = 0;
  arjun.set_verb(arjun_verb);
  arjun.set_or_gate_based(arjun_gates);
  arjun.set_xor_gates_based(arjun_gates);
  arjun.set_ite_gate_based(arjun_gates);
  arjun.set_irreg_gate_based(arjun_gates);
  arjun.set_extend_max_confl(arjun_extend_max_confl);
  arjun.set_extend_ccnr(arjun_extend_ccnr);
  cnf.set_orig_clauses(cnf.get_clauses());
  cnf.set_orig_sampl_vars(cnf.get_sampl_vars());
  // Arjun's definitions need a satisfiable input
  bool sat = true;
  {
    CMSat::SATSolver solver;
    solver.set_verbosity(0);
    solver.new_vars(cnf.nVars());
    for (const auto& cl : cnf.get_clauses()) solver.add_clause(cl);
    sat = solver.solve() != CMSat::l_False;
  }
  if (do_pre_backbone && sat) arjun.standalone_backbone(cnf, pre_backbone_max_confl);
  if (do_puura && sat) {
    if (conf.certifying()) arjun.set_certify_log(arjun_proof_fname());
    auto sc = simp_conf;
    sc.keep_empty_sampl = true;
    cnf = arjun.standalone_get_simplified_cnf(cnf, sc);
    if (etof_conf.do_autarky) arjun.standalone_autarky(cnf);
    if (etof_conf.do_extend_indep && cnf.get_opt_sampl_vars().size() != cnf.nVars())
      arjun.standalone_extend_sampl_set(cnf, iconf);
  }
  cnf.renumber_sampling_vars_for_ganak();
  disconnected_allowed = true;
  verb_print(1, "[compile] Arjun T: " << (cpu_time() - my_time));
}

// Proof that Arjun kept the projected models: arjun is the one that simplified cnf. The clauses of its output are then the CNF for the proof of the circuit.
ArjunNS::Arjun::Certified certify_arjun(ArjunNS::Arjun& arjun, ArjunNS::SimplifiedCNF& cnf, const vector<vector<int>>& in_file) {
  vector<vector<CMSat::Lit>> input;
  for (const auto& cl : in_file) {
    input.emplace_back();
    for (const int l : cl) input.back().emplace_back((uint32_t)std::abs(l) - 1, l < 0);
  }
  ArjunNS::Arjun::Certified r;
  std::string err;
  const string fname = arjun_proof_fname();
  ArjunNS::Arjun::UniCert part;
  if (unicert) {
    part.out = unicert->file();
    part.for_search = true;
  }
  if (!arjun.standalone_certify(cnf, input, false, fname, err, &r, unicert ? &part : nullptr)) {
    cerr << "ERROR: --" << (unicert ? "unicert" : "certify") << ": Arjun's output cannot be proved: " << err << endl;
    exit(EXIT_FAILURE);
  }
  conf.lrat_num_input = (int64_t)r.cls.size();
  if (unicert) unicert->start({part.next, part.problem, part.reduced, part.determined, part.shown, part.determines, conf.lrat_num_input});
  else verb_print(1, "[certify] wrote " << fname << size_of_file(fname));
  SLOW_DEBUG_DO(conf.lrat_inputs = r.cls);
  conf.lrat_input_ids.clear();
  vector<vector<CMSat::Lit>> kept;
  vector<char> from_cnf(r.cls.size(), 0);
  for (size_t i = 0; i < r.places.size(); i++) {
    if (r.places[i] == ArjunNS::Arjun::Certified::gone) continue;
    kept.push_back(cnf.get_clauses()[i]);
    conf.lrat_input_ids.push_back((int64_t)r.places[i] + 1);
    from_cnf[r.places[i]] = 1;
  }
  if (kept.size() < r.places.size()) cnf.set_all_clauses(std::move(kept), {});
  for (size_t i = 0; i < r.cls.size(); i++) {
    const auto& cl = r.cls[i];
    if (from_cnf[i]) continue;
    if (cl.size() == 1) conf.lrat_unit_ids[cl[0]] = (int64_t)i + 1;
    else conf.lrat_equiv_ids[cl.at(1)] = (int64_t)i + 1;  // {-first, other}, then {first, -other}
  }
  return r;
}

// As set_compile_map(), with the classes and definitions of the proof
void set_compile_map(const ArjunNS::Arjun::Certified& c, const uint32_t onv) {
  conf.compile_nvars = onv;
  conf.compile_lit_map = c.classes;
  vector<char> seen(onv + 1, 0);
  for (const auto& ls : c.classes) for (const int l : ls) seen[std::abs(l)] = 1;
  auto ref_of = [&](const int l) {
    const uint32_t v = std::abs(l);
    return 2 * (uint64_t)(v <= onv ? v : v == onv + 1 ? 0 : v - 1) + (l < 0);
  };
  for (const auto& [a, b] : c.def_nodes) conf.compile_def_nodes.emplace_back(ref_of(a), ref_of(b));
  for (const auto& [v, l] : c.defs) {
    conf.compile_defs.emplace_back((uint32_t)v, ref_of(l));
    seen[v] = 1;
  }
  for (const auto& [l, _] : conf.lrat_unit_ids) {
    conf.compile_root_units.push_back(l);
    seen[std::abs(l)] = 1;
  }
  std::sort(conf.compile_root_units.begin(), conf.compile_root_units.end());
  for (uint32_t v = 1; v <= onv; v++) if (!seen[v]) conf.compile_root_free.push_back((int)v);
}

// The circuit is given over the input's vars: map each internal var to the
// input literals equivalent to it, and give the input vars Arjun took out of
// the CNF as root units (constants), extra equivalent literals, AIG
// definitions, or root free vars (unconstrained).
void set_compile_map(const ArjunNS::SimplifiedCNF& cnf, const bool with_arjun) {
  const uint32_t onv = with_arjun ? cnf.get_orig_num_vars() : cnf.nVars();
  conf.compile_nvars = onv;
  auto& m = conf.compile_lit_map;
  m.assign(cnf.nVars(), {});
  auto vis = [](uint32_t v, bool neg) { return neg ? -(int)(v + 1) : (int)(v + 1); };
  std::vector<char> in_cnf(std::max<size_t>(onv, cnf.get_orig_num_vars()), 0);
  for (const auto& [nv, ols] : cnf.get_new_to_orig_var_list()) {
    if (nv >= cnf.nVars()) continue;
    for (const auto& ol : ols) {
      release_assert(ol.var() < in_cnf.size());
      m[nv].push_back(vis(ol.var(), ol.sign()));
      in_cnf[ol.var()] = 1;
    }
  }
  if (!with_arjun) {
    for (uint32_t v = 0; v < cnf.nVars(); v++) if (m[v].empty()) m[v].push_back((int)v + 1);
    return;
  }
  std::map<uint32_t, uint32_t> new_of_orig;
  for (const auto& [o, nl] : cnf.get_orig_to_new_var())
    if (nl != CMSat::lit_Undef) new_of_orig[o] = nl.var();
  std::map<const ArjunNS::AIG*, uint64_t> node_ref;
  auto& nodes = conf.compile_def_nodes;
  // Iterative post-order: deep AIGs would blow the stack.
  auto ref_of = [&](const ArjunNS::aig_lit& root) -> uint64_t {
    std::vector<std::pair<const ArjunNS::aig_lit*, bool>> st{{&root, false}};
    auto plain = [&](const ArjunNS::aig_lit& a) -> uint64_t {
      if (a->type == ArjunNS::AIGT::t_const) return 0;
      if (a->type == ArjunNS::AIGT::t_lit) return 2 * (uint64_t)(a->var + 1);
      return node_ref.at(a.get());
    };
    while (!st.empty()) {
      auto [a, expanded] = st.back();
      if ((*a)->type != ArjunNS::AIGT::t_and || node_ref.count(a->get())) { st.pop_back(); continue; }
      if (!expanded) {
        st.back().second = true;
        st.push_back({&(*a)->l, false});
        st.push_back({&(*a)->r, false});
        continue;
      }
      st.pop_back();
      const uint64_t l = plain((*a)->l) ^ ((*a)->l.neg ? 1 : 0);
      const uint64_t r = plain((*a)->r) ^ ((*a)->r.neg ? 1 : 0);
      node_ref[a->get()] = 2 * ((uint64_t)onv + 1 + nodes.size());
      nodes.emplace_back(l, r);
    }
    return plain(root) ^ (root.neg ? 1 : 0);
  };
  for (uint32_t o = 0; o < onv; o++) {
    if (in_cnf[o]) continue;
    const auto& d = cnf.get_def(o);
    if (d == nullptr) { conf.compile_root_free.push_back((int)o + 1); continue; }
    if (d->type == ArjunNS::AIGT::t_const) {
      conf.compile_root_units.push_back(vis(o, d.neg));
      continue;
    }
    if (d->type == ArjunNS::AIGT::t_lit && in_cnf[d->var] && new_of_orig.count(d->var)) {
      // o = x ^ neg, and x is (or is equivalent to) an internal var
      const uint32_t nv = new_of_orig[d->var];
      for (int l : std::vector<int>(m[nv])) {
        if (std::abs(l) != (int)d->var + 1) continue;
        const bool x_neg = l < 0;
        m[nv].push_back(vis(o, x_neg != d.neg));
        break;
      }
      in_cnf[o] = 1;
      continue;
    }
    conf.compile_defs.emplace_back(o + 1, ref_of(d));
  }
}

// Proof checkers number the clauses by their place in the file, but add_clause() drops tautologies
struct CertifiedCNF : ArjunNS::SimplifiedCNF {
  using SimplifiedCNF::SimplifiedCNF;
  vector<vector<int>> in_file;

  void add_clause(const vector<CMSat::Lit>& cl) {
    vector<int> lits;
    for (const auto& l : cl) lits.push_back(l.sign() ? -(int)l.var() - 1 : (int)l.var() + 1);
    in_file.push_back(lits);
    conf.lrat_num_input++;
    SLOW_DEBUG_DO(conf.lrat_inputs.push_back(lits));
    const size_t before = get_clauses().size();
    SimplifiedCNF::add_clause(cl);
    if (get_clauses().size() > before) conf.lrat_input_ids.push_back(conf.lrat_num_input);
  }
};

// --certify without --compile. The proof is written only when it is complete.
mpz_class write_count_proof(const ArjunNS::SimplifiedCNF& cnf, vector<vector<int>> in_file) {
  auto fail = [&](const string& m) {
    cerr << "ERROR: --certify without --compile: " << m << endl;
    exit(EXIT_FAILURE);
  };
  const GanakInt::circuit::Formula f{cnf.nVars(), std::move(in_file)};
  direct.temp_file = certify_fname + ".sat.tmp";
  GanakInt::circuit::Projection visible(f.n + 1);
  for (const auto& v : cnf.get_sampl_vars()) visible[v + 1] = 1;
  const bool projected = cnf.get_sampl_vars().size() < f.n;
  const auto proof = root::prove(f, projected ? &visible : nullptr, direct, conf);
  if (!proof) fail("no direct counter can prove the count of this CNF, use --compile");
  std::ofstream out(certify_fname, std::ios::binary);
  out << proof->text;
  out.close();
  if (!out) {
    std::remove(certify_fname.c_str());
    fail("cannot write " + certify_fname);
  }
  verb_print(1, "[certify] wrote " << certify_fname << size_of_file(certify_fname));
  return proof->count;
}

// The CNF the circuit is compiled from, over the input's vars: the simplified
// clauses with one input lit per internal lit, the input lits equivalent to
// each internal var, and the root units. Every model of the circuit satisfies it.
vector<vector<int>> compile_cnf_clauses(const ArjunNS::SimplifiedCNF& cnf) {
  const auto& m = conf.compile_lit_map;
  auto in_lit = [&](const CMSat::Lit l) {
    release_assert(l.var() < m.size() && !m[l.var()].empty());
    return l.sign() ? -m[l.var()][0] : m[l.var()][0];
  };
  vector<vector<int>> r;
  for (const auto& cl : cnf.get_clauses()) {
    vector<int> c;
    for (const auto& l : cl) c.push_back(in_lit(l));
    r.push_back(std::move(c));
  }
  for (const auto& ls : m)
    for (size_t i = 1; i < ls.size(); i++) {
      r.push_back({-ls[0], ls[i]});
      r.push_back({ls[0], -ls[i]});
    }
  for (int u : conf.compile_root_units) r.push_back({u});
  return r;
}

void write_compile_cnf(const string& fname, const vector<vector<int>>& cls) {
  std::ofstream f(fname);
  f << "p cnf " << conf.compile_nvars << " " << cls.size() << "\n";
  if (conf.compile_projected) {
    f << "c p show ";
    for (uint32_t v : conf.compile_proj) f << v << " ";
    f << "0\n";
  }
  for (const auto& cl : cls) {
    for (int l : cl) f << l << " ";
    f << "0\n";
  }
  if (!f) {
    cerr << "ERROR: cannot write " << fname << endl;
    exit(EXIT_FAILURE);
  }
}

// Input vars outside the projection that ganak branches on: Arjun's extension
// (or the input's 'c p optshow'), each claimed to be a function of the projection.
vector<uint32_t> compile_proj_defined(const ArjunNS::SimplifiedCNF& cnf) {
  const std::set<uint32_t> proj(conf.compile_proj.begin(), conf.compile_proj.end());
  const std::set<uint32_t> sampl(cnf.get_sampl_vars().begin(), cnf.get_sampl_vars().end());
  std::set<uint32_t> r;
  for (const auto& v : cnf.get_opt_sampl_vars()) {
    if (sampl.count(v)) continue;
    for (int l : conf.compile_lit_map[v])
      if (!proj.count((uint32_t)std::abs(l))) r.insert((uint32_t)std::abs(l));
  }
  return {r.begin(), r.end()};
}

// --compilecheckthorough: what --compilecheck cannot see. With F' the CNF the
// circuit is compiled from and F the input, F' and the definitions must imply
// every clause of F with a defined var (the others: bdnnf verify --cnf F checks
// them against the circuit), and each projection-defined var must be defined
// by the projection in F' (Padoa: two models of F' agreeing on it agree on the var).
void run_compile_check_thorough(const vector<vector<CMSat::Lit>>& orig, const vector<vector<int>>& fp,
                            const vector<uint32_t>& pdef) {
  const double t = cpu_time();
  auto fail = [](const string& msg) {
    cerr << "*** d-DNNF THOROUGH CHECK FAILED: " << msg << endl;
    std::abort();
  };
  const uint32_t onv = conf.compile_nvars;
  const auto& nodes = conf.compile_def_nodes;
  CMSat::SATSolver s;
  s.set_verbosity(0);
  // thousands of tiny incremental calls: inprocessing at each would dominate
  s.set_no_simplify();
  s.set_no_simplify_at_startup();
  s.set_no_equivalent_lit_replacement();
  const uint32_t tv = onv + (uint32_t)nodes.size();  // TRUE
  s.new_vars(tv + 1);
  s.add_clause({CMSat::Lit(tv, false)});
  auto lit = [](int x) { return CMSat::Lit((uint32_t)std::abs(x) - 1, x < 0); };
  auto aref = [&](uint64_t r) {
    const uint64_t k = r >> 1;
    // var k is solver var k-1, and so is AND node k-onv-1, after the input vars
    const CMSat::Lit l = k == 0 ? CMSat::Lit(tv, false) : CMSat::Lit((uint32_t)(k - 1), false);
    return (r & 1) ? ~l : l;
  };
  for (size_t j = 0; j < nodes.size(); j++) {
    const CMSat::Lit n(onv + (uint32_t)j, false), a = aref(nodes[j].first), b = aref(nodes[j].second);
    s.add_clause({~n, a});
    s.add_clause({~n, b});
    s.add_clause({n, ~a, ~b});
  }
  for (const auto& [v, r] : conf.compile_defs) {
    const CMSat::Lit x((uint32_t)v - 1, false), y = aref(r);
    s.add_clause({~x, y});
    s.add_clause({x, ~y});
  }
  vector<CMSat::Lit> c;
  for (const auto& cl : fp) {
    c.clear();
    for (int l : cl) c.push_back(lit(l));
    s.add_clause(c);
  }
  if (s.solve() == CMSat::l_False) {
    verb_print(1, "[compile] thorough check: the compiled CNF is UNSAT T: " << (cpu_time() - t));
    return;
  }
  vector<char> defined(onv + 1, 0);
  for (const auto& [v, r] : conf.compile_defs) defined[v] = 1;
  // A solve() costs about the formula's size, so first refute the clause's
  // negation by propagation alone, which settles most of them.
  uint64_t checked = 0, solved = 0;
  vector<CMSat::Lit> implied;
  for (const auto& cl : orig) {
    bool has_def = false;
    for (const auto& l : cl) has_def |= l.var() < onv && defined[l.var() + 1];
    if (!has_def) continue;
    checked++;
    c.clear();
    for (const auto& l : cl) c.push_back(~l);
    if (!s.implied_by(c, implied)) continue;
    solved++;
    s.set_no_confl_needed();
    if (s.solve(&c) == CMSat::l_True) {
      string m;
      for (const auto& l : cl) m += std::to_string(l.sign() ? -(int)l.var() - 1 : (int)l.var() + 1) + " ";
      fail("input clause " + m + "0 is not implied by the compiled CNF and the definitions");
    }
  }
  const double t_cls = cpu_time() - t;
  if (!pdef.empty()) {
    const std::set<uint32_t> proj(conf.compile_proj.begin(), conf.compile_proj.end());
    vector<uint32_t> copy(onv + 1, 0);
    for (uint32_t v = 1; v <= onv; v++) {
      if (proj.count(v)) { copy[v] = v - 1; continue; }
      copy[v] = s.nVars();
      s.new_var();
    }
    for (const auto& cl : fp) {
      c.clear();
      for (int l : cl) c.push_back(CMSat::Lit(copy[(uint32_t)std::abs(l)], l < 0));
      s.add_clause(c);
    }
    for (uint32_t y : pdef)
      for (bool neg : {false, true}) {
        c = {CMSat::Lit(y - 1, neg), CMSat::Lit(copy[y], !neg)};
        s.set_no_confl_needed();
        if (s.solve(&c) == CMSat::l_True)
          fail("var " + std::to_string(y) + " is branched on as a function of the projection, but it is not one");
      }
  }
  verb_print(1, "[compile] thorough check: " << checked << " input clauses with a defined var ("
      << solved << " not by propagation) T: " << t_cls
      << ", " << pdef.size() << " projection-defined vars T: " << (cpu_time() - t - t_cls));
}

const char* mpfr_prec_name(const int prec) {
    if (prec <= 16) return "half float";
    if (prec <= 32) return "single float";
    if (prec <= 64) return "double float";
    if (prec <= 128) return "quadruple float";
    return "octuple float";
}

string print_mpq_as_scientific(const mpq_class& number) {
    mpf_class const mpf_value(number);
    std::ostringstream oss;
    oss << std::scientific << setprecision(8) << mpf_value;
    return oss.str();
}

void print_log(const mpfr_t& cnt, string extra = "") {
    mpfr_t log10_val;
    mpfr_init2(log10_val, 256);
    mpfr_set(log10_val, cnt, MPFR_RNDN);
    if (mpfr_sgn(log10_val) < 0) {
      cout << "c s neglog10-estimate" << extra << " ";
      mpfr_neg(log10_val, log10_val, MPFR_RNDN);
    } else {
      cout << "c s log10-estimate" << extra << " ";
    }
    mpfr_log10(log10_val, log10_val, MPFR_RNDN);

    char* tmp = nullptr;
    mpfr_asprintf(&tmp, "%.8Re", log10_val);
    cout << tmp << endl;
    mpfr_free_str(tmp);
    mpfr_clear(log10_val);
}

void print_log(const mpz_class& cnt, string extra = "") {
    mpz_class abs_cnt = cnt;
    if (abs_cnt < 0) {
      cout << "c s neglog10-estimate" << extra << " ";
      abs_cnt *= -1;
    } else {
      cout << "c s log10-estimate" << extra << " ";
    }
    mpfr_t log10_val;
    mpfr_init2(log10_val, 256);
    mpfr_set_z(log10_val, abs_cnt.get_mpz_t(), MPFR_RNDN);
    mpfr_log10(log10_val, log10_val, MPFR_RNDN);

    char* tmp = nullptr;
    mpfr_asprintf(&tmp, "%.8Re", log10_val);
    cout << tmp << endl;
    mpfr_free_str(tmp);
    mpfr_clear(log10_val);
}

// compute collision probability, i.e. 2^(log2(lookups) + log2(elems) - 128)
// result must be initialized with mpfr_init2 before calling
void compute_collision_prob(mpfr_t result, const uint64_t lookups, uint64_t elems) {
    mpfr_t lookups2;
    mpfr_init2(lookups2, 256);
    mpfr_set_ui(lookups2, lookups, MPFR_RNDN);
    mpfr_log2(lookups2, lookups2, MPFR_RNDN);

    mpfr_t elems2;
    mpfr_init2(elems2, 256);
    mpfr_set_ui(elems2, elems, MPFR_RNDN);
    mpfr_log2(elems2, elems2, MPFR_RNDN);

    mpfr_t e;
    mpfr_init2(e, 256);
    mpfr_set_si(e, -128, MPFR_RNDN);
    mpfr_add(e, lookups2, e, MPFR_RNDN);
    mpfr_add(e, elems2, e, MPFR_RNDN);
    // e = log2(lookups) + log2(elems) - 128

    // Compute 2^e
    mpfr_exp2(result, e, MPFR_RNDN);

    // Clear temporary variables
    mpfr_clear(lookups2);
    mpfr_clear(elems2);
    mpfr_clear(e);
}

static bool complex_weights_are_integers(const ArjunNS::SimplifiedCNF& f) {
  for (const auto& entry : f.get_weights())
    for (const CMSat::Field* w : {entry.second.pos.get(), entry.second.neg.get()}) {
      const auto* c = dynamic_cast<const ArjunNS::FComplex*>(w);
      if (!c || c->real.get_den() != 1 || c->imag.get_den() != 1) return false;
    }
  return true;
}

// setup_ganak() for a counter over FGauss: converts the FComplex weights
struct GaussWeights {
  Ganak& counter;
  void new_vars(const uint32_t n) { counter.new_vars(n); }
  void set_indep_support(const std::set<uint32_t>& s) { counter.set_indep_support(s); }
  void set_optional_indep_support(const std::set<uint32_t>& s) { counter.set_optional_indep_support(s); }
  void set_lit_weight(const GanakInt::Lit l, const FF& w) {
    counter.set_lit_weight(l, std::make_unique<FGauss>(static_cast<const ArjunNS::FComplex&>(*w)));
  }
  auto add_irred_cl(const std::vector<GanakInt::Lit>& cl) { return counter.add_irred_cl(cl); }
  auto add_red_cl(const std::vector<GanakInt::Lit>& cl) { return counter.add_red_cl(cl); }
};

// A zero total may be due to cancellation or a zero price. For the
// general solver, retain a bounded copy before preprocessing changes the
// support. This check affects only the SAT status, never the count.
class ZeroStatus {
  using Rows = std::vector<std::vector<CMSat::Lit>>;
  const unsigned n;
  bool ambiguous = false;
  std::optional<Rows> rows;

public:
  explicit ZeroStatus(const ArjunNS::SimplifiedCNF& f) : n(f.nVars()) {
    if (mode != 1 && mode != 2) return;
    ambiguous = f.get_multiplier_weight()->is_zero();
    for (const auto& entry : f.get_weights()) {
      if (ambiguous) break;
      const auto& w = entry.second;
      const auto* a = dynamic_cast<const ArjunNS::FMpq*>(w.pos.get());
      const auto* b = dynamic_cast<const ArjunNS::FMpq*>(w.neg.get());
      // The simple sign test applies only to rational weights. A fixed
      // nonzero sign per variable rules out cancellation.
      ambiguous = !a || !b || sgn(a->val) * sgn(b->val) != 1;
    }
    if (!ambiguous || n > 100000 || f.get_clauses().size() > 300000 || f.get_num_quant_blocks()) return;
    size_t volume = 0;
    for (const auto& c : f.get_clauses())
      if ((volume += c.size()) > 1500000) return;
    try {
      rows.emplace(f.get_clauses());
    } catch (const std::bad_alloc&) {
      // The exact count remains available without the optional SAT check.
    }
  }

  const char* decide() const try {
    if (!ambiguous) return "UNSATISFIABLE";
    if (!rows) return "UNKNOWN";
    CMSat::SATSolver solver;
    solver.set_verbosity(0);
    solver.new_vars(n);
    for (const auto& c : *rows)
      if (!solver.add_clause(c)) return "UNSATISFIABLE";
    solver.set_max_confl(20000);
    const auto sat = solver.solve();
    if (sat == CMSat::l_True) return "SATISFIABLE";
    if (sat == CMSat::l_False) return "UNSATISFIABLE";
    return "UNKNOWN";
  } catch (const std::bad_alloc&) {
    return "UNKNOWN";
  }
};

static void print_count(const FF& cnt, const char* status, bool projected, double start_time,
                        const Ganak* counter = nullptr) {
    const bool approximate = counter && counter->get_is_approximate();
    if (conf.verb) cout << "c o Total time [Arjun+GANAK]: " << setprecision(2)
        << std::fixed << (cpu_time() - start_time) << endl;

    cout << "s " << status << endl;
    // --unicert: no checker can confirm this count
    if (uncertified) cout << "c s certificate none" << endl;
    if (mode == 0 || mode == 1 || mode == 2 || mode == 6 || mode == 7) {
      std::stringstream ss;
      ss << std::scientific << setprecision(40);
      const CMSat::Field* ptr = cnt.get();
      assert(ptr != nullptr);
      if (mode == 0) {
        // Integer numbers
        if (projected) cout << "c s type pmc" << endl;
        else cout << "c s type mc" << endl;
        const ArjunNS::FMpz* od = dynamic_cast<const ArjunNS::FMpz*>(ptr);
        print_log(od->val);
        ss << *od;
        if (approximate) {
          cout << "c s approx arb int "  << ss.str() << endl;
        } else {
          cout << "c s exact arb int "  << ss.str() << endl;
        }
      } else if (mode == 1) {
        // Rational numbers
        if (projected) cout << "c s type pwmc" << endl;
        else cout << "c s type wmc" << endl;
        const ArjunNS::FMpq* od = dynamic_cast<const ArjunNS::FMpq*>(ptr);
        mpfr_t r;
        mpfr_init2(r, 256);
        mpfr_set_q(r, od->val.get_mpq_t(), MPFR_RNDN);
        print_log(r);
        mpfr_clear(r);

        cout << "c o exact quadruple float "  << print_mpq_as_scientific(od->val) << endl;
        cout << "c s exact arb frac " << *cnt << endl;
      } else if (mode == 2) {
        // Complex rational numbers
        cout << "c s type amc-complex" << endl;
        const ArjunNS::FComplex* od = dynamic_cast<const ArjunNS::FComplex*>(ptr);
        mpfr_t r, i;
        mpfr_init2(r, 256);
        mpfr_set_q(r, od->real.get_mpq_t(), MPFR_RNDN);
        mpfr_init2(i, 256);
        mpfr_set_q(i, od->imag.get_mpq_t(), MPFR_RNDN);
        print_log(r, "-real");
        print_log(i, "-imag");
        mpfr_clear(r);
        mpfr_clear(i);

        cout << "c o exact quadruple float " << print_mpq_as_scientific(od->real) << " + "
          << print_mpq_as_scientific(od->imag) << "i" << endl;
        cout << "c s exact arb frac " << *cnt << endl;
      } else if (mode == 6) {
        // Complex MPF numbers
        cout << "c s type amc-complex" << endl;
        const ArjunNS::MPFComplex* od = dynamic_cast<const ArjunNS::MPFComplex*>(ptr);
        print_log(od->real, "-real");
        print_log(od->imag, "-imag");
        mpfr_printf("c s exact %s %.8Re + %.8Rei\n", mpfr_prec_name(mpfr_precision), od->real, od->imag);
      } else if (mode == 7) {
        // MPFR numbers
        if (projected) cout << "c s type pwmc" << endl;
        else cout << "c s type wmc" << endl;
        const ArjunNS::FMpfr* od = dynamic_cast<const ArjunNS::FMpfr*>(ptr);
        print_log(od->val);
        mpfr_printf("c s exact %s %.8Re\n", mpfr_prec_name(mpfr_precision), od->val);
      }
    } else if (mode == 3) {
      cout << "c s exact poly " << *cnt << endl;
    } else if (mode == 13) {
      cout << "c s exact laurent " << *cnt << endl;
    } else if (mode == 4) {
      cout << "c s exact parity " << *cnt << endl;
    } else if (mode == 5) {
      cout << "c s exact modprime " << *cnt << " mod " << prime_field << endl;
    }
    if (approximate) {
      cout << "c s pac guarantees epsilon: " << conf.appmc_epsilon << " delta: " << conf.delta << endl;
    } else if (!counter || !conf.do_probabilistic_hashing ||
               counter->get_num_cache_lookups() == 0 || counter->get_max_cache_elems() == 0) {
      cout << "c s pac guarantees epsilon: 0 delta: 0" << endl;
    } else {
      mpfr_t collision_prob;
      mpfr_init2(collision_prob, 256);
      compute_collision_prob(collision_prob, counter->get_num_cache_lookups(), counter->get_max_cache_elems());
      cout << "c s pac guarantees epsilon: 0" << " delta: ";
      char* tmp = nullptr;
      mpfr_asprintf(&tmp, "%.8Re", collision_prob);
      cout << tmp << endl;
      mpfr_free_str(tmp);
      mpfr_clear(collision_prob);
    }
}

bool same_output(const string& a, const string& b) {
  if (a.empty() || b.empty()) return false;
  std::error_code ec;
  if (std::filesystem::exists(a, ec) && !std::filesystem::is_regular_file(a, ec)) return false;  // e.g. /dev/null
  return bdnnf::same_file(a, b) || std::filesystem::weakly_canonical(std::filesystem::absolute(a, ec), ec) ==
         std::filesystem::weakly_canonical(std::filesystem::absolute(b, ec), ec);
}

// Before anything is written or parsed.
void check_files(const string& cnf) {
  auto fail = [](const string& m) {
    cerr << "ERROR: " << m << endl;
    exit(EXIT_FAILURE);
  };
  const vector<std::pair<string, string>> outs{
    {"--compile", conf.compile_fname}, {"--certify", certify_fname}, {"--unicert", conf.unicert_fname}, {"--arjundebugcnf", debug_arjun_cnf}};
  for (size_t i = 0; i < outs.size(); i++) {
    if (cnf != "-" && same_output(outs[i].second, cnf)) fail(outs[i].first + " would overwrite the input CNF");
    for (size_t j = 0; j < i; j++)
      if (same_output(outs[i].second, outs[j].second)) fail(outs[j].first + " and " + outs[i].first + " are the same file");
  }
  std::error_code ec;
  if (cnf == "-" || !std::filesystem::is_regular_file(cnf, ec)) return;  // a pipe can be read only once
  string start(8, 0);
  std::ifstream(cnf, std::ios::binary).read(start.data(), 8);
  if (start == string((const char*)bdnnf::MAGIC, 8)) fail(cnf + " is a circuit, not a CNF");
  if (start == ProofWriter::magic) fail(cnf + " is a proof, not a CNF");
}

// GMP aborts when an allocation fails, and its allocation functions must not
// throw (the GMP manual leaves that undefined). Report it like every other
// allocation failure instead of dumping core.
[[noreturn]] static void gmp_out_of_memory() {
  std::fputs("ERROR: Ganak ran out of memory.\n", stderr);
  std::_Exit(EXIT_FAILURE);
}
static void* gmp_alloc(size_t n) {
  void* p = std::malloc(n);
  if (p == nullptr && n != 0) gmp_out_of_memory();
  return p;
}
static void* gmp_realloc(void* p, size_t, size_t n) {
  void* q = std::realloc(p, n);
  if (q == nullptr && n != 0) gmp_out_of_memory();
  return q;
}
static void gmp_free(void* p, size_t) { std::free(p); }

// A direct route counted instead of the search. With --unicert, it has either written the proof of its count, or there
// is no certificate: the file does not exist, and the output says so.
static void route_counted() {
  if (!unicert) return;
  if (route_cert->certified() || (route_cert_input && route_cert_input->certified())) {
    unicert->finish();
    verb_print(1, "[unicert] wrote " << conf.unicert_fname << size_of_file(conf.unicert_fname));
    return;
  }
  direct.unicert = nullptr;
  direct.unicert_input = nullptr;
  conf.unicert = nullptr;
  route_cert.reset();
  route_cert_input.reset();
  unicert.reset();
  uncertified = true;
  // Also "c s certificate none", at any verbosity
  if (conf.verb) cout << "c o [unicert] UNCERTIFIED: a direct route counted without a proof, " << conf.unicert_fname
    << " is not written. With --unicertstrict 1 the search counts instead" << endl;
}

// Counts with the search. With a long attempt of the polarity counter pending
// (later), the search gives up after --polaritydec decisions and the long
// attempt runs; if that fails as well, the search starts again without the
// decision limit. Returns nothing if the long attempt counted: it has printed
// the result. counter: the search that counted, for its statistics.
// make_counter builds and sets up a fresh search for the restart.
template<class CNF, class MakeCounter>
static std::optional<FF> search_count(const CNF& cnf, std::unique_ptr<root::Later>& later,
                                      std::unique_ptr<Ganak>& counter, MakeCounter make_counter,
                                      double start_time) {
  try {
    return counter->count(bits_jobs, num_threads, debug_threads);
  } catch (const GanakInt::GaveUp&) {
    // Free the search before the long attempt, which needs the memory.
    counter.reset();
    if (conf.verb) cout << "c o [polarity] the search passed " << conf.give_up_decisions
      << " decisions, trying the long attempt" << endl;
    if (auto result = root::count_later(*later, direct, conf)) {
      route_counted();
      print_count(result->total, result->feasible ? "SATISFIABLE" : "UNSATISFIABLE",
                  cnf.get_projected(), start_time);
      return std::nullopt;
    }
    later.reset();
    conf.give_up_decisions = 0;
    counter = make_counter();
    return counter->count(bits_jobs, num_threads, debug_threads);
  }
}

int main(int argc, char *argv[]) try {
  mp_set_memory_functions(gmp_alloc, gmp_realloc, gmp_free);
  mpf_set_default_prec(256);
  const double start_time = cpu_time();
#if defined(__GNUC__) && defined(__linux__)
  feenableexcept(FE_INVALID   |
                 FE_DIVBYZERO |
                 FE_OVERFLOW
                );
#endif

  //Reconstruct the command line so we can emit it later if needed
  string command_line;
  for(int i = 0; i < argc; i++) {
      command_line += string(argv[i]);
      if (i+1 < argc) command_line += " ";
  }
  parse_supported_options(argc, argv);
  if (conf.verb) {
    cout << print_version();
    cout << "c o called with: " << command_line << endl;
  }

  switch (mode) {
    case 0:
        fg = std::make_unique<ArjunNS::FGenMpz>();
        break;
    case 1:
        fg = std::make_unique<ArjunNS::FGenMpq>();
        break;
    case 7:
        fg = std::make_unique<ArjunNS::FGenMpfr>(mpfr_precision);
        break;
    case 2:
        fg = std::make_unique<ArjunNS::FGenComplex>();
        break;
    case 6:
        fg = std::make_unique<ArjunNS::FGenMPFComplex>(mpfr_precision);
        break;
    case 3:
        if (poly_nvars == -1) {
          cerr << "ERROR: Must provide number of polynomial vars for mode 3 via --npolyvars" << endl;
          exit(EXIT_FAILURE);
        }
        fg = std::make_unique<FGenPoly>(poly_nvars);
        break;
    case 13:
        if (poly_nvars == -1) {
          cerr << "ERROR: Must provide number of polynomial vars for mode 13 via --npolyvars" << endl;
          exit(EXIT_FAILURE);
        }
        fg = std::make_unique<LaurentPolyGen>(poly_nvars);
        break;
    case 4:
        fg = std::make_unique<FGenParity>();
        break;
    case 5:
        if (prime_field == -1) {
          cerr << "ERROR: Must provide prime field for mode 5 via --prime" << endl;
          exit(EXIT_FAILURE);
        }
        // weights are divided by, so it must be a field
        if (prime_field < 2 || mpz_probab_prime_p(mpz_class(prime_field).get_mpz_t(), 30) == 0) {
          cerr << "ERROR: --prime " << prime_field << " is not a prime" << endl;
          exit(EXIT_FAILURE);
        }
        fg = std::make_unique<FGenPrime>(prime_field);
        break;
    default:
        cerr << "ERROR: Unknown mode " << mode << ", see --help" << endl;
        exit(EXIT_FAILURE);
  }
  ArjunNS::SimplifiedCNF cnf(fg);
  // --compile with Arjun: Arjun keeps an AIG definition of every input var it
  // takes out of the CNF, so the circuit can be given over the input's vars.
  bool compile_arjun = conf.compiling() && do_arjun;
  if (compile_arjun) cnf.set_need_aig();

  // Parse the CNF
  std::string in_fname = "-";
  if (program.is_used("inputfile")) in_fname = program.get<string>("inputfile");
  check_files(in_fname);
  vector<vector<int>> in_file;
  if (!conf.unicert_fname.empty()) unicert = std::make_unique<UniCert>(conf.unicert_fname);
  if (certify_fname.empty() && !unicert) read_in_a_file(in_fname, &cnf, etof_conf.all_indep, fg);
  else {
    CertifiedCNF read(fg);
    if (compile_arjun) read.set_need_aig();
    read_in_a_file(in_fname, &read, etof_conf.all_indep, fg);
    cnf = read;
    in_file = std::move(read.in_file);
  }
  // Arjun keeps no definitions together with 'c p no-touch': compile without it
  if (compile_arjun && cnf.get_num_no_touch() > 0) {
    if (in_fname == "-") {
      cerr << "ERROR: --compile of a CNF with 'c p no-touch' from STDIN: give it as a file" << endl;
      exit(EXIT_FAILURE);
    }
    verb_print(1, "[compile] 'c p no-touch' given: compiling without Arjun");
    compile_arjun = false;
    do_arjun = 0;
    cnf = ArjunNS::SimplifiedCNF(fg);
    read_in_a_file(in_fname, &cnf, etof_conf.all_indep, fg);
  }

  if (conf.do_buddy && !GANAK::buddy_enabled()) {
    cerr << "ERROR: --buddy needs a ganak built with cmake -DBUDDY=ON" << endl;
    exit(EXIT_FAILURE);
  }
  if (conf.do_buddy && (num_threads != 1 || debug_threads)) {
    // BuDDy keeps one global node table
    verb_print(1, "[buddy] not thread-safe, turned off with --threads");
    conf.do_buddy = 0;
  }
  cnf.clean_idiotic_mccomp_weights();
  cnf.check_cnf_sampl_sanity();
  cnf.check_cnf_vars();
  verb_print(1, "CNF projection set size: " << cnf.get_sampl_vars().size());
  if (conf.compiling() && cnf.get_sampl_vars().size() < cnf.nVars()) {
    conf.compile_projected = true;
    for (const auto& v : cnf.get_sampl_vars()) conf.compile_proj.push_back(v + 1);
  }

  // The circuit does not depend on the weights: the checker reads them from the CNF
  const bool weighted = mode != 0 || cnf.get_weighted() || !cnf.get_multiplier_weight()->is_one();
  if (certify_count && weighted && !certify_197) {
    cerr << "ERROR: --certify without --compile is only for unweighted counting, --mode 0" << endl;
    exit(EXIT_FAILURE);
  }
  if (unicert && weighted) {
    cerr << "ERROR: --unicert is only for unweighted counting" << endl;
    exit(EXIT_FAILURE);
  }
  // What the certificate counts over: the projection, or all variables
  auto shown_vars = [&] {
    std::set<int> shown;
    if (conf.compile_projected) shown.insert(conf.compile_proj.begin(), conf.compile_proj.end());
    else for (uint32_t v = 1; v <= cnf.nVars(); v++) shown.insert((int)v);
    return shown;
  };
  if (unicert) {
    // Before Arjun, a route counts the input
    unicert_nvars = cnf.nVars();
    route_cert = std::make_unique<RouteCert>(*unicert, unicert_strict != 0,
      [] { return UniCert::Address(0); },
      [&] { return RouteCert::Formula{cnf.nVars(), std::shared_ptr<const vector<vector<int>>>(std::shared_ptr<void>(), &in_file), shown_vars(), shown_vars()}; });
    direct.unicert = route_cert.get();
  }
  if (!certify_fname.empty() && mode > 2) {
    cerr << "ERROR: --certify is only for --mode 0, 1 and 2" << endl;
    exit(EXIT_FAILURE);
  }

  if (certify_197) {
    if (mode > 1 || (mode == 0 && weighted)) {
      cerr << "ERROR: count 2 supports integer and real rational counts only" << endl;
      return EXIT_FAILURE;
    }
    std::string certificate;
    direct.cert_text = &certificate;
    auto result = root::count(cnf, mode, direct, conf);
    direct.cert_text = nullptr;
    if (!result || certificate.empty()) {
      cerr << "ERROR: count 2: selected direct route did not emit a certificate" << endl;
      return EXIT_FAILURE;
    }
    // Only publish a complete certificate. A failure is not a certified count.
    std::ofstream out(certify_fname, std::ios::binary);
    out << certificate;
    out.close();
    if (!out) {
      std::remove(certify_fname.c_str());
      cerr << "ERROR: cannot write count proof" << endl;
      return EXIT_FAILURE;
    }
    verb_print(1, "[certify] wrote " << certify_fname << size_of_file(certify_fname));
    print_count(result->total, result->feasible ? "SATISFIABLE" : "UNSATISFIABLE", cnf.get_projected(), start_time);
    mpfr_free_cache();
    return 0;
  }
  if (certify_count) {
    const ArjunNS::FMpz total(write_count_proof(cnf, std::move(in_file)));
    print_count(total.dup(), total.is_zero() ? "UNSATISFIABLE" : "SATISFIABLE", cnf.get_projected(), start_time);
    mpfr_free_cache();
    return 0;
  }

  // Set if the short attempt of the polarity counter did not finish: the long
  // one runs if the search makes --polaritydec decisions without finishing.
  std::unique_ptr<root::Later> polarity_later;
  // Compilation and debug exports require every original variable identity.
  if (conf.compile_fname.empty() && debug_arjun_cnf.empty()) {
    // A route that declines may leave another CNF with the same count, but the certificate is about the input
    std::optional<ArjunNS::SimplifiedCNF> copy;
    if (unicert) copy = cnf;
    if (auto result = root::count(copy ? *copy : cnf, mode, direct, conf, &polarity_later)) {
      route_counted();
      print_count(result->total, result->feasible ? "SATISFIABLE" : "UNSATISFIABLE",
                  cnf.get_projected(), start_time);
      mpfr_free_cache();
      return 0;
    }
  }

  if (conf.certifying()) {
    // ORs on optional vars are exclusive only given the CNF. Arjun's proof shows it
    if (!compile_arjun) strip_opt_indep = 1;
  }

  const ZeroStatus zero_status(cnf);
  vector<vector<CMSat::Lit>> compile_orig_cls;
  if (compile_check_thorough && !conf.compile_fname.empty()) compile_orig_cls = cnf.get_clauses();
  // Run Arjun
  ArjunNS::Arjun arjun;
  if (compile_arjun) run_arjun_compile(arjun, cnf);
  else if (!do_arjun) {
    cnf.renumber_sampling_vars_for_ganak();
    disconnected_allowed = true;
  } else run_arjun(cnf);
  cnf.remove_equiv_weights();
  if (strip_opt_indep) cnf.strip_opt_sampling_vars();
  if (shuffle_vars_seed) shuffle_vars(cnf, shuffle_vars_seed);
  if (conf.verb >= 2) {
    cout << "c o sampl_vars: "; print_vars(cnf.get_sampl_vars()); cout << endl;
    if (cnf.get_opt_sampl_vars_set()) {
      cout << "c o opt sampl_vars: "; print_vars(cnf.get_opt_sampl_vars()); cout << endl;
    }
  }


  if (!debug_arjun_cnf.empty() && conf.compile_fname.empty()) cnf.write_simpcnf(debug_arjun_cnf, true);

  // Run Ganak
  conf.disconnected_allowed = disconnected_allowed;
  if (conf.compiling()) {
    if (unicert && !compile_arjun) {
      const int64_t num = (int64_t)in_file.size();
      const auto shown = shown_vars();
      unicert_nvars = cnf.nVars();
      unicert->start({1, 0, -1, -1, shown, shown, num});
    }
    if (compile_arjun && conf.certifying()) set_compile_map(certify_arjun(arjun, cnf, in_file), cnf.get_orig_num_vars());
    else set_compile_map(cnf, compile_arjun);
    conf.compile_meta = {
      {"input", in_fname},
      {"command", command_line},
      {"arjun", ArjunNS::Arjun::get_version_sha1()},
      {"sbva", ArjunNS::Arjun::get_sbva_version_sha1()},
      {"cryptominisat", CMSat::SATSolver::get_version_sha1()},
      {"cadical", CMSat::SATSolver::get_cadical_version_sha1()},
      {"cadiback", CMSat::SATSolver::get_cadiback_version_sha1()},
      {"approxmc", ApproxMC::AppMC::get_version_sha1()},
      {"treedecomp", TWD::get_version_sha1()},
      {"kahypar", GANAK::get_kahypar_version_sha1()},
    };
    const auto pdef = compile_proj_defined(cnf);
    if (conf.compile_projected) {
      string pd;
      for (uint32_t v : pdef) pd += (pd.empty() ? "" : " ") + std::to_string(v);
      conf.compile_meta.emplace_back("projection-defined", pd);
    }
    if (!debug_arjun_cnf.empty() || compile_check_thorough) {
      const auto fp = compile_cnf_clauses(cnf);
      if (!debug_arjun_cnf.empty()) write_compile_cnf(debug_arjun_cnf, fp);
      if (compile_check_thorough) run_compile_check_thorough(compile_orig_cls, fp, pdef);
    }
  }
  // After Arjun, a route counts what the search would
  if (unicert) {
    route_cert = std::make_unique<RouteCert>(*unicert, unicert_strict != 0, [&] { return unicert->search_problem(); },
      [&, with_arjun = compile_arjun] {
        RouteCert::Formula f{unicert_nvars, nullptr, unicert->started_from().shown, unicert->started_from().decided};
        if (!with_arjun) f.clauses = std::shared_ptr<const vector<vector<int>>>(std::shared_ptr<void>(), &in_file);
        else if (auto cls = unicert->search_clauses(in_file)) f.clauses = std::make_shared<vector<vector<int>>>(std::move(*cls));
        return f;
      });
    direct.unicert = route_cert.get();
    // Arjun's part has deleted the input by then, so it is written again
    if (compile_arjun) {
      auto shown_of_input = [&] {
        std::set<int> shown;
        if (conf.compile_projected) shown.insert(conf.compile_proj.begin(), conf.compile_proj.end());
        else for (uint32_t v = 1; v <= unicert_nvars; v++) shown.insert((int)v);
        return shown;
      };
      route_cert_input = std::make_unique<RouteCert>(*unicert, unicert_strict != 0,
        [&, shown_of_input] { return unicert->problem(unicert_nvars, in_file, shown_of_input()); },
        [&, shown_of_input] {
          const auto shown = shown_of_input();
          return RouteCert::Formula{unicert_nvars, std::shared_ptr<const vector<vector<int>>>(std::shared_ptr<void>(), &in_file), shown, shown};
        },
        true);
      direct.unicert_input = route_cert_input.get();
    }
  }
  // The search cannot be left from several threads, or towards ApproxMC.
  if (num_threads != 1 || debug_threads || conf.appmc_timeout >= 0 || !conf.compile_fname.empty())
    polarity_later.reset();
  if (polarity_later) conf.give_up_decisions = direct.polarity_decisions;
  // Only the counter gets scaled weights: in Arjun, a variable set to a
  // literal of weight 1 would multiply a long factor into the multiplier.
  // A compiled circuit and the debug export keep the weights of the input.
  FF unscale;
  const bool scale = (mode == 1 || mode == 2) && do_weight_scale
    && !conf.compiling() && debug_arjun_cnf.empty();
  if (scale) unscale = scale_weights_to_integers(cnf);
  if (unscale) verb_print(1, "[weight-scale] weights scaled to coprime integers");
  // Short integer weights also keep the tables of the elimination small.
  // An expensive plan waits until the counter has had a head start of as
  // many work units, at most --simpelimhead: the counter may be done in seconds.
  root::SimplifiedPlan plan;
  const bool head_start = direct.simplified_head && num_threads == 1 && !debug_threads && conf.appmc_timeout <= 0;
  auto print_direct = [&](root::Answer& result) {
    route_counted();
    if (unscale) *result.total *= *unscale;
    print_count(result.total, result.total->is_zero() ? zero_status.decide() : "SATISFIABLE",
                cnf.get_projected(), start_time);
    mpfr_free_cache();
  };
  if (conf.compile_fname.empty() && debug_arjun_cnf.empty()) {
    if (auto result = root::count_simplified(cnf, mode, direct, conf, head_start ? &plan : nullptr)) {
      print_direct(*result);
      return 0;
    }
  }
  // Integer complex weights are counted over FGauss, the CNF stays over FComplex
  const bool gauss = mode == 2 && scale && complex_weights_are_integers(cnf);
  conf.unicert = unicert.get();
  // False if the counter stopped at the work limit
  auto count_general = [&](const uint64_t work_limit) {
    conf.work_limit = work_limit;
    std::unique_ptr<CMSat::FieldGen> count_fg = gauss ? std::make_unique<FGenGauss>() : fg->dup();
    auto make_counter = [&] {
      auto c = std::make_unique<Ganak>(conf, count_fg);
      if (gauss) {
        GaussWeights to_gauss{*c};
        setup_ganak(cnf, to_gauss);
      } else setup_ganak(cnf, *c);
      return c;
    };
    auto counter = make_counter();
    FF total = cnf.get_multiplier_weight()->dup();
    // Compilation must still write a circuit for a zero multiplier.
    if (!total->is_zero() || conf.compiling()) {
      FF cnt;
      try {
        // The long polarity attempt counts its own copy of the input formula:
        // it prints its total itself, without the weight scaling.
        auto found = search_count(cnf, polarity_later, counter, make_counter, start_time);
        if (!found) {
          mpfr_free_cache();
          return true;
        }
        cnt = std::move(*found);
      } catch (const GanakInt::WorkLimitReached&) {
        return false;
      }
      if (gauss) cnt = std::make_unique<ArjunNS::FComplex>(static_cast<const FGauss&>(*cnt).to_complex());
      *total *= *cnt;
    }
    if (unicert) {
      unicert->finish();
      verb_print(1, "[unicert] wrote " << conf.unicert_fname << size_of_file(conf.unicert_fname));
    }
    if (unscale) *total *= *unscale;
    print_count(total, total->is_zero() ? zero_status.decide() : "SATISFIABLE",
                cnf.get_projected(), start_time, counter.get());
    mpfr_free_cache();
    return true;
  };
  if (plan.estimate) {
    const uint64_t head = std::min(plan.estimate, direct.simplified_head);
    verb_print(1, "[priced] the counter goes first, for " << head << " work units");
    if (count_general(head)) return 0;
    verb_print(1, "[priced] the counter stopped at its work limit T: " << (cpu_time() - start_time));
    if (auto result = root::count_postponed(cnf, mode, direct, conf, plan)) {
      print_direct(*result);
      return 0;
    }
  }
  count_general(0);
  return 0;
} catch (const std::bad_alloc&) {
  std::fputs("ERROR: Ganak ran out of memory.\n", stderr);
  return EXIT_FAILURE;
}
