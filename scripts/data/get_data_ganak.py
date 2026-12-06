#!/usr/bin/python3

import argparse
import collections
import csv
import decimal
import glob
import os
import re
import sqlite3 as sqlite_mod
import string
import sys

sys.set_int_max_str_digits(2000000)


##########################
# gpmc

#c o Components            = 339421
#c o conflicts             = 291050      (count 287680, sat 3370)
#c o decisions             = 643616      (count 335433, sat 308183)
def find_gpmc_time_cnt(fname):
    result = {}
    with open(fname, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith("c o Real time "):
                result["t"] = float(line.split()[5])
            elif line.startswith("c s exact arb int") or line.startswith("c s exact arb prec-sci"):
                val = line.split()[5]
                result["cnt"] = len(val) if len(val) > 1000 else decimal.Decimal(val).log10()
            elif line.startswith("c s log10-estimate"):
                result["mc_log10"] = float(line.split()[3])
            elif line.startswith("c o Components"):
                result["compsK"] = int(line.split()[4]) / 1000
            elif line.startswith("c o conflicts"):
                result["conflicts"] = int(line.split()[4])
            elif line.startswith("c o decisions"):
                result["decisionsK"] = int(line.split()[4]) / 1000
    return result


def approxmc_version(fname):
    aver = None
    cver = None
    with open(fname, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith("c ApproxMC SHA revision"):
                aver = line.split()[4]
            elif line.startswith("c CMS SHA revision"):
                cver = line.split()[4]
    if aver is not None:
        aver = "appmc" + aver[:8]
    if cver is not None:
        cver = cver[:8]
    return [aver, cver]


############################
## timeout wrapper
def timeout_parse(fname):
    t = None
    signal = None
    mem = None
    call = None
    solver = None
    page_faults = None
    with open(fname, "r") as f:
        for line in f:
            line = line.strip()
            if "Command terminated by signal" in line:
                signal = int(line.split()[4])
            elif "Minor (reclaiming a frame) page faults:" in line:
                page_faults = int(line.split()[6])
            elif "User time (seconds)" in line:
                t = float(line.split()[3])
            elif "Maximum resident set size (kbytes)" in line:
                mem = float(line.split()[5]) / 1000  # get it in MB
            elif "Command being timed" in line:
                call = " ".join(line.split()[3:])
                if "mc2022" in call:
                    call = call.split("mc2022_")[0]
                elif "mc2023" in call:
                    call = call.split("mc2023_")[0]
                else:
                    call = " ".join(call.split()[:-1])
                call = call.replace(" -t real", "")
                m = re.search(r"doalarm \d+", call)
                if m:
                    call = call.split(m.group(0))[1]
                else:
                    print("WARNING: no doalarm found in call: ", call)

                if "./ganak" in call:
                    solver = "ganak"
                if "./d4" in call:
                    solver = "d4"
                if "./approxmc" in call:
                    solver = "approxmc"
                if "./gpmc" in call:
                    solver = "gpmc"
                if "./gpmc-complex" in call:
                    solver = "gpmc"
                if "./KCBox" in call:
                    solver = "exactmc"
                if "./sharpSAT" in call:
                    solver = "sharptd"

                call = call.replace("././ganak ", "")
                call = call.replace("././d4-1d9cc6146f18b8 ", "")
                call = call.replace("././approxmc ", "")
                call = call.replace("././gpmc ", "")
                call = call.replace("././gpmc-complex ", "")
                call = call.replace("././KCBox-371eb601f2aa", "")
                call = call.replace("././sharpSAT", "")
                call = call.strip()

    if signal is None:
        signal = ""
    return {"t": t, "mem": mem, "call": call, "solver": solver,
            "page_faults": page_faults, "signal": signal}


# c o width 45
# c o CMD: timeout 60.000000s ./flow_cutter_pace17 ...
def sstd_treewidth(fname):
    result = {}
    with open(fname, "r") as f:
        for line in f:
            line = line.strip()
            if "c o width" in line:
                result["td_width"] = int(line.split()[3])
            elif "CMD: timeout" in line:
                result["td_time"] = float(line.split()[4][:-1])
    return result


def find_bad_solve(fname):
    mem_out = 0
    not_solved = True
    errored = 0
    with open(fname, "r") as f:
        for line in f:
            line = line.strip()
            if "bad_alloc" in line:
                mem_out = 1
            elif line.startswith("s SATISFIABLE"):
                not_solved = False
            elif line.startswith("s UNSATISFIABLE"):
                not_solved = False
            if "ERROR" in line or "assertion fail" in line.lower():
                errored = 1
    return mem_out, not_solved, errored


def td_update(c, width, t):
    c["td_width"] = width
    if t is not None:
        c["td_iter_time"] = t


_COMP_SUM_KEYS = ["newnvars", "indepsz", "optindepsz", "irred_bin", "irred_long", "irred_tri",
                  "conflicts", "decisionsK", "compsK",
                  "bce_blockedK", "bce_pops", "bce_reproc", "bce_triples", "bce_skipped_lits",
                  "count_time", "buddy_seen", "buddy_tried", "buddy_counted", "buddy_gaveup",
                  "buddy_to_branch", "buddy_time", "comps_recordK", "work_propK", "work_proplK",
                  "work_anaK", "work_compK", "work_setupK", "work_btK", "work_branchK"]
WORK_COLS = ["work_propK", "work_proplK", "work_anaK", "work_compK", "work_setupK", "work_btK", "work_branchK"]
BUDDY_COLS = [("buddy_seen", "INT"), ("buddy_tried", "INT"), ("buddy_counted", "INT"), ("buddy_gaveup", "INT"),
              ("buddy_to_branch", "INT"), ("buddy_time", "FLOAT")]
HC_COLS = [("hc_ran", "INT"), ("hc_result", "STRING"), ("hc_calls", "INT"), ("hc_max_depth", "INT"),
           ("hc_top_cut", "INT"), ("hc_top_he", "INT"), ("hc_vars_cut", "INT"), ("hc_weight", "FLOAT"),
           ("hc_budget_depth", "INT"), ("hc_cut_per_depth", "STRING"), ("hc_time", "FLOAT")]
BR_HC_COLS = [("br_hc_obeyed_pct", "FLOAT"), ("br_hc_flat_pct", "FLOAT"), ("br_hc_used_pct", "FLOAT"),
              ("br_share_hc", "FLOAT")]
STAT_COLS = (BUDDY_COLS + [("comps_recordK", "FLOAT")] + [(c, "FLOAT") for c in WORK_COLS]
             + HC_COLS + BR_HC_COLS)
_BUDDY_BUCKET_RE = re.compile(r'^c o \[buddy\] \d+-\d+(?:/L\S+)?\s+(\S+)\s')


def _human(x):
    m = {"K": 1e3, "M": 1e6, "G": 1e9, "T": 1e12}
    return float(x[:-1]) * m[x[-1]] if x[-1] in m else float(x)


def _human_time(x):
    return sum(float(v) * {"h": 3600, "m": 60, "s": 1}[u] for v, u in re.findall(r'([0-9.]+)([hms])', x))


FORMULA_KEYS = {
    False: [("f_binfrac", "binfrac"), ("f_avglong", "avglong"), ("f_clsvar", "cls/var"), ("f_occcv", "cv")],
    True: [("f_modallen", "modal-len-frac"), ("f_horn", "horn"), ("f_polarity", "polarity"), ("f_binonly", "bin-only-vars"), ("f_span", "span"), ("f_random", "randomness"), ("f_cluster", "clustering"), ("f_wbits", "bits")],
}
_COMP_LARGEST_KEYS = ["f_binfrac", "f_avglong", "f_clsvar", "f_occcv", "f_modallen", "f_horn", "f_polarity", "f_binonly", "f_span", "f_random", "f_cluster", "f_wbits", "primal_density", "primal_edge_var_ratio", "td_nodes", "td_split",
                      "td_bags", "td_src", "td_band", "td_cands", "td_accepts", "td_levels",
                      "td_centroid_bag", "td_soft_width", "td_ind_n", "td_ind_levels",
                      "td_ind_top_pct", "td_weight", "hc_ran", "hc_result", "hc_calls", "hc_max_depth",
                      "hc_top_cut", "hc_top_he", "hc_vars_cut", "hc_weight", "hc_budget_depth",
                      "hc_cut_per_depth", "hc_time"]
_COMP_BUSIEST_KEYS = ["cache_miss_rate", "cache_avg_hit_vars", "cache_avg_store_vars",
                      "br_multi_pct", "br_comps_per_split", "br_largest_pct", "br_td_ties",
                      "br_td_obeyed_pct", "br_td_flat_pct", "br_share_td", "br_share_act",
                      "br_share_freq", "br_hc_obeyed_pct", "br_hc_flat_pct", "br_hc_used_pct", "br_share_hc"]


# Timed-out runs only have the components that were started, so sizes are partial
def aggregate_comps(result, comps):
    for k in _COMP_SUM_KEYS:
        vals = [c[k] for c in comps if k in c]
        if vals:
            result[k] = sum(vals)

    largest = max(comps, key=lambda c: c.get("newnvars", -1), default=None)
    busiest = max(comps, key=lambda c: c.get("compsK", -1), default=None)

    # TD runs once per component: report the largest component's, not a
    # small side component's (and nothing if TD was skipped for it)
    if largest is not None and "td_width" in largest:
        result["td_width"] = largest["td_width"]
        if "td_time" in largest:
            result["td_time"] = largest["td_time"]
        elif "td_iter_time" in largest:
            result["td_time"] = largest["td_iter_time"]
    for k in _COMP_LARGEST_KEYS:
        if largest is not None and k in largest:
            result[k] = largest[k]
    for k in _COMP_BUSIEST_KEYS:
        if busiest is not None and k in busiest:
            result[k] = busiest[k]


############################
## ganak — single-pass parser combining all per-line extractions
def parse_ganak_output(fname):
    result = {
        "errored": 0,
        "mem_out": 0,
        "not_solved": True,
        "cache_del_time": 0.0,
        "cubes_orig": 0,
        "cubes_final": 0,
    }
    aver = None
    cver = None
    # Ganak counts each disconnected component separately and prints the
    # size/TD/search stats once per component, so collect them per component
    # Stats seen before the first component (older logs, or arjun's own) go to
    # a placeholder that the first real component replaces
    comps = []

    def comp():
        if not comps:
            comps.append({"pre": True})
        return comps[-1]

    with open(fname, "r") as f:
        for line in f:
            # every colour, not just the reset: "[33m" left over broke startswith()
            line = _ANSI_RE.sub("", line).replace("[0m", "").replace("\x1b", "")
            line = ''.join(filter(lambda x: x in string.printable, line))
            line = line.strip()

            # Unconditional status checks
            if "ERROR" in line or "assertion fail" in line.lower():
                result["errored"] = 1
            if "Cannot allocate memory" in line or"bad_alloc" in line:
                result["mem_out"] = 1
            if line.startswith("s SATISFIABLE") or line.startswith("s UNSATISFIABLE"):
                result["not_solved"] = False

            # Mutually exclusive pattern matching
            if line.startswith("c o ind size:"):
                if len(comps) == 1 and comps[0].get("pre"):
                    comps.clear()
                comps.append({})
            elif line.startswith("c o conflicts ") and line.split()[3] == ":":  # cryptominisat style
                comp()["conflicts"] = int(line.split()[4])
            elif line.startswith("c o conflicts ") and line.split()[3].isdigit():
                comp()["conflicts"] = int(line.split()[3])
            elif line.startswith("c o decisions K"):
                comp()["decisionsK"] = int(line.split()[4])
            elif line.startswith("c GANAK SHA revision"):
                aver = line.split()[4]
            elif line.startswith("c CMS version"):
                cver = line.split()[3]
            elif line.startswith("c o GANAK SHA revision"):
                aver = line.split()[5]
            elif line.startswith("c p CMS version"):
                cver = line.split()[4]
            elif line.startswith("c o CMS revision"):
                cver = line.split()[4]
            elif line.startswith("c o buddy called /unsat ratio"):
                result["bdd_called"] = int(line.split()[6])
            elif line.startswith("c o buddy called"):
                result["bdd_called"] = int(line.split()[4])
            elif line.startswith("c o Sampling set size:") and "indepsz" not in comp():
                indep_sz = line.split()[5].strip()
                indep_sz = 0 if indep_sz == "" else int(indep_sz)
                comp()["indepsz"] = 0 if indep_sz == 4294967295 else indep_sz
            elif line.startswith("c o opt ind size") and "newnvars" not in comp():
                comp()["newnvars"] = int(line.split()[10])
            elif line.startswith("c o Opt sampling set size:") and "optindepsz" not in comp():
                opt_indep_sz = line.split()[6].strip()
                opt_indep_sz = 0 if opt_indep_sz == "" else int(opt_indep_sz)
                comp()["optindepsz"] = 0 if opt_indep_sz == 4294967295 else opt_indep_sz
            elif line.startswith("c o CNF projection set size:"):
                result["origprojsz"] = int(line.split()[6])
            elif line.startswith("c o [extend-gates] Gates added to opt"):
                result["gates_extended"] = int(line.split()[8])
                result["gates_extend_t"] = float(line.split()[10])
            elif line.startswith("c o [arjun-extend] Extend finished"):
                orig = int(line.split()[7])
                final = int(line.split()[10])
                result["padoa_extended"] = final - orig
                result["padoa_extend_t"] = float(line.split()[14])
            elif line.startswith("c o [arjun] Start unknown size:"):
                result["unknsz"] = int(line.split()[6])
            elif "c o [arjun] backward round finished" in line:
                result["backwtime"] = float(line.split()[10])
            elif line.startswith("c o  ") and "% total" in line:
                result["backboneT"] = result.get("backboneT", 0) + float(line.split()[2])
            elif line.startswith("c o Arjun T:"):
                result["arjuntime"] = float(line.split()[4])
            elif line.startswith("c o [congruence] gates"):
                w = line.split()
                val = lambda k: w[w.index(k) + 1]
                if "cong_calls" not in result:
                    result["cong_and"] = int(val("and:"))
                    result["cong_xor"] = int(val("xor:"))
                result["cong_calls"] = result.get("cong_calls", 0) + 1
                result["cong_merged"] = result.get("cong_merged", 0) + int(val("merged:"))
                result["cong_units"] = result.get("cong_units", 0) + int(val("units:"))
                result["cong_time"] = result.get("cong_time", 0) + float(val("T:"))
            elif "[autarky] Found autarkies:" in line:
                w = line.split()
                if "autarky_vars" not in result:
                    result["autarky_vars"] = int(w[w.index("vars:") + 1])
                    result["autarky_time"] = float(w[w.index("T:") + 1])
            # Last one wins: newer treedecomp may accept a slightly wider TD
            # that splits better, older logs only ever printed narrower ones
            elif line.startswith("c o [td] iter") and "best bag" in line:
                td_update(comp(), int(line.split()[7]) - 1, float(line.split()[12]))
            elif line.startswith("c o [td] iter") and "width:" in line:
                td_update(comp(), int(line.split()[6]) - 1, float(line.split()[11]))
            elif line.startswith("c o [td] #bags") and " tw " in line:
                td_update(comp(), int(line.split(" tw ")[1].split()[0].rstrip(",")) - 1, None)
            elif line.startswith("c o [td] accepted TD,"):
                td_update(comp(), int(line.split(" tw: ")[1].split()[0]) - 1, None)
            # Summary of which TD the component ended up with, and why
            elif line.startswith("c o [td] final TD:"):
                f = line.split()
                c = comp()
                td_update(c, int(f[6]) - 1, None)
                split, nodes = f[8].split("/")
                c["td_nodes"] = int(nodes)
                # largest comp left after branching on the centroid bag
                c["td_split"] = int(split) / int(nodes) if int(nodes) else 0
                c["td_bags"] = int(f[10])
                c["td_src"] = f[12]
                c["td_band"] = 1 if f[14] == "on" else 0
                c["td_cands"] = int(f[20])
                c["td_accepts"] = int(f[22])
            # log2(sum over bags of 2^|bag|): what cached counting along the TD costs
            elif line.startswith("c o [td] soft width"):
                comp()["td_soft_width"] = float(line.split("): ")[1].split()[0])
            elif line.startswith("c o [td] centroid bag id:"):
                comp()["td_centroid_bag"] = int(line.split()[-1])
            # number of distinct levels the TD order gives the branching
            elif line.startswith("c o [td] weight:") and " max ord diff: " in line:
                comp()["td_levels"] = int(line.split(" max ord diff: ")[1].split()[0]) + 1
            # how well the TD orders the indep vars, and the TD weight actually
            # used (0: TD ignored as flat, 0.1: indep vars tie on the top level)
            elif line.startswith("c o [td] indep vars:"):
                f = line.split()
                c = comp()
                c["td_ind_n"] = int(f[5])
                c["td_ind_levels"] = int(f[9])
                c["td_ind_top_pct"] = float(f[15])
                c["td_weight"] = float(f[18])
            # TD ignored before the weight is computed: all indep vars on one level
            elif "ignoring TD" in line and line.startswith("c o "):
                c = comp()
                c["td_weight"] = 0.0
                if "TD width is 0" not in line:
                    c["td_levels"] = 1
                    c["td_ind_levels"] = 1
                    c["td_ind_top_pct"] = 100.0
            # Branching quality stats. Printed periodically, the last one wins
            elif line.startswith("c o br splitsK/multi%/none%/comps"):
                f = line.split()
                comp()["br_multi_pct"] = float(f[5])
                comp()["br_comps_per_split"] = float(f[7])
            elif line.startswith("c o br avg sup vars/largest%/kept%"):
                comp()["br_largest_pct"] = float(line.split()[7])
            elif line.startswith("c o br dec avg lev/cands/td-ties"):
                comp()["br_td_ties"] = float(line.split()[8])
            elif line.startswith("c o br td obeyed%/td flat%"):
                f = line.split()
                comp()["br_td_obeyed_pct"] = float(f[6])
                comp()["br_td_flat_pct"] = float(f[7])
            elif line.startswith("c o br hc obeyed%/hc flat%/used%"):
                f = line.split()
                comp()["br_hc_obeyed_pct"] = float(f[6])
                comp()["br_hc_flat_pct"] = float(f[7])
                comp()["br_hc_used_pct"] = float(f[8])
            elif line.startswith("c o br score share hc %"):
                comp()["br_share_hc"] = float(line.split()[7])
            elif line.startswith("c o [hc] decision:"):
                w = line.split()
                comp()["hc_ran"] = int(w[w.index("ran:") + 1])
                comp()["hc_result"] = w[w.index("result:") + 1]
            elif line.startswith("c o [hc] done."):
                w = line.split()
                val = lambda k: w[w.index(k) + 1]
                c = comp()
                c["hc_calls"] = int(val("calls:"))
                c["hc_max_depth"] = int(val("depth:"))
                c["hc_top_cut"], c["hc_top_he"] = (int(x) for x in val("cut:").split("/"))
                c["hc_vars_cut"] = int(w[w.index("cut:", w.index("vars")) + 1].split("/")[0])
                c["hc_weight"] = float(val("weight:"))
                if "budget" in w:
                    c["hc_budget_depth"] = int(w[w.index("budget") + 2])
                if "cut/depth:" in w:
                    c["hc_cut_per_depth"] = val("cut/depth:")
                c["hc_time"] = float(val("T:"))
            elif line.startswith("c o br score share td/act/freq %"):
                f = line.split()
                comp()["br_share_td"] = float(f[7])
                comp()["br_share_act"] = float(f[8])
                comp()["br_share_freq"] = float(f[9])
            elif line.startswith("c o [td] decompose time:"):
                comp()["td_time"] = float(line.split()[5])
            elif line.startswith("c o [formula] vars ") or line.startswith("c o [formula] shape "):
                w = line.split()
                for col, key in FORMULA_KEYS.get(w[3] == "shape", ()):
                    if key in w and w.index(key)+1 < len(w):
                        try: comp()[col] = float(w[w.index(key)+1])
                        except ValueError: pass
            elif line.startswith("c o [td] Primal graph"):
                comp()["primal_density"] = float(line.split()[10])
                comp()["primal_edge_var_ratio"] = float(line.split()[12])
            # BCE and count time: per Counter, printed with every stats block, last one wins
            elif line.startswith("c o bce blockedK/movesK/pops/reproc/T"):
                f = line.split()
                comp()["bce_blockedK"] = int(f[4])
                comp()["bce_pops"] = int(f[8])
                comp()["bce_reproc"] = int(f[10])
            elif line.startswith("c o [bce] blk vars from:"):
                w = line.split()
                comp()["bce_triples"] = int(w[w.index("triples:") + 1])
                comp()["bce_skipped_lits"] = int(w[w.index("lits:") + 1])
            elif line.startswith("c o count time:"):
                comp()["count_time"] = float(line.split()[4])
            # BuDDy: per Counter, with every stats block; the size buckets follow the "tried" line
            elif line.startswith("c o [buddy] tried "):
                m = re.search(r'tried (\S+): counted (\S+), gave up (\S+),.*(?:race|cost model) sent to branching (\S+)', line)
                if m:
                    c = comp()
                    c["buddy_tried"], c["buddy_counted"], c["buddy_gaveup"], c["buddy_to_branch"] = (
                        int(_human(m.group(i))) for i in range(1, 5))
                    c["buddy_seen"] = 0
            elif line.startswith("c o [buddy] time "):
                comp()["buddy_time"] = _human_time(line.split()[4])
            elif line.startswith("c o [buddy] ") and _BUDDY_BUCKET_RE.match(line):
                comp()["buddy_seen"] = comp().get("buddy_seen", 0) + int(_human(_BUDDY_BUCKET_RE.match(line).group(1)))
            elif line.startswith("c o comps recordK/non-reset ratio"):
                comp()["comps_recordK"] = float(line.split()[5])
            elif line.startswith("c o work K prop/cl/ana/cmp/sup/bt/br"):
                vals = line.split("br", 1)[1].split("/")
                for col, v in zip(WORK_COLS, vals):
                    comp()[col] = float(v)
            elif line.startswith("c o cache miss rate"):
                comp()["cache_miss_rate"] = float(line.split()[5])
            elif line.startswith("c o cache K (lookup/ stores/ hits/ dels)"):
                comp()["compsK"] = float(line.split()[8])
            elif line.startswith("c o avg hit/store num vars"):
                comp()["cache_avg_hit_vars"] = float(line.split()[6])
                comp()["cache_avg_store_vars"] = float(line.split()[8])
            elif line.startswith("c o deletion done. T:"):
                result["cache_del_time"] += float(line.split()[5])
            elif line.startswith("c o cubes orig:"):
                result["cubes_orig"] += int(line.split()[4])
                result["cubes_final"] += int(line.split()[6])
            elif line.startswith("c o Num restarts:"):
                result["restarts"] = int(line.split()[4])
            elif line.startswith("c o [rst-cube] Num restarts:"):
                result["restarts"] = int(line.split()[5])
            elif line.startswith("c o tot restarts"):
                result["restarts"] = int(line.split()[4])
            elif line.startswith("c o sat called/sat/unsat/conflK"):
                result["sat_called"] = int(line.split()[4])
            elif line.startswith("c o sat call/sat/unsat/confl/rst"):
                result["sat_called"] = int(line.split()[4])
                result["satrst"] = int(line.split()[8])
            elif line.startswith("c o Bin irred/red") and "irred_bin" not in comp():
                comp()["irred_bin"] = int(line.split()[4])
            elif line.startswith("c o Long irred cls/tri") and "irred_long" not in comp():
                comp()["irred_long"] = int(line.split()[5])
                comp()["irred_tri"] = int(line.split()[6])
            elif line.startswith("c s log10-estimate"):
                result["mc_log10"] = float(line.split()[3])

    if aver is not None:
        aver = aver[:8]
    if cver is not None:
        cver = cver[:8]
    result["solverver"] = ["ganak", "%s-%s" % (aver, cver)]
    aggregate_comps(result, comps)

    irred_bin  = result.get("irred_bin",  0)
    irred_long = result.get("irred_long", 0)
    irred_tri  = result.get("irred_tri",  0)
    if irred_bin or irred_long or irred_tri:
        result["irred_cls"] = irred_bin + irred_long + irred_tri

    return result


_SIMP_STATS_RE = re.compile(
    r'c o \[simp-stats\] (BEFORE|AFTER) (\S+) '
    r'irred_bins (\d+) irred_long_cls (\d+) irred_long_lits (\d+) free_vars (\d+)'
    r'(?:\s+elimed_vars (\d+) replaced_vars (\d+) units (\d+) mem_MB (\d+) T:\s*([\d.]+))?'
    r'(?:\s+depth (\d+))?'
)
# Newer CMS: two lines per event, lowercase bef/aft, colour codes around the name
_SIMP_STATS_NEW1_RE = re.compile(
    r'c o \[simp-stats\] (bef|aft) (\S+)\s+'
    r'irred_bins (\d+) irred_long_cls (\d+) irred_long_lits (\d+) units (\d+)'
)
_SIMP_STATS_NEW2_RE = re.compile(
    r'c o \[simp-stats\]\s+free_vars (\d+) elimed_vars (\d+) replaced_vars (\d+) '
    r'mem_MB (\d+) T:\s*([\d.]+)(?:\s+T-step:\s*[\d.]+)?\s+depth (\d+)'
)
_ANSI_RE = re.compile(r'\x1b\[[0-9;]*m')


def _simp_stats_events(f):
    """Yield (kind, name, core, ext, depth) for old one-line and new two-line formats."""
    new1 = None
    for line in f:
        line = _ANSI_RE.sub("", line).replace("[0m", "").strip()
        if "[simp-stats]" not in line:
            continue
        m = _SIMP_STATS_NEW1_RE.search(line)
        if m:
            new1 = m
            continue
        m = _SIMP_STATS_NEW2_RE.search(line)
        if m:
            if new1 is None:
                continue
            kind = "BEFORE" if new1.group(1) == "bef" else "AFTER"
            core = (int(new1.group(3)), int(new1.group(4)), int(new1.group(5)), int(m.group(1)))
            ext = (int(m.group(2)), int(m.group(3)), int(new1.group(6)),
                   int(m.group(4)), float(m.group(5)))
            yield kind, new1.group(2), core, ext, int(m.group(6))
            new1 = None
            continue
        m = _SIMP_STATS_RE.search(line)
        if not m:
            continue
        core = (int(m.group(3)), int(m.group(4)), int(m.group(5)), int(m.group(6)))
        ext = None
        if m.group(7) is not None:
            ext = (int(m.group(7)), int(m.group(8)), int(m.group(9)),
                   int(m.group(10)), float(m.group(11)))
        depth = int(m.group(12)) if m.group(12) is not None else 0
        yield m.group(1), m.group(2), core, ext, depth


def parse_simp_stats(fname):
    """Parse [simp-stats] BEFORE/AFTER pairs from a ganak output file.
    Returns a list of dicts, one per matched BEFORE/AFTER pair.

    Each record carries `depth` (nesting level of the wrapper at emission
    time). Top-level steps are depth=0; nested children are depth>=1 and
    their work is already counted by the parent — sum only depth=0 for
    total-time accounting.

    Older logs without the `depth N` suffix get depth=0 (treated as flat).
    """
    # pending[(name, depth)] -> stack of pending BEFOREs awaiting matching AFTER.
    # LIFO matching is required when the same-name step nests (e.g. clean-cls
    # called from inside another clean-cls dispatch).
    pending = {}
    step_counts = {}  # name -> number of completed pairs so far
    records = []
    last_completed_step = "none"  # tracks prev_step

    with open(fname, "r") as f:
        for kind, name, core, ext, depth in _simp_stats_events(f):
            key = (name, depth)
            if kind == "BEFORE":
                pending.setdefault(key, []).append((core, ext))
            elif kind == "AFTER":
                if pending.get(key):
                    before_core, before_ext = pending[key].pop()
                    occurrence = step_counts.get(name, 0)
                    step_counts[name] = occurrence + 1
                    step_num = len(records)
                    rec = {
                        "step_num":  step_num,
                        "occurrence": occurrence,
                        "name":      name,
                        "depth":     depth,
                        "prev_step": last_completed_step,
                        "before_irred_bins":      before_core[0],
                        "before_irred_long_cls":  before_core[1],
                        "before_irred_long_lits": before_core[2],
                        "before_free_vars":       before_core[3],
                        "after_irred_bins":       core[0],
                        "after_irred_long_cls":   core[1],
                        "after_irred_long_lits":  core[2],
                        "after_free_vars":        core[3],
                        "delta_irred_bins":       core[0] - before_core[0],
                        "delta_irred_long_cls":   core[1] - before_core[1],
                        "delta_irred_long_lits":  core[2] - before_core[2],
                        "delta_free_vars":        core[3] - before_core[3],
                    }
                    # Extended fields
                    if ext is not None and before_ext is not None:
                        rec["before_elimed_vars"]   = before_ext[0]
                        rec["before_replaced_vars"] = before_ext[1]
                        rec["before_units"]         = before_ext[2]
                        rec["before_mem_MB"]        = before_ext[3]
                        rec["after_elimed_vars"]    = ext[0]
                        rec["after_replaced_vars"]  = ext[1]
                        rec["after_units"]          = ext[2]
                        rec["after_mem_MB"]         = ext[3]
                        rec["delta_elimed_vars"]    = ext[0] - before_ext[0]
                        rec["delta_replaced_vars"]  = ext[1] - before_ext[1]
                        rec["delta_units"]          = ext[2] - before_ext[2]
                        rec["delta_mem_MB"]         = ext[3] - before_ext[3]
                        rec["step_time"]            = ext[4] - before_ext[4]
                    records.append(rec)
                    last_completed_step = name
    return records


def load_already_parsed(db_path):
    """Return set of (dirname, fname) tuples already in data.sqlite3."""
    if not os.path.exists(db_path):
        return set()
    try:
        conn = sqlite_mod.connect(db_path)
        cur = conn.cursor()
        cur.execute("SELECT dirname, fname FROM data")
        result = set(cur.fetchall())
        conn.close()
        return result
    except Exception:
        return set()


def main():
    parser = argparse.ArgumentParser(description="Parse ganak output files into CSV")
    parser.add_argument("--files", default="out-ganak*/*cnf*",
                        help="Glob pattern for input files (default: 'out-ganak*/*cnf*')")
    parser.add_argument("--verbose", action="store_true",
                        help="Print each file being parsed")
    parser.add_argument("--reparse", action="store_true",
                        help="Delete data.sqlite3 and reparse all files from scratch")
    args = parser.parse_args()

    if args.reparse and os.path.exists("data.sqlite3"):
        os.remove("data.sqlite3")
        print("Deleted data.sqlite3, reparsing all files")

    already_parsed = load_already_parsed("data.sqlite3")
    if already_parsed:
        skip_counts = collections.Counter(dirname for dirname, _ in already_parsed)
        print(f"Skipping {len(already_parsed)} already-parsed files from data.sqlite3:")
        for d in sorted(skip_counts):
            print(f"  {d}: {skip_counts[d]} files")

    file_list = glob.glob(args.files)
    files = {}
    for f in file_list:
        if ".csv" in f:
            continue

        dirname = f.split("/")[0]
        if "competitors" in dirname:
            continue
        full_fname = f.split("/")[1].split(".cnf")[0] + ".cnf"
        base = dirname + "/" + full_fname

        if (dirname, full_fname) in already_parsed:
            if args.verbose:
                print(f"skipping (already in DB): {base}")
            continue

        if args.verbose:
            print("parsing file: ", f)

        if base not in files:
            files[base] = {}
        files[base]["dirname"] = dirname
        files[base]["fname"] = full_fname

        if f.endswith(".timeout") or ".timeout_" in f:
            tp = timeout_parse(f)
            files[base]["timeout_t"] = tp["t"]
            files[base]["timeout_mem"] = tp["mem"]
            files[base]["timeout_call"] = tp["call"]
            files[base]["page_faults"] = tp["page_faults"]
            files[base]["signal"] = tp["signal"]
            if "solver" not in files[base] or files[base]["solver"] is None:
                files[base]["solver"] = tp["solver"]
            continue

        if f.endswith(".out_ganak") or f.endswith(".out_arjun") or f.endswith(".out"):
            files[base]["solver"] = "ganak"
            files[base].update(parse_ganak_output(f))
            simp = parse_simp_stats(f)
            if simp:
                files[base]["simp_stats"] = simp
        if ".out_approxmc" in f:
            files[base]["solver"] = "approxmc"
            files[base]["solverver"] = approxmc_version(f)
        if ".out_gpmc" in f:
            files[base]["solver"] = "gpmc"
            gpmc = find_gpmc_time_cnt(f)
            files[base]["conflicts"] = gpmc.get("conflicts")
            files[base]["compsK"] = gpmc.get("compsK")
            files[base]["decisionsK"] = gpmc.get("decisionsK")
            files[base]["solverver"] = ["gpmc", "gpmc"]
        if ".out_sharptd" in f:
            files[base]["solver"] = "sharptd"
            files[base]["solverver"] = ["sharptd", "sharptd"]
            td = sstd_treewidth(f)
            files[base]["td_width"] = td.get("td_width")
            files[base]["td_time"] = td.get("td_time")
        if ".out_d4" in f:
            files[base]["solver"] = "d4"
            files[base]["solverver"] = ["d4", "d4"]
        if ".out_dsharp" in f:
            files[base]["solver"] = "dsharp"
            files[base]["solverver"] = ["dsharp", "dsharp"]
        if ".out_minic2d" in f:
            files[base]["solver"] = "minic2d"
            files[base]["solverver"] = ["minic2d", "minic2d"]
        if ".out_exactmc" in f:
            files[base]["solver"] = "exactmc"
            files[base]["solverver"] = ["exactmc", "exactmc"]

        if ".out" in f:
            mem_out, not_solved, errored = find_bad_solve(f)
            files[base]["mem_out"] = max(files[base].get("mem_out", 0), mem_out)
            files[base]["not_solved"] = not_solved
            files[base]["errored"] = max(files[base].get("errored", 0), errored)

    if not files:
        print("No new files to insert into data.sqlite3")
        return

    new_counts = collections.Counter(v["dirname"] for v in files.values())
    print(f"Parsing {len(files)} new files:")
    for d in sorted(new_counts):
        print(f"  {d}: {new_counts[d]} files")

    cols = ["solver", "dirname", "fname", "mem_out", "errored", "ganak_time", "ganak_mem_MB",
            "ganak_call", "page_faults", "signal", "ganak_ver", "conflicts", "decisionsK",
            "compsK", "primal_density", "primal_edge_var_ratio", "td_width", "td_time",
            "td_nodes", "td_split", "td_bags", "td_src", "td_band", "td_cands", "td_accepts",
            "td_levels", "td_centroid_bag", "td_soft_width", "td_ind_n", "td_ind_levels", "td_ind_top_pct", "td_weight", "br_multi_pct", "br_comps_per_split", "br_largest_pct", "br_td_ties", "br_td_obeyed_pct", "br_td_flat_pct", "br_share_td", "br_share_act", "br_share_freq",
            "arjun_time", "backboneT", "backwardT", "indepsz", "optindepsz", "origprojsz",
            "new_nvars", "unknsz", "cache_del_time", "cache_avg_hit_vars",
            "cache_avg_store_vars", "cache_miss_rate", "bdd_called", "sat_called",
            "sat_rst", "rst", "cubes_orig", "cubes_final", "gates_extended",
            "gates_extend_t", "padoa_extended", "padoa_extend_t", "timeout_t",
            "irred_bin", "irred_long", "irred_tri", "irred_cls"]

    def g(d, key):
        v = d.get(key)
        return "" if v is None else v

    with open("mydata.csv", "w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(cols)
        for _, f in files.items():
            if "not_solved" not in f:
                print("WARNING no 'out' file parsed for, skipping: ", f["fname"])
                continue
            if "solver" not in f:
                print("oops, solver not found, that's wrong")
                print(f)
                exit(-1)
            if "timeout_t" not in f:
                print("timeout not parsed for f: ", f)
                exit(-1)

            ganak_time = "" if (f["timeout_t"] is None or f["not_solved"]) else f["timeout_t"]

            solverver = ""
            if "solverver" in f and f["solverver"] != [None, None]:
                solverver = "%s-%s" % (f["solverver"][0], f["solverver"][1])

            writer.writerow([
                g(f, "solver"),
                g(f, "dirname"),
                g(f, "fname"),
                g(f, "mem_out"),
                g(f, "errored"),
                ganak_time,
                g(f, "timeout_mem"),
                g(f, "timeout_call"),
                g(f, "page_faults"),
                g(f, "signal"),
                solverver,
                g(f, "conflicts"),
                g(f, "decisionsK"),
                g(f, "compsK"),
                g(f, "primal_density"),
                g(f, "primal_edge_var_ratio"),
                g(f, "td_width"),
                g(f, "td_time"),
                g(f, "td_nodes"),
                g(f, "td_split"),
                g(f, "td_bags"),
                g(f, "td_src"),
                g(f, "td_band"),
                g(f, "td_cands"),
                g(f, "td_accepts"),
                g(f, "td_levels"),
                g(f, "td_centroid_bag"),
                g(f, "td_soft_width"),
                g(f, "td_ind_n"),
                g(f, "td_ind_levels"),
                g(f, "td_ind_top_pct"),
                g(f, "td_weight"),
                g(f, "br_multi_pct"),
                g(f, "br_comps_per_split"),
                g(f, "br_largest_pct"),
                g(f, "br_td_ties"),
                g(f, "br_td_obeyed_pct"),
                g(f, "br_td_flat_pct"),
                g(f, "br_share_td"),
                g(f, "br_share_act"),
                g(f, "br_share_freq"),
                g(f, "arjuntime"),
                g(f, "backboneT"),
                g(f, "backwtime"),
                g(f, "indepsz"),
                g(f, "optindepsz"),
                g(f, "origprojsz"),
                g(f, "newnvars"),
                g(f, "unknsz"),
                g(f, "cache_del_time"),
                g(f, "cache_avg_hit_vars"),
                g(f, "cache_avg_store_vars"),
                g(f, "cache_miss_rate"),
                g(f, "bdd_called"),
                g(f, "sat_called"),
                g(f, "satrst"),
                g(f, "restarts"),
                g(f, "cubes_orig"),
                g(f, "cubes_final"),
                g(f, "gates_extended"),
                g(f, "gates_extend_t"),
                g(f, "padoa_extended"),
                g(f, "padoa_extend_t"),
                g(f, "timeout_t"),
                g(f, "irred_bin"),
                g(f, "irred_long"),
                g(f, "irred_tri"),
                g(f, "irred_cls"),
            ])

    preproc_cols = [
        "dirname", "fname", "step_num", "occurrence", "name", "depth", "prev_step",
        "before_irred_bins", "before_irred_long_cls", "before_irred_long_lits", "before_free_vars",
        "after_irred_bins", "after_irred_long_cls", "after_irred_long_lits", "after_free_vars",
        "delta_irred_bins", "delta_irred_long_cls", "delta_irred_long_lits", "delta_free_vars",
        # Extended fields (newer log format)
        "before_elimed_vars", "before_replaced_vars", "before_units", "before_mem_MB",
        "after_elimed_vars", "after_replaced_vars", "after_units", "after_mem_MB",
        "delta_elimed_vars", "delta_replaced_vars", "delta_units", "delta_mem_MB",
        "step_time",
    ]

    def g_rec(rec, key):
        v = rec.get(key)
        return "" if v is None else v

    with open("preproc.csv", "w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(preproc_cols)
        for _, f in files.items():
            if "simp_stats" not in f:
                continue
            for rec in f["simp_stats"]:
                writer.writerow([
                    f["dirname"],
                    f["fname"],
                    rec["step_num"],
                    rec["occurrence"],
                    rec["name"],
                    rec.get("depth", 0),
                    rec.get("prev_step", "none"),
                    rec["before_irred_bins"],
                    rec["before_irred_long_cls"],
                    rec["before_irred_long_lits"],
                    rec["before_free_vars"],
                    rec["after_irred_bins"],
                    rec["after_irred_long_cls"],
                    rec["after_irred_long_lits"],
                    rec["after_free_vars"],
                    rec["delta_irred_bins"],
                    rec["delta_irred_long_cls"],
                    rec["delta_irred_long_lits"],
                    rec["delta_free_vars"],
                    g_rec(rec, "before_elimed_vars"),
                    g_rec(rec, "before_replaced_vars"),
                    g_rec(rec, "before_units"),
                    g_rec(rec, "before_mem_MB"),
                    g_rec(rec, "after_elimed_vars"),
                    g_rec(rec, "after_replaced_vars"),
                    g_rec(rec, "after_units"),
                    g_rec(rec, "after_mem_MB"),
                    g_rec(rec, "delta_elimed_vars"),
                    g_rec(rec, "delta_replaced_vars"),
                    g_rec(rec, "delta_units"),
                    g_rec(rec, "delta_mem_MB"),
                    g_rec(rec, "step_time"),
                ])

    def n(v):
        """Convert empty string to None for sqlite NULL."""
        return None if v == "" else v

    conn = sqlite_mod.connect("data.sqlite3")
    conn.executescript("""
        CREATE TABLE IF NOT EXISTS data (
          solver STRING NOT NULL,
          dirname STRING NOT NULL,
          fname STRING NOT NULL,
          mem_out INT,
          errored INT,
          ganak_time FLOAT,
          ganak_mem_MB FLOAT,
          ganak_call TEXT NOT NULL,
          page_faults INT NOT NULL,
          signal INT,
          ganak_ver TEXT NOT NULL,
          conflicts INT,
          decisionsK INT,
          compsK INT,
          primal_density FLOAT,
          primal_edge_var_ratio FLOAT,
          td_width INT,
          td_time FLOAT,
          td_nodes INT,
          td_split FLOAT,
          td_bags INT,
          td_src STRING,
          td_band INT,
          td_cands INT,
          td_accepts INT,
          td_levels INT,
          td_centroid_bag INT,
          td_soft_width FLOAT,
          td_ind_n INT,
          td_ind_levels INT,
          td_ind_top_pct FLOAT,
          td_weight FLOAT,
          br_multi_pct FLOAT,
          br_comps_per_split FLOAT,
          br_largest_pct FLOAT,
          br_td_ties FLOAT,
          br_td_obeyed_pct FLOAT,
          br_td_flat_pct FLOAT,
          br_share_td FLOAT,
          br_share_act FLOAT,
          br_share_freq FLOAT,
          arjun_time FLOAT,
          backbone_time FLOAT,
          backward_time FLOAT,
          indep_sz INT,
          opt_indep_sz INT,
          orig_proj_sz INT,
          new_nvars INT,
          unkn_sz INT,
          cache_del_time FLOAT,
          cache_avg_hit_vars FLOAT,
          cache_avg_store_vars FLOAT,
          cache_miss_rate FLOAT,
          bdd_called INT,
          sat_called INT,
          sat_rst INT,
          restarts INT,
          cubes_orig INT,
          cubes_final INT,
          gates_extended INT,
          gates_extend_t INT,
          padoa_extended INT,
          padoa_extend_t INT,
          timeout_t FLOAT,
          irred_bin INT,
          irred_long INT,
          irred_tri INT,
          irred_cls INT,
          mc_log10 FLOAT,
          cong_calls INT,
          cong_and INT,
          cong_xor INT,
          cong_merged INT,
          cong_units INT,
          cong_time FLOAT,
          autarky_vars INT,
          autarky_time FLOAT,
          bce_blockedK INT,
          bce_pops INT,
          bce_reproc INT,
          bce_triples INT,
          bce_skipped_lits INT,
          count_time FLOAT,
          f_binfrac FLOAT,
          f_avglong FLOAT,
          f_clsvar FLOAT,
          f_occcv FLOAT,
          f_modallen FLOAT,
          f_horn FLOAT,
          f_polarity FLOAT,
          f_binonly FLOAT,
          f_span FLOAT,
          f_random FLOAT,
          f_cluster FLOAT,
          f_wbits FLOAT,
          buddy_seen INT,
          buddy_tried INT,
          buddy_counted INT,
          buddy_gaveup INT,
          buddy_to_branch INT,
          buddy_time FLOAT,
          comps_recordK FLOAT,
          work_propK FLOAT,
          work_proplK FLOAT,
          work_anaK FLOAT,
          work_compK FLOAT,
          work_setupK FLOAT,
          work_btK FLOAT,
          work_branchK FLOAT
        );
        CREATE TABLE IF NOT EXISTS preproc (
          dirname STRING NOT NULL,
          fname STRING NOT NULL,
          step_num INT NOT NULL,
          occurrence INT NOT NULL,
          name STRING NOT NULL,
          depth INT NOT NULL DEFAULT 0,
          prev_step STRING NOT NULL DEFAULT 'none',
          before_irred_bins INT,
          before_irred_long_cls INT,
          before_irred_long_lits INT,
          before_free_vars INT,
          after_irred_bins INT,
          after_irred_long_cls INT,
          after_irred_long_lits INT,
          after_free_vars INT,
          delta_irred_bins INT,
          delta_irred_long_cls INT,
          delta_irred_long_lits INT,
          delta_free_vars INT,
          before_elimed_vars INT,
          before_replaced_vars INT,
          before_units INT,
          before_mem_MB INT,
          after_elimed_vars INT,
          after_replaced_vars INT,
          after_units INT,
          after_mem_MB INT,
          delta_elimed_vars INT,
          delta_replaced_vars INT,
          delta_units INT,
          delta_mem_MB INT,
          step_time FLOAT
        );
        CREATE INDEX IF NOT EXISTS preproc_dirname ON preproc(dirname);
        CREATE INDEX IF NOT EXISTS data_dirname_fname ON data(dirname, fname);
    """)

    data_rows = []
    for _, f in files.items():
        if "not_solved" not in f:
            print("WARNING no 'out' file parsed for, skipping: ", f["fname"])
            continue
        if "solver" not in f:
            print("oops, solver not found, that's wrong")
            print(f)
            exit(-1)
        if "timeout_t" not in f:
            print("timeout not parsed for f: ", f)
            exit(-1)

        ganak_time = None if (f["timeout_t"] is None or f["not_solved"]) else f["timeout_t"]

        solverver = ""
        if "solverver" in f and f["solverver"] != [None, None]:
            solverver = "%s-%s" % (f["solverver"][0], f["solverver"][1])

        data_rows.append((
            f.get("solver", ""),
            f.get("dirname", ""),
            f.get("fname", ""),
            n(f.get("mem_out", "")),
            n(f.get("errored", "")),
            ganak_time,
            n(f.get("timeout_mem", "")),
            f.get("timeout_call", "") or "",
            f.get("page_faults", "") or "",
            n(f.get("signal", "")),
            solverver,
            n(f.get("conflicts", "")),
            n(f.get("decisionsK", "")),
            n(f.get("compsK", "")),
            n(f.get("primal_density", "")),
            n(f.get("primal_edge_var_ratio", "")),
            n(f.get("td_width", "")),
            n(f.get("td_time", "")),
            n(f.get("td_nodes", "")),
            n(f.get("td_split", "")),
            n(f.get("td_bags", "")),
            n(f.get("td_src", "")),
            n(f.get("td_band", "")),
            n(f.get("td_cands", "")),
            n(f.get("td_accepts", "")),
            n(f.get("td_levels", "")),
            n(f.get("td_centroid_bag", "")),
            n(f.get("td_soft_width", "")),
            n(f.get("td_ind_n", "")),
            n(f.get("td_ind_levels", "")),
            n(f.get("td_ind_top_pct", "")),
            n(f.get("td_weight", "")),
            n(f.get("br_multi_pct", "")),
            n(f.get("br_comps_per_split", "")),
            n(f.get("br_largest_pct", "")),
            n(f.get("br_td_ties", "")),
            n(f.get("br_td_obeyed_pct", "")),
            n(f.get("br_td_flat_pct", "")),
            n(f.get("br_share_td", "")),
            n(f.get("br_share_act", "")),
            n(f.get("br_share_freq", "")),
            n(f.get("arjuntime", "")),
            n(f.get("backboneT", "")),
            n(f.get("backwtime", "")),
            n(f.get("indepsz", "")),
            n(f.get("optindepsz", "")),
            n(f.get("origprojsz", "")),
            n(f.get("newnvars", "")),
            n(f.get("unknsz", "")),
            n(f.get("cache_del_time", "")),
            n(f.get("cache_avg_hit_vars", "")),
            n(f.get("cache_avg_store_vars", "")),
            n(f.get("cache_miss_rate", "")),
            n(f.get("bdd_called", "")),
            n(f.get("sat_called", "")),
            n(f.get("satrst", "")),
            n(f.get("restarts", "")),
            n(f.get("cubes_orig", "")),
            n(f.get("cubes_final", "")),
            n(f.get("gates_extended", "")),
            n(f.get("gates_extend_t", "")),
            n(f.get("padoa_extended", "")),
            n(f.get("padoa_extend_t", "")),
            n(f.get("timeout_t", "")),
            n(f.get("irred_bin", "")),
            n(f.get("irred_long", "")),
            n(f.get("irred_tri", "")),
            n(f.get("irred_cls", "")),
            n(f.get("mc_log10", "")),
            n(f.get("cong_calls", "")),
            n(f.get("cong_and", "")),
            n(f.get("cong_xor", "")),
            n(f.get("cong_merged", "")),
            n(f.get("cong_units", "")),
            n(f.get("cong_time", "")),
            n(f.get("autarky_vars", "")),
            n(f.get("autarky_time", "")),
            n(f.get("bce_blockedK", "")),
            n(f.get("bce_pops", "")),
            n(f.get("bce_reproc", "")),
            n(f.get("bce_triples", "")),
            n(f.get("bce_skipped_lits", "")),
            n(f.get("count_time", "")),
            n(f.get("f_binfrac", "")),
            n(f.get("f_avglong", "")),
            n(f.get("f_clsvar", "")),
            n(f.get("f_occcv", "")),
            n(f.get("f_modallen", "")),
            n(f.get("f_horn", "")),
            n(f.get("f_polarity", "")),
            n(f.get("f_binonly", "")),
            n(f.get("f_span", "")),
            n(f.get("f_random", "")),
            n(f.get("f_cluster", "")),
            n(f.get("f_wbits", "")),
            *(n(f.get(col, "")) for col, _ in STAT_COLS),
        ))

    # an older data.sqlite3 predates the td_* columns, add them rather than
    # forcing a full --reparse
    have = {r[1] for r in conn.execute("PRAGMA table_info(data)")}
    if "buddy_raced" in have:  # the cost model's old name
        conn.execute("ALTER TABLE data RENAME COLUMN buddy_raced TO buddy_to_branch")
        have = {r[1] for r in conn.execute("PRAGMA table_info(data)")}
    for col, typ in (("td_nodes", "INT"), ("td_split", "FLOAT"), ("td_bags", "INT"),
                     ("td_src", "STRING"), ("td_band", "INT"), ("td_cands", "INT"),
                     ("td_accepts", "INT"),
                     ("td_levels", "INT"),
                     ("td_centroid_bag", "INT"),
                     ("td_soft_width", "FLOAT"),
                     ("td_ind_n", "INT"),
                     ("td_ind_levels", "INT"),
                     ("td_ind_top_pct", "FLOAT"),
                     ("td_weight", "FLOAT"),
                     ("br_multi_pct", "FLOAT"),
                     ("br_comps_per_split", "FLOAT"),
                     ("br_largest_pct", "FLOAT"),
                     ("br_td_ties", "FLOAT"),
                     ("br_td_obeyed_pct", "FLOAT"),
                     ("br_td_flat_pct", "FLOAT"),
                     ("br_share_td", "FLOAT"),
                     ("br_share_act", "FLOAT"),
                     ("br_share_freq", "FLOAT"),
                     ("cong_calls", "INT"), ("cong_and", "INT"), ("cong_xor", "INT"),
                     ("cong_merged", "INT"), ("cong_units", "INT"), ("cong_time", "FLOAT"),
                     ("autarky_vars", "INT"), ("autarky_time", "FLOAT"),
                     ("bce_blockedK", "INT"), ("bce_pops", "INT"), ("bce_reproc", "INT"),
                     ("bce_triples", "INT"), ("bce_skipped_lits", "INT"),
                     ("count_time", "FLOAT"),
                     ("f_binfrac", "FLOAT"),
                     ("f_avglong", "FLOAT"),
                     ("f_clsvar", "FLOAT"),
                     ("f_occcv", "FLOAT"),
                     ("f_modallen", "FLOAT"),
                     ("f_horn", "FLOAT"),
                     ("f_polarity", "FLOAT"),
                     ("f_binonly", "FLOAT"),
                     ("f_span", "FLOAT"),
                     ("f_random", "FLOAT"),
                     ("f_cluster", "FLOAT"),
                     ("f_wbits", "FLOAT"), *STAT_COLS):
        if col not in have:
            conn.execute(f"ALTER TABLE data ADD COLUMN {col} {typ}")

    data_cols = [r[1] for r in conn.execute("PRAGMA table_info(data)")]
    # name the columns: ALTER TABLE appends, so positions may differ from the
    # CREATE TABLE order above
    ordered = ["solver", "dirname", "fname", "mem_out", "errored", "ganak_time",
               "ganak_mem_MB", "ganak_call", "page_faults", "signal", "ganak_ver",
               "conflicts", "decisionsK", "compsK", "primal_density",
               "primal_edge_var_ratio", "td_width", "td_time", "td_nodes", "td_split",
               "td_bags", "td_src", "td_band", "td_cands", "td_accepts",
               "td_levels", "td_centroid_bag", "td_soft_width", "td_ind_n", "td_ind_levels",
               "td_ind_top_pct", "td_weight", "br_multi_pct", "br_comps_per_split", "br_largest_pct",
               "br_td_ties", "br_td_obeyed_pct", "br_td_flat_pct", "br_share_td", "br_share_act", "br_share_freq",
               "arjun_time",
               "backbone_time", "backward_time", "indep_sz", "opt_indep_sz",
               "orig_proj_sz", "new_nvars", "unkn_sz", "cache_del_time",
               "cache_avg_hit_vars", "cache_avg_store_vars", "cache_miss_rate",
               "bdd_called", "sat_called", "sat_rst", "restarts", "cubes_orig",
               "cubes_final", "gates_extended", "gates_extend_t", "padoa_extended",
               "padoa_extend_t", "timeout_t", "irred_bin", "irred_long", "irred_tri",
               "irred_cls", "mc_log10", "cong_calls", "cong_and", "cong_xor",
               "cong_merged", "cong_units", "cong_time", "autarky_vars", "autarky_time",
               "bce_blockedK", "bce_pops", "bce_reproc", "bce_triples", "bce_skipped_lits",
               "count_time", "f_binfrac", "f_avglong", "f_clsvar", "f_occcv", "f_modallen", "f_horn", "f_polarity", "f_binonly", "f_span", "f_random", "f_cluster", "f_wbits"] + [col for col, _ in STAT_COLS]
    # the DB may have columns another branch's parser added (e.g. from older parsers): they stay NULL
    assert len(set(ordered)) == len(ordered) and set(ordered) <= set(data_cols), set(ordered) - set(data_cols)
    conn.executemany(
        "INSERT INTO data (" + ",".join(ordered) + ") VALUES ("
        + ",".join(["?"] * len(ordered)) + ")",
        data_rows
    )

    preproc_rows = []
    for _, f in files.items():
        if "simp_stats" not in f:
            continue
        for rec in f["simp_stats"]:
            preproc_rows.append((
                f["dirname"],
                f["fname"],
                rec["step_num"],
                rec["occurrence"],
                rec["name"],
                rec.get("depth", 0),
                rec.get("prev_step", "none"),
                n(rec.get("before_irred_bins")),
                n(rec.get("before_irred_long_cls")),
                n(rec.get("before_irred_long_lits")),
                n(rec.get("before_free_vars")),
                n(rec.get("after_irred_bins")),
                n(rec.get("after_irred_long_cls")),
                n(rec.get("after_irred_long_lits")),
                n(rec.get("after_free_vars")),
                n(rec.get("delta_irred_bins")),
                n(rec.get("delta_irred_long_cls")),
                n(rec.get("delta_irred_long_lits")),
                n(rec.get("delta_free_vars")),
                n(rec.get("before_elimed_vars")),
                n(rec.get("before_replaced_vars")),
                n(rec.get("before_units")),
                n(rec.get("before_mem_MB")),
                n(rec.get("after_elimed_vars")),
                n(rec.get("after_replaced_vars")),
                n(rec.get("after_units")),
                n(rec.get("after_mem_MB")),
                n(rec.get("delta_elimed_vars")),
                n(rec.get("delta_replaced_vars")),
                n(rec.get("delta_units")),
                n(rec.get("delta_mem_MB")),
                n(rec.get("step_time")),
            ))

    conn.executemany(
        "INSERT INTO preproc VALUES (" + ",".join(["?"] * 32) + ")",
        preproc_rows
    )

    conn.commit()
    conn.close()
    print(f"Inserted {len(data_rows)} new rows into data, {len(preproc_rows)} rows into preproc")


if __name__ == "__main__":
    main()
