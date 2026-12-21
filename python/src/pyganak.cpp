/******************************************
Copyright (C) 2023-2025 Authors of GANAK, see AUTHORS file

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

#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <ganak.hpp>
#include <arjun/arjun.h>
#include <cryptominisat5/solvertypesmini.h>
#include <mpfr.h>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <vector>
#include <set>
#include <string>
#include <memory>
#include <stdexcept>

#ifndef PYGANAK_VERSION
#define PYGANAK_VERSION "1.1.0"
#endif

// Highest variable CryptoMiniSat can represent, same limit as the DIMACS parser's
static constexpr uint32_t MAX_VAR = 1U << 28;
static constexpr unsigned long MAX_PREC = 1000000;

// -------------------------------------------------------------------------
// State and methods shared by Counter and WeightedCounter
// -------------------------------------------------------------------------
struct CounterState {
    int verbose = 0;
    uint64_t seed = 0;
    uint32_t max_var = 0;  // highest 1-indexed variable seen so far
    std::vector<std::vector<CMSat::Lit>> clauses;
    std::vector<uint32_t> sampling_set;   // 0-indexed (CMSat convention)
    bool sampling_set_given = false;
    bool counted = false;  // count() may only be called once
};

struct WCounterState : CounterState {
    mpfr_prec_t prec = 128;
    std::vector<std::pair<CMSat::Lit, double>> weights;
};

template<class State>
struct PyCounter {
    PyObject_HEAD
    State* state;
};
using Counter = PyCounter<CounterState>;
using WCounter = PyCounter<WCounterState>;

// Signed, 1-indexed Python integer -> CMSat::Lit. Sets a Python exception on error.
static bool lit_from_py(PyObject* item, CMSat::Lit& lit) {
    // Python < 3.10 would also truncate floats via __int__
    PyObject* index = PyNumber_Index(item);
    if (!index) return false;
    int overflow = 0;
    const long long val = PyLong_AsLongLongAndOverflow(index, &overflow);
    Py_DECREF(index);
    if (val == -1 && PyErr_Occurred()) return false;
    if (overflow || val > (long long)MAX_VAR || val < -(long long)MAX_VAR) {
        PyErr_Format(PyExc_OverflowError, "Variable too large: %R, the maximum is %u", item, MAX_VAR);
        return false;
    }
    if (val == 0) {
        PyErr_SetString(PyExc_ValueError, "Literals and variables must be nonzero integers");
        return false;
    }
    lit = CMSat::Lit((uint32_t)(val < 0 ? -val : val) - 1, val < 0);
    return true;
}

// Calls f(item) for each item, until it returns false
template<class F>
static bool for_each(PyObject* iterable, F f) {
    PyObject* iter = PyObject_GetIter(iterable);
    if (!iter) return false;
    while (PyObject* item = PyIter_Next(iter)) {
        const bool ok = f(item);
        Py_DECREF(item);
        if (!ok) { Py_DECREF(iter); return false; }
    }
    Py_DECREF(iter);
    return !PyErr_Occurred();
}

static bool parse_clause(PyObject* obj, std::vector<CMSat::Lit>& lits, uint32_t& max_var) {
    return for_each(obj, [&](PyObject* item) {
        CMSat::Lit lit;
        if (!lit_from_py(item, lit)) return false;
        lits.push_back(lit);
        max_var = std::max(max_var, lit.var() + 1);
        return true;
    });
}

template<class State>
static PyObject* counter_new(PyTypeObject* type, PyObject* /*args*/, PyObject* /*kwds*/) {
    auto* self = (PyCounter<State>*)type->tp_alloc(type, 0);
    if (self) {
        self->state = new (std::nothrow) State();
        if (!self->state) {
            Py_DECREF(self);
            return PyErr_NoMemory();
        }
    }
    return (PyObject*)self;
}

template<class State>
static void counter_dealloc(PyCounter<State>* self) {
    delete self->state;
    self->state = nullptr;
    Py_TYPE(self)->tp_free((PyObject*)self);
}

// The methods below change the state only once all of the input was accepted

template<class State>
static PyObject* counter_add_clause(PyCounter<State>* self, PyObject* clause) {
    std::vector<CMSat::Lit> lits;
    uint32_t max_var = self->state->max_var;
    if (!parse_clause(clause, lits, max_var)) return nullptr;
    self->state->clauses.push_back(std::move(lits));
    self->state->max_var = std::max(self->state->max_var, max_var);
    Py_RETURN_NONE;
}

template<class State>
static PyObject* counter_add_clauses(PyCounter<State>* self, PyObject* clauses) {
    std::vector<std::vector<CMSat::Lit>> cls;
    uint32_t max_var = self->state->max_var;
    if (!for_each(clauses, [&](PyObject* clause) {
            cls.emplace_back();
            return parse_clause(clause, cls.back(), max_var);
        })) return nullptr;
    auto& to = self->state->clauses;
    to.insert(to.end(), std::make_move_iterator(cls.begin()), std::make_move_iterator(cls.end()));
    self->state->max_var = std::max(self->state->max_var, max_var);
    Py_RETURN_NONE;
}

template<class State>
static PyObject* counter_set_sampling_set(PyCounter<State>* self, PyObject* vars) {
    std::vector<uint32_t> sampl;
    uint32_t max_var = self->state->max_var;
    if (!for_each(vars, [&](PyObject* item) {
            CMSat::Lit lit;
            if (!lit_from_py(item, lit)) return false;
            if (lit.sign()) {
                PyErr_SetString(PyExc_ValueError, "Sampling set variables must be positive integers (1-indexed)");
                return false;
            }
            sampl.push_back(lit.var());
            max_var = std::max(max_var, lit.var() + 1);
            return true;
        })) return nullptr;
    self->state->sampling_set = std::move(sampl);
    self->state->sampling_set_given = true;
    self->state->max_var = std::max(self->state->max_var, max_var);
    Py_RETURN_NONE;
}

template<class State>
static PyObject* counter_new_vars(PyCounter<State>* self, PyObject* arg) {
    const unsigned long n = PyLong_AsUnsignedLong(arg);
    if (PyErr_Occurred()) return nullptr;
    if (n > MAX_VAR - self->state->max_var) {
        PyErr_Format(PyExc_OverflowError, "new_vars: too many variables, the maximum is %u", MAX_VAR);
        return nullptr;
    }
    self->state->max_var += (uint32_t)n;
    Py_RETURN_NONE;
}

template<class State>
static PyObject* counter_nof_vars(PyCounter<State>* self, PyObject*) {
    return PyLong_FromUnsignedLong(self->state->max_var);
}

template<class State>
static PyObject* counter_nof_clauses(PyCounter<State>* self, PyObject*) {
    return PyLong_FromSize_t(self->state->clauses.size());
}

// Runs without the GIL
static std::unique_ptr<CMSat::Field> do_count(const CounterState& st,
        std::unique_ptr<CMSat::FieldGen> fg,
        const std::vector<std::pair<CMSat::Lit, std::unique_ptr<CMSat::Field>>>& weights)
{
    // Without variables, the only possible clause is the empty one
    if (st.max_var == 0) return st.clauses.empty() ? fg->one() : fg->zero();

    ArjunNS::SimplifiedCNF cnf(fg);
    cnf.new_vars(st.max_var);
    for (const auto& cl : st.clauses) cnf.add_clause(cl);

    std::set<uint32_t> sampl(st.sampling_set.begin(), st.sampling_set.end());
    if (!st.sampling_set_given)
        for (uint32_t i = 0; i < st.max_var; i++) sampl.insert(sampl.end(), i);
    cnf.set_sampl_vars(sampl);

    if (!weights.empty()) {
        cnf.set_weighted(true);
        // Arjun calls exit() on a weight outside of the sampling set. The ganak binary ignores them too
        for (const auto& [lit, w] : weights)
            if (sampl.count(lit.var())) cnf.set_lit_weight(lit, w);
    }

    ArjunNS::Arjun arjun;
    arjun.set_verb(0);
    ArjunNS::Arjun::ElimToFileConf etof_conf;
    ArjunNS::SimpConf simp_conf;
    ArjunNS::Arjun::InterpConf iconf;
    arjun.standalone_minimize_indep(cnf, iconf, /*all_indep=*/false);
    arjun.standalone_elim_to_file(cnf, etof_conf, simp_conf, iconf);

    GanakInt::CounterConfiguration conf;
    conf.verb = st.verbose;
    conf.seed = st.seed;
    Ganak counter(conf, fg);
    setup_ganak(cnf, counter);

    auto cnt = cnf.get_multiplier_weight()->dup();
    if (!cnt->is_zero()) *cnt *= *counter.count();
    return cnt;
}

static std::unique_ptr<CMSat::Field> do_count(const CounterState& st) {
    return do_count(st, std::make_unique<ArjunNS::FGenMpz>(), {});
}

static std::unique_ptr<CMSat::Field> do_count(const WCounterState& st) {
    std::vector<std::pair<CMSat::Lit, std::unique_ptr<CMSat::Field>>> weights;
    for (const auto& [lit, w] : st.weights)
        weights.emplace_back(lit, std::make_unique<ArjunNS::FMpfr>(w, st.prec));
    return do_count(st, std::make_unique<ArjunNS::FGenMpfr>(st.prec), weights);
}

static PyObject* to_py(const CounterState&, const CMSat::Field& cnt) {
    const std::string s = static_cast<const ArjunNS::FMpz&>(cnt).val.get_str(16);
    return PyLong_FromString(s.c_str(), nullptr, 16);
}

static PyObject* to_py(const WCounterState&, const CMSat::Field& cnt) {
    return PyFloat_FromDouble(mpfr_get_d(static_cast<const ArjunNS::FMpfr&>(cnt).val, MPFR_RNDN));
}

template<class State>
static PyObject* counter_count(PyCounter<State>* self, PyObject*) {
    if (self->state->counted) {
        PyErr_SetString(PyExc_RuntimeError, "count() may only be called once per instance");
        return nullptr;
    }
    self->state->counted = true;

    // Other Python threads may change self->state while the GIL is released
    const State st = *self->state;
    std::unique_ptr<CMSat::Field> result;
    std::string error_msg;
    Py_BEGIN_ALLOW_THREADS
    try {
        result = do_count(st);
    } catch (const std::exception& e) {
        error_msg = e.what();
    } catch (...) {
        error_msg = "Unknown C++ exception in count()";
    }
    Py_END_ALLOW_THREADS

    if (!result) {
        PyErr_SetString(PyExc_RuntimeError, error_msg.c_str());
        return nullptr;
    }
    return to_py(st, *result);
}

// -------------------------------------------------------------------------
// Counter
// -------------------------------------------------------------------------

static int Counter_init(Counter* self, PyObject* args, PyObject* kwds) {
    static const char* kwlist[] = {"verbose", "seed", nullptr};
    int verbose = 0;
    unsigned long long seed = 0;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "|iK",
                                      const_cast<char**>(kwlist),
                                      &verbose, &seed))
        return -1;
    *self->state = CounterState();
    self->state->verbose = verbose;
    self->state->seed = (uint64_t)seed;
    return 0;
}

// -------------------------------------------------------------------------
// Method table
// -------------------------------------------------------------------------

static PyMethodDef counter_methods[] = {
    {"add_clause",       (PyCFunction)counter_add_clause<CounterState>, METH_O,
     "add_clause(clause)\n\n"
     "Add a clause. *clause* is an iterable of nonzero signed integers;\n"
     "positive integers represent positive literals, negative integers\n"
     "represent negative literals.  Variable indices are 1-based.\n\n"
     "Example::\n\n"
     "    c.add_clause([1, -2, 3])   # x1 OR NOT x2 OR x3\n"},

    {"add_clauses",      (PyCFunction)counter_add_clauses<CounterState>, METH_O,
     "add_clauses(clauses)\n\n"
     "Add multiple clauses at once. *clauses* is an iterable of clauses,\n"
     "where each clause is an iterable of nonzero signed integers.\n"},

    {"set_sampling_set", (PyCFunction)counter_set_sampling_set<CounterState>, METH_O,
     "set_sampling_set(vars)\n\n"
     "Set the *sampling set* (also called the independent support).\n"
     "*vars* is an iterable of positive integers (1-based variable indices).\n"
     "Only variables in this set are counted; variables not in the set are\n"
     "treated as existentially quantified.  If this method is never called,\n"
     "all variables are included in the sampling set (unweighted projected\n"
     "model counting becomes plain model counting).\n\n"
     "If any variable index in *vars* exceeds the current variable count,\n"
     "the variable universe is extended automatically to accommodate it.\n"},

    {"count",            (PyCFunction)counter_count<CounterState>, METH_NOARGS,
     "count() -> int\n\n"
     "Run Arjun preprocessing followed by the Ganak model counter and\n"
     "return the exact model count as a Python integer.\n\n"
     "count() may only be called once per Counter instance.  Calling it\n"
     "a second time raises RuntimeError.  To count a modified formula,\n"
     "create a new Counter and add the desired clauses to it.\n"},

    {"new_vars",         (PyCFunction)counter_new_vars<CounterState>, METH_O,
     "new_vars(n)\n\n"
     "Declare *n* new variables.  Equivalent to extending the variable\n"
     "universe without adding any clauses.  Useful when you want to count\n"
     "over a known number of variables without adding tautological clauses.\n"},

    {"nof_vars",         (PyCFunction)counter_nof_vars<CounterState>, METH_NOARGS,
     "nof_vars() -> int\n\nReturn the number of variables seen so far.\n"},

    {"nof_clauses",      (PyCFunction)counter_nof_clauses<CounterState>, METH_NOARGS,
     "nof_clauses() -> int\n\nReturn the number of clauses added so far.\n"},

    {nullptr, nullptr, 0, nullptr}
};

// -------------------------------------------------------------------------
// Type object
// -------------------------------------------------------------------------

static PyTypeObject counter_type = {
    PyVarObject_HEAD_INIT(nullptr, 0)
    "pyganak.Counter",                           /* tp_name */
    sizeof(Counter),                             /* tp_basicsize */
    0,                                           /* tp_itemsize */
    (destructor)counter_dealloc<CounterState>,                 /* tp_dealloc */
    0,                                           /* tp_vectorcall_offset */
    nullptr,                                     /* tp_getattr */
    nullptr,                                     /* tp_setattr */
    nullptr,                                     /* tp_as_async */
    nullptr,                                     /* tp_repr */
    nullptr,                                     /* tp_as_number */
    nullptr,                                     /* tp_as_sequence */
    nullptr,                                     /* tp_as_mapping */
    nullptr,                                     /* tp_hash */
    nullptr,                                     /* tp_call */
    nullptr,                                     /* tp_str */
    nullptr,                                     /* tp_getattro */
    nullptr,                                     /* tp_setattro */
    nullptr,                                     /* tp_as_buffer */
    Py_TPFLAGS_DEFAULT,                          /* tp_flags */
    "Counter(verbose=0, seed=0)\n\n"
    "Exact model counter backed by the Ganak solver.\n\n"
    "Usage example::\n\n"
    "    from pyganak import Counter\n"
    "    c = Counter()\n"
    "    c.add_clause([1, 2])    # x1 OR x2\n"
    "    c.add_clause([-1, 2])   # NOT x1 OR x2\n"
    "    print(c.count())        # prints 2\n",
                                                 /* tp_doc */
    nullptr,                                     /* tp_traverse */
    nullptr,                                     /* tp_clear */
    nullptr,                                     /* tp_richcompare */
    0,                                           /* tp_weaklistoffset */
    nullptr,                                     /* tp_iter */
    nullptr,                                     /* tp_iternext */
    counter_methods,                             /* tp_methods */
    nullptr,                                     /* tp_members */
    nullptr,                                     /* tp_getset */
    nullptr,                                     /* tp_base */
    nullptr,                                     /* tp_dict */
    nullptr,                                     /* tp_descr_get */
    nullptr,                                     /* tp_descr_set */
    0,                                           /* tp_dictoffset */
    (initproc)Counter_init,                      /* tp_init */
    nullptr,                                     /* tp_alloc */
    counter_new<CounterState>, /* tp_new */
};

// =========================================================================
// WeightedCounter — like Counter but with per-literal MPFR weights.
// Accepts weights as Python floats (doubles); uses MPFR internally.
// count() returns a Python float (the MPFR result converted to double).
// =========================================================================

static int WCounter_init(WCounter* self, PyObject* args, PyObject* kwds) {
    static const char* kwlist[] = {"verbose", "seed", "prec", nullptr};
    int verbose = 0;
    unsigned long long seed = 0;
    unsigned long prec = 128;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "|iKk",
                                      const_cast<char**>(kwlist),
                                      &verbose, &seed, &prec))
        return -1;
    if (prec < 2 || prec > MAX_PREC) {
        PyErr_Format(PyExc_ValueError, "prec must be between 2 and %lu bits", MAX_PREC);
        return -1;
    }
    *self->state = WCounterState();
    self->state->verbose = verbose;
    self->state->seed = (uint64_t)seed;
    self->state->prec = (mpfr_prec_t)prec;
    return 0;
}

static PyObject* WCounter_set_lit_weight(WCounter* self, PyObject* args) {
    PyObject* lit_obj = nullptr;
    double weight = 0.0;
    if (!PyArg_ParseTuple(args, "Od", &lit_obj, &weight)) return nullptr;
    CMSat::Lit lit;
    if (!lit_from_py(lit_obj, lit)) return nullptr;
    if (!std::isfinite(weight)) {
        PyErr_SetString(PyExc_ValueError, "Weights must be finite");
        return nullptr;
    }
    self->state->max_var = std::max(self->state->max_var, lit.var() + 1);
    self->state->weights.emplace_back(lit, weight);
    Py_RETURN_NONE;
}

// -------------------------------------------------------------------------
// WeightedCounter method table
// -------------------------------------------------------------------------

static PyMethodDef wcounter_methods[] = {
    {"add_clause",       (PyCFunction)counter_add_clause<WCounterState>, METH_O,
     "add_clause(clause)\n\nAdd a clause (iterable of nonzero signed integers).\n"},
    {"add_clauses",      (PyCFunction)counter_add_clauses<WCounterState>, METH_O,
     "add_clauses(clauses)\n\nAdd multiple clauses at once.\n"},
    {"set_sampling_set", (PyCFunction)counter_set_sampling_set<WCounterState>, METH_O,
     "set_sampling_set(vars)\n\nSet the projection set (1-indexed variable numbers).\n"},
    {"set_lit_weight",   (PyCFunction)WCounter_set_lit_weight,   METH_VARARGS,
     "set_lit_weight(lit, weight)\n\n"
     "Set the weight of a literal.\n\n"
     "*lit* is a nonzero signed integer (1-indexed, positive = positive literal).\n"
     "*weight* is a Python float (double) — stored internally as an MPFR value\n"
     "at the precision specified in the constructor (default 128 bits).\n\n"
     "If only one literal of a variable is given a weight w, the other one gets\n"
     "1-w, as in the Model Counting Competition's format. Variables without any\n"
     "weight have weight 1 for both literals. Weights of variables outside of the\n"
     "sampling set are ignored.\n\n"
     "Example::\n\n"
     "    c.set_lit_weight( 1, 0.3)   # weight of x1  = 0.3\n"
     "    c.set_lit_weight(-1, 0.7)   # weight of ¬x1 = 0.7\n"},
    {"count",            (PyCFunction)counter_count<WCounterState>, METH_NOARGS,
     "count() -> float\n\n"
     "Run Arjun preprocessing followed by Ganak weighted model counting.\n"
     "Returns the weighted count as a Python float, inf if it is too large for one.\n"
     "The internal computation uses MPFR at the precision set in the constructor.\n"
     "count() may only be called once per instance.\n"},
    {"new_vars",         (PyCFunction)counter_new_vars<WCounterState>, METH_O,
     "new_vars(n)\n\nDeclare n new variables.\n"},
    {"nof_vars",         (PyCFunction)counter_nof_vars<WCounterState>, METH_NOARGS,
     "nof_vars() -> int\n\nReturn the number of variables seen so far.\n"},
    {"nof_clauses",      (PyCFunction)counter_nof_clauses<WCounterState>, METH_NOARGS,
     "nof_clauses() -> int\n\nReturn the number of clauses added so far.\n"},
    {nullptr, nullptr, 0, nullptr}
};

// -------------------------------------------------------------------------
// WeightedCounter type object
// -------------------------------------------------------------------------

static PyTypeObject wcounter_type = {
    PyVarObject_HEAD_INIT(nullptr, 0)
    "pyganak.WeightedCounter",                    /* tp_name */
    sizeof(WCounter),                             /* tp_basicsize */
    0,                                            /* tp_itemsize */
    (destructor)counter_dealloc<WCounterState>,                 /* tp_dealloc */
    0,                                            /* tp_vectorcall_offset */
    nullptr,                                      /* tp_getattr */
    nullptr,                                      /* tp_setattr */
    nullptr,                                      /* tp_as_async */
    nullptr,                                      /* tp_repr */
    nullptr,                                      /* tp_as_number */
    nullptr,                                      /* tp_as_sequence */
    nullptr,                                      /* tp_as_mapping */
    nullptr,                                      /* tp_hash */
    nullptr,                                      /* tp_call */
    nullptr,                                      /* tp_str */
    nullptr,                                      /* tp_getattro */
    nullptr,                                      /* tp_setattro */
    nullptr,                                      /* tp_as_buffer */
    Py_TPFLAGS_DEFAULT,                           /* tp_flags */
    "WeightedCounter(verbose=0, seed=0, prec=128)\n\n"
    "Weighted exact model counter backed by Ganak (MPFR field).\n\n"
    "Weights are supplied as Python floats (doubles) via set_lit_weight().\n"
    "Internally the computation uses MPFR at *prec* bits of precision\n"
    "(default 128).  count() returns a Python float.\n\n"
    "Example::\n\n"
    "    from pyganak import WeightedCounter\n"
    "    c = WeightedCounter()\n"
    "    c.add_clause([1, 2])      # x1 OR x2\n"
    "    c.set_lit_weight( 1, 0.3)\n"
    "    c.set_lit_weight(-1, 0.7)\n"
    "    c.set_lit_weight( 2, 0.4)\n"
    "    c.set_lit_weight(-2, 0.6)\n"
    "    print(c.count())\n",                     /* tp_doc */
    nullptr,                                      /* tp_traverse */
    nullptr,                                      /* tp_clear */
    nullptr,                                      /* tp_richcompare */
    0,                                            /* tp_weaklistoffset */
    nullptr,                                      /* tp_iter */
    nullptr,                                      /* tp_iternext */
    wcounter_methods,                             /* tp_methods */
    nullptr,                                      /* tp_members */
    nullptr,                                      /* tp_getset */
    nullptr,                                      /* tp_base */
    nullptr,                                      /* tp_dict */
    nullptr,                                      /* tp_descr_get */
    nullptr,                                      /* tp_descr_set */
    0,                                            /* tp_dictoffset */
    (initproc)WCounter_init,                      /* tp_init */
    nullptr,                                      /* tp_alloc */
    counter_new<WCounterState>, /* tp_new */
};

// -------------------------------------------------------------------------
// Module definition
// -------------------------------------------------------------------------

static PyModuleDef pyganak_module = {
    PyModuleDef_HEAD_INIT,
    "pyganak",
    "Python bindings for Ganak, an exact model counter.\n\n"
    "Ganak supports exact projected model counting with Arjun preprocessing.\n"
    "See Counter for the main API.\n",
    -1,
    nullptr,  /* module-level methods */
};

PyMODINIT_FUNC PyInit_pyganak(void) {
    if (PyType_Ready(&counter_type) < 0) return nullptr;
    if (PyType_Ready(&wcounter_type) < 0) return nullptr;

    PyObject* mod = PyModule_Create(&pyganak_module);
    if (!mod) return nullptr;

    Py_INCREF(&counter_type);
    if (PyModule_AddObject(mod, "Counter", (PyObject*)&counter_type) < 0) {
        Py_DECREF(&counter_type);
        Py_DECREF(mod);
        return nullptr;
    }

    Py_INCREF(&wcounter_type);
    if (PyModule_AddObject(mod, "WeightedCounter", (PyObject*)&wcounter_type) < 0) {
        Py_DECREF(&wcounter_type);
        Py_DECREF(mod);
        return nullptr;
    }

    if (PyModule_AddStringConstant(mod, "__version__", PYGANAK_VERSION) < 0) {
        Py_DECREF(mod);
        return nullptr;
    }
    if (PyModule_AddStringConstant(mod, "VERSION", PYGANAK_VERSION) < 0) {
        Py_DECREF(mod);
        return nullptr;
    }

    return mod;
}
