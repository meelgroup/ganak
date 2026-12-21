"""
Tests for the pyganak Python bindings.

Each test verifies model counts against independently known correct values.
Variable indices are 1-based (positive = positive literal, negative = negated).
"""

import importlib.metadata
import math
import re
import threading
from array import array
from fractions import Fraction
from pathlib import Path

import pytest
import pyganak

ROOT = Path(__file__).resolve().parents[2]


def count(clauses, sampling=None, nvars=0, **kwargs):
    c = pyganak.Counter(**kwargs)
    c.new_vars(nvars)
    c.add_clauses(clauses)
    if sampling is not None:
        c.set_sampling_set(sampling)
    return c.count()


def wcount(clauses, weights, sampling=None, nvars=0, **kwargs):
    c = pyganak.WeightedCounter(**kwargs)
    c.new_vars(nvars)
    c.add_clauses(clauses)
    if sampling is not None:
        c.set_sampling_set(sampling)
    for lit, w in weights.items():
        c.set_lit_weight(lit, w)
    return c.count()


# ---------------------------------------------------------------------------
# Module-level sanity
# ---------------------------------------------------------------------------

class TestModule:
    def test_version_exists(self):
        assert hasattr(pyganak, "__version__")
        assert isinstance(pyganak.__version__, str)
        assert len(pyganak.__version__) > 0

    def test_version_alias(self):
        assert pyganak.VERSION == pyganak.__version__

    def test_package_installs_only_pyganak(self):
        try:
            dist = importlib.metadata.distribution("pyganak")
        except importlib.metadata.PackageNotFoundError:
            pytest.skip("not installed as a package")
        modules = [f for f in dist.files if f.suffix == ".so" and len(f.parts) == 1]
        if Path(pyganak.__file__).resolve() not in [Path(f.locate()).resolve() for f in modules]:
            pytest.skip("testing another pyganak than the installed one")
        assert len(modules) == 1

    def test_counter_class_exists(self):
        assert hasattr(pyganak, "Counter")


# ---------------------------------------------------------------------------
# Constructor / basic interface
# ---------------------------------------------------------------------------

class TestConstructor:
    def test_default_construction(self):
        c = pyganak.Counter()
        assert c.nof_vars() == 0
        assert c.nof_clauses() == 0

    def test_verbose_kwarg(self):
        c = pyganak.Counter(verbose=0)
        assert c is not None

    def test_seed_kwarg(self):
        c = pyganak.Counter(seed=42)
        assert c is not None

    def test_both_kwargs(self):
        c = pyganak.Counter(verbose=0, seed=123)
        assert c is not None

    def test_bad_arg_type(self):
        with pytest.raises(TypeError):
            pyganak.Counter(verbose="yes")  # type: ignore


# ---------------------------------------------------------------------------
# add_clause / add_clauses
# ---------------------------------------------------------------------------

class TestAddClause:
    def test_add_single_clause(self):
        c = pyganak.Counter()
        c.add_clause([1, 2])
        assert c.nof_clauses() == 1
        assert c.nof_vars() == 2

    def test_add_clause_updates_max_var(self):
        c = pyganak.Counter()
        c.add_clause([3, -5])
        assert c.nof_vars() == 5

    def test_add_clauses_list(self):
        c = pyganak.Counter()
        c.add_clauses([[1, 2], [-1, 3], [2, -3]])
        assert c.nof_clauses() == 3

    def test_add_clauses_generator(self):
        c = pyganak.Counter()
        c.add_clauses(([i] for i in [1, 2, 3]))
        assert c.nof_clauses() == 3

    def test_zero_literal_raises(self):
        c = pyganak.Counter()
        with pytest.raises(ValueError):
            c.add_clause([1, 0, 2])

    def test_empty_clause_is_unsat(self):
        # An empty clause makes the formula UNSAT → count = 0
        c = pyganak.Counter()
        c.add_clause([1])
        c.add_clause([])     # empty clause = False
        assert c.count() == 0


# ---------------------------------------------------------------------------
# set_sampling_set
# ---------------------------------------------------------------------------

class TestSamplingSet:
    def test_set_sampling_set_basic(self):
        c = pyganak.Counter()
        c.add_clause([1, 2, 3])
        c.set_sampling_set([1, 2])    # count only over vars 1 and 2
        assert c.count() == 4

    def test_sampling_set_zero_raises(self):
        c = pyganak.Counter()
        with pytest.raises(ValueError):
            c.set_sampling_set([0, 1])

    def test_sampling_set_negative_raises(self):
        c = pyganak.Counter()
        with pytest.raises(ValueError):
            c.set_sampling_set([-1, 1])


# ---------------------------------------------------------------------------
# Core counting correctness
# ---------------------------------------------------------------------------

class TestCounting:
    """
    All expected counts are independently verified.
    """

    def test_no_vars_no_clauses(self):
        # Empty formula over 0 variables: exactly 1 model (the empty assignment).
        c = pyganak.Counter()
        result = c.count()
        assert result == 1

    def test_two_unconstrained_vars(self):
        # 2 unconstrained variables → 4 models.
        c = pyganak.Counter()
        c.new_vars(2)
        assert c.count() == 4

    def test_new_vars_increases_nof_vars(self):
        c = pyganak.Counter()
        c.new_vars(5)
        assert c.nof_vars() == 5
        c.new_vars(3)
        assert c.nof_vars() == 8

    def test_unit_clause_positive(self):
        # x1: exactly 1 model (x1=T), var x2 free → 2 models (if 2 vars declared)
        # Use only x1: 1 model.
        c = pyganak.Counter()
        c.add_clause([1])
        assert c.count() == 1

    def test_unit_clause_negative(self):
        # ¬x1: 1 model (x1=F)
        c = pyganak.Counter()
        c.add_clause([-1])
        assert c.count() == 1

    def test_two_unit_clauses(self):
        # x1 ∧ x2: 1 model
        c = pyganak.Counter()
        c.add_clause([1])
        c.add_clause([2])
        assert c.count() == 1

    def test_contradicting_units(self):
        # x1 ∧ ¬x1: UNSAT → 0 models
        c = pyganak.Counter()
        c.add_clause([1])
        c.add_clause([-1])
        assert c.count() == 0

    def test_two_var_disjunction(self):
        # (x1 ∨ x2): 3 models (TT, TF, FT)
        c = pyganak.Counter()
        c.add_clause([1, 2])
        assert c.count() == 3

    def test_two_var_conjunction(self):
        # (x1) ∧ (x2): 1 model
        c = pyganak.Counter()
        c.add_clause([1])
        c.add_clause([2])
        assert c.count() == 1

    def test_two_var_xor_via_clauses(self):
        # x1 XOR x2 = (x1 ∨ x2) ∧ (¬x1 ∨ ¬x2): 2 models (TF, FT)
        c = pyganak.Counter()
        c.add_clause([1, 2])
        c.add_clause([-1, -2])
        assert c.count() == 2

    def test_two_var_xnor_via_clauses(self):
        # ¬(x1 XOR x2) = (¬x1 ∨ x2) ∧ (x1 ∨ ¬x2): 2 models (TT, FF)
        c = pyganak.Counter()
        c.add_clause([-1, 2])
        c.add_clause([1, -2])
        assert c.count() == 2

    def test_three_var_all_false_forbidden(self):
        # (x1 ∨ x2 ∨ x3): 7 models (all assignments except FFF)
        c = pyganak.Counter()
        c.add_clause([1, 2, 3])
        assert c.count() == 7

    def test_three_var_all_true_forced(self):
        # x1 ∧ x2 ∧ x3: 1 model
        c = pyganak.Counter()
        c.add_clause([1])
        c.add_clause([2])
        c.add_clause([3])
        assert c.count() == 1

    def test_pigeon_hole_2_3(self):
        # Pigeonhole: 2 pigeons, 3 holes: 3^3 - 2*2^3 + 1 = 12
        # var(i,j) = (i-1)*3 + j  →  p11=1, p12=2, p13=3, p21=4, p22=5, p23=6
        c = pyganak.Counter()
        c.add_clause([1, 2, 3])    # pigeon 1 in some hole
        c.add_clause([4, 5, 6])    # pigeon 2 in some hole
        # At-most-one-pigeon-per-hole:
        c.add_clause([-1, -4])
        c.add_clause([-2, -5])
        c.add_clause([-3, -6])
        assert c.count() == 12

    def test_result_is_python_int(self):
        c = pyganak.Counter()
        c.add_clause([1, 2])
        result = c.count()
        assert type(result) is int

    def test_large_count_is_big_integer(self):
        # 20 unconstrained variables → 2^20 = 1,048,576 models
        c = pyganak.Counter()
        c.new_vars(20)
        result = c.count()
        assert result == 2**20

    def test_count_second_call_raises(self):
        # count() may only be called once per instance.
        c = pyganak.Counter()
        c.add_clause([1, 2])
        c.count()
        with pytest.raises(RuntimeError):
            c.count()

    def test_sampling_set_projection(self):
        # (x1 ∨ x2 ∨ x3) projected onto {x1, x2}:
        #   x1=T, x2=T  → satisfiable (x3 free) → 1 projected model
        #   x1=T, x2=F  → satisfiable               → 1 projected model
        #   x1=F, x2=T  → satisfiable               → 1 projected model
        #   x1=F, x2=F  → only if x3=T satisfies → 1 projected model
        # All 4 assignments of {x1,x2} satisfy the projected formula → 4
        c = pyganak.Counter()
        c.add_clause([1, 2, 3])
        c.set_sampling_set([1, 2])
        assert c.count() == 4

    def test_sampling_set_strict_projection(self):
        # x1 ∧ x2: projected onto {x1} → 1 (x1 must be T)
        c = pyganak.Counter()
        c.add_clause([1])
        c.add_clause([2])
        c.set_sampling_set([1])
        assert c.count() == 1

    def test_clauses_with_large_var_index(self):
        # Make sure high variable numbers work without issue
        c = pyganak.Counter()
        c.add_clause([100, -200])
        assert c.count() == 3 * 2**198


# ---------------------------------------------------------------------------
# Multiple independent Counter instances
# ---------------------------------------------------------------------------

class TestMultipleCounters:
    def test_independent_instances(self):
        c1 = pyganak.Counter()
        c1.add_clause([1, 2])

        c2 = pyganak.Counter()
        c2.add_clause([1])

        assert c1.count() == 3
        assert c2.count() == 1

    def test_instance_isolation(self):
        # Adding to c1 doesn't affect c2
        c1 = pyganak.Counter()
        c2 = pyganak.Counter()
        c1.add_clause([1, 2])
        assert c2.nof_clauses() == 0


# ---------------------------------------------------------------------------
# Successive counts use separate Counter instances (count() is one-shot)
# ---------------------------------------------------------------------------

class TestSuccessiveCounts:
    def test_tighter_formula_has_fewer_models(self):
        # (x1 ∨ x2) alone: 3 models.
        # (x1 ∨ x2) ∧ (¬x1 ∨ ¬x2): 2 models (XOR).
        # Use two separate Counter instances.
        c1 = pyganak.Counter()
        c1.add_clause([1, 2])
        assert c1.count() == 3

        c2 = pyganak.Counter()
        c2.add_clause([1, 2])
        c2.add_clause([-1, -2])
        assert c2.count() == 2

    def test_contradiction_gives_zero(self):
        # x1 alone: 1 model.  x1 ∧ ¬x1: 0 models.
        c1 = pyganak.Counter()
        c1.add_clause([1])
        assert c1.count() == 1

        c2 = pyganak.Counter()
        c2.add_clause([1])
        c2.add_clause([-1])
        assert c2.count() == 0


# ---------------------------------------------------------------------------
# WeightedCounter
# ---------------------------------------------------------------------------

class TestWeightedCounterBasic:
    def test_class_exists(self):
        assert hasattr(pyganak, "WeightedCounter")

    def test_default_construction(self):
        c = pyganak.WeightedCounter()
        assert c.nof_vars() == 0
        assert c.nof_clauses() == 0

    def test_prec_kwarg(self):
        c = pyganak.WeightedCounter(prec=256)
        assert c is not None

    def test_prec_too_small_raises(self):
        with pytest.raises(ValueError):
            pyganak.WeightedCounter(prec=1)

    def test_result_is_float(self):
        c = pyganak.WeightedCounter()
        c.add_clause([1])
        c.set_lit_weight(1, 1.0)
        c.set_lit_weight(-1, 0.0)
        result = c.count()
        assert type(result) is float

    def test_count_once_only(self):
        c = pyganak.WeightedCounter()
        c.add_clause([1])
        c.count()
        with pytest.raises(RuntimeError):
            c.count()

    def test_zero_lit_weight_raises(self):
        c = pyganak.WeightedCounter()
        with pytest.raises((ValueError, TypeError)):
            c.set_lit_weight(0, 1.0)


class TestWeightedCounterCorrectness:
    def test_unit_clause_weighted(self):
        # x1 forced true, w(x1)=0.3, w(¬x1)=0.7 → count = 0.3
        c = pyganak.WeightedCounter()
        c.add_clause([1])
        c.set_lit_weight( 1, 0.3)
        c.set_lit_weight(-1, 0.7)
        assert math.isclose(c.count(), 0.3, rel_tol=1e-9)

    def test_two_var_disjunction_weighted(self):
        # (x1 ∨ x2):  models (T,T), (T,F), (F,T)
        # w(x1=T)=0.3, w(x1=F)=0.7, w(x2=T)=0.4, w(x2=F)=0.6
        # (T,T)=0.3*0.4=0.12, (T,F)=0.3*0.6=0.18, (F,T)=0.7*0.4=0.28
        # total = 0.58
        c = pyganak.WeightedCounter()
        c.add_clause([1, 2])
        c.set_lit_weight( 1, 0.3)
        c.set_lit_weight(-1, 0.7)
        c.set_lit_weight( 2, 0.4)
        c.set_lit_weight(-2, 0.6)
        assert math.isclose(c.count(), 0.58, rel_tol=1e-9)

    def test_unsat_formula_weighted(self):
        # x1 ∧ ¬x1 is UNSAT → count = 0
        c = pyganak.WeightedCounter()
        c.add_clause([1])
        c.add_clause([-1])
        c.set_lit_weight( 1, 0.5)
        c.set_lit_weight(-1, 0.5)
        assert c.count() == 0.0

    def test_unit_weight_equals_unweighted(self):
        # When all weights are 1.0, the weighted count equals the plain count.
        c_plain = pyganak.Counter()
        c_plain.add_clause([1, 2])
        plain = c_plain.count()  # 3

        c_weighted = pyganak.WeightedCounter()
        c_weighted.add_clause([1, 2])
        c_weighted.set_lit_weight( 1, 1.0)
        c_weighted.set_lit_weight(-1, 1.0)
        c_weighted.set_lit_weight( 2, 1.0)
        c_weighted.set_lit_weight(-2, 1.0)
        assert math.isclose(c_weighted.count(), float(plain), rel_tol=1e-9)

    def test_higher_precision_same_result(self):
        # prec=128 and prec=256 should give the same double-precision result.
        def make():
            c = pyganak.WeightedCounter(prec=128)
            c.add_clause([1, 2])
            c.set_lit_weight( 1, 0.3)
            c.set_lit_weight(-1, 0.7)
            c.set_lit_weight( 2, 0.4)
            c.set_lit_weight(-2, 0.6)
            return c.count()

        def make256():
            c = pyganak.WeightedCounter(prec=256)
            c.add_clause([1, 2])
            c.set_lit_weight( 1, 0.3)
            c.set_lit_weight(-1, 0.7)
            c.set_lit_weight( 2, 0.4)
            c.set_lit_weight(-2, 0.6)
            return c.count()

        assert math.isclose(make(), make256(), rel_tol=1e-12)

    def test_add_clauses_weighted(self):
        c = pyganak.WeightedCounter()
        c.add_clauses([[1, 2], [-1, 2]])
        c.set_lit_weight( 1, 0.5)
        c.set_lit_weight(-1, 0.5)
        c.set_lit_weight( 2, 0.5)
        c.set_lit_weight(-2, 0.5)
        assert c.count() == 0.5

    def test_sampling_set_weighted(self):
        # (x1 ∨ x2 ∨ x3) projected onto {x1, x2}, all weights 0.5
        c = pyganak.WeightedCounter()
        c.add_clause([1, 2, 3])
        c.set_sampling_set([1, 2])
        for lit in [1, -1, 2, -2, 3, -3]:
            c.set_lit_weight(lit, 0.5)
        assert c.count() == 1.0


# ---------------------------------------------------------------------------
# Free, fixed and equivalent variables: Arjun takes them out of the formula,
# and their factor has to come back (the pyapproxmc bug, ApproxMC issue #87)
# ---------------------------------------------------------------------------

README_CLAUSES = [[1, 2, 3], [3, 20]]


class TestSimplifiedAwayVars:
    @pytest.mark.parametrize("seed", [0, 7, 2157])
    def test_free_vars(self, seed):
        assert count(README_CLAUSES, seed=seed) == 11 * 2**16
        assert count(README_CLAUSES, range(1, 10), seed=seed) == 7 * 2**6

    def test_projection_on_all_vars_same_as_none(self):
        assert count(README_CLAUSES, range(1, 21)) == 11 * 2**16

    def test_projection_order_and_duplicates_irrelevant(self):
        assert count(README_CLAUSES, [9, 3, 7, 1, 5, 2, 8, 4, 6, 3, 9]) == 7 * 2**6

    def test_projection_only_free_vars(self):
        assert count([[1, 20]], range(2, 10)) == 2**8
        assert count([[1, 20]], [5]) == 2

    def test_projection_without_free_vars(self):
        assert count(README_CLAUSES, [1, 2, 3]) == 7

    def test_projection_var_free_after_projecting(self):
        assert count([[3, 20]], [3]) == 2

    def test_projection_var_in_no_clause(self):
        assert count([[1, 2]], [1, 2, 10]) == 3 * 2

    def test_empty_projection(self):
        assert count([[1, 2]], []) == 1
        assert count([[1], [-1]], []) == 0

    def test_new_vars_are_counted(self):
        assert count([[1, 2]], nvars=10) == 3 * 2**8
        assert wcount([[1, 2]], {}, nvars=10) == 3 * 2**8

    def test_unit(self):
        assert count([[-5]]) == 2**4

    def test_equivalence(self):
        assert count([[1, -2], [-1, 2], [10, 9]]) == 2 * 2**6 * 3

    def test_xor(self):
        xor = [[1, 2, 3], [1, -2, -3], [-1, 2, -3], [-1, -2, 3]]
        assert count(xor + [[10, 9]], range(1, 9)) == 4 * 2**5

    def test_unsat(self):
        assert count([[1], [-1], [2, 20]]) == 0
        assert count([[1], [-1], [2, 20]], range(1, 10)) == 0

    def test_tautology_and_repeated_literals(self):
        assert count([[1, -1], [2, 2, 3, 3], [-1, 1, 2]]) == 6

    def test_more_than_4300_digits(self):
        assert count([], nvars=20000) == 2**20000

    def test_weighted_free_fixed_equivalent(self):
        w = {1: 0.25, -1: 0.5, 2: 2.0, -2: 3.0, 3: 0.5, -3: 0.125, 4: 5.0, -4: 1.0}
        assert wcount([[2], [3, -4], [-3, 4]], w) == 0.75 * 2 * (0.5 * 5 + 0.125)


# ---------------------------------------------------------------------------
# Weight semantics: the same as the ganak binary's
# ---------------------------------------------------------------------------

class TestWeightSemantics:
    @pytest.mark.parametrize("clauses, want", [
        ([[2]], 2.0),                   # fixed
        ([[1, -2], [-1, 2]], 2.0),      # equivalent to a projected var
        ([[1, 2]], 2.0),
        ([[1, 2], [-1, 2]], 2.0),
        ([[1], [1, 2]], 1.0),
    ])
    def test_weights_outside_projection_ignored(self, clauses, want):
        assert wcount(clauses, {2: 0.25, -2: 0.75}, [1], nvars=2) == want

    def test_weights_outside_projection_ignored_in_any_order(self):
        c = pyganak.WeightedCounter()
        c.set_lit_weight(2, 0.25)
        c.set_lit_weight(1, 0.5)
        c.set_lit_weight(-1, 3.0)
        c.add_clause([1, -2])
        c.add_clause([-1, 2])
        c.set_sampling_set([1])
        assert c.count() == 3.5

    def test_one_sided_weight(self):
        assert wcount([[-1]], {1: 0.25}) == 0.75
        assert wcount([[1]], {-1: 0.25}) == 0.75

    def test_unweighted_vars_count_as_one(self):
        assert wcount([], {1: 0.25, -1: 0.5}, nvars=3) == 0.75 * 4

    def test_last_weight_wins(self):
        c = pyganak.WeightedCounter()
        c.add_clause([1])
        c.set_lit_weight(1, 0.25)
        c.set_lit_weight(-1, 0.5)
        c.set_lit_weight(1, 4.0)
        assert c.count() == 4.0

    def test_negative_and_cancelling_weights(self):
        assert wcount([[1, 2]], {1: -1.0, -1: 1.0, 2: 0.5, -2: 2.0}) == -2.0
        assert wcount([], {1: -1.0, -1: 1.0}, nvars=5) == 0.0

    def test_zero_weight(self):
        assert wcount([[1, 2]], {1: 0.0, -1: 1.0, 2: 0.5, -2: 0.5}) == 0.5

    def test_weighted_variable_in_no_clause(self):
        assert wcount([], {3: 0.5, -3: 0.75}) == 1.25 * 4

    def test_too_large_for_a_float(self):
        assert wcount([], {}, nvars=2000) == math.inf

    @pytest.mark.parametrize("weight", [math.nan, math.inf, -math.inf])
    def test_not_finite_raises(self, weight):
        c = pyganak.WeightedCounter()
        with pytest.raises(ValueError):
            c.set_lit_weight(1, weight)
        assert c.nof_vars() == 0

    @pytest.mark.parametrize("prec", [0, 1, 2**40, 2**62])
    def test_bad_precision_raises(self, prec):
        with pytest.raises(ValueError):
            pyganak.WeightedCounter(prec=prec)


# ---------------------------------------------------------------------------
# Input handling, the same for both classes
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("cls", [pyganak.Counter, pyganak.WeightedCounter])
class TestInput:
    def test_empty_clause_without_vars(self, cls):
        c = cls()
        c.add_clause([])
        assert c.count() == 0

    @pytest.mark.parametrize("to_clause", [list, tuple, iter, set, lambda cl: array("i", cl), lambda cl: array("q", cl)])
    def test_iterables(self, cls, to_clause):
        c = cls()
        c.add_clause(to_clause([1, 2, 3]))
        c.add_clauses(to_clause(cl) for cl in [[3, 20]])
        c.set_sampling_set(to_clause(range(1, 10)))
        assert c.count() == 7 * 2**6

    def test_numpy(self, cls):
        np = pytest.importorskip("numpy")
        c = cls()
        c.add_clauses(np.array([[1, 2], [-1, 2]]))
        c.set_sampling_set(np.arange(1, 5))
        assert c.count() == 2 * 4

    @pytest.mark.parametrize("var", [2**28 + 1, 2**31, 2**32 + 1, 2**63, 2**64 + 1])
    def test_too_large_var_raises(self, cls, var):
        c = cls()
        for lit in (var, -var):
            with pytest.raises(OverflowError):
                c.add_clause([1, lit])
            with pytest.raises(OverflowError):
                c.add_clauses([[1, lit]])
        with pytest.raises(OverflowError):
            c.set_sampling_set([var])
        with pytest.raises(OverflowError):
            c.new_vars(var)
        assert (c.nof_vars(), c.nof_clauses()) == (0, 0)

    @pytest.mark.parametrize("bad, exc", [
        ([10, 0], ValueError), ([10, 1.5], TypeError), ([10, "1"], TypeError), ([10, None], TypeError), (10, TypeError)])
    def test_rejected_input_changes_nothing(self, cls, bad, exc):
        c = cls()
        c.add_clause([1, 2])
        with pytest.raises(exc):
            c.add_clause(bad)
        with pytest.raises(exc):
            c.add_clauses([[5, 6], bad])
        with pytest.raises(exc):
            c.set_sampling_set(bad)
        assert (c.nof_vars(), c.nof_clauses()) == (2, 1)
        assert c.count() == 3

    def test_exception_in_generator_passes_through(self, cls):
        def gen():
            yield [1, 2]
            raise KeyError("mine")
        c = cls()
        with pytest.raises(KeyError):
            c.add_clauses(gen())
        assert (c.nof_vars(), c.nof_clauses()) == (0, 0)

    def test_negative_new_vars_raises(self, cls):
        with pytest.raises(OverflowError):
            cls().new_vars(-1)

    def test_reinit_starts_over(self, cls):
        c = cls()
        c.add_clauses(README_CLAUSES)
        c.set_sampling_set([1])
        c.count()
        c.__init__()
        assert (c.nof_vars(), c.nof_clauses()) == (0, 0)
        c.add_clause([1, 2])
        assert c.count() == 3

    def test_counts_in_parallel_threads(self, cls):
        res = {}

        def run(i):
            c = cls(seed=i)
            c.add_clauses([[v, v + 1, -(v + 2)] for v in range(1, 30 + i % 4)])
            res[i] = c.count()
        threads = [threading.Thread(target=run, args=(i,)) for i in range(16)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        for i in range(16):
            c = cls()
            c.add_clauses([[v, v + 1, -(v + 2)] for v in range(1, 30 + i % 4)])
            assert res[i] == c.count()


# ---------------------------------------------------------------------------
# The expected counts in the ganak binary's own tests, and in the README
# ---------------------------------------------------------------------------

def cnf_files_with_counts():
    for path in sorted((ROOT / "tests" / "cnf-files").rglob("*.cnf")):
        text = path.read_text()
        want = set(re.findall(r"\^c s exact arb (int|frac) (-?\d+(?:/\d+)?)\$", text))
        weighted = re.search(r"^c p weight", text, re.M)
        want = {Fraction(n) for kind, n in want if kind == "frac" or not weighted}
        if len(want) == 1 and "MUST MULTIPLY" not in text:
            yield pytest.param(text, want.pop(), id=path.name)


CNF_FILES = list(cnf_files_with_counts())


def test_found_cnf_files():
    assert len(CNF_FILES) >= 15


@pytest.mark.parametrize("text, want", CNF_FILES)
def test_cnf_file(text, want):
    nvars, clauses, sampling, weights = 0, [], None, {}
    for line in text.splitlines():
        t = line.split()
        if t[:2] == ["p", "cnf"]:
            nvars = int(t[2])
        elif t[:3] == ["c", "p", "show"]:
            sampling = [int(x) for x in t[3:-1]]
        elif t[:3] == ["c", "p", "weight"]:
            weights[int(t[3])] = float(Fraction(t[4]))
        elif t and t[0] != "c":
            clauses.append([int(x) for x in t[:-1]])
    if not weights:
        assert count(clauses, sampling, nvars) == want
    assert math.isclose(wcount(clauses, weights, sampling, nvars), want, rel_tol=1e-12)


def test_readme_examples(capsys):
    blocks = re.findall(r"```python\n(.*?)```", (ROOT / "python" / "README.md").read_text(), re.S)
    checked = 0
    for block in blocks:
        want = re.findall(r"^print\(.*\) *# (?:→ )?([\d.]+)", block, re.M)
        if "import" not in block or not want:
            continue
        exec(block, {})
        got = capsys.readouterr().out.split()
        assert [float(x) for x in got] == pytest.approx([float(x) for x in want])
        checked += 1
    assert checked >= 5
