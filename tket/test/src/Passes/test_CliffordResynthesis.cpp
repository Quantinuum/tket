// Copyright Quantinuum
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include "../testutil.hpp"
#include "tket/Circuit/Circuit.hpp"
#include "tket/Clifford/UnitaryTableau.hpp"
#include "tket/Converters/Converters.hpp"
#include "tket/OpType/OpType.hpp"
#include "tket/Ops/ClExpr.hpp"
#include "tket/Ops/ClassicalOps.hpp"
#include "tket/Predicates/CompilationUnit.hpp"
#include "tket/Predicates/PassGenerators.hpp"
#include "tket/Transformations/BasicOptimisation.hpp"
#include "tket/Transformations/Decomposition.hpp"
#include "tket/Transformations/OptimisationPass.hpp"
#include "tket/Utils/Expression.hpp"

namespace tket {
namespace test_CliffordResynthesis {

void check_clifford_resynthesis(const Circuit &c) {
  Circuit c0 = c;
  CompilationUnit cu(c0);
  gen_clifford_resynthesis_pass()->apply(cu);
  Circuit c1 = cu.get_circ_ref();

  REQUIRE(test_unitary_comparison(c0, c1, true));
}

// The result of the first step of the default resynthesis, which only uses
// tableaus.
static Circuit apply_tableau_method(const Circuit &c0, bool allow_swaps) {
  const auto tableau_method = [allow_swaps](const Circuit &c) {
    Circuit c1(c);
    Transforms::decompose_multi_qubits_CX().apply(c1);
    Transforms::decompose_cliffords_std().apply(c1);
    Transforms::remove_redundancies().apply(c1);
    Circuit c2 = unitary_tableau_to_circuit(circuit_to_unitary_tableau(c1));
    Transforms::clifford_simp(allow_swaps).apply(c2);
    return c2;
  };
  CompilationUnit cu(c0);
  gen_clifford_resynthesis_pass(tableau_method, allow_swaps)->apply(cu);
  return cu.get_circ_ref();
}

// Check that the result of the default resynthesis is equivalent to the
// original, and not worse than the result of its first step. Returns the
// result.
static Circuit check_not_worse_than_tableau_method(
    const Circuit &c0, bool allow_swaps) {
  CompilationUnit cu(c0);
  gen_clifford_resynthesis_pass(std::nullopt, allow_swaps)->apply(cu);
  const Circuit tableau_result = apply_tableau_method(c0, allow_swaps);
  if (c0.n_bits() == 0) {
    symbol_map_t values;
    for (const Sym &symbol : c0.free_symbols()) {
      values.insert({symbol, 0.3 + 0.26 * values.size()});
    }
    Circuit c1(c0), c2(cu.get_circ_ref());
    c1.symbol_substitution(values);
    c2.symbol_substitution(values);
    REQUIRE(test_unitary_comparison(c1, c2, true));
  }
  if (!allow_swaps) CHECK_FALSE(cu.get_circ_ref().has_implicit_wireswaps());
  // Compare the circuits directly and after common follow-up steps.
  const Transform replace_wire_swaps([](Circuit &c) {
    c.replace_all_implicit_wire_swaps();
    return true;
  });
  const Transform to_tk1 = Transforms::squash_1qb_to_tk1();
  const Transform to_cx_and_tk1 =
      Transforms::decompose_multi_qubits_CX() >> to_tk1;
  for (const Transform &transform :
       {Transforms::id, to_tk1, to_cx_and_tk1, replace_wire_swaps,
        replace_wire_swaps >> to_tk1, replace_wire_swaps >> to_cx_and_tk1}) {
    Circuit c1(cu.get_circ_ref());
    Circuit c2(tableau_result);
    transform.apply(c1);
    transform.apply(c2);
    CHECK(c1.count_n_qubit_gates(2) <= c2.count_n_qubit_gates(2));
    CHECK(c1.n_gates() <= c2.n_gates());
    CHECK(c1.depth() <= c2.depth());
    CHECK(c1.depth_2q() <= c2.depth_2q());
  }
  return cu.get_circ_ref();
}

struct RandomCircuitCase {
  unsigned seed;
  unsigned n_qubits;
  unsigned n_gates;
  // On average, `add_first` and `add_second` are called after this many gates.
  unsigned first_period;
  unsigned second_period;
  bool allow_swaps;
  unsigned n_2q_gates;  // expected number after the resynthesis
};

typedef std::function<void(Circuit &, std::mt19937 &, unsigned)> AddOperation;

// Resynthesise a circuit with random gates of the given types, each of them
// followed by other operations on two of its qubits.
static void check_random_circuit(
    const RandomCircuitCase &test_case, unsigned n_bits,
    const std::vector<OpType> &types, const AddOperation &add_first,
    const AddOperation &add_second) {
  const unsigned n = test_case.n_qubits;
  std::mt19937 rng(test_case.seed);
  Circuit c0(n, n_bits);
  for (unsigned i = 0; i < test_case.n_gates; i++) {
    const unsigned a = rng() % n;
    const unsigned b = (a + 1 + rng() % (n - 1)) % n;
    const OpType type = types[rng() % types.size()];
    std::vector<unsigned> qubits{a, b};
    if (type == OpType::BRIDGE || type == OpType::CCX) {
      unsigned c = 0;
      while (c == a || c == b) c++;
      qubits.push_back(c);
    }
    c0.add_op<unsigned>(type, qubits);
    if (rng() % test_case.first_period == 0) add_first(c0, rng, b);
    if (rng() % test_case.second_period == 0) add_second(c0, rng, a);
  }
  const Circuit c1 =
      check_not_worse_than_tableau_method(c0, test_case.allow_swaps);
  CHECK(c1.count_n_qubit_gates(2) <= test_case.n_2q_gates);
}

static void add_h(Circuit &c, std::mt19937 &, unsigned qubit) {
  c.add_op<unsigned>(OpType::H, {qubit});
}

SCENARIO("SynthesiseCliffordResynthesis correctness") {
  GIVEN("A small Clifford circuit") {
    Circuit c(2);
    c.add_op<unsigned>(OpType::H, {0});
    c.add_op<unsigned>(OpType::CX, {0, 1});
    check_clifford_resynthesis(c);
  }
  GIVEN("A Clifford and a non-Clifford operation") {
    Circuit c(2);
    c.add_op<unsigned>(OpType::CX, {0, 1});
    c.add_op<unsigned>(OpType::T, {0});
    check_clifford_resynthesis(c);
  }
  GIVEN("A circuit with two Clifford subcircuits") {
    Circuit c(4);
    c.add_op<unsigned>(OpType::T, {0});
    c.add_op<unsigned>(OpType::CX, {0, 1});  // (0)
    c.add_op<unsigned>(OpType::CY, {1, 2});  // (0)
    c.add_op<unsigned>(OpType::CZ, {0, 1});  // (0)
    c.add_op<unsigned>(OpType::TK2, {0.1, 0.2, 0.3}, {2, 3});
    c.add_op<unsigned>(OpType::T, {1});
    c.add_op<unsigned>(OpType::CX, {1, 2});  // (1)
    c.add_op<unsigned>(OpType::H, {2});      // (1)
    c.add_op<unsigned>(OpType::CY, {2, 3});  // (1)
    c.add_op<unsigned>(OpType::TK2, {0.1, 0.2, 0.3}, {1, 2});
    check_clifford_resynthesis(c);
  }
  GIVEN("A more complex example") {
    Circuit c(5);
    c.add_op<unsigned>(OpType::H, {0});
    c.add_op<unsigned>(OpType::X, {1});
    c.add_op<unsigned>(OpType::T, {2});
    c.add_op<unsigned>(OpType::Y, {3});
    c.add_op<unsigned>(OpType::Z, {4});
    c.add_op<unsigned>(OpType::CX, {2, 3});
    c.add_op<unsigned>(OpType::T, {2});
    c.add_op<unsigned>(OpType::S, {3});
    c.add_op<unsigned>(OpType::V, {1});
    c.add_op<unsigned>(OpType::V, {2});
    c.add_op<unsigned>(OpType::Vdg, {3});
    c.add_op<unsigned>(OpType::CY, {1, 3});
    c.add_op<unsigned>(OpType::CZ, {3, 4});
    c.add_op<unsigned>(OpType::SWAP, {2, 3});
    c.add_op<unsigned>(OpType::Sdg, {4});
    c.add_op<unsigned>(OpType::CX, {3, 0});
    c.add_op<unsigned>(OpType::V, {0});
    check_clifford_resynthesis(c);
  }
  GIVEN("A circuit with no Clifford gates") {
    Circuit c(1);
    c.add_op<unsigned>(OpType::T, {0});
    check_clifford_resynthesis(c);
  }
  GIVEN("An Rz(0) gate and a ZZMax gate") {
    // Test workaround for https://github.com/quantinuum/tket/issues/1268
    Circuit c(2);
    c.add_op<unsigned>(OpType::Rz, 0., {0});
    c.add_op<unsigned>(OpType::ZZMax, {0, 1});
    check_clifford_resynthesis(c);
  }
  GIVEN("A troublesome circuit (1)") {
    // https://github.com/quantinuum/tket/issues/1279
    Circuit c(3);
    c.add_op<unsigned>(OpType::ECR, {1, 2});
    c.add_op<unsigned>(OpType::CnRy, 0., {0, 1});
    c.add_op<unsigned>(OpType::Rz, 0., {1});
    c.add_op<unsigned>(OpType::ZZMax, {2, 1});
    check_clifford_resynthesis(c);
  }
  GIVEN("A troublesome circuit (2)") {
    Circuit c(2);
    c.add_op<unsigned>(OpType::CX, {0, 1});
    c.add_op<unsigned>(OpType::Z, {0});
    c.add_op<unsigned>(OpType::T, {0});
    c.add_op<unsigned>(OpType::CY, {1, 0});
    check_clifford_resynthesis(c);
  }
  GIVEN("A Clifford-angle NPhasedX on 1 qubit") {
    // https://github.com/quantinuum/tket/issues/1408
    Circuit c(1);
    c.add_op<unsigned>(OpType::NPhasedX, {0.5, 0.0}, {0});
    check_clifford_resynthesis(c);
  }
  GIVEN("A Clifford-angle NPhasedX on 2 qubits") {
    Circuit c(2);
    c.add_op<unsigned>(OpType::NPhasedX, {0.5, 0.0}, {0, 1});
    check_clifford_resynthesis(c);
  }

  GIVEN("A troublesome circuit (3)") {
    // https://github.com/quantinuum/tket/issues/1468
    Circuit c0(6);
    c0.add_op<unsigned>(OpType::XXPhase, 0.5, {1, 4});
    c0.add_op<unsigned>(OpType::XXPhase, 1.5, {2, 3});
    c0.add_op<unsigned>(OpType::XXPhase, 2.5, {1, 3});
    c0.add_op<unsigned>(OpType::YYPhase, 0.5, {4, 5});
    c0.add_op<unsigned>(OpType::YYPhase, 1.5, {4, 2});
    c0.add_op<unsigned>(OpType::YYPhase, 2.5, {3, 1});
    c0.add_op<unsigned>(OpType::ZZPhase, 0.5, {0, 3});
    c0.add_op<unsigned>(OpType::ZZPhase, 1.5, {4, 1});
    c0.add_op<unsigned>(OpType::ZZPhase, 2.5, {0, 5});
    CompilationUnit cu(c0);
    gen_clifford_resynthesis_pass()->apply(cu);
    Circuit c1 = cu.get_circ_ref();
    std::vector<Command> cmds = c1.get_commands();
    CHECK(std::all_of(cmds.begin(), cmds.end(), [](const Command &cmd) {
      return cmd.get_op_ptr()->is_clifford();
    }));
    CHECK(c1.count_n_qubit_gates(2) <= c0.count_n_qubit_gates(2));
  }

  GIVEN("Layers with a CX gate for every pair of qubits") {
    // The order matters. For increasing i and then increasing j > i, the
    // ladder CX(i, i+1) with i decreasing from n-2 to 0 is equivalent.
    const unsigned n = GENERATE(3, 4, 6);
    const bool allow_swaps = GENERATE(true, false);
    const unsigned n_layers = 2;
    Circuit c0(n);
    for (unsigned layer = 0; layer < n_layers; layer++) {
      for (unsigned i = 0; i < n; i++) {
        c0.add_op<unsigned>(OpType::Ry, 0.1 * (i + 1) + 0.03 * layer, {i});
      }
      for (unsigned i = 0; i < n; i++) {
        for (unsigned j = i + 1; j < n; j++) {
          c0.add_op<unsigned>(OpType::CX, {i, j});
        }
      }
    }
    CompilationUnit cu(c0);
    REQUIRE(
        gen_clifford_resynthesis_pass(std::nullopt, allow_swaps)->apply(cu));
    const Circuit &c1 = cu.get_circ_ref();
    REQUIRE(test_unitary_comparison(c0, c1, true));
    CHECK(c1.count_n_qubit_gates(2) <= n_layers * (n - 1));
  }

  GIVEN("A circuit that is cheaper with wire swaps") {
    const bool allow_swaps = GENERATE(true, false);
    Circuit c0(4);
    for (unsigned i = 0; i < 4; i++) {
      for (unsigned j = i + 1; j < 4; j++) {
        c0.add_op<unsigned>(OpType::CX, {i, j});
      }
    }
    // Swap qubits 0 and 1.
    c0.add_op<unsigned>(OpType::CX, {0, 1});
    c0.add_op<unsigned>(OpType::CX, {1, 0});
    c0.add_op<unsigned>(OpType::CX, {0, 1});
    CompilationUnit cu(c0);
    REQUIRE(
        gen_clifford_resynthesis_pass(std::nullopt, allow_swaps)->apply(cu));
    const Circuit &c1 = cu.get_circ_ref();
    REQUIRE(test_unitary_comparison(c0, c1, true));
    CHECK(c1.count_n_qubit_gates(2) < c0.count_n_qubit_gates(2));
    CHECK((allow_swaps || !c1.has_implicit_wireswaps()));
    CHECK(c1.count_gates(OpType::SWAP) == 0);
  }

  GIVEN("Clifford subcircuits that already have the fewest possible gates") {
    Circuit c0(4);
    c0.add_op<unsigned>(OpType::H, {0});
    c0.add_op<unsigned>(OpType::CX, {0, 1});
    c0.add_op<unsigned>(OpType::CZ, {1, 2});
    c0.add_op<unsigned>(OpType::ECR, {3, 1});
    for (unsigned i = 0; i < 4; i++) {
      c0.add_op<unsigned>(OpType::T, {i});
    }
    c0.add_op<unsigned>(OpType::ZZMax, {0, 1});
    c0.add_op<unsigned>(OpType::CY, {2, 3});
    CompilationUnit cu(c0);
    CHECK_FALSE(gen_clifford_resynthesis_pass()->apply(cu));
    CHECK(cu.get_circ_ref() == c0);
  }

  GIVEN("A user-provided method") {
    // It is applied to all Clifford subcircuits, and only used if it reduces
    // the number of two-qubit gates.
    Circuit c0(2);
    c0.add_op<unsigned>(OpType::CX, {0, 1});
    c0.add_op<unsigned>(OpType::CX, {0, 1});
    c0.add_op<unsigned>(OpType::T, {0});
    c0.add_op<unsigned>(OpType::T, {1});
    c0.add_op<unsigned>(OpType::CX, {0, 1});
    unsigned n_calls = 0;
    const auto transform = [&n_calls](const Circuit &c) {
      n_calls++;
      return c.count_n_qubit_gates(2) == 2 ? Circuit(2) : c;
    };
    CompilationUnit cu(c0);
    REQUIRE(gen_clifford_resynthesis_pass(transform)->apply(cu));
    // Two subcircuits in the first round and one in the second.
    CHECK(n_calls == 3);
    CHECK(cu.get_circ_ref().count_n_qubit_gates(2) == 1);
    REQUIRE(test_unitary_comparison(c0, cu.get_circ_ref(), true));
  }

  GIVEN("Random circuits with many Clifford subcircuits") {
    const unsigned seed = GENERATE(range(0u, 10u));
    const bool allow_swaps = GENERATE(true, false);
    const std::vector<OpType> types_1q = {
        OpType::T, OpType::T, OpType::H, OpType::S, OpType::V};
    const std::vector<OpType> types_2q = {
        OpType::CX, OpType::CZ, OpType::ZZMax, OpType::SWAP};
    std::mt19937 rng(seed);
    const unsigned n = 5;
    Circuit c0(n);
    for (unsigned i = 0; i < 60; i++) {
      const unsigned a = rng() % n;
      const unsigned b = (a + 1 + rng() % (n - 1)) % n;
      c0.add_op<unsigned>(types_2q[rng() % types_2q.size()], {a, b});
      c0.add_op<unsigned>(types_1q[rng() % types_1q.size()], {a});
    }
    CompilationUnit cu(c0);
    const bool changed =
        gen_clifford_resynthesis_pass(std::nullopt, allow_swaps)->apply(cu);
    const Circuit &c1 = cu.get_circ_ref();
    REQUIRE(test_unitary_comparison(c0, c1, true));
    CHECK(changed == (c1.count_n_qubit_gates(2) < c0.count_n_qubit_gates(2)));
    CHECK((allow_swaps || !c1.has_implicit_wireswaps()));
  }

  GIVEN("Random circuits for which greedy synthesis can be worse") {
    const std::vector<OpType> cx{OpType::CX};
    const std::vector<OpType> cx_cz{OpType::CX, OpType::CZ};
    const std::vector<OpType> two_qubit{
        OpType::CX, OpType::CZ, OpType::ZZMax, OpType::SWAP};
    const std::vector<OpType> three_qubit{
        OpType::CX, OpType::CX, OpType::BRIDGE, OpType::CCX};
    typedef RandomCircuitCase Case;
    const auto [types, test_case] = GENERATE_COPY(
        table<std::vector<OpType>, Case>({
            // The tableau method must be used for the whole circuit. Otherwise
            // it would have more gates or a higher depth, directly or after one
            // of the follow-up steps.
            {three_qubit, Case{14, 4, 12, 6, 3, false, 8}},
            {two_qubit, Case{7, 4, 8, 3, 3, true, 5}},
            {two_qubit, Case{30, 3, 20, 6, 3, false, 11}},
            {two_qubit, Case{20, 4, 8, 3, 8, true, 6}},
            {cx_cz, Case{24, 4, 8, 6, 3, true, 5}},
            {two_qubit, Case{5, 3, 12, 6, 8, true, 4}},
            // Greedy synthesis helps, but only if the comparisons are exact and
            // larger results for single subcircuits are not used.
            {two_qubit, Case{16, 5, 12, 6, 3, true, 11}},
            {cx_cz, Case{19, 5, 20, 6, 3, true, 13}},
            {cx, Case{3, 3, 8, 3, 3, false, 6}},
            {cx, Case{12, 5, 12, 3, 3, true, 10}},
            {cx_cz, Case{22, 4, 20, 3, 3, true, 11}},
        }));
    const auto add_t = [](Circuit &c, std::mt19937 &, unsigned qubit) {
      c.add_op<unsigned>(OpType::T, {qubit});
    };
    check_random_circuit(test_case, 0, types, add_t, add_h);
  }

  GIVEN("Random circuits with measurements and conditional gates") {
    // Operations that read a bit do not depend on each other, but the next
    // write of the bit must wait for them.
    typedef RandomCircuitCase Case;
    const Case test_case = GENERATE(
        // The tableau method must be used for the whole circuit.
        Case{41, 5, 20, 6, 3, true, 20}, Case{50, 5, 8, 3, 8, true, 8},
        Case{4, 3, 8, 3, 8, true, 5}, Case{44, 5, 12, 3, 3, true, 11},
        // Greedy synthesis helps.
        Case{53, 4, 8, 3, 3, false, 7}, Case{40, 4, 20, 3, 3, true, 17},
        Case{21, 3, 12, 6, 3, true, 7}, Case{5, 5, 20, 6, 8, false, 19});
    const auto add_conditional_x = [](Circuit &c, std::mt19937 &rng,
                                      unsigned qubit) {
      c.add_conditional_gate<unsigned>(
          OpType::X, {}, {qubit}, {unsigned(rng() % 2)}, 1);
    };
    const auto add_measure = [](Circuit &c, std::mt19937 &rng, unsigned qubit) {
      c.add_measure(qubit, unsigned(rng() % 2));
    };
    check_random_circuit(
        test_case, 2, {OpType::CX}, add_conditional_x, add_measure);
  }

  GIVEN("Random circuits with symbolic gates") {
    typedef RandomCircuitCase Case;
    const Case test_case = GENERATE(
        // The tableau method must be used for the whole circuit.
        Case{16, 3, 12, 3, 3, true, 7}, Case{19, 3, 20, 3, 8, true, 12},
        Case{27, 3, 8, 6, 8, true, 3}, Case{18, 4, 8, 6, 3, true, 8},
        Case{34, 5, 8, 3, 3, true, 8},
        // Greedy synthesis helps.
        Case{18, 4, 20, 3, 3, true, 15}, Case{59, 5, 8, 6, 3, true, 5},
        Case{17, 3, 20, 6, 3, false, 10}, Case{54, 3, 20, 3, 8, true, 7});
    const auto add_symbolic = [](Circuit &c, std::mt19937 &rng,
                                 unsigned qubit) {
      const Expr a("a"), b("b");
      const std::vector<Expr> angles{a, -a, b};
      const Expr angle = angles[rng() % 3];
      if (rng() % 2) {
        c.add_op<unsigned>(OpType::Ry, angle, {qubit});
      } else {
        c.add_op<unsigned>(OpType::TK1, {0.25, angle, 0.5}, {qubit});
      }
    };
    check_random_circuit(test_case, 0, {OpType::CX}, add_symbolic, add_h);
  }

  GIVEN("Symbolic gates that cannot be squashed well") {
    // Squashing the gates on qubit 2 gives more gates than before.
    const Expr a("a");
    Circuit c0(5);
    c0.add_op<unsigned>(OpType::TK1, {0.44, 0.75 + a, 0.25 + 2 * a}, {2});
    c0.add_op<unsigned>(OpType::CX, {4, 1});
    c0.add_op<unsigned>(OpType::BRIDGE, {3, 4, 2});
    c0.add_op<unsigned>(OpType::ECR, {3, 2});
    check_not_worse_than_tableau_method(c0, false);
  }

  GIVEN("Similar symbolic gates with different names") {
    // The result of squashing depends on the names. Greedy synthesis would give
    // more gates and a higher depth after squashing.
    const Expr a("a"), b("b"), f("f"), n("n"), r("r"), s("s");
    typedef std::vector<Expr> Angles;
    const auto [first, second_on_4, second_on_0] = GENERATE_COPY(
        table<Angles, Angles, Angles>({
            {{1.5, 1., 0.},
             {0., Expr("weights_layer_2"), 1.75},
             {0., Expr("x"), 1.75}},
            {{1.5, 3., 3.5}, {1., (a - b) / r, 1.5}, {1., (f - n) / s, 1.5}},
        }));
    Circuit c0(5);
    c0.add_op<unsigned>(OpType::CX, {2, 1});
    c0.add_op<unsigned>(OpType::TK1, first, {4});
    c0.add_op<unsigned>(OpType::CZ, {1, 0});
    c0.add_op<unsigned>(OpType::TK1, second_on_4, {4});
    c0.add_op<unsigned>(OpType::CZ, {2, 0});
    c0.add_op<unsigned>(OpType::CX, {0, 1});
    c0.add_op<unsigned>(OpType::CX, {2, 3});
    c0.add_op<unsigned>(OpType::TK1, first, {0});
    c0.add_op<unsigned>(OpType::TK1, second_on_0, {0});
    check_not_worse_than_tableau_method(c0, true);
  }

  GIVEN("Many symbolic gates") {
    // Layers with a CX gate for every pair of qubits, and symbolic gates.
    const unsigned n = 5;
    Circuit cx_layer(n);
    for (unsigned i = 0; i < n; i++) {
      for (unsigned j = i + 1; j < n; j++) {
        cx_layer.add_op<unsigned>(OpType::CX, {i, j});
      }
    }
    const auto symbol = [](const std::string &name, unsigned i) {
      return Expr(name + std::to_string(i));
    };
    WHEN("The gates only differ in the symbols") {
      Circuit c0(150);
      c0.append(cx_layer);
      for (unsigned i = 0; i < c0.n_qubits(); i++) {
        c0.add_op<unsigned>(OpType::Ry, symbol("a", i), {i});
        c0.add_op<unsigned>(OpType::Rz, symbol("b", i), {i});
      }
      CompilationUnit cu(c0);
      REQUIRE(gen_clifford_resynthesis_pass()->apply(cu));
      CHECK(cu.get_circ_ref().count_n_qubit_gates(2) == n - 1);
    }
    // In the other cases, checking that the result is not worse would take too
    // long. So the result of the tableau method is used.
    WHEN("The gates also differ in the numbers") {
      Circuit c0(150);
      c0.append(cx_layer);
      for (unsigned i = 0; i < c0.n_qubits(); i++) {
        c0.add_op<unsigned>(
            OpType::TK1, {symbol("a", i), 0.001 * (i + 1), 0.}, {i});
      }
      CompilationUnit cu(c0);
      gen_clifford_resynthesis_pass()->apply(cu);
      CHECK(cu.get_circ_ref() == apply_tableau_method(c0, true));
    }
    WHEN("There is a large expression") {
      const Expr sum = Expr("a") + Expr("b") + Expr("c") + Expr("d");
      Expr roots = 0;
      for (int i : {2, 3, 5, 7, 11, 13})
        roots += Expr(SymEngine::sqrt(Expr(i)));
      const Expr angle = GENERATE_COPY(
          Expr(SymEngine::pow(sum, Expr(30))),
          Expr("a") * Expr(SymEngine::pow(roots, Expr(8))));
      Circuit c0(cx_layer);
      c0.add_op<unsigned>(OpType::Rz, angle, {0});
      CompilationUnit cu(c0);
      gen_clifford_resynthesis_pass()->apply(cu);
      CHECK(cu.get_circ_ref() == apply_tableau_method(c0, true));
    }
    WHEN("There is a long sequence of gates") {
      Circuit c0(cx_layer);
      for (unsigned i = 0; i < 4; i++) {
        c0.add_op<unsigned>(
            OpType::TK1, {symbol("a", i), symbol("b", i), symbol("c", i)}, {0});
      }
      CompilationUnit cu(c0);
      gen_clifford_resynthesis_pass()->apply(cu);
      CHECK(cu.get_circ_ref() == apply_tableau_method(c0, true));
    }
  }

  GIVEN("A bit that is overwritten after it is read") {
    // Greedy synthesis would increase the depth, because the measurement must
    // come after the first conditional gate.
    Circuit c0(3, 1);
    c0.add_conditional_gate<unsigned>(OpType::X, {}, {2}, {0}, 1);
    c0.add_measure(1, 0);
    c0.add_op<unsigned>(OpType::CX, {2, 0});
    c0.add_op<unsigned>(OpType::CX, {0, 1});
    c0.add_op<unsigned>(OpType::CX, {2, 0});
    c0.add_conditional_gate<unsigned>(OpType::X, {}, {1}, {0}, 1);
    check_not_worse_than_tableau_method(c0, false);
  }

  GIVEN("A circuit with SWAP gates") {
    // Greedy synthesis finds a circuit with fewer two-qubit gates, but this
    // circuit has more CX gates after replacing the SWAP gates.
    Circuit c0(3);
    c0.add_op<unsigned>(OpType::CX, {1, 2});
    c0.add_op<unsigned>(OpType::SWAP, {1, 0});
    c0.add_op<unsigned>(OpType::SWAP, {1, 0});
    c0.add_op<unsigned>(OpType::T, {1});
    c0.add_op<unsigned>(OpType::CX, {1, 0});
    c0.add_op<unsigned>(OpType::CX, {2, 1});
    c0.add_op<unsigned>(OpType::CX, {0, 1});
    c0.add_op<unsigned>(OpType::CX, {0, 2});
    c0.add_op<unsigned>(OpType::CX, {1, 2});
    check_not_worse_than_tableau_method(c0, true);
  }

  GIVEN("A circuit for which greedy synthesis finds a wire swap") {
    // The result with the wire swap has 3 instead of 4 CX gates, but 6 if the
    // wire swap is replaced by gates.
    Circuit c0(4);
    c0.add_op<unsigned>(OpType::CX, {2, 3});
    c0.add_op<unsigned>(OpType::CX, {2, 1});
    c0.add_op<unsigned>(OpType::CX, {1, 0});
    c0.add_op<unsigned>(OpType::CX, {3, 2});
    check_not_worse_than_tableau_method(c0, true);
  }

  GIVEN("Operations that are not in a Clifford subcircuit") {
    // Greedy synthesis reduces the CX gates, and all types of operations must
    // be accepted when the circuits are compared.
    Circuit c0(3, 32);
    for (unsigned i = 0; i < 3; i++) {
      for (unsigned j = i + 1; j < 3; j++) {
        c0.add_op<unsigned>(OpType::CX, {i, j});
      }
    }
    const ClExpr bit_xor(ClOp::BitXor, {ClBitVar{0}, ClBitVar{1}});
    c0.add_op<unsigned>(
        std::make_shared<ClExprOp>(
            WiredClExpr(bit_xor, {{0, 0}, {1, 1}}, {}, {2})),
        {0, 1, 2});
    c0.add_conditional_gate<unsigned>(OpType::CnX, {}, {0}, {2}, 1);
    c0.add_conditional_gate<unsigned>(OpType::CX, {}, {0, 1}, {2}, 1);
    c0.add_op<unsigned>(OpType::CCX, {0, 1, 2});
    c0.add_op<unsigned>(OpType::Reset, {0});
    c0.add_measure(1, 1);
    const std::vector<unsigned> widths{1};
    c0.add_op<UnitID>(
        std::make_shared<WASMOp>(2, 1, widths, widths, "function", "file"),
        {Bit(0), Bit(1), WasmState(0)});
    std::vector<UnitID> rng_args;
    for (unsigned i = 0; i < 32; i++) rng_args.push_back(Bit(i));
    rng_args.push_back(RngState(0));
    c0.add_op<UnitID>(
        std::make_shared<OpaqueClassicalOp>(OpType::RNGBound), rng_args);
    CompilationUnit cu(c0);
    REQUIRE(gen_clifford_resynthesis_pass()->apply(cu));
    const Circuit &c1 = cu.get_circ_ref();
    CHECK(c1.count_gates(OpType::CX) == 2);
    CHECK(c1.get_commands().size() == c0.get_commands().size() - 1);
  }

  GIVEN("A single SWAP gate") {
    // One gate on two qubits, but not equivalent to a CX gate.
    Circuit c0(2);
    c0.add_op<unsigned>(OpType::SWAP, {0, 1});
    CompilationUnit cu(c0);
    REQUIRE(gen_clifford_resynthesis_pass()->apply(cu));
    CHECK(cu.get_circ_ref().n_gates() == 0);
    REQUIRE(test_unitary_comparison(c0, cu.get_circ_ref(), true));
  }

  GIVEN("A bit that is read and then overwritten") {
    // The gates on both sides of the measurement must not be merged.
    Circuit c0(4, 2);
    c0.add_op<unsigned>(OpType::CX, {3, 2});
    c0.add_op<unsigned>(OpType::CX, {3, 1});
    c0.add_op<unsigned>(OpType::CX, {1, 2});
    c0.add_conditional_gate<unsigned>(OpType::X, {}, {1}, {1}, 1);
    c0.add_measure(0, 1);
    c0.add_op<unsigned>(OpType::CX, {3, 0});
    CompilationUnit cu(c0);
    gen_clifford_resynthesis_pass()->apply(cu);
    const Circuit &c1 = cu.get_circ_ref();
    CHECK(c1.count_n_qubit_gates(2) <= 4);
    // This fails if the order of the gates is cyclic.
    CHECK(c1.get_commands().size() == c1.n_gates());
  }

  GIVEN("A circuit with only CX and TK1 gates") {
    // The replacements must not bring in other types of gates.
    Circuit c0(4);
    for (unsigned i = 0; i < 4; i++) {
      for (unsigned j = i + 1; j < 4; j++) {
        c0.add_op<unsigned>(OpType::TK1, {0.5, 0.5, 0.}, {i});
        c0.add_op<unsigned>(OpType::CX, {i, j});
      }
    }
    for (unsigned i = 0; i < 4; i++) {
      for (unsigned j = i + 1; j < 4; j++) {
        c0.add_op<unsigned>(OpType::CX, {i, j});
      }
    }
    CompilationUnit cu(c0);
    REQUIRE(gen_clifford_resynthesis_pass()->apply(cu));
    const Circuit &c1 = cu.get_circ_ref();
    REQUIRE(test_unitary_comparison(c0, c1, true));
    CHECK(c1.count_n_qubit_gates(2) < c0.count_n_qubit_gates(2));
    for (const Command &cmd : c1) {
      const OpType type = cmd.get_op_ptr()->get_type();
      CHECK((type == OpType::CX || type == OpType::TK1));
    }
  }
}

}  // namespace test_CliffordResynthesis
}  // namespace tket
