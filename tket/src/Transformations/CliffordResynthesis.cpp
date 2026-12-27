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

#include "tket/Transformations/CliffordResynthesis.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "tket/Circuit/Circuit.hpp"
#include "tket/Circuit/DAGDefs.hpp"
#include "tket/Clifford/UnitaryTableau.hpp"
#include "tket/Converters/Converters.hpp"
#include "tket/OpType/OpTypeFunctions.hpp"
#include "tket/Transformations/BasicOptimisation.hpp"
#include "tket/Transformations/CliffordOptimisation.hpp"
#include "tket/Transformations/CliffordReductionPass.hpp"
#include "tket/Transformations/Decomposition.hpp"
#include "tket/Transformations/GreedyPauliOptimisation.hpp"
#include "tket/Transformations/Replacement.hpp"
#include "tket/Transformations/Transform.hpp"
#include "tket/Utils/Constants.hpp"
#include "tket/Utils/EigenConfig.hpp"
#include "tket/Utils/Expression.hpp"

namespace tket {

namespace Transforms {

// The time for greedy synthesis grows quickly with the number of qubits. Up to
// this number it takes less time than the rest of the resynthesis.
constexpr unsigned MAX_GREEDY_QUBITS = 64;

// The two-qubit gate count, the gate count, the two-qubit depth and the depth.
typedef std::array<unsigned, 4> Size;

// The operations of a circuit, with the numbers of the units (such as qubits
// and bits) that they act on. The units are numbered in the order of their
// names.
struct OperationList {
  std::size_t n_units = 0;
  std::vector<std::pair<Op_ptr, std::vector<std::size_t>>> operations;
};

// List the operations of a circuit such that each one comes after all those
// that it depends on. An operation that writes a bit also comes after those
// that read the old value, although the circuit has no edge between them.
//
// Iterating over the commands gives the same operations, but takes much longer
// for circuits with many qubits or conditional gates.
static OperationList list_operations(const Circuit &circ) {
  const IndexMap index = circ.index_map();
  std::vector<VertexVec> next(index.size());
  std::vector<std::size_t> n_waiting(index.size());
  VertexVec ready;
  BGL_FORALL_VERTICES(v, circ.dag, DAG) {
    std::size_t &n = n_waiting[index.at(v)];
    for (const Edge &e : circ.get_in_edges(v)) {
      const Vertex source = circ.source(e);
      next[index.at(source)].push_back(v);
      n++;
      if (circ.get_edgetype(e) != EdgeType::Classical) continue;
      for (const Edge &read :
           circ.get_nth_b_out_bundle(source, circ.get_source_port(e))) {
        if (circ.target(read) == v) continue;
        next[index.at(circ.target(read))].push_back(v);
        n++;
      }
    }
    if (n == 0) ready.push_back(v);
  }
  OperationList list;
  std::vector<std::vector<std::size_t>> units(index.size());  // by port
  for (const BoundaryElement &el : circ.boundary.get<TagID>()) {
    units[index.at(el.in_)].push_back(list.n_units++);
  }
  while (!ready.empty()) {
    const Vertex v = ready.back();
    ready.pop_back();
    if (!circ.detect_boundary_Op(v)) {
      std::vector<std::size_t> &args = units[index.at(v)];
      for (const Edge &e : circ.get_in_edges(v)) {
        args.push_back(
            units[index.at(circ.source(e))][circ.get_source_port(e)]);
      }
      list.operations.push_back({circ.get_Op_ptr_from_Vertex(v), args});
    }
    for (const Vertex &w : next[index.at(v)]) {
      if (--n_waiting[index.at(w)] == 0) ready.push_back(w);
    }
  }
  return list;
}

// Replace multi-qubit gates by CX and one-qubit gates. This excludes
// non-Clifford gates on more than 3 qubits: their decomposition can be very
// large, and resynthesis does not change them.
static OperationList decompose_operations(
    const OperationList &list, std::map<Op_ptr, OperationList> &cache) {
  OperationList result;
  result.n_units = list.n_units;
  for (const auto &[op, args] : list.operations) {
    const OpType type = op->get_type();
    if (!is_gate_type(type) || is_projective_type(type) || type == OpType::CX ||
        op->n_qubits() < 2 || (op->n_qubits() > 3 && !op->is_clifford())) {
      result.operations.push_back({op, args});
      continue;
    }
    auto it = cache.find(op);
    if (it == cache.end()) {
      it = cache.insert({op, list_operations(CX_circ_from_multiq(op))}).first;
    }
    for (const auto &[part, part_args] : it->second.operations) {
      std::vector<std::size_t> new_args;
      for (std::size_t arg : part_args) new_args.push_back(args[arg]);
      result.operations.push_back({part, new_args});
    }
  }
  return result;
}

typedef std::function<unsigned(const std::vector<Op_ptr> &)> SequenceCounter;

// Get the size of a circuit. If `count_sequence` is given, it is called for
// each maximal sequence of one-qubit gates to get the number of gates that it
// counts as.
//
// Unlike transforming the circuit and calling the methods of `Circuit`, this is
// fast for circuits with many qubits or large gates, and it accepts all types
// of operations.
static Size get_size(
    const OperationList &list, const SequenceCounter &count_sequence = {}) {
  struct Wire {
    unsigned depth_2q = 0;
    unsigned depth = 0;
    // The same for the operations that have read this bit since the last write.
    unsigned read_depth_2q = 0;
    unsigned read_depth = 0;
    // If `count_sequence`, the one-qubit gates at the end, not yet counted.
    std::vector<Op_ptr> sequence;
  };
  std::vector<Wire> wires(list.n_units);
  Size size{};
  const auto finish_sequence = [&](Wire &wire) {
    if (wire.sequence.empty()) return;
    const unsigned n_gates = count_sequence(wire.sequence);
    size[1] += n_gates;
    wire.depth += n_gates;
    size[3] = std::max(size[3], wire.depth);
    wire.sequence.clear();
  };
  for (const auto &[op, args] : list.operations) {
    const OpType type = op->get_type();
    if (count_sequence && is_single_qubit_unitary_type(type)) {
      wires[args[0]].sequence.push_back(op);
      continue;
    }
    const op_signature_t signature = op->get_signature();
    unsigned depth_2q = 0;
    unsigned depth = 0;
    for (std::size_t i = 0; i < args.size(); i++) {
      Wire &wire = wires[args[i]];
      finish_sequence(wire);
      depth_2q = std::max(depth_2q, wire.depth_2q);
      depth = std::max(depth, wire.depth);
      if (signature[i] != EdgeType::Boolean) {
        depth_2q = std::max(depth_2q, wire.read_depth_2q);
        depth = std::max(depth, wire.read_depth);
      }
    }
    if (type != OpType::Barrier) {
      size[1]++;
      depth++;
      if (std::count(signature.begin(), signature.end(), EdgeType::Quantum) ==
          2) {
        size[0]++;
        depth_2q++;
      }
    }
    size[2] = std::max(size[2], depth_2q);
    size[3] = std::max(size[3], depth);
    for (std::size_t i = 0; i < args.size(); i++) {
      Wire &wire = wires[args[i]];
      if (signature[i] == EdgeType::Boolean) {
        wire.read_depth_2q = std::max(wire.read_depth_2q, depth_2q);
        wire.read_depth = std::max(wire.read_depth, depth);
      } else {
        wire = Wire{};
        wire.depth_2q = depth_2q;
        wire.depth = depth;
      }
    }
  }
  for (Wire &wire : wires) finish_sequence(wire);
  return size;
}

// Whether `size1` is larger than `size0` in any respect.
static bool is_larger(const Size &size1, const Size &size0) {
  for (std::size_t i = 0; i < size0.size(); i++) {
    if (size1[i] > size0[i]) return true;
  }
  return false;
}

// An upper bound for the number of terms of an expression after expanding it.
// It is infinite if the expression has functions of symbols. Stops counting
// above the limit.
static double count_terms(const Expr &expr, double limit) {
  const ExprPtr basic = expr;
  const SymEngine::vec_basic args = basic->get_args();
  if (args.empty()) return 1;
  if (SymEngine::is_a<SymEngine::Add>(*basic)) {
    double sum = 0;
    for (const ExprPtr &arg : args) {
      sum += count_terms(arg, limit);
      if (sum > limit) break;
    }
    return sum;
  }
  if (SymEngine::is_a<SymEngine::Mul>(*basic)) {
    double product = 1;
    for (const ExprPtr &arg : args) {
      product *= count_terms(arg, limit);
      if (product > limit) break;
    }
    return product;
  }
  if (SymEngine::is_a<SymEngine::Pow>(*basic)) {
    const std::optional<double> exponent = eval_expr(args[1]);
    if (exponent) {
      return std::pow(
          count_terms(args[0], limit), std::max(1., std::abs(*exponent)));
    }
  }
  if (expr_free_symbols(expr).empty()) return 1;
  return std::numeric_limits<double>::infinity();
}

// Counts the gates that remain after squashing sequences of one-qubit gates.
class SquashedGateCounter {
 public:
  unsigned operator()(const std::vector<Op_ptr> &gates) {
    if (std::any_of(gates.begin(), gates.end(), [](const Op_ptr &gate) {
          return !gate->free_symbols().empty();
        })) {
      return count_symbolic(gates);
    }
    Eigen::Matrix2cd product = Eigen::Matrix2cd::Identity();
    for (const Op_ptr &gate : gates) product = gate->get_unitary() * product;
    const bool is_identity = std::abs(product(0, 1)) < EPS &&
                             std::abs(product(0, 0) - product(1, 1)) < EPS;
    return is_identity ? 0 : 1;
  }

  // Whether any of the numbers is unknown because finding it takes too long.
  bool failed() const { return failed_; }

 private:
  // The time to squash symbolic gates grows quickly with the number of symbolic
  // parameters and the size of the expressions. With these limits, it is below
  // about 20 ms for one sequence.
  static constexpr unsigned MAX_SYMBOLIC_PARAMS = 3;
  static constexpr unsigned MAX_TERMS = 9;
  static constexpr std::size_t MAX_SYMBOLIC_SEQUENCES = 100;

  // The number of symbolic gates after squashing has no simple rule, and it can
  // be higher than before. So squash them, but only once for all sequences that
  // are the same up to the names of the symbols.
  unsigned count_symbolic(const std::vector<Op_ptr> &gates) {
    if (failed_) return 0;
    const auto it = counts_.find(gates);
    if (it != counts_.end()) return it->second;

    unsigned n_params = 0;
    double n_terms = 0;
    bool has_single_symbols = true;
    SymSet symbols;
    for (const Op_ptr &gate : gates) {
      for (const Expr &param : gate->get_params()) {
        const SymSet param_symbols = expr_free_symbols(param);
        if (param_symbols.empty()) continue;
        n_params++;
        n_terms += count_terms(param, MAX_TERMS);
        if (param_symbols.size() > 1) has_single_symbols = false;
        symbols.insert(param_symbols.begin(), param_symbols.end());
      }
    }
    if (n_params > MAX_SYMBOLIC_PARAMS || n_terms > MAX_TERMS) {
      failed_ = true;
      return 0;
    }
    // Squashing compares the lengths of printed expressions. So the result also
    // depends on the lengths of the names and on their order. If a parameter
    // has several symbols, it can depend on the names in other ways too.
    std::stringstream key;
    SymEngine::map_basic_basic new_names;
    for (const Sym &symbol : symbols) {
      const std::string name = symbol->get_name();
      key << name.size() << ' ';
      if (!has_single_symbols) key << name << ' ';
      const std::string new_name = "s" + std::to_string(new_names.size());
      new_names.insert({symbol, SymEngine::symbol(new_name)});
    }
    for (const Op_ptr &gate : gates) {
      key << ';' << static_cast<unsigned>(gate->get_type());
      for (const Expr &param : gate->get_params()) {
        key << ' ' << param.subs(new_names);
      }
    }
    auto new_it = counts_by_key_.find(key.str());
    if (new_it == counts_by_key_.end()) {
      if (counts_by_key_.size() == MAX_SYMBOLIC_SEQUENCES) {
        failed_ = true;
        return 0;
      }
      Circuit circ(1);
      for (const Op_ptr &gate : gates) circ.add_op<unsigned>(gate, {0});
      squash_1qb_to_tk1().apply(circ);
      new_it = counts_by_key_.insert({key.str(), circ.n_gates()}).first;
    }
    counts_.insert({gates, new_it->second});
    return new_it->second;
  }

  bool failed_ = false;
  std::map<std::vector<Op_ptr>, unsigned> counts_;
  std::map<std::string, unsigned> counts_by_key_;
};

// Whether `circ1` is larger than `circ0` in any respect, directly or after
// common follow-up steps: squashing the one-qubit gates, and also replacing
// gates such as SWAP by CX gates. Also returns true if this is unknown.
static bool is_worse(
    const Circuit &circ1, const Circuit &circ0, SquashedGateCounter &counter) {
  const auto is_larger_after_squashing =
      [&counter](const OperationList &list1, const OperationList &list0) {
        const Size size1 = get_size(list1, std::ref(counter));
        const Size size0 = get_size(list0, std::ref(counter));
        return counter.failed() || is_larger(size1, size0);
      };
  const OperationList list1 = list_operations(circ1);
  const OperationList list0 = list_operations(circ0);
  if (is_larger(get_size(list1), get_size(list0)) ||
      is_larger_after_squashing(list1, list0)) {
    return true;
  }
  std::map<Op_ptr, OperationList> cache;
  return is_larger_after_squashing(
      decompose_operations(list1, cache), decompose_operations(list0, cache));
}

// The default resynthesis of Clifford subcircuits.
class DefaultResynthesis {
 public:
  explicit DefaultResynthesis(bool allow_swaps) : allow_swaps_(allow_swaps) {}

  // Returns an equivalent circuit with fewer two-qubit gates, or the circuit
  // itself if none is found.
  Circuit operator()(const Circuit &circ, bool use_greedy) {
    // Most subcircuits are the same in the next round, and many circuits have
    // repeated parts. So remember the results. The key only has the names of
    // boxes, but the conversion to a tableau does not support them anyway.
    std::stringstream key;
    for (const Command &cmd : circ) key << cmd << ' ';
    auto it = results_.find(key.str());
    if (it == results_.end()) {
      it = results_.insert({key.str(), resynthesise(circ)}).first;
    }
    const Results &results = it->second;
    if (use_greedy && results.greedy) return *results.greedy;
    return results.tableau.value_or(circ);
  }

  // Whether greedy synthesis was better for any subcircuit.
  bool has_greedy_results() const { return has_greedy_results_; }

 private:
  struct Results {
    // The result of the tableau method, if it has fewer two-qubit gates than
    // the original.
    std::optional<Circuit> tableau;
    // The result of the greedy method, if it has fewer two-qubit gates than the
    // better one of the original and the tableau result, and is not larger.
    std::optional<Circuit> greedy;
  };

  Results resynthesise(const Circuit &circ) {
    Results results;
    Circuit circ1(circ);
    // Ensure all recognized Clifford gates are Clifford types:
    decompose_multi_qubits_CX().apply(circ1);
    decompose_cliffords_std().apply(circ1);
    remove_redundancies().apply(circ1);

    // Convert to tableau and back, and simplify. This is `clifford_simp`
    // without its last steps, which are slow and only change one-qubit gates.
    Circuit tableau_circ =
        unitary_tableau_to_circuit(circuit_to_unitary_tableau(circ1));
    (decompose_cliffords_std() >> clifford_reduction(allow_swaps_) >>
     decompose_multi_qubits_CX())
        .apply(tableau_circ);
    if (tableau_circ.count_n_qubit_gates(2) < circ.count_n_qubit_gates(2)) {
      (singleq_clifford_sweep() >> squash_1qb_to_tk1()).apply(tableau_circ);
      results.tableau = std::move(tableau_circ);
    }

    // The tableau method can miss the ladder for CX(i, j) with i < j in
    // lexicographic order. Try greedy synthesis too.
    const Circuit &best = results.tableau ? *results.tableau : circ;
    const unsigned n_2q = best.count_n_qubit_gates(2);
    if (circ1.n_qubits() <= MAX_GREEDY_QUBITS &&
        circ1.count_n_qubit_gates(2) >= 3 && n_2q > 0) {
      Circuit greedy_circ =
          GreedyPauliSimp::greedy_pauli_graph_synthesis(circ1);
      if (!allow_swaps_) greedy_circ.replace_all_implicit_wire_swaps();
      decompose_multi_qubits_CX().apply(greedy_circ);
      if (greedy_circ.count_n_qubit_gates(2) < n_2q) {
        squash_1qb_to_tk1().apply(greedy_circ);
        if (!is_larger(
                get_size(list_operations(greedy_circ)),
                get_size(list_operations(best)))) {
          results.greedy = std::move(greedy_circ);
          has_greedy_results_ = true;
        }
      }
    }
    return results;
  }

  const bool allow_swaps_;
  bool has_greedy_results_ = false;
  std::map<std::string, Results> results_;
};

// Whether the given (convex, connected) vertex set is known to have the fewest
// possible two-qubit gates.
//
// This holds if they are all equivalent to CX up to one-qubit gates and connect
// the n qubits as a tree. Then no qubit subset can be separated from the
// others, even up to a permutation of the outputs: operators on a qubit always
// spread to its neighbours in the tree. So every equivalent circuit connects
// all n qubits, which needs at least n-1 gates.
static bool has_minimal_2q_count(const Circuit &circ, const VertexSet &verts) {
  unsigned n_qubits = 0;
  unsigned n_2q_gates = 0;
  for (const Vertex &v : verts) {
    const EdgeVec ins = circ.get_in_edges_of_type(v, EdgeType::Quantum);
    if (ins.size() > 1) {
      switch (circ.get_OpType_from_Vertex(v)) {
        case OpType::CX:
        case OpType::CY:
        case OpType::CZ:
        case OpType::ECR:
        case OpType::ZZMax:
          n_2q_gates++;
          break;
        default:
          return false;
      }
    }
    for (const Edge &e : ins) {
      if (!verts.contains(circ.source(e))) n_qubits++;
    }
  }
  return n_2q_gates + 1 == n_qubits;
}

// Repeatedly replaces the Clifford subcircuit whose resynthesis reduces the
// two-qubit gate count the most.
static bool resynthesise_cliffords(
    Circuit &circ, const std::function<Circuit(const Circuit &)> &resynthesis,
    bool skip_minimal) {
  bool changed = false;
  while (true) {
    std::vector<VertexSet> vertex_sets =
        circ.get_subcircuits([](Op_ptr op) { return op->is_clifford(); });
    if (skip_minimal) {
      std::erase_if(vertex_sets, [&circ](const VertexSet &verts) {
        return has_minimal_2q_count(circ, verts);
      });
    }
    unsigned best_reduction = 0;
    Subcircuit best_subcircuit;
    Circuit best_replacement;
    for (const Subcircuit &subcircuit : circ.make_subcircuits(vertex_sets)) {
      const Circuit subc = circ.subcircuit(subcircuit);
      Circuit newsubc = resynthesis(subc);
      const unsigned n_old = subc.count_n_qubit_gates(2);
      const unsigned n_new = newsubc.count_n_qubit_gates(2);
      if (n_old > n_new + best_reduction) {
        best_reduction = n_old - n_new;
        best_subcircuit = subcircuit;
        best_replacement = std::move(newsubc);
      }
    }
    if (best_reduction == 0) return changed;
    circ.substitute(best_replacement, best_subcircuit);
    changed = true;
  }
}

Transform clifford_resynthesis(
    std::optional<std::function<Circuit(const Circuit &)>> transform,
    bool allow_swaps) {
  return Transform([transform, allow_swaps](Circuit &circ) {
    if (transform) return resynthesise_cliffords(circ, *transform, false);

    DefaultResynthesis resynthesis(allow_swaps);
    auto resynthesise = [&resynthesis](Circuit &c, bool use_greedy) {
      return resynthesise_cliffords(
          c,
          [&resynthesis, use_greedy](const Circuit &subc) {
            return resynthesis(subc, use_greedy);
          },
          true);
    };
    Circuit greedy_circ(circ);
    const bool changed = resynthesise(circ, false);
    if (!resynthesis.has_greedy_results()) return changed;

    // Replacing one subcircuit changes the options for the others and the paths
    // through them. So better subcircuits can lead to a worse circuit. Only use
    // greedy synthesis if the final circuit has fewer two-qubit gates and is
    // not worse otherwise, also if implicit wire swaps are replaced by gates.
    resynthesise(greedy_circ, true);
    SquashedGateCounter counter;
    if (greedy_circ.count_n_qubit_gates(2) >= circ.count_n_qubit_gates(2) ||
        is_worse(greedy_circ, circ, counter)) {
      return changed;
    }
    if (greedy_circ.has_implicit_wireswaps()) {
      Circuit circ0(circ);
      Circuit circ1(greedy_circ);
      circ0.replace_all_implicit_wire_swaps();
      circ1.replace_all_implicit_wire_swaps();
      if (is_worse(circ1, circ0, counter)) return changed;
    }
    circ = std::move(greedy_circ);
    return true;
  });
}

}  // namespace Transforms

}  // namespace tket
