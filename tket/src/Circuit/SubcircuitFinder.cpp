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
#include <boost/dynamic_bitset.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/topological_sort.hpp>
#include <cstddef>
#include <iterator>
#include <optional>
#include <set>
#include <utility>
#include <vector>

#include "tket/Circuit/Circuit.hpp"
#include "tket/Circuit/DAGDefs.hpp"
#include "tket/OpType/EdgeType.hpp"

namespace tket {

// Helper class for finding connected convex subcircuits.
//
// Subcircuits are numbered in order of creation. When two of them are merged,
// the union gets a new number.
class SubcircuitFinder {
 public:
  // Begins with one subcircuit for each vertex that satisfies the criterion.
  // The vertices of the circuit must be indexed.
  SubcircuitFinder(
      const Circuit &circ, const std::function<bool(Op_ptr)> &criterion)
      : circ_(circ),
        index_(boost::get(boost::vertex_index, circ.dag)),
        columns_(circ.n_vertices()),
        futures_(circ.n_vertices()),
        labels_(circ.n_vertices()) {
    std::size_t n_columns = 0;
    BGL_FORALL_VERTICES(v, circ.dag, DAG) {
      if (!criterion(circ.get_Op_ptr_from_Vertex(v))) continue;
      const VertexSet preds = get_predecessors(v);
      for (const Vertex &w : preds) {
        std::optional<std::size_t> &column = columns_[index_[w]];
        if (!column && !circ.detect_boundary_Op(w)) column = n_columns++;
      }
      labels_[index_[v]] = add_subcircuit({preds, get_successors(v)});
      verts_.push_back(v);
    }
    // The order of the vertices, including the order that classical bits impose
    // without an edge in the circuit.
    boost::adjacency_list<> order(circ.n_vertices());
    BGL_FORALL_VERTICES(v, circ.dag, DAG) {
      for (const Vertex &w : get_successors(v)) {
        boost::add_edge(index_[v], index_[w], order);
      }
    }
    std::vector<std::size_t> indices;  // in reverse topological order
    boost::topological_sort(order, std::back_inserter(indices));
    for (std::size_t i : indices) {
      boost::dynamic_bitset<> future(n_columns);
      if (columns_[i]) future.set(*columns_[i]);
      BGL_FORALL_ADJ(i, j, order, boost::adjacency_list<>) {
        future |= futures_[j];
      }
      futures_[i] = std::move(future);
    }
  }

  // Find a maximal partition of the vertices satisfying the criterion into
  // connected convex subcircuits. We use a greedy algorithm, beginning with the
  // trivial partition into singletons, and then repeatedly merging the first
  // pair (i, j), in lexicographic order, that we can merge.
  std::vector<VertexSet> find_subcircuits() {
    // Whether a pair can be merged does not depend on the other subcircuits, so
    // no pair needs to be tested twice.
    for (std::size_t i = 0; i < boundaries_.size(); i++) {
      if (merged_into_[i] != i) continue;
      std::optional<std::size_t> j =
          find_mergeable(i, i + 1, boundaries_.size());
      if (!j) continue;
      std::size_t k = merge(i, *j);
      // The only new pairs before (i + 1, _) are those with the union.
      while ((j = find_mergeable(k, 0, i))) {
        k = merge(*j, k);
      }
    }
    std::vector<VertexSet> sets(boundaries_.size());
    for (const Vertex &v : verts_) {
      sets[find(*labels_[index_[v]])].insert(v);
    }
    std::erase_if(sets, [](const VertexSet &set) { return set.empty(); });
    return sets;
  }

 private:
  struct Boundary {
    VertexSet preds;  // all predecessors of vertices in the subcircuit that are
                      // not themselves in it
    VertexSet succs;  // all successors of vertices in the subcircuit that are
                      // not themselves in it
  };

  // All vertices that must come directly after v. If v reads a bit, this
  // includes the next vertex that overwrites it.
  VertexSet get_successors(const Vertex &v) const {
    const VertexVec succs = circ_.get_successors(v);
    VertexSet result(succs.begin(), succs.end());
    for (const Edge &e : circ_.get_in_edges_of_type(v, EdgeType::Boolean)) {
      result.insert(circ_.target(circ_.get_linear_edge(e)));
    }
    result.erase(v);  // v may overwrite a bit that it reads
    return result;
  }

  // All vertices that must come directly before v. If v overwrites a bit, this
  // includes the vertices that read it.
  VertexSet get_predecessors(const Vertex &v) const {
    const VertexVec preds = circ_.get_predecessors(v);
    VertexSet result(preds.begin(), preds.end());
    for (const Edge &e : circ_.get_in_edges_of_type(v, EdgeType::Classical)) {
      for (const Edge &read : circ_.get_nth_b_out_bundle(
               circ_.source(e), circ_.get_source_port(e))) {
        result.insert(circ_.target(read));
      }
    }
    result.erase(v);
    return result;
  }

  std::size_t add_subcircuit(Boundary &&boundary) {
    const std::size_t i = boundaries_.size();
    boundaries_.push_back(std::move(boundary));
    merged_into_.push_back(i);
    return i;
  }

  // The current subcircuit that contains the original subcircuit i.
  std::size_t find(std::size_t i) {
    while (merged_into_[i] != i) {
      merged_into_[i] = merged_into_[merged_into_[i]];
      i = merged_into_[i];
    }
    return i;
  }

  // Whether there is a path (possibly empty) from any of vs to any of ws. The
  // latter must be predecessors of subcircuits.
  bool path_exists(const VertexSet &vs, const VertexSet &ws) const {
    return std::any_of(vs.begin(), vs.end(), [&](const Vertex &v) {
      const boost::dynamic_bitset<> &future = futures_[index_[v]];
      return std::any_of(ws.begin(), ws.end(), [&](const Vertex &w) {
        const std::optional<std::size_t> &column = columns_[index_[w]];
        return column && future[*column];
      });
    });
  }

  // Test whether the union of two subcircuits is convex.
  bool union_is_convex(std::size_t i, std::size_t j) const {
    return !path_exists(boundaries_[i].succs, boundaries_[j].preds) &&
           !path_exists(boundaries_[j].succs, boundaries_[i].preds);
  }

  // Find the first subcircuit j, with begin <= j < end, whose union with i is
  // connected and convex.
  std::optional<std::size_t> find_mergeable(
      std::size_t i, std::size_t begin, std::size_t end) {
    std::set<std::size_t> neighbours;
    for (const VertexSet *side :
         {&boundaries_[i].preds, &boundaries_[i].succs}) {
      for (const Vertex &v : *side) {
        if (const std::optional<std::size_t> &label = labels_[index_[v]]) {
          const std::size_t j = find(*label);
          if (j >= begin && j < end) neighbours.insert(j);
        }
      }
    }
    for (std::size_t j : neighbours) {
      if (union_is_convex(i, j)) return j;
    }
    return std::nullopt;
  }

  // Merge two subcircuits and return the number of the union.
  std::size_t merge(std::size_t i, std::size_t j) {
    Boundary boundary = std::move(boundaries_[i]);
    boundary.preds.merge(boundaries_[j].preds);
    boundary.succs.merge(boundaries_[j].succs);
    const std::size_t k = add_subcircuit({});
    merged_into_[i] = merged_into_[j] = k;
    const auto is_inside = [&](const Vertex &v) {
      const std::optional<std::size_t> &label = labels_[index_[v]];
      return label && find(*label) == k;
    };
    std::erase_if(boundary.preds, is_inside);
    std::erase_if(boundary.succs, is_inside);
    boundaries_[k] = std::move(boundary);
    return k;
  }

  const Circuit &circ_;
  const boost::property_map<DAG, boost::vertex_index_t>::const_type index_;
  // The number of each vertex that a path can end at: the predecessors of the
  // original subcircuits, except boundary vertices, which are on no path
  // between operations. There can be far fewer of them than vertices.
  std::vector<std::optional<std::size_t>> columns_;
  // For each vertex, which of the numbered vertices are in its future,
  // including itself:
  std::vector<boost::dynamic_bitset<>> futures_;
  // The vertices that satisfy the criterion:
  VertexVec verts_;
  // For each vertex, the original (singleton) subcircuit containing it, if any:
  std::vector<std::optional<std::size_t>> labels_;
  // For each subcircuit, itself or a larger one that it has been merged into:
  std::vector<std::size_t> merged_into_;
  std::vector<Boundary> boundaries_;
};

std::vector<VertexSet> Circuit::get_subcircuits(
    std::function<bool(Op_ptr)> criterion) /*const*/ {
  index_vertices();
  return SubcircuitFinder(*this, criterion).find_subcircuits();
}

static Subcircuit make_subcircuit_from_units(
    const Circuit &circ, const VertexSet &verts,
    const std::map<Edge, UnitID> &unitmap) {
  std::map<UnitID, Edge> out_lookup;
  EdgeSet ins, outs, b_future;
  for (const Vertex &v : verts) {
    for (const Edge &e : circ.get_in_edges(v)) {
      if (!verts.contains(circ.source(e))) {
        ins.insert(e);
      }
    }
    for (const Edge &e : circ.get_all_out_edges(v)) {
      if (!verts.contains(circ.target(e))) {
        if (circ.get_edgetype(e) == EdgeType::Boolean) {
          b_future.insert(e);
        } else {
          outs.insert(e);
          out_lookup.insert({unitmap.at(e), e});
        }
      }
    }
  }
  // Convert to vectors, sort by UnitID, making UnitIDs of corresponding ins and
  // outs match position
  EdgeVec ins_vec{ins.begin(), ins.end()};
  auto compare = [&unitmap](const Edge &e0, const Edge &e1) {
    return unitmap.at(e0) < unitmap.at(e1);
  };
  std::sort(ins_vec.begin(), ins_vec.end(), compare);
  std::vector<std::optional<Edge>> outs_vec;
  for (const Edge &e : ins_vec) {
    if (circ.get_edgetype(e) == EdgeType::Boolean) {
      outs_vec.push_back(std::nullopt);
    } else {
      outs_vec.push_back(out_lookup.at(unitmap.at(e)));
    }
  }
  // b_future can go in any order
  EdgeVec b_future_vec{b_future.begin(), b_future.end()};
  return {ins_vec, outs_vec, b_future_vec, verts};
}

Subcircuit Circuit::make_subcircuit(const VertexSet &verts) const {
  return make_subcircuit_from_units(*this, verts, edge_unit_map());
}

std::vector<Subcircuit> Circuit::make_subcircuits(
    const std::vector<VertexSet> &vertex_sets) const {
  const std::map<Edge, UnitID> unitmap = edge_unit_map();
  std::vector<Subcircuit> subcircuits;
  for (const VertexSet &verts : vertex_sets) {
    subcircuits.push_back(make_subcircuit_from_units(*this, verts, unitmap));
  }
  return subcircuits;
}

}  // namespace tket
