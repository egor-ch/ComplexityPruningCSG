# Orthtree

`OrthTree` is the generalization of [binary-](https://en.wikipedia.org/wiki/Binary_tree),
[quad-](https://en.wikipedia.org/wiki/Quadtree), and [oc-](https://en.wikipedia.org/wiki/Octree)
trees with $n$-dimensional connectivity, which provides access to the stored nodes by an
$n$-dimensional index using given mapping. `OrthTree` is used as a basic structure for data transfer
between localities.

## Node storage

`OrthTree` nodes are stored in a data structure that satisfies the constraints imposed by the
concept `OrthNodeStore`.

## Tree traversal

`OrthTree` can be traversed as a [range](https://en.cppreference.com/w/cpp/ranges/range) using
`OrthTree::take_all()` and `OrthTree::take_while()` methods. The latter takes as a mandatory
argument a predicate, which limits tree traversal: if a node does not satisfy the predicate, the
member function yields neither it nor its descendants. The optional argument of these functions can
be used to decorate nodes with their location in the tree.

### Example

```c++
#include <iostream> // for cout
#include <ranges>   // for filter

#include "wlt/container/index.hpp"              // for Level, Vector
#include "wlt/container/index_predicates.hpp"   // for level_less_equal
#include "wlt/container/node_decoration.hpp"    // for with_ijk
#include "wlt/container/node_predicates.hpp"    // for is_adjacent
#include "wlt/container/orth/node_stores.hpp"   // for StdDeque
#include "wlt/container/orth/tree.hpp"          // for OrthTree

constexpr int dim = 3;

int main() {
    using namespace wlt;

    // Create an empty tree.
    const Level level_max = 3;
    OrthTree<dim, orth_node_store::StdDeque> tree(level_max);

    // Add several nodes to the tree.
    tree.mark({7, 0, 2}, node::significant);
    tree.mark({7, 2, 2}, node::adjacent);
    tree.mark({4, 4, 4}, node::adjacent);

    // Generate a range of nodes decorated with their multidimensional indexes and take only
    // adjacent nodes from levels 0 and 1.
    for (const auto& [ijk, node] : tree.take_while(level_less_equal(1), node::with_ijk) |
                                       std::views::filter(node::is_adjacent)) {
        std::cout << ijk << std::endl;
    }
}
```

## Forest

`OrthForest` is a structure that contains a set of `OrthTree` objects. It provides access to them
and their nodes by multidimensional indexes. Orthtrees are stored in a dictionary that satisfies the
constraints imposed by the concept `OrthTreeDictionary`.

A function object satisfying the `DecoratedNodeVisitor` concept can be applied to all the nodes
using `OrthForest::traverse()`. If the function object is `IntrusiveNodeVisitor`, a shallow copy of
the forest is traversed. `OrthForest::traverse_if()` visits only those nodes that meet the criteria
provided by the additional arguments. The first of them is mandatory and should be
`TraversalPredicate`. The others must be node predicates only.

```c++
#include <hpx/execution.hpp> // for seq

#include <fmt/core.h>   // for println
#include <fmt/ranges.h> // extends fmt::format for ranges

#include "wlt/container/index.hpp"                // for Level, Vector
#include "wlt/container/index_order/morton.hpp"   // for Morton
#include "wlt/container/node.hpp"                 // for Node, significant, adjacent, ghost
#include "wlt/container/node_predicates.hpp"      // for is_adjacent, is_ghost
#include "wlt/container/node_visitor.hpp"         // for NonIntrusiveVisitor
#include "wlt/container/orth/forest.hpp"          // for OrthForest
#include "wlt/container/orth/node_stores.hpp"     // for StdDeque
#include "wlt/container/orth/tree_dictionary.hpp" // for StdMap
#include "wlt/container/traversal_predicates.hpp" // for LevelEqual

constexpr int dim = 3;

struct MyVisitor : public wlt::node::NonIntrusiveVisitor {
    void operator()(wlt::Node& node, const wlt::index::Vector<dim>& ijk, wlt::Level level) {
        fmt::println("state: {}, ijk: {}, level: {}.", node.state.load().to_string(), ijk, level);
    }
};

int main() {
    using namespace wlt;

    // Create an empty forest.
    const Level level_max = 3;
    const auto& shape_base = index::Vector<dim>::Ones();
    const Level level_root = 1;
    OrthForest<dim, index_order::Morton, orth_tree_dictionary::StdMap, orth_node_store::StdDeque>
        forest(level_max, shape_base, level_root);

    // Add several nodes to the forest.
    forest.mark({7, 0, 2}, node::significant);
    forest.mark({7, 2, 2}, node::adjacent);
    forest.mark({4, 4, 4}, node::ghost);

    fmt::println("Apply MyVisitor to all the nodes:");
    forest.traverse(hpx::execution::seq, MyVisitor{});

    fmt::println("Apply MyVisitor only to the nodes with level equal to 2:");
    forest.traverse_if(hpx::execution::seq, MyVisitor{}, LevelEqual(2));

    fmt::println(
        "Apply MyVisitor only to simultaneously adjacent and ghost nodes with level equal to 2:");
    forest.traverse_if(
        hpx::execution::seq, MyVisitor{}, LevelEqual(2), node::is_adjacent, node::is_ghost);
}
```
