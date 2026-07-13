#include "wlt/container/orth/tree.hpp" // for OrthTree

#include <gtest/gtest.h>

#include <iostream> // for cout
#include <ranges>   // for filter

#include "wlt/container/index.hpp"            // for Level, Vector
#include "wlt/container/index_predicates.hpp" // for level_less_equal
#include "wlt/container/node_decoration.hpp"  // for with_ijk
#include "wlt/container/node_predicates.hpp"  // for is_adjacent
#include "wlt/container/orth/node_stores.hpp" // for StdDeque

namespace wlt {

constexpr int dim = 2;

TEST(TreeTest, ExampleTest) {
    // Create an empty tree.
    const Level level_max = 3;
    OrthTree<dim, orth_node_store::StdDeque> tree(level_max);

    // Add several nodes to the tree.
    // tree.mark(index::Vector<dim>{3}, node::significant);
    // tree.mark(index::Vector<dim>{7}, node::adjacent);
    // tree.mark(index::Vector<dim>{6}, node::adjacent);
    // tree.mark(index::Vector<dim>{2}, node::adjacent);
    // tree.mark(index::Vector<dim>{4, 0}, node::adjacent);
    // tree.mark(index::Vector<dim>{6, 3}, node::adjacent);
    // tree.mark(index::Vector<dim>{4, 4}, node::adjacent);
    // tree.mark(index::Vector<dim>{1, 7}, node::adjacent);

    // Generate a range of nodes decorated with their multidimensional indexes and take only
    // adjacent nodes from levels 0 and 1.
    // std::cout << tree.size() << std::endl;
    tree.refine(index::Vector<dim>{0, 0});
    tree.refine(index::Vector<dim>{0, 0});
    tree.refine(index::Vector<dim>{7, 7});
    tree.refine(index::Vector<dim>{7, 7});
    // tree.refine(index::Vector<dim>{0});
    // tree.refine(index::Vector<dim>{5});
    // tree.refine(index::Vector<dim>{5});
    // tree.refine(index::Vector<dim>{7});
    // tree.refine(index::Vector<dim>{7});
    // tree.refine(index::Vector<dim>{3});
    // tree.refine(index::Vector<dim>{6});

    // return;

    std::cout << "Find method:" << std::endl;
    for (std::size_t i = 0; i < (1 << (level_max)); ++i) {
        for (std::size_t j = 0; j < (1 << (level_max)); ++j) {
            std::cout << i << " " << j << std::endl;
            auto node = tree.find(index::Vector<dim>{i, j});
            if (node) {
                std::cout << node->ijk[0] << " " << node->ijk[1] << "\t" << node->level.load() << std::endl;
            }
        }
    }

    std::cout << std::endl;

    std::cout << "Locate method:" << std::endl;
    for (std::size_t i = 0; i < (1 << (level_max)); ++i) {
        for (std::size_t j = 0; j < (1 << (level_max)); ++j) {
            std::cout << i << " " << j << std::endl;
            auto node = tree.locate(index::Vector<dim>{i, j});
            if (node) {
                std::cout << node->ijk[0] << " " << node->ijk[1] << "\t" << node->level.load() << std::endl;
            }
        }
    }

    std::cout << std::endl;

    std::cout << "Take all leaves method:" << std::endl;
    for (const auto& node : tree.take_all_leaves()) {
        std::cout << node->ijk[0] << " " << node->ijk[1] << "\t" << node->level.load() << std::endl;
    }

    // for (const auto& [ijk, node] : tree.take_all(node::with_ijk)) {
    //     std::cout << ijk << " " << index::level(ijk, level_max) << " " << node->children.size()
    //     << std::endl;
    // }
}

} // namespace wlt