#ifndef PAWEMM_SRC_WLT_CONTAINER_ORTH_FOREST_HPP
#define PAWEMM_SRC_WLT_CONTAINER_ORTH_FOREST_HPP

#include <cassert>      // for assert
#include <concepts>     // for convertible_to
#include <functional>   // for plus
#include <memory>       // for make_shared, shared_ptr, unique_ptr
#include <mutex>        // for lock_guard
#include <numeric>      // for transform_reduce
#include <ranges>       // for input_range, range_value_t
#include <shared_mutex> // for shared_lock
#include <stdexcept>    // for domain_error
#include <string_view>  // for string_view
#include <utility>      // for forward, as_const
#include <vector>       // for vector

#include <hpx/algorithm.hpp>    // for for_each
#include <hpx/shared_mutex.hpp> // for shared_mutex

#include <range/v3/range.hpp> // for to

#include <yaml-cpp/yaml.h> // for Node, convert

#include "util/class_name.hpp" // for class_name
#include "util/factory.hpp"    // for create

#include "wlt/container/index.hpp" // for Level, Vector, Int, modulo, check_ijk, check_shape, level
#include "wlt/container/index_order.hpp"     // for IndexOrder
#include "wlt/container/node.hpp"            // for Node, State
#include "wlt/container/node_decoration.hpp" // for with_ijk

#include "node_store.hpp"                      // for OrthNodeStore
#include "node_store/efficiency_criterion.hpp" // for EfficiencyCriterion // IWYU pragma: keep
#include "tree.hpp"                            // for OrthTree
#include "tree_dictionary.hpp"                 // for OrthTreeDictionary
#include "trees.hpp"                           // for OrthTrees

namespace util {
class YAMLable;
}

namespace wlt {

/// Container of orthtrees.
/**
 * \tparam Order Mapping of multidimensional indexes to one-dimensional.
 * \tparam Map Associative container for trees.
 * \tparam Container %Node container.
 * \note Only mark(), plant(), find(), tree(), and operator[] can be called concurrently.
 */
template<
    int dimension, template<int> class Order, template<int, template<int> class> class Map,
    template<int> class Container>
    requires IndexOrder<Order<dimension>> && OrthTreeDictionary<Map<dimension, Container>> &&
             OrthNodeStore<Container<dimension>>
class OrthForest : public OrthTrees<dimension, Order, Map<dimension, Container>> {
public:
    /// Underlying traversable container of trees.
    using Trees = OrthTrees<dimension, Order, Map<dimension, Container>>;

    /// Contained tree.
    using Tree = OrthTree<dimension, Container>;

    /// Dimensionality of the forest.
    static constexpr int dim = dimension;

    /**
     * \param j_max Maximum resolution level.
     * \param shape_base Shape at the base level.
     * \param j_root Level of tree roots.
     * \throws std::domain_error when at least one of the base level dimension sizes is
     * non-positive.
     * \throws std::domain_error when the level of tree roots exceeds the maximum resolution.
     */
    OrthForest(Level j_max, const index::Vector<dim>& shape_base, Level j_root)
        : Trees(j_max, Order<dim>(shape_base << j_root), {}),
          shape_base_(shape_base),
          tree_level_max_(j_max - j_root),
          shape_root_(shape_base_ << j_root),
          efficiency_criterion_(util::create<orth_node_store::EfficiencyCriterion<Container<dim>>>(
              util::class_name("AlwaysInefficient", util::class_name<Container<dim>>()),
              YAML::Node{})) {
        index::check_shape(shape_base_);
        if (j_root > this->j_max()) {
            throw std::domain_error("Level of tree roots must not exceed maximum resolution.");
        }
    }

    /// Deserializes a forest from a YAML node.
    /**
     * \param yaml Parsed YAML node.
     * \throws std::domain_error when at least one of the base level dimension sizes is
     * non-positive.
     * \throws std::domain_error when the level of tree roots exceeds the maximum resolution.
     * \throws std::domain_error when any of tree root indexes is invalid.
     * \throws YAML::InvalidNode when the provided YAML is invalid.
     */
    explicit OrthForest(const YAML::Node& yaml)
        : OrthForest(
              yaml["j_max"].as<Level>(), yaml["shape_base"].as<typename index::Vector<dim>>(),
              yaml["j_root"].as<Level>()) {
        if (yaml["trees"] && yaml["trees"].size() > 0) {
            for (auto& yaml_tree : yaml["trees"].as<std::vector<YAML::Node>>()) {
                const auto& ijk_root = yaml_tree["ijk_root"].as<typename index::Vector<dim>>();
                index::check_ijk(ijk_root, shape_root_);
                yaml_tree["level_max"] = YAML::Node(tree_level_max_);
                this->try_emplace(
                    this->index_order().ijk2i(ijk_root), std::make_shared<Tree>(yaml_tree));
            }
        }
        if (yaml["efficiency_criterion"]) {
            efficiency_criterion_ =
                util::create<orth_node_store::EfficiencyCriterion<Container<dim>>>(
                    util::class_name(
                        yaml["efficiency_criterion"]["name"].template as<std::string_view>(),
                        util::class_name<Container<dim>>()),
                    yaml["efficiency_criterion"]);
        }
    }

    /// Emplaces a new tree if the specified place is free.
    /**
     * \param ijk_root Multidimensional index of the emplaced tree.
     * \returns Pointer to the emplaced tree or the existing one.
     */
    std::shared_ptr<Tree> plant(const index::Vector<dim>& ijk_root) {
        assert(valid_ijk_root(ijk_root));
        const index::Int index = this->index_order().ijk2i(ijk_root);
        if constexpr (orth_tree_dictionary::is_thread_safe<Map<dim, Container>>) {
            return this->try_emplace(index, std::make_shared<Tree>(tree_level_max_)).first->second;
        } else {
            auto tree_iter = Map<dim, Container>::find(index);
            if (tree_iter == this->end()) {
                const std::lock_guard lock(mutex_);
                tree_iter = this->try_emplace(index, std::make_shared<Tree>(tree_level_max_)).first;
            }
            return tree_iter->second;
        }
    }

    /// \copydoc OrthTree::mark().
    Node& mark(const index::Vector<dim>& ijk, node::State state) {
        return plant(ijk >> tree_level_max_)->mark(index::modulo(ijk, tree_level_max_), state);
    }

    /**
     * No bounds checking is performed.
     * \param ijk_root Multidimensional index of an existing tree.
     * \returns Pointer to the tree.
     */
    std::shared_ptr<const Tree> tree(const index::Vector<dim>& ijk_root) const noexcept {
        // This function is called every time a node is accessed, performance is critical.
        const auto& tree_iter = find_tree(ijk_root);
        assert(tree_iter != this->end());
        return tree_iter->second;
    }

    /// \copydoc OrthTree::operator[]().
    const Node& operator[](const index::Vector<dim>& ijk) const noexcept {
        return (*tree(ijk >> tree_level_max_))[index::modulo(ijk, tree_level_max_)];
    }

    /// \copydoc operator[]().
    Node& operator[](const index::Vector<dim>& ijk) noexcept {
        return const_cast<Node&>(std::as_const(*this)[ijk]);
    }

    /// \copydoc OrthTree::find().
    const Node* find(const index::Vector<dim>& ijk) const noexcept {
        const auto& tree_iter = find_tree(ijk >> tree_level_max_);
        return tree_iter != this->end()
                   ? tree_iter->second->find(index::modulo(ijk, tree_level_max_))
                   : nullptr;
    }

    /// \copydoc find().
    Node* find(const index::Vector<dim>& ijk) noexcept {
        return const_cast<Node*>(std::as_const(*this).find(ijk));
    }

    /// Removes redundant nodes and trees.
    /**
     * \param policy Execution policy.
     */
    template<class ExPolicy>
        requires hpx::is_execution_policy_v<ExPolicy>
    void trim(ExPolicy&& policy) noexcept {
        hpx::ranges::for_each(std::forward<ExPolicy>(policy), *this, [&](auto& key_and_tree) {
            key_and_tree.second->trim(*efficiency_criterion_);
        });
        std::erase_if(
            *this, [](const auto& key_and_tree) { return key_and_tree.second->redundant(); });
    }

    /// Inserts a range of index-tree pairs into the forest.
    /**
     * Trying to insert a segment with an index already present in the forest results in nodes being
     * inserted one by one. States of the existing nodes are updated by applying logical OR.
     * \param policy Execution policy.
     * \param source Range of inserted segments.
     */
    template<class ExPolicy, std::ranges::input_range Source>
        requires hpx::is_execution_policy_v<ExPolicy> &&
                 std::convertible_to<std::ranges::range_value_t<Source>, typename Trees::Segment>
    void merge(ExPolicy&& policy, Source&& source) {
        auto trees = std::forward<Source>(source) | ranges::to<Map<dim, Container>>();
        if constexpr (orth_tree_dictionary::is_thread_safe<Map<dim, Container>>) {
            Map<dim, Container>::merge(trees);
        } else {
            const std::lock_guard lock(mutex_);
            Map<dim, Container>::merge(trees);
        }
        hpx::ranges::for_each(std::forward<ExPolicy>(policy), trees, [&](const auto& pair) {
            const auto& [index, merged_tree_ptr] = pair;
            auto& tree_ptr = this->at(index);
            for (const auto& [ijk, node] : merged_tree_ptr->take_all(node::with_ijk)) {
                tree_ptr->mark(ijk, node.state.load());
            }
        });
    }

    /**
     * \returns Number of nodes in the forest.
     */
    index::Int size() const noexcept {
        return std::transform_reduce(
            this->begin(), this->end(), 0, std::plus<>(),
            [&](const auto& key_and_tree) { return key_and_tree.second->size(); });
    }

private:
    bool valid_ijk_root(const index::Vector<dim>& ijk) const noexcept {
        return (ijk.array() >= 0).all() && (ijk.array() < shape_root_.array()).all();
    }

    auto find_tree(const index::Vector<dim>& ijk_root) const {
        assert(valid_ijk_root(ijk_root));
        const int index = this->index_order().ijk2i(ijk_root);
        if constexpr (orth_tree_dictionary::is_thread_safe<Map<dim, Container>>) {
            return Map<dim, Container>::find(index);
        } else {
            const std::shared_lock lock(mutex_);
            return Map<dim, Container>::find(index);
        }
    }

    friend bool operator==(
        const OrthForest<dim, Order, Map, Container>& lhs,
        const OrthForest<dim, Order, Map, Container>& rhs) {
        bool result = (lhs.shape_base_.array() == rhs.shape_base_.array()).all() &&
                      lhs.tree_level_max_ == rhs.tree_level_max_ &&
                      *lhs.efficiency_criterion_ == *rhs.efficiency_criterion_ &&
                      static_cast<const Trees&>(lhs) == rhs;
        return result;
    }

    template<class T>
    friend struct YAML::convert;

    template<bool>
    struct Mutex {};

    template<bool flag>
        requires flag
    struct Mutex<flag> : hpx::shared_mutex {};

    index::Vector<dim> shape_base_;
    Level tree_level_max_;
    index::Vector<dim> shape_root_;
    std::unique_ptr<orth_node_store::EfficiencyCriterion<Container<dim>>> efficiency_criterion_;
    mutable Mutex<!orth_tree_dictionary::is_thread_safe<Map<dim, Container>>> mutex_;
};

} // namespace wlt

namespace YAML {

// IWYU pragma: no_forward_declare YAML::convert
template<
    int dim, template<int> class Order, template<int, template<int> class> class Map,
    template<int> class Container>
struct convert<wlt::OrthForest<dim, Order, Map, Container>> {
    using Forest = wlt::OrthForest<dim, Order, Map, Container>;

    static Node encode(const Forest& forest) {
        Node yaml(static_cast<const Forest::Trees&>(forest));
        yaml["shape_base"] = forest.shape_base_;
        yaml["j_root"] = forest.j_max() - forest.tree_level_max_;
        yaml["efficiency_criterion"] =
            static_cast<const util::YAMLable&>(*forest.efficiency_criterion_);
        return yaml;
    }
};

} // namespace YAML

#endif // PAWEMM_SRC_WLT_CONTAINER_ORTH_FOREST_HPP
