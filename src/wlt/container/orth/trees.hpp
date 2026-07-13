#ifndef PAWEMM_SRC_WLT_CONTAINER_ORTH_TREES_HPP
#define PAWEMM_SRC_WLT_CONTAINER_ORTH_TREES_HPP

#include <algorithm>   // for equal
#include <cassert>     // for assert
#include <concepts>    // for convertible_to, derived_from, predicate, same_as
#include <memory>      // for make_shared, shared_ptr, unique_ptr
#include <ranges>      // for filter, forward_range, transform, range_value
#include <tuple>       // for apply, tuple
#include <type_traits> // for remove_reference, remove_cvref, conditional, is_nothrow_invocable
#include <utility>     // for forward, as_const
#include <vector>      // for vector

#include <hpx/algorithm.hpp> // for for_each

#include <range/v3/range.hpp> // for to

#include <yaml-cpp/yaml.h> // for Node, convert

#include "util/try_predicate.hpp"    // for try_predicate
#include "util/tuple_applicator.hpp" // for TupleApplicator

#include "wlt/container/index.hpp" // for Level, Vector, Int, modulo, check_ijk, check_shape, level
#include "wlt/container/index_order.hpp"         // for IndexOrder
#include "wlt/container/index_predicate.hpp"     // for IndexPredicate
#include "wlt/container/node.hpp"                // for Node, State
#include "wlt/container/node_decoration.hpp"     // for Decoration, function_decoration
#include "wlt/container/node_visitor.hpp"        // for DecoratedNodeVisitor
#include "wlt/container/traversal_limiter.hpp"   // for traversal_limiter
#include "wlt/container/traversal_predicate.hpp" // for TraversalPredicate

namespace wlt {

/// Traversable indexed orthtrees.
/**
 * \tparam Order Mapping of multidimensional indexes to one-dimensional.
 * \tparam Trees Forward range of index-tree pairs.
 */
template<int dim, template<int> class Order, std::ranges::forward_range Trees>
    requires IndexOrder<Order<dim>>
class OrthTrees : public std::remove_reference_t<Trees> {
public:
    /// Contained tree.
    using Tree =
        std::remove_reference_t<std::ranges::range_value_t<Trees>>::second_type::element_type;

    /// Indexed tree.
    using Segment = std::pair<index::Int, std::shared_ptr<Tree>>;

    /// Constant indexed tree.
    using ConstSegment = std::pair<index::Int, std::shared_ptr<const Tree>>;

    /**
     * \param j_max Maximum resolution level.
     * \param index_order Mapping from 1-D index of the tree to N-D index of its root.
     * \param trees Range of index-tree pairs.
     */
    OrthTrees(Level j_max, const Order<dim>& index_order, Trees&& trees)
        : Trees(std::move(trees)), j_max_(j_max), index_order_(index_order) {}

    /// Applies the given function object to all the nodes satisfying the conjunction of predicates.
    /**
     * \param policy Execution policy.
     * \param func Function object taking a node and/or its decorations.
     * \param trav_pred Traversal predicate.
     * \param node_preds %Node predicates.
     */
    template<
        class ExPolicy, DecoratedNodeVisitor<dim> Func, TraversalPredicate<dim> TravPred,
        std::predicate<const Node&>... NodePreds>
        requires hpx::is_execution_policy_v<ExPolicy> && NonIntrusiveNodeVisitor<Func>
    void traverse_if(
        ExPolicy&& policy, Func&& func, TravPred&& trav_pred,
        // NOLINTNEXTLINE(cppcoreguidelines-missing-std-forward)
        NodePreds&&... node_preds) const {
        traverse_impl(
            trees<Func>(), std::forward<ExPolicy>(policy), std::forward<Func>(func),
            std::forward<TravPred>(trav_pred), util::TupleApplicator{node_preds}...);
    }

    /// \copydoc traverse_if().
    template<
        class ExPolicy, DecoratedNodeVisitor<dim> Func, TraversalPredicate<dim> TravPred,
        std::predicate<Node&>... NodePreds>
        requires hpx::is_execution_policy_v<ExPolicy>
    void traverse_if(
        ExPolicy&& policy, Func&& func, TravPred&& trav_pred,
        // NOLINTNEXTLINE(cppcoreguidelines-missing-std-forward)
        NodePreds&&... node_preds) {
        std::as_const(*this).traverse_impl(
            trees<Func>(), std::forward<ExPolicy>(policy), std::forward<Func>(func),
            std::forward<TravPred>(trav_pred), util::TupleApplicator{node_preds}...);
    }

    /// Applies the given function object to all the nodes.
    /**
     * \param policy Execution policy.
     * \param func Function object taking a node and/or its decorations.
     */
    template<class ExPolicy, DecoratedNodeVisitor<dim> Func>
        requires hpx::is_execution_policy_v<ExPolicy> && NonIntrusiveNodeVisitor<Func>
    void traverse(ExPolicy&& policy, Func&& func) const {
        traverse_impl(
            trees<Func>(), std::forward<ExPolicy>(policy), std::forward<Func>(func), [] {});
    }

    /// \copydoc traverse().
    template<class ExPolicy, DecoratedNodeVisitor<dim> Func>
        requires hpx::is_execution_policy_v<ExPolicy>
    void traverse(ExPolicy&& policy, Func&& func) {
        std::as_const(*this).traverse_impl(
            trees<Func>(), std::forward<ExPolicy>(policy), std::forward<Func>(func), [] {});
    }

    /**
     * \param pred Predicate taking an indexed tree.
     * \returns Traversable range of indexed trees satisfying the predicate.
     */
    template<std::predicate<ConstSegment&> Pred>
    auto segments(Pred&& pred) const {
        return wlt::OrthTrees(
            j_max_, index_order_,
            *this | std::views::filter(std::forward<Pred>(pred)) |
                std::views::transform([](auto& index_tree) { return ConstSegment{index_tree}; }));
    }

    /// \copydoc segments().
    template<std::predicate<Segment&> Pred>
    auto segments(Pred pred) {
        return wlt::OrthTrees(
            j_max_, index_order_, *this | std::views::filter(std::forward<Pred>(pred)));
    }

    /**
     * \returns Maximum resolution level.
     */
    Level j_max() const noexcept { return j_max_; }

    /**
     * \returns Mapping of trees' one-dimensional indexes to their roots' multidimensional indexes.
     */
    const Order<dim>& index_order() const noexcept { return index_order_; }

private:
    // Transforms tree local levels and multidimensional indexes into global ones.
    struct IndexGlobalizer {
        Level level_root;
        index::Vector<dim> ijk_root;
        Level j_root;

        template<class T>
            requires std::same_as<std::remove_cvref_t<T>, Node>
        T& operator()(T& node_ref) const noexcept {
            return node_ref;
        }

        template<template<class...> class Tuple, class... Ts>
        auto operator()(const Tuple<Ts...>& tuple) const noexcept {
            return std::apply(
                [this]<class... Args>(Args&&... args) {
                    return std::tuple<remove_cvref_index_t<Ts>...>{
                        (*this)(std::forward<Args>(args))...};
                },
                tuple);
        }

    private:
        template<class T>
        // NOLINTNEXTLINE(readability-identifier-naming)
        using remove_cvref_index_t = std::conditional_t<
            std::is_same_v<std::remove_cvref_t<T>, Node>, T, std::remove_cvref_t<T>>;

        // Returns the node tree-local level shifted by the level of tree roots.
        // If the node is a tree root, the level is calculated from the node multidimensional index.
        Level operator()(Level level) const { return level + (level ? j_root : level_root); }

        index::Vector<dim> operator()(const index::Vector<dim>& ijk) const {
            return ijk + ijk_root;
        }
    };

    // Localizes an index predicate to a particular tree.
    template<IndexPredicate<dim> Pred>
    struct IndexPredicateLocalizer {
        Pred pred;
        Level level_root;
        index::Vector<dim> ijk_root;
        Level j_root;

        template<class T>
            requires std::predicate<Pred, T>
        bool operator()(T&& value) const noexcept(std::is_nothrow_invocable_v<Pred, T>) {
            if constexpr (std::convertible_to<T, Level>) {
                return pred(std::forward<T>(value) + (value ? j_root : level_root));
            } else {
                return pred(std::forward<T>(value) + ijk_root);
            }
        }
    };

    template<class F, class... Ts>
    IndexPredicateLocalizer(F, Ts...) -> IndexPredicateLocalizer<F>;

    template<class TravTrees, class ExPolicy, class Func, class TravPred, class... NodePreds>
    void traverse_impl(
        TravTrees&& trees, ExPolicy&& policy,
        // NOLINTBEGIN(cppcoreguidelines-missing-std-forward)
        Func&& func, TravPred&& trav_pred,
        util::TupleApplicator<NodePreds>&&... node_preds_tuple) const {
        // NOLINTEND(cppcoreguidelines-missing-std-forward)
        auto func_tuple = util::TupleApplicator{func};
        auto trav_pred_tuple = util::TupleApplicator{trav_pred};
        auto traversal_limiter_global = traversal_limiter(trav_pred);
        constexpr auto decoration = node::Decoration<(
            node::function_decoration<std::remove_reference_t<Func>> |
            node::function_decoration<std::remove_reference_t<TravPred>>)>{};
        hpx::ranges::for_each(
            std::forward<ExPolicy>(policy), std::forward<TravTrees>(trees), [&](auto&& pair) {
                auto&& [index, tree_ptr] = pair;
#ifdef __cpp_lib_forward_like
                auto&& tree = std::forward_like<TravTrees>(*tree_ptr);
#else
                std::conditional_t<std::is_const_v<decltype(tree_ptr)>, const Tree&, Tree&> tree =
                    *tree_ptr;
#endif
                const auto tree_level_max = tree.level_max();
                const auto ijk_root = (index_order_.i2ijk(index) << tree_level_max).eval();
                const Level j_root = j_max_ - tree_level_max;
                assert(j_root >= 0);
                const Level level_root = index::level(ijk_root, j_max_);
                const IndexGlobalizer index_globalizer{level_root, ijk_root, j_root};
                const IndexPredicateLocalizer traversal_limiter_local{
                    traversal_limiter_global, level_root, ijk_root, j_root};
                for (auto&& decorated_node :
                     tree.take_while(traversal_limiter_local, decoration) |
                         std::views::transform(index_globalizer) |
                         std::views::filter([&](const auto& tuple) {
                             return (
                                 util::try_predicate(trav_pred_tuple, tuple) && ... &&
                                 node_preds_tuple(tuple));
                         })) {
                    func_tuple(decorated_node);
                }
            });
    }

    template<NonIntrusiveNodeVisitor Func>
    auto& trees() const {
        return *this;
    }

    template<NonIntrusiveNodeVisitor Func>
    auto& trees() {
        return *this;
    }

    template<IntrusiveNodeVisitor Func>
    auto trees() {
        return *this | ranges::to<std::vector<Segment>>();
    }

    template<class T>
    friend struct YAML::convert;

    Level j_max_;
    Order<dim> index_order_;
};

template<int dim, template<int> class Order, class TreesLhs, class TreesRhs>
bool operator==(
    const OrthTrees<dim, Order, TreesLhs>& lhs, const OrthTrees<dim, Order, TreesRhs>& rhs) {
    // Conditions sufficient for index orderings equality are checked in OrthForest::operator==().
    return lhs.j_max() == rhs.j_max() && std::ranges::equal(
                                             // NOLINTBEGIN(cppcoreguidelines-pro-type-const-cast)
                                             const_cast<OrthTrees<dim, Order, TreesLhs>&>(lhs),
                                             const_cast<OrthTrees<dim, Order, TreesRhs>&>(rhs),
                                             // NOLINTEND(cppcoreguidelines-pro-type-const-cast)
                                             [](const auto& pair1, const auto& pair2) {
                                                 return pair1.first == pair2.first &&
                                                        *pair1.second == *pair2.second;
                                             });
}

} // namespace wlt

namespace YAML {

// IWYU pragma: no_forward_declare YAML::convert
template<int dim, template<int> class Order, class Trees>
struct convert<wlt::OrthTrees<dim, Order, Trees>> {
    using OrthTrees = wlt::OrthTrees<dim, Order, Trees>;

    static Node encode(const OrthTrees& trees) {
        std::vector<Node> yaml_trees;
        for (auto&& [key, tree_ptr] :
             // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
             const_cast<OrthTrees&>(trees)) {
            yaml_trees.emplace_back(*tree_ptr)["ijk_root"] = trees.index_order_.i2ijk(key);
        }
        Node yaml;
        yaml["j_max"] = trees.j_max_;
        yaml["trees"] = yaml_trees;
        return yaml;
    }
};

} // namespace YAML

#endif // PAWEMM_SRC_WLT_CONTAINER_ORTH_TREES_HPP
