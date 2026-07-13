#ifndef PAWEMM_SRC_WLT_CONTAINER_ORTH_TREE_HPP
#define PAWEMM_SRC_WLT_CONTAINER_ORTH_TREE_HPP

#include <algorithm>   // for transform
#include <atomic>      // for relaxed, acquire, release
#include <bitset>      // for bitset // IWYU pragma: keep
#include <cassert>     // for assert
#include <concepts>    // for invocable
#include <cstddef>     // for size_t
#include <memory>      // for construct_at
#include <mutex>       // for lock_guard
#include <ranges>      // for filter
#include <type_traits> // for invoke_result_t
#include <utility>     // for as_const, forward
#include <vector>      // for vector

#include <boost/predef/compiler/gcc.h> // for BOOST_COMP_GNUC

#include <hpx/algorithm.hpp>                       // for for_each
#include <hpx/execution.hpp>                       // for par_unseq
#include <hpx/mutex.hpp>                           // for mutex
#include <hpx/serialization/base_object.hpp>       // for base_object
#include <hpx/serialization/serialization_fwd.hpp> // for HPX_SERIALIZATION_SPLIT_MEMBER

#include <range/v3/experimental/utility/generator.hpp> // for generator
#include <range/v3/view.hpp>                           // for enumerate

#include <yaml-cpp/yaml.h> // for Node, convert

#include "util/predicates.hpp"    // for always
#include "util/rank.hpp"          // for RankedObject
#include "util/try_predicate.hpp" // for try_predicate

#include "wlt/container/index.hpp"           // for Level, Vector, Int, check_ijk
#include "wlt/container/index_predicate.hpp" // for IndexPredicate
#include "wlt/container/node.hpp"            // for Node, State
#include "wlt/container/node_decoration.hpp" // for Decoration, Decorator

#include "node_store.hpp" // for OrthNodeStore

namespace hpx::serialization {

class access;
struct input_archive;
struct output_archive;

} // namespace hpx::serialization

namespace wlt {

template<int>
struct OrthNode;

/// Orthtree data structure.
/**
 * Generalization of [quadtree](https://en.wikipedia.org/wiki/Quadtree) and
 * [octree](https://en.wikipedia.org/wiki/Octree) for arbitrary dimension.
 * \tparam Container %Node container.
 * \note Only mark(), find(), and operator[] can be called concurrently. Simultaneous calls to
 * `OrthTree::trim()` are executed serially.
 */
template<int dimension, template<int> class Container>
    requires OrthNodeStore<Container<dimension>>
class OrthTree : public util::RankedObject {
public:
    /// Dimensionality of the tree.
    static constexpr int dim = dimension;

    /**
     * \param level_max Maximum tree level.
     */
    explicit OrthTree(Level level_max)
        : level_max_(level_max), root_(&nodes_.emplace_back()), size_(1) {
        root_->is_leaf = true;
    }

    OrthTree(Level level_max, const std::vector<uint32_t>& bit_mask, int rpn_length)
        : OrthTree(level_max) {
        root_->bit_mask = bit_mask;
        root_->rpn_length = rpn_length;
    }

    /// Deserializes a tree from a YAML node.
    /**
     * \param yaml Parsed YAML node.
     * \throws std::domain_error when YAML node contains an out of bounds multidimensional index.
     * \throws YAML::InvalidNode when the provided YAML is invalid.
     */
    // explicit OrthTree(const YAML::Node& yaml) : OrthTree(yaml["level_max"].as<Level>()) {
    //     if (yaml["nodes"]) {
    //         const index::Vector<dim>& shape = index::Vector<dim>::Ones() << level_max_;
    //         const auto& tree_nodes = yaml["nodes"].as<std::vector<YAML::Node>>();
    //         for (const auto& tree_node : tree_nodes) {
    //             const auto& ijk = tree_node["ijk"].as<index::Vector<dim>>();
    //             index::check_ijk(ijk, shape);
    //             auto& node = mark(ijk, tree_node["state"].as<node::State>());
    //             if (tree_node["index_field"]) {
    //                 node.index_field =
    //                 tree_node["index_field"].as<decltype(Node::index_field)>();
    //             }
    //             if (tree_node["level_field"]) {
    //                 node.level_field = tree_node["level_field"].as<Level>();
    //             }
    //         }
    //     }
    //     if (yaml["rank"]) {
    //         rank(yaml["rank"].as<util::Rank>());
    //     }
    // }

    OrthTree(const OrthTree&) = delete;

    OrthTree& operator=(const OrthTree&) = delete;

    OrthTree(OrthTree&&) noexcept = delete;

    OrthTree& operator=(OrthTree&&) noexcept = delete;

    ~OrthTree() = default;

    /// Updates the node state by applying logical OR.
    /**
     * If the specified node does not exist, it is added first. More than one node can be added,
     * but only the specified one is marked with the given state.
     * \param ijk Multidimensional index of the node to mark.
     * \param state State to mark the node with.
     * \returns Reference to the marked node.
     */
    // Node& mark(const index::Vector<dim>& ijk, node::State state) {
    //     assert(valid_ijk(ijk));
    //     const Level level_node = index::level(ijk, level_max_);
    //     OrthNode<dim>* node_ptr = root_;
    //     // Traverse from the root to the given node and activate all nodes on the path.
    //     for (Level j = 1; j <= level_node; j++) {
    //         node_ptr = child_pointer(node_ptr, child_index(ijk, j));
    //     }
    //     node_ptr->state |= state;
    //     return *node_ptr;
    // }

    /**
     * No bounds checking is performed.
     * \param ijk Multidimensional index of the node to return.
     * \returns Reference to the node.
     */
    // const Node& operator[](const index::Vector<dim>& ijk) const noexcept {
    //     assert(valid_ijk(ijk));
    //     const Level level_node = index::level(ijk, level_max_);
    //     OrthNode<dim>* node_ptr = root_;
    //     for (Level j = 1; j <= level_node; j++) {
    //         node_ptr = node_ptr->children[child_index(ijk, j)].load(std::memory_order::relaxed);
    //         assert(node_ptr);
    //     }
    //     return *node_ptr;
    // }

    /// \copydoc operator[]().
    // Node& operator[](const index::Vector<dim>& ijk) noexcept {
    //     return const_cast<Node&>(std::as_const(*this)[ijk]);
    // }

    OrthNode<dim>* root() { return root_; }

    const VoxelNode<dim>* root() const { return root_; }

    /// Finds a node that is mapped to a given multidimensional index.
    /**
     * \param ijk Multidimensional index of the node to return.
     * \returns Pointer to the node if it is found, `nullptr` otherwise.
     */
    const VoxelNode<dim>* find(const index::Vector<dim>& ijk, Level level_node) const noexcept {
        assert(valid_ijk(ijk));
        // const Level level_node = index::level(ijk, level_max_);
        OrthNode<dim>* node_ptr = root_;
        Level j = 1;
        // clock_t start = clock();
        for (; j <= level_node && node_ptr; j++) {
            // std::cout << node_ptr->level << std::endl;
            OrthNode<dim>* next_node_ptr =
                node_ptr->children[child_index(ijk, j)].load(std::memory_order::relaxed);
            if (next_node_ptr) {
                node_ptr = next_node_ptr;
            } else {
                break;
            }
            // node_ptr = node_ptr->children[child_index(ijk, j)].load(std::memory_order::relaxed);
        }
        // clock_t end = clock();
        // std::cout << "Time to find leaf: " << double(end - start) / CLOCKS_PER_SEC * 1000000 << "
        // ns." << std::endl; if (j != (level_max_ + 1)) std::cout << j << std::endl;
        return node_ptr;
    }

    /// Finds a leaf node that is mapped to a given multidimensional index.
    /**
     * \param ijk Multidimensional index of the node to return.
     * \returns Pointer to the leaf node
     */
    const VoxelNode<dim>* locate(const index::Vector<dim>& ijk) const noexcept {
        assert(valid_ijk(ijk));
        OrthNode<dim>* node_ptr = root_;
        for (Level j = 1; j <= level_max_ && node_ptr; j++) {
            OrthNode<dim>* next_node_ptr =
                node_ptr->children[child_index(ijk, j)].load(std::memory_order::relaxed);
            if (next_node_ptr) {
                node_ptr = next_node_ptr;
            } else {
                break;
            }
        }
        return node_ptr;
    }

    std::vector<VoxelNode<dim>*> refine(const index::Vector<dim>& ijk) noexcept {
        assert(valid_ijk(ijk));
        OrthNode<dim>* node_ptr = root_;
        Level j = 1;
        index::Vector<dim> node_ijk = index::Vector<dim>::Zero();
        std::vector<VoxelNode<dim>*> new_nodes;

        for (; j <= level_max_; j++) {
            // std::cout << child_index(ijk, j) << std::endl;
            OrthNode<dim>* next_node_ptr =
                node_ptr->children[child_index(ijk, j)].load(std::memory_order::relaxed);
            if (next_node_ptr) {
                // std::cout << "HERE" << std::endl;
                node_ptr = next_node_ptr;
                for (int i = 0; i < dim; ++i) {
                    node_ijk[i] |= (child_index(ijk, j) & (1U << i)) >> i << (level_max_ - j);
                }
            } else {
                break;
            }
        }
        if (j > level_max_) return std::vector<VoxelNode<dim>*>();
        // std::cout << j << std::endl;
        for (std::size_t index_child = 0; index_child < (1U << (dim)); ++index_child) {
            auto child_node_ijk = node_ijk;
            auto child_node_ptr = child_pointer(node_ptr, index_child);
            for (int i = 0; i < dim; ++i) {
                child_node_ijk[i] |= (index_child & (1U << i)) >> i << (level_max_ - j);
                // std::cout << std::bitset<3>(child_node_ijk[i]) << " ";
            }
            // std::cout << std::endl;
            // state[level_max_ - j] = index_child;
            child_node_ptr->ijk = child_node_ijk;
            child_node_ptr->level = j;
            child_node_ptr->bit_mask = node_ptr->bit_mask;
            child_node_ptr->indices = node_ptr->indices;
            child_node_ptr->parents = node_ptr->parents;
            child_node_ptr->rpn_length = node_ptr->rpn_length;
            child_node_ptr->far_field_value = node_ptr->far_field_value;
            new_nodes.push_back(child_node_ptr);
        }
        node_ptr->is_leaf = false;
        // std::vector<uint32_t>().swap(node_ptr->bit_mask);
        return new_nodes;
    }

    std::vector<VoxelNode<dim>*> take_all_leaves() const {
        std::vector<VoxelNode<dim>*> leaves_vec;
        take_all_leaves(root_, leaves_vec);
        return leaves_vec;
    }

    std::vector<VoxelNode<dim>*> take_all_nodes() const {
        std::vector<VoxelNode<dim>*> nodes_vec;
        take_all_nodes(root_, nodes_vec);
        return nodes_vec;
    }

    // bool node_is_leaf(OrthNode<dim>* node_ptr) const {
    //     for (std::size_t index_child = 0; index_child < (1 << (dim)); ++index_child) {
    //         if (node_ptr->children[index_child].load(std::memory_order::relaxed)) {
    //             return false;
    //         }
    //     }
    //     return true;
    // }

    void take_all_leaves(OrthNode<dim>* node_ptr, std::vector<VoxelNode<dim>*>& leaves_vec) const {
        if (!node_ptr) return;
        if (!node_ptr->is_leaf) {
            for (std::size_t index_child = 0; index_child < (1 << (dim)); ++index_child) {
                take_all_leaves(
                    node_ptr->children[index_child].load(std::memory_order::relaxed), leaves_vec);
            }
        } else {
            leaves_vec.push_back(node_ptr);
        }
    }

    void take_all_nodes(OrthNode<dim>* node_ptr, std::vector<VoxelNode<dim>*>& nodes_vec) const {
        if (!node_ptr) return;
        nodes_vec.push_back(node_ptr);
        for (std::size_t index_child = 0; index_child < (1 << (dim)); ++index_child) {
            take_all_nodes(
                node_ptr->children[index_child].load(std::memory_order::relaxed), nodes_vec);
        }
    }

    /// \copydoc find().
    VoxelNode<dim>* find(const index::Vector<dim>& ijk, Level level_node) noexcept {
        return const_cast<VoxelNode<dim>*>(std::as_const(*this).find(ijk, level_node));
    }

    /**
     * \returns Number of nodes in the tree.
     */
    index::Int size() const noexcept { return size_; }

    /**
     * \returns True if the root is redundant and the only node.
     */
    bool redundant() const noexcept { return size_ == 1 && !root_->state; }

    /// Removes redundant nodes and optimizes the node storage.
    /**
     * Node is redundant if it has a default state as well as all its descendants.
     * \note The tree is traversed recursively.
     * \param is_storage_efficient Predicate for storage efficiency evaluation.
     * \returns True if the tree is redundant.
     */
    // template<std::predicate<const Container<dim>&> Pred = decltype(util::predicate::always)>
    // bool trim(Pred&& is_storage_efficient = {}) {
    //     const std::lock_guard lock(mutex_);
    //     bool result = trim(root_);
    //     if (!std::forward<Pred>(is_storage_efficient)(nodes_)) {
    //         Container<dim> nodes;
    //         root_ = copy_node_store(root_, nodes);
    //         nodes_ = std::move(nodes);
    //     }
    //     return result;
    // }

    /// Generates a sequence of all the nodes.
    /**
     * \note Recursive coroutines are used to generate a sequence.
     * \param decoration Decoration tag.
     * \returns Range of decorated nodes starting from the root.
     */
    // template<class Decoration = node::Decoration<node::no_decoration>>
    // auto take_all(Decoration decoration = {}) const {
    //     return take_while<ConstNodeDecoratorResult>([] {}, decoration);
    // }

    /// \copydoc take_all().
    // template<class Decoration = node::Decoration<node::no_decoration>>
    // auto take_all(Decoration decoration = {}) {
    //     return std::as_const(*this).template take_while<NodeDecoratorResult>([] {}, decoration);
    // }

    /// Generates a sequence of all nodes that, together with their ancestors, satisfy a predicate.
    /**
     * \note Recursive coroutines are used to generate a sequence.
     * \param pred Predicate taking a level or a multidimensional index.
     * \param decoration Decoration tag.
     * \returns Range of decorated nodes starting from the root.
     */
    // template<IndexPredicate<dim> Pred, class Decoration = node::Decoration<node::no_decoration>>
    // auto take_while(Pred pred, Decoration decoration = {}) const {
    //     return take_while<ConstNodeDecoratorResult>(pred, decoration);
    // }

    /// \copydoc take_while().
    // template<IndexPredicate<dim> Pred, class Decoration = node::Decoration<node::no_decoration>>
    // auto take_while(Pred pred, Decoration decoration = {}) {
    //     return std::as_const(*this).template take_while<NodeDecoratorResult>(pred, decoration);
    // }

    /**
     * \returns Maximum tree level.
     */
    auto level_max() const { return level_max_; }

    // Accesses the node child concurrently if the child exists, adds it serially otherwise.
    OrthNode<dim>* child_pointer(OrthNode<dim>* node_ptr, std::size_t index_child) {
        // Double-checked locking pattern is implemented for child addition.
        auto result = node_ptr->children[index_child].load(std::memory_order::acquire);
        if (!result) {
            // The lock prevents a race condition in both the node store and node children array.
            const std::lock_guard lock(mutex_);
            result = node_ptr->children[index_child].load(std::memory_order::relaxed);
            if (!result) {
                result = &nodes_.emplace_back();
                node_ptr->children[index_child].store(result, std::memory_order::release);
                size_ += static_cast<index::Int>(index_child > 0);
            }
        }
        return result;
    }

private:
    // template<class F, class IJK>
    // using NodeDecoratorResult = std::invoke_result_t<F, Node&, Level, IJK>;

    // template<class F, class IJK>
    // using ConstNodeDecoratorResult = std::invoke_result_t<F, const Node&, Level, IJK>;

#if BOOST_COMP_GNUC
    // TODO(akulikov): Change to a lambda expression when GCC Bug 113754 is fixed.
    static constexpr struct IsActive {
        bool operator()(const auto& pair) const noexcept {
            return pair.second.load(std::memory_order::relaxed);
        }
    } is_active{};
#else
    static constexpr auto is_active = [](const auto& pair) {
        return pair.second.load(std::memory_order::relaxed);
    };
#endif

    std::size_t child_index(const index::Vector<dim>& ijk, Level level_child) const noexcept {
        assert(level_child <= level_max_);
        std::size_t result = 0;
        const unsigned single_bit = 1U << level_max_ >> level_child;
        for (int i = 0; i < dim; i++) {
            result += ((static_cast<unsigned>(ijk[i]) & single_bit)) >>
                      (level_max_ - level_child) << static_cast<unsigned>(i);
        }
        return result;
    }

    index::Vector<dim> child_ijk(
        const index::Vector<dim>& ijk, std::size_t index_child, Level level_child) const noexcept {
        index::Vector<dim> result = ijk;
        for (unsigned k = 0; k < dim; k++) {
            result[k] += static_cast<index::Int>(
                (index_child & (1U << k)) >> k << (level_max_ - level_child));
        }
        return result;
    }

    // Returns true if the given node is redundant and removes it.
    // NOLINTNEXTLINE(misc-no-recursion)
    // cppcheck-suppress constParameterPointer
    // bool trim(OrthNode<dim>* const node_ptr) noexcept {
    //     bool result = !node_ptr->state;
    //     for (auto&& [idx, child] : node_ptr->children | ranges::views::enumerate) {
    //         if (child.load(std::memory_order::relaxed) &&
    //             trim(child.load(std::memory_order::relaxed))) {
    //             child.load(std::memory_order::relaxed)->removed = true;
    //             child.store(nullptr, std::memory_order::relaxed);
    //             size_ -= index::Int{idx > 0};
    //         }
    //         result &= !child;
    //     }
    //     return result;
    // }

    bool valid_ijk([[maybe_unused]] const index::Vector<dim>& ijk) const noexcept {
        // return (ijk.array() >= 0).all() && !(ijk >> level_max_).any();
        return true;
    }

    template<bool>
    struct IJK {
        auto operator()(
            const auto& /*unused*/, std::size_t /*unused*/, Level /*unused*/) const noexcept {
            return *this;
        }
    };

    // TODO(olegrog): Use full template specialization when GCC Bug 85282 is fixed.
    template<bool flag>
        requires flag
    struct IJK<flag> : public index::Vector<dim> {
        explicit IJK(const index::Vector<dim>& ijk = index::Vector<dim>::Zero())
            : index::Vector<dim>(ijk) {}

        auto operator()(const auto& tree, std::size_t idx, Level level) const noexcept {
            return tree.child_ijk(*this, idx, level);
        }
    };

    // template<template<class, class> class Result, class Pred, class Decoration>
    //     requires IndexPredicate<Pred, dim> || std::invocable<Pred>
    // auto take_while(Pred pred, Decoration decoration) const {
    //     // A multidimensional index is computed only when the predicate or the decorator uses it.
    //     constexpr bool is_ijk_needed =
    //         std::invocable<Pred, index::Vector<dim>> || decoration & node::with_ijk;
    //     const IJK<is_ijk_needed> ijk;
    //     const node::Decorator<dim, decoration> dec;
    //     const Level level_root = 0;
    //     const bool is_root_taken = util::try_predicate(pred, level_root) &&
    //                                util::try_predicate(pred, index::Vector<dim>::Zero());
    //     return take_while<Result>(root_, is_root_taken, level_root, ijk, dec, pred);
    // }

    // template<template<class, class> class Result, class IJK, class Dec, class Pred>
    //     requires std::invocable<Dec, Node&, Level, IJK> &&
    //              (IndexPredicate<Pred, dim> || std::invocable<Pred>)
    // ranges::experimental::generator<Result<Dec, IJK>> take_while(
    //     OrthNode<dim>* node_ptr, bool index_child, Level level, IJK ijk, Dec dec, Pred pred)
    //     const {
    //     // Auxiliary nodes are filtered out.
    //     if (index_child) {
    //         co_yield dec(*node_ptr, level, ijk);
    //     }
    //     level++;
    //     if (util::try_predicate(pred, level)) {
    //         for (const auto& [idx, child_ptr] :
    //              node_ptr->children | ranges::views::enumerate | std::views::filter(is_active)) {
    //             const IJK ijk_child{ijk(*this, idx, level)};
    //             if (util::try_predicate(pred, ijk_child)) {
    //                 for (auto&& descendant : take_while<Result>(
    //                          child_ptr.load(std::memory_order::relaxed), idx, level, ijk_child,
    //                          dec, pred)) {
    //                     co_yield descendant;
    //                 }
    //             }
    //         }
    //     } // cppcheck-suppress missingReturn
    // }

    // NOLINTNEXTLINE(misc-no-recursion)
    static OrthNode<dim>* copy_node_store(OrthNode<dim>* node_ptr, Container<dim>& nodes) {
        auto new_node_ptr = &nodes.emplace_back(node_ptr->state.load());
        new_node_ptr->index_field = node_ptr->index_field;
        new_node_ptr->level_field.store(
            node_ptr->level_field.load(std::memory_order::relaxed), std::memory_order::relaxed);
        for (const auto& [idx, child_ptr] :
             node_ptr->children | ranges::views::enumerate | std::views::filter(is_active)) {
            new_node_ptr->children[idx] =
                copy_node_store(child_ptr.load(std::memory_order::relaxed), nodes);
        }
        return new_node_ptr;
    }

    // The trees are traversed recursively.
    friend bool operator==(
        const OrthTree<dim, Container>& lhs, const OrthTree<dim, Container>& rhs) {
        return static_cast<const util::RankedObject&>(lhs) ==
                   static_cast<const util::RankedObject&>(rhs) &&
               lhs.level_max_ == rhs.level_max_ && *lhs.root_ == *rhs.root_;
    }

    // struct OrthNodePacked {
    //     node::State state;
    //     std::size_t position_parent{};
    //     std::size_t index_child{};
    // };

    // void pack(std::vector<OrthNodePacked>& nodes, OrthNode<dim>* const node_ptr, std::size_t&
    // pos)
    //     const noexcept {
    //     const auto position_parent = pos;
    //     for (const auto& [idx, child] : node_ptr->children | ranges::views::enumerate) {
    //         const auto& child_ptr = child.load(std::memory_order::relaxed);
    //         if (child_ptr) {
    //             nodes.emplace_back(child_ptr->state.load(), position_parent, idx);
    //             pack(nodes, child_ptr, ++pos);
    //         }
    //     }
    // }

    // template<class Archive>
    // void save(Archive& archive, unsigned /*unused*/) const {
    //     archive << hpx::serialization::base_object<RankedObject>(*this);
    //     std::vector<OrthNodePacked> nodes;
    //     nodes.reserve(nodes_.size());
    //     nodes.emplace_back(root_->state.load(), 0, 0);
    //     std::size_t pos = 0;
    //     pack(nodes, root_, pos);
    //     archive << size_ << nodes;
    // }

    // template<class Archive>
    // void load(Archive& archive, unsigned /*unused*/) {
    //     archive >> hpx::serialization::base_object<RankedObject>(*this);
    //     std::vector<OrthNodePacked> nodes;
    //     archive >> size_ >> nodes;
    //     std::vector<OrthNode<dim>*> node_ptrs(nodes.size());
    //     std::ranges::transform(nodes, node_ptrs.begin(), [&](const auto& node) {
    //         return &nodes_.emplace_back(node.state);
    //     });
    //     root_ = node_ptrs.front();
    //     const auto& non_root_nodes = ranges::views::zip(node_ptrs, nodes) | std::views::drop(1);
    //     hpx::ranges::for_each(hpx::execution::par_unseq, non_root_nodes, [&](const auto& pair) {
    //         const auto& [node_ptr, node] = pair;
    //         node_ptrs[node.position_parent]->children[node.index_child].store(
    //             node_ptr, std::memory_order::relaxed);
    //     });
    // }

    // HPX_SERIALIZATION_SPLIT_MEMBER()

    // friend class hpx::serialization::access;

    // template<class Archive>
    // friend void save_construct_data(
    //     Archive& archive, OrthTree<dim, Container>* tree, unsigned /*unused*/) {
    //     archive << tree->level_max_;
    // }

    // template<class Archive>
    // friend void load_construct_data(
    //     Archive& archive, OrthTree<dim, Container>* tree, unsigned /*unused*/) {
    //     Level level_max{};
    //     archive >> level_max;
    //     std::construct_at(tree, level_max);
    // }

    template<class T>
    friend struct YAML::convert;

    Level level_max_;
    Container<dim> nodes_;
    OrthNode<dim>* root_;
    index::Int size_;
    hpx::mutex mutex_;
};

} // namespace wlt

namespace YAML {

// IWYU pragma: no_forward_declare YAML::convert
// template<int dim, template<int> class Container>
// struct convert<wlt::OrthTree<dim, Container>> {
//     static Node encode(const wlt::OrthTree<dim, Container>& tree) {
//         Node yaml;
//         yaml["level_max"] = tree.level_max_;
//         yaml["rank"] = tree.rank();
//         for (const auto& [ijk, node] : tree.take_all(wlt::node::with_ijk)) {
//             Node yaml_node(node);
//             yaml_node["ijk"] = ijk;
//             yaml["nodes"].push_back(yaml_node);
//         }
//         return yaml;
//     }
// };

} // namespace YAML

#endif // PAWEMM_SRC_WLT_CONTAINER_ORTH_TREE_HPP
