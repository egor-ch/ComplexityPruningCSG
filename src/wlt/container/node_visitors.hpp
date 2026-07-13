#ifndef PAWEMM_SRC_WLT_CONTAINER_NODE_VISITORS_HPP
#define PAWEMM_SRC_WLT_CONTAINER_NODE_VISITORS_HPP

#include <atomic>      // for atomic, relaxed
#include <cassert>     // for assert
#include <cstddef>     // for size_t
#include <iterator>    // for size
#include <ranges>      // for random_access_range
#include <type_traits> // for remove_reference, is_invocable_r
#include <utility>     // for forward

#include <boost/mp11/list.hpp> // for mp_list

#include "util/function_traits.hpp" // for FunctionTraits

#include "wlt/container/node_visitor.hpp" // for NonIntrusiveVisitor

#include "node.hpp" // for Node, State

namespace wlt::node {

namespace detail {
struct MarkSpecificBit : public NonIntrusiveVisitor {
    State bit;

    void operator()(Node& node) const { node.state |= bit; }
};
} // namespace detail

/// Marks the node significant.
inline constexpr detail::MarkSpecificBit mark_significant{{}, significant};

/// Marks the node adjacent.
inline constexpr detail::MarkSpecificBit mark_adjacent{{}, adjacent};

/// Marks the node ghost.
inline constexpr detail::MarkSpecificBit mark_ghost{{}, ghost};

/// Counts nodes.
struct Counter : public NonIntrusiveVisitor {
    /// Increments the number of nodes.
    /**
     * \returns Number of nodes immediately before the function call.
     */
    auto operator()(const Node& /*unused*/ = {}) {
        return value_.fetch_add(1, std::memory_order::relaxed);
    }

private:
    std::atomic<std::size_t> value_;
};

template<class, class, class>
class Dump {};

/// Dumps projected decorated nodes into a given container.
template<
    std::ranges::random_access_range Container, class Proj, template<class...> class L,
    class... Args>
    requires std::is_invocable_r_v<typename Container::value_type, Proj, Args...>
class Dump<Container, Proj, L<Args...>> : public NonIntrusiveVisitor {
public:
    /**
     * \param container Container to dump the decorated nodes into.
     * \param proj Projection to apply to the decorated nodes.
     */
    // NOLINTNEXTLINE(cppcoreguidelines-rvalue-reference-param-not-moved)
    Dump(Container& container, Proj&& proj)
        : container_(container), proj_(std::forward<Proj>(proj)) {}

    /// Dumps a projected decorated node into the container.
    /**
     * No bounds checking is performed.
     * \param args Decorated node.
     */
    void operator()(Args&&... args) {
        assert(pos_.load(std::memory_order::relaxed) < std::size(container_));
        container_[pos_.fetch_add(1, std::memory_order::relaxed)] =
            proj_(std::forward<Args>(args)...);
    }

private:
    std::atomic<std::size_t> pos_;
    Container& container_;
    Proj proj_;
};

/// \private.
template<class Container, class Proj>
Dump(Container, Proj&&) -> Dump<
    Container, Proj,
    typename util::FunctionTraits<std::remove_reference_t<Proj>>::template PackArgs<
        boost::mp11::mp_list>>;

} // namespace wlt::node

#endif // PAWEMM_SRC_WLT_CONTAINER_NODE_VISITORS_HPP
