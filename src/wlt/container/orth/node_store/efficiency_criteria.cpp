#include "util/instantiation.hpp" // for WLT_INSTANTIATE, WLT_TEMPLATE_PRODUCT

#include "wlt/container/orth/node.hpp"        // for OrthNode
#include "wlt/container/orth/node_stores.hpp" // for StdDeque, BoostDeque, StdList

#include "efficiency_criterion/always_efficient.hpp"       // for AlwaysEfficient
#include "efficiency_criterion/always_inefficient.hpp"     // for AlwaysInefficient
#include "efficiency_criterion/max_redundant_fraction.hpp" // for MaxRedundantFraction

namespace wlt::orth_node_store {

WLT_INSTANTIATE(
    efficiency_criterion::AlwaysEfficient,
    (WLT_TEMPLATE_PRODUCT((StdDeque, BoostDeque, StdList), (1, 2, 3))))

WLT_INSTANTIATE(
    efficiency_criterion::AlwaysInefficient,
    (WLT_TEMPLATE_PRODUCT((StdDeque, BoostDeque, StdList), (1, 2, 3))))

WLT_INSTANTIATE(
    efficiency_criterion::MaxRedundantFraction,
    (WLT_TEMPLATE_PRODUCT((StdDeque, BoostDeque, StdList), (1, 2, 3))))

} // namespace wlt::orth_node_store
