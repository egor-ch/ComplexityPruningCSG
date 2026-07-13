#ifndef PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_EFFICIENCY_CRITERION_HPP
#define PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_EFFICIENCY_CRITERION_HPP

#include <yaml-cpp/yaml.h> // for Node

#include "util/class_name.hpp" // for class_name
#include "util/factory.hpp"    // for WLT_VIRTUAL_CONSTRUCTOR_TEMPLATES
#include "util/yamlable.hpp"   // for YAMLable

#include "../node_store.hpp" // for OrthNodeStore

namespace wlt::orth_node_store {

/// Abstract storage efficiency criterion.
template<OrthNodeStore Store>
class EfficiencyCriterion : public util::YAMLable {
public:
    WLT_VIRTUAL_CONSTRUCTOR_TEMPLATES(
        EfficiencyCriterion, (Store), (util::class_name<Store>()), (YAML::Node))

    /**
     * \returns True if storage is efficient.
     */
    virtual bool operator()(const Store&) const = 0;

    /**
     * \returns True if storage efficiency criteria match.
     */
    virtual bool operator==(const EfficiencyCriterion&) const = 0;
};

/// Predicates for storage efficiency evaluation.
namespace efficiency_criterion {}

} // namespace wlt::orth_node_store

#endif // PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_EFFICIENCY_CRITERION_HPP
