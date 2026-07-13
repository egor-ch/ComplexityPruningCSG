#ifndef PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_EFFICIENCY_CRITERION_ALWAYS_INEFFICIENT_HPP
#define PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_EFFICIENCY_CRITERION_ALWAYS_INEFFICIENT_HPP

#include <string>      // for string
#include <string_view> // for string_view

#include <yaml-cpp/yaml.h> // for Node

#include "util/class_name.hpp" // for class_name
#include "util/factory.hpp"    // for WLT_REGISTER_CLASS_TEMPLATE

#include "wlt/container/orth/node_store.hpp" // for OrthNodeStore

#include "../efficiency_criterion.hpp" // for EfficiencyCriterion

namespace util {
class YAMLable;
}

namespace wlt::orth_node_store::efficiency_criterion {

/// Predicate always assuming storage is inefficient.
template<OrthNodeStore Store>
class AlwaysInefficient : public EfficiencyCriterion<Store> {
public:
    WLT_REGISTER_CLASS_TEMPLATE(AlwaysInefficient, (Store), (util::class_name<Store>()))

    /// Constructs the predicate regardless of the provided YAML.
    explicit AlwaysInefficient(const YAML::Node& /*unused*/) {}

    bool operator()(const Store& /*unused*/) const noexcept final { return false; }

    bool operator==(const EfficiencyCriterion<Store>& rhs) const final {
        const YAML::Node rhs_yaml(static_cast<const util::YAMLable&>(rhs));
        return template_name == rhs_yaml["name"].template as<std::string>();
    }

private:
    explicit operator YAML::Node() const noexcept final {
        YAML::Node yaml;
        yaml["name"] = template_name;
        return yaml;
    }
};

} // namespace wlt::orth_node_store::efficiency_criterion

#endif // PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_EFFICIENCY_CRITERION_ALWAYS_INEFFICIENT_HPP
