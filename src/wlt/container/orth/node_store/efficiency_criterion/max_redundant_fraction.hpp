#ifndef PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_EFFICIENCY_CRITERION_MAX_REDUNDANT_FRACTION_HPP
#define PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_EFFICIENCY_CRITERION_MAX_REDUNDANT_FRACTION_HPP

#include <algorithm>   // for count_if
#include <cmath>       // for fabs
#include <limits>      // for numeric_limits
#include <stdexcept>   // for domain_error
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

/// Predicate checking that the fraction of redundant nodes is less than the specified value.
template<OrthNodeStore Store>
class MaxRedundantFraction : public EfficiencyCriterion<Store> {
public:
    WLT_REGISTER_CLASS_TEMPLATE(MaxRedundantFraction, (Store), (util::class_name<Store>()))

    /**
     * Real field `value` must be specified in the provided YAML node.
     * \param yaml Parsed YAML node.
     * \throws std::domain_error when YAML `value` is outside the range [0, 1].
     * \throws YAML::InvalidNode when the provided YAML node is invalid.
     */
    explicit MaxRedundantFraction(const YAML::Node& yaml) : value_(yaml["value"].as<float>()) {
        if (value_ < 0 || value_ > 1) {
            throw std::domain_error("Redundant fraction value must lie in [0, 1].");
        }
    };

    bool operator()(const Store& store) const noexcept final {
        return redundant_fraction(store) < value_;
    }

    bool operator==(const EfficiencyCriterion<Store>& rhs) const final {
        const YAML::Node rhs_yaml(static_cast<const util::YAMLable&>(rhs));
        bool result = template_name == rhs_yaml["name"].as<std::string>();
        if (result) {
            result = std::fabs(value_ - rhs_yaml["value"].as<float>()) <
                     std::numeric_limits<float>::epsilon();
        }
        return result;
    }

private:
    static float redundant_fraction(const Store& store) noexcept {
        float result = 0;
        if (store.size() > 0) {
            result = static_cast<float>(std::ranges::count_if(
                         store, [](const auto& node) { return node.removed; })) /
                     static_cast<float>(store.size());
        }
        return result;
    }

    explicit operator YAML::Node() const noexcept final {
        YAML::Node yaml;
        yaml["name"] = template_name;
        yaml["value"] = value_;
        return yaml;
    }

    float value_;
};

} // namespace wlt::orth_node_store::efficiency_criterion

#endif // PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_EFFICIENCY_CRITERION_MAX_REDUNDANT_FRACTION_HPP
