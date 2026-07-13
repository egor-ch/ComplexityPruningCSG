#ifndef PAWEMM_SRC_WLT_CONTAINER_TRAVERSAL_PREDICATES_HPP
#define PAWEMM_SRC_WLT_CONTAINER_TRAVERSAL_PREDICATES_HPP

#include <cassert> // for assert
#include <cstddef> // for size_t

#include "wlt/container/index.hpp"            // for Level, Vector, mdlevel
#include "wlt/container/index_predicates.hpp" // for level_less_equal, ijk_less_equal

namespace wlt {

/// Constrains traversal to the maximum resolution level.
class LevelLessEqual {
public:
    /**
     * \param level_max Maximum level.
     */
    explicit LevelLessEqual(Level level_max) : level_max_(level_max) {}

    /**
     * \returns Predicate constraining data structure traversal.
     */
    auto traversal_limiter() const { return index::level_less_equal(level_max_); }

private:
    Level level_max_;
};

/// Constrains traversal to the maximum multidimensional index.
template<int dim>
class IJKLessEqual {
public:
    /**
     * \param ijk_max Maximum multidimensional index.
     */
    explicit IJKLessEqual(const index::Vector<dim>& ijk_max) : ijk_max_(ijk_max) {}

    /**
     * \returns Predicate constraining data structure traversal.
     */
    auto traversal_limiter() const { return index::ijk_less_equal(ijk_max_); }

private:
    index::Vector<dim> ijk_max_;
};

/// Constrains traversal to the maximum multidimensional index and resolution level.
template<int dim>
class IJKLevelLessEqual {
public:
    /**
     * \param ijk_max Maximum multidimensional index.
     * \param level_max Maximum level.
     */
    explicit IJKLevelLessEqual(const index::Vector<dim>& ijk_max, Level level_max)
        : ijk_max_(ijk_max), level_max_(level_max) {}

    /**
     * \returns Predicate constraining data structure traversal.
     */
    auto traversal_limiter() const { return index::ijk_level_less_equal(ijk_max_, level_max_); }

private:
    index::Vector<dim> ijk_max_;
    Level level_max_;
};

/// Constrains traversal to a specific resolution level.
class LevelEqual {
public:
    /**
     * \param level Desired level.
     */
    explicit LevelEqual(Level level) : level_(level) {}

    /**
     * \returns Predicate constraining data structure traversal.
     */
    auto traversal_limiter() const { return index::level_less_equal(level_); }

    /**
     * \param level Level of resolution.
     * \returns True if a level is equal to the desired value.
     */
    bool operator()(Level level) const { return level == level_; }

private:
    Level level_;
};

/// Constrains traversal to a specific resolution level in a specific axis.
/**
 * \note Levels in other axes are constrained to not exceed the desired one.
 */
template<int dim>
class AxisLevelEqual {
public:
    /**
     * \param level Desired level.
     * \param level_max Maximum level of resolution.
     * \param axis Axis along which the levels are compared.
     */
    // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
    AxisLevelEqual(Level level, Level level_max, int axis)
        : level_(level), level_max_(level_max), axis_(static_cast<std::size_t>(axis)) {
        assert(level <= level_max);
        assert(axis < dim);
    }

    /**
     * \returns Predicate constraining data structure traversal.
     */
    auto traversal_limiter() const { return index::level_less_equal(level_); }

    /**
     * \param ijk Multidimensional index.
     * \returns True if the index level along the specified axis is equal to the desired value.
     */
    bool operator()(const index::Vector<dim>& ijk) const {
        return index::mdlevel(ijk, level_max_)[axis_] == level_;
    }

private:
    Level level_;
    Level level_max_;
    std::size_t axis_;
};

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_TRAVERSAL_PREDICATES_HPP
