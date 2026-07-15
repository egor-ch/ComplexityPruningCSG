#ifndef CSGP_SRC_FREP_TREE_EXPRESSION_HPP
#define CSGP_SRC_FREP_TREE_EXPRESSION_HPP

#include <cxxabi.h>

#include <atomic>
#include <cassert>
#include <chrono>
#include <iostream>
#include <numeric>
#include <ostream>
#include <stack>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "arithmetic/ia/simple_if.hpp"
#include "term.hpp"

namespace geometry_kernel {


enum State {
    Inside,
    Outside,
    Boundary
};

enum class PruningCriterion { Boolean, Keeter, Lipschitz };

// RPN sequence storage and processing
template<typename RetT, int d = 3>
class FRepExpression {
public:
    static constexpr int dim = d;
    using FRepPrimitive = Term<RetT, dim>::FRepPrimitive;
    using RPNSeq = std::vector<Term<RetT, dim>>;

    struct PruningStatistics {
        long long prune_bitmask_ns = 0;
        long long prune_bitmask_calls = 0;
        long long prune_indices_ns = 0;
        long long prune_indices_calls = 0;
        long long prune_lipschitz_ns = 0;
        long long prune_lipschitz_calls = 0;
    };

    static PruningStatistics consume_pruning_statistics();

    FRepExpression() = default;

    /**
     * \brief Create FRepExpression from given RPN sequence.
     * \param rpn RPN sequence.
     */
    explicit FRepExpression(RPNSeq&& rpn) : rpn_(std::move(rpn)) {}

    explicit FRepExpression(const RPNSeq& rpn) : rpn_(rpn) {}

    /**
     * \brief Create FRepExpression from given FRep primitive.
     * \param rpn FRep primitive.
     */
    explicit FRepExpression(const FRepPrimitive& frep_primitive)
        : FRepExpression({Term<RetT, dim>(frep_primitive)}) {}

    /**
     * \returns Copy of RPN sequence.
     */
    RPNSeq rpn() const { return rpn_; }

    /**
     * \returns Copy of array of global parents of F-rep nodes.
     */
    std::vector<uint32_t> global_parents() const { return global_parents_; }

    /**
     * \brief Evaluate entire expression at the given point
     * \param xyz 3D point in floating point or interval-based arithmetic
     */
    RetT operator()(const XYZ<RetT, dim>& xyz, const std::vector<uint32_t>& bitmask) const {
        // assert(rpn_.size() == bitmask.size());
        std::stack<RetT> stack;

        for (size_t i = next_bit(bitmask, 0); i < rpn_.size(); i = next_bit(bitmask, i + 1)) {
            const Term<RetT, dim>& term = rpn_[i];
            std::visit(
                [&stack, &xyz, &term]<class TermType>(TermType&& arg) {
                    using TT = std::remove_cvref_t<TermType>;
                    if constexpr (std::is_same_v<TT, FRepPrimitive>) {
                        std::visit(
                            [&stack, &xyz](auto&& frep_prim) { stack.push(frep_prim(xyz)); },
                            std::get<FRepPrimitive>(term.get()));
                    } else if constexpr (requires(RetT op) { arg(op); }) {
                        if (stack.empty()) {
                            throw std::runtime_error("Invalid RPN expression during evaluation");
                        }
                        RetT operand = stack.top();
                        stack.pop();
                        stack.push(arg(operand));
                    } else if constexpr (requires(RetT lhs, RetT rhs) { arg(lhs, rhs); }) {
                        if (stack.size() < 2) {
                            throw std::runtime_error("Invalid RPN expression during evaluation");
                        }
                        RetT right = stack.top();
                        stack.pop();
                        RetT left = stack.top();
                        stack.pop();
                        stack.push(arg(left, right));
                    }
                },
                term.get());
        }

        // assert(stack.size() <= 1);
        if (stack.size() == 0) return RetT{-1};
        return stack.top();
    }

    /**
     * \brief Evaluate entire expression at the given point
     * \param xyz 3D point in floating point or interval-based arithmetic
     */
    RetT eval_optimal(const XYZ<RetT, dim>& xyz, const std::vector<uint32_t>& indices) const {
        // assert(rpn_.size() == bitmask.size());
        // std::stack<RetT> stack;
        // if (indices.size() == 0) return RetT{-1};
        // if (indices.size() == 1) return std::get<Sphere<double, 3>>(std::get<FRepPrimitive>(rpn_[indices[0]].get()))(xyz);
        std::vector<RetT> stack;
        stack.reserve(indices.size());

        for (uint32_t i : indices) {
            const Term<RetT, dim>& term = rpn_[i];
            std::visit(
                [&stack, &xyz, &term]<class TermType>(TermType&& arg) {
                    using TT = std::remove_cvref_t<TermType>;
                    if constexpr (std::is_same_v<TT, FRepPrimitive>) {
                        std::visit(
                            [&stack, &xyz](auto&& frep_prim) { stack.push_back(frep_prim(xyz)); },
                            std::get<FRepPrimitive>(term.get()));
                    } else if constexpr (requires(RetT op) { arg(op); }) {
                        if (stack.size() == 0) {
                            throw std::runtime_error("Invalid RPN expression during evaluation");
                        }
                        RetT operand = stack.back();
                        stack.pop_back();
                        stack.push_back(arg(operand));
                    } else if constexpr (requires(RetT lhs, RetT rhs) { arg(lhs, rhs); }) {
                        if (stack.size() < 2) {
                            throw std::runtime_error("Invalid RPN expression during evaluation");
                        }
                        RetT right = stack.back();
                        stack.pop_back();
                        RetT left = stack.back();
                        stack.pop_back();
                        stack.push_back(arg(left, right));
                    }
                },
                term.get());
        }

        // assert(stack.size() <= 1);
        if (stack.size() == 0) return RetT{-1};
        return stack.back();
    }

    /**
     * \brief Evaluate material at the given point
     * \param xyz 3D point in floating point or interval-based arithmetic
     */
    Material eval_material(
        const XYZ<double, dim>& xyz, const std::vector<uint32_t>& indices) const {
        assert(indices.size() != 0);
        std::stack<std::pair<double, Material>> stack;

        for (uint32_t i : indices) {
            const Term<double, dim>& term = rpn_[i];
            std::visit(
                [&stack, &xyz, &term]<class TermType>(TermType&& arg) {
                    using TT = std::remove_cvref_t<TermType>;
                    if constexpr (std::is_same_v<TT, FRepPrimitive>) {
                        std::visit(
                            [&stack, &xyz](auto&& frep_prim) {
                                stack.push({frep_prim(xyz), frep_prim.material});
                            },
                            std::get<FRepPrimitive>(term.get()));
                    } else if constexpr (requires(double op) { arg(op); }) {
                        if (stack.empty()) {
                            throw std::runtime_error("Invalid RPN expression during evaluation");
                        }
                        std::pair<double, Material> operand = stack.top();
                        stack.pop();
                        stack.push({arg(operand.first), operand.second});
                    } else if constexpr (requires(double lhs, double rhs) { arg(lhs, rhs); }) {
                        if (stack.size() < 2) {
                            throw std::runtime_error("Invalid RPN expression during evaluation");
                        }
                        std::pair<double, Material> right = stack.top();
                        stack.pop();
                        std::pair<double, Material> left = stack.top();
                        stack.pop();
                        // Works only for Union and Intersection operations and max/min
                        // implementation
                        Material material{};
                        if constexpr (std::is_same_v<TT, Union<double>>) {
                            if (left.first > right.first)
                                material = left.second;
                            else
                                material = right.second;
                        } else if constexpr (std::is_same_v<TT, Intersection<double>>) {
                            if (left.first > right.first)
                                material = right.second;
                            else
                                material = left.second;
                        }
                        stack.push({arg(left.first, right.first), material});
                    }
                },
                term.get());
        }

        // assert(stack.size() <= 1);
        // if (stack.size() == 0) return double{-1};
        return stack.top().second;
    }

    /**
     * \brief Prune expression with the given voxel and bitmask
     * \param voxel 3D voxel in interval-based arithmetic
     * \param bitmask Bitmask of RPN sequence
     */
    template<PruningCriterion pruning_criterion>
    requires((pruning_criterion == PruningCriterion::Boolean || pruning_criterion == PruningCriterion::Keeter) && !std::is_same_v<RetT, double>)
    std::vector<uint32_t> prune(
        const XYZ<RetT, dim>& voxel, const std::vector<uint32_t>& bitmask) const {
        if (std::is_arithmetic_v<RetT>) {
            throw std::runtime_error(
                "Invalid return type of F-rep expression for pruning operation");
        }

        ScopedProfilingTimer profiling_guard(pruning_profiler().prune_bitmask);
        // assert(rpn_.size() == bitmask.size());
        std::vector<uint32_t> bitmask_res = bitmask;
        std::vector<RetT> intervals(rpn_.size());
        std::stack<size_t> stack;
        for (size_t i = next_bit(bitmask_res, 0); i < rpn_.size();
             i = next_bit(bitmask_res, i + 1)) {
            const Term<RetT, dim>& term = rpn_[i];
            std::visit(
                [&]<class TermType>(TermType&& arg) {
                    using TT = std::remove_cvref_t<TermType>;
                    if constexpr (std::is_same_v<TT, FRepPrimitive>) {
                        std::visit(
                            [&](auto&& frep_prim) {
                                intervals[i] = frep_prim(voxel);
                                stack.push(i);
                            },
                            std::get<FRepPrimitive>(term.get()));
                    } else if constexpr (requires(RetT op) { arg(op); }) {
                        if (stack.empty()) {
                            // std::cout << "HERE 1" << std::endl;
                            throw std::runtime_error("Invalid RPN expression during pruning");
                        }
                        size_t bit_i = stack.top();
                        stack.pop();
                        RetT operand = intervals[bit_i];
                        intervals[i] = arg(operand);
                        stack.push(i);
                    } else if constexpr (
                        // TODO: Remove code here
                        std::is_same_v<TT, Intersection<RetT>> ||
                        std::is_same_v<TT, Union<RetT>>) {
                        if (stack.size() < 2) {
                            // std::cout << "HERE 2" << std::endl;
                            throw std::runtime_error("Invalid RPN expression during pruning");
                        }
                        size_t right_bit_i = stack.top();
                        stack.pop();
                        size_t left_bit_i = stack.top();
                        stack.pop();
                        RetT right = intervals[right_bit_i];
                        RetT left = intervals[left_bit_i];
                        intervals[i] = arg(left, right);
                        stack.push(i);
                        size_t bit_to_prune, bit_to_leave;
                        bool prune = false;
                        constexpr bool is_union = std::is_same_v<TT, Union<RetT>>;
                        if constexpr (pruning_criterion == PruningCriterion::Boolean) {
                            if (left.lower() > 0 || right.upper() < 0) {
                                bit_to_prune = is_union ? right_bit_i : left_bit_i;
                                bit_to_leave =
                                    (left_bit_i == bit_to_prune) ? right_bit_i : left_bit_i;
                                prune = true;
                            } else if (left.upper() < 0 || right.lower() > 0) {
                                bit_to_prune = is_union ? left_bit_i : right_bit_i;
                                bit_to_leave =
                                    (left_bit_i == bit_to_prune) ? right_bit_i : left_bit_i;
                                prune = true;
                            }
                        } else if constexpr (pruning_criterion == PruningCriterion::Keeter) {
                            if (left.lower() > right.upper()) {
                                bit_to_prune = is_union ? right_bit_i : left_bit_i;
                                bit_to_leave =
                                    (left_bit_i == bit_to_prune) ? right_bit_i : left_bit_i;
                                prune = true;
                            } else if (left.upper() < right.lower()) {
                                bit_to_prune = is_union ? left_bit_i : right_bit_i;
                                bit_to_leave =
                                    (left_bit_i == bit_to_prune) ? right_bit_i : left_bit_i;
                                prune = true;
                            }
                        }

                        if (prune) { // Only for boolean composite FRep tree
                            bitmask_res[i / 32] ^= (1 << (i % 32));
                            stack.pop();
                            stack.push(bit_to_leave);
                            prune_preRPN(bitmask_res, bit_to_prune);
                        }
                    }
                },
                term.get());
        }
        if ((intervals[stack.top()].lower() > 0 || intervals[stack.top()].upper() < 0)) {
            size_t bit_to_prune = stack.top();
            stack.pop();
            prune_preRPN(bitmask_res, bit_to_prune);
        }
        return bitmask_res;
    }

    /**
     * \brief Prune expression with the given voxel and bitmask
     * \param p center of 3D voxel
     * \param R radius of 3D voxel
     * \param bitmask Bitmask of RPN sequence
     */
    std::vector<uint32_t> prune(
        const XYZ<RetT, dim>& p, double R, const std::vector<uint32_t>& bitmask) const requires std::is_same_v<RetT, double> {
        ScopedProfilingTimer profiling_guard(pruning_profiler().prune_bitmask);
        // assert(rpn_.size() == bitmask.size());
        std::vector<uint32_t> bitmask_res = bitmask;
        std::vector<RetT> values(rpn_.size());
        std::stack<size_t> stack;
        for (size_t i = next_bit(bitmask_res, 0); i < rpn_.size();
             i = next_bit(bitmask_res, i + 1)) {
            const Term<RetT, dim>& term = rpn_[i];
            std::visit(
                [&]<class TermType>(TermType&& arg) {
                    using TT = std::remove_cvref_t<TermType>;
                    if constexpr (std::is_same_v<TT, FRepPrimitive>) {
                        std::visit(
                            [&](auto&& frep_prim) {
                                values[i] = frep_prim(p);
                                stack.push(i);
                            },
                            std::get<FRepPrimitive>(term.get()));
                    } else if constexpr (requires(RetT op) { arg(op); }) {
                        if (stack.empty()) {
                            // std::cout << "HERE 1" << std::endl;
                            throw std::runtime_error("Invalid RPN expression during pruning");
                        }
                        size_t bit_i = stack.top();
                        stack.pop();
                        RetT operand = values[bit_i];
                        values[i] = arg(operand);
                        stack.push(i);
                    } else if constexpr (
                        // TODO: Remove code here
                        std::is_same_v<TT, Intersection<RetT>> ||
                        std::is_same_v<TT, Union<RetT>>) {
                        if (stack.size() < 2) {
                            // std::cout << "HERE 2" << std::endl;
                            throw std::runtime_error("Invalid RPN expression during pruning");
                        }
                        size_t right_bit_i = stack.top();
                        stack.pop();
                        size_t left_bit_i = stack.top();
                        stack.pop();
                        RetT right = values[right_bit_i];
                        RetT left = values[left_bit_i];
                        values[i] = arg(left, right);
                        stack.push(i);
                        size_t bit_to_prune, bit_to_leave;
                        bool prune = false;
                        constexpr double k = 0;
                        constexpr bool is_union = std::is_same_v<TT, Union<RetT>>;
                        if (std::abs(right - left) > k + 2 * R) {
                            if (left > right) {
                                bit_to_prune = is_union ? right_bit_i : left_bit_i;
                            } else {
                                bit_to_prune = is_union ? left_bit_i : right_bit_i;
                            }
                            bit_to_leave = (left_bit_i == bit_to_prune) ? right_bit_i : left_bit_i;
                            prune = true;
                        }

                        if (prune) { // Only for boolean composite FRep tree
                            bitmask_res[i / 32] ^= (1 << (i % 32));
                            stack.pop();
                            stack.push(bit_to_leave);
                            prune_preRPN(bitmask_res, bit_to_prune);
                        }
                    }
                },
                term.get());
        }

        constexpr double C = 1;
        if (std::abs(values[stack.top()]) > C * R) {
        // if ((values[stack.top()].lower() > 0 || values[stack.top()].upper() < 0)) {
            size_t bit_to_prune = stack.top();
            stack.pop();
            prune_preRPN(bitmask_res, bit_to_prune);
        }
        return bitmask_res;
    }

    /**
     * \brief Prune expression with the given voxel and array of indices
     * \param voxel 3D voxel in interval-based arithmetic
     * \param bitmask Indices of active elements of RPN sequence
     */
    template<PruningCriterion pruning_criterion>
    requires((pruning_criterion == PruningCriterion::Boolean || pruning_criterion == PruningCriterion::Keeter) && !std::is_same_v<RetT, double>)
    std::vector<uint32_t> prune_indices(
        const XYZ<RetT, dim>& voxel, const std::vector<uint32_t>& indices) const {
        if (std::is_arithmetic_v<RetT>) {
            throw std::runtime_error(
                "Invalid return type of F-rep expression for pruning operation");
        }
        ScopedProfilingTimer profiling_guard(pruning_profiler().prune_indices);
        constexpr bool is_new_method = true;
        std::vector<uint32_t> bitmask;
        std::vector<uint32_t> pruned_indices;
        if constexpr (!is_new_method) {
            bitmask = indices_to_bitmask(indices);
            bitmask = prune(voxel, bitmask);
            pruned_indices.reserve(count(bitmask));
            for (size_t i = next_bit(bitmask, 0); i < rpn_.size(); i = next_bit(bitmask, i + 1)) {
                pruned_indices.push_back(static_cast<uint32_t>(i));
            }
        } else {
            // --------------------------------------New method--------------------------------- //
            bitmask = std::vector<uint32_t>(indices.size() / 32 + 1, 0xFFFFFFFF);

            std::vector<RetT> intervals(indices.size());
            std::stack<size_t> stack;
            for (size_t i = next_bit(bitmask, 0); i < indices.size();
                 i = next_bit(bitmask, i + 1)) {
                const Term<RetT, dim>& term = rpn_[indices[i]];
                std::visit(
                    [&]<class TermType>(TermType&& arg) {
                        using TT = std::remove_cvref_t<TermType>;
                        if constexpr (std::is_same_v<TT, FRepPrimitive>) {
                            std::visit(
                                [&](auto&& frep_prim) {
                                    intervals[i] = frep_prim(voxel);
                                    stack.push(i);
                                },
                                std::get<FRepPrimitive>(term.get()));
                        } else if constexpr (requires(RetT op) { arg(op); }) {
                            if (stack.empty()) {
                                std::cout << "HERE 1" << std::endl;
                                throw std::runtime_error("Invalid RPN expression during pruning");
                            }
                            size_t bit_i = stack.top();
                            stack.pop();
                            RetT operand = intervals[bit_i];
                            intervals[i] = arg(operand);
                            stack.push(i);
                        } else if constexpr (
                            // TODO: Remove code here
                            std::is_same_v<TT, Intersection<RetT>> ||
                            std::is_same_v<TT, Union<RetT>>) {
                            if (stack.size() < 2) {
                                std::cout << "HERE 2" << std::endl;
                                throw std::runtime_error("Invalid RPN expression during pruning");
                            }
                            size_t right_bit_i = stack.top();
                            stack.pop();
                            size_t left_bit_i = stack.top();
                            stack.pop();
                            RetT right = intervals[right_bit_i];
                            RetT left = intervals[left_bit_i];
                            intervals[i] = arg(left, right);
                            State left_state = (left.lower() > 0) ? State::Inside : ((left.upper() < 0) ? State::Outside : State::Boundary);
                            State right_state = (right.lower() > 0) ? State::Inside : ((right.upper() < 0) ? State::Outside : State::Boundary);
                            stack.push(i);
                            size_t bit_to_prune, bit_to_leave;
                            bool prune = false;
                            constexpr bool is_union = std::is_same_v<TT, Union<RetT>>;
                            if constexpr (pruning_criterion == PruningCriterion::Boolean) {
                                if (left_state == State::Inside || right_state == State::Outside) {
                                    bit_to_prune = is_union ? right_bit_i : left_bit_i;
                                    bit_to_leave =
                                        (left_bit_i == bit_to_prune) ? right_bit_i : left_bit_i;
                                    prune = true;
                                } else if (left_state == State::Outside || right_state == State::Inside) {
                                    bit_to_prune = is_union ? left_bit_i : right_bit_i;
                                    bit_to_leave =
                                        (left_bit_i == bit_to_prune) ? right_bit_i : left_bit_i;
                                    prune = true;
                                }
                            } else if constexpr (pruning_criterion == PruningCriterion::Keeter) {
                                if (left.lower() > right.upper()) {
                                    bit_to_prune = is_union ? right_bit_i : left_bit_i;
                                    bit_to_leave =
                                        (left_bit_i == bit_to_prune) ? right_bit_i : left_bit_i;
                                    prune = true;
                                } else if (left.upper() < right.lower()) {
                                    bit_to_prune = is_union ? left_bit_i : right_bit_i;
                                    bit_to_leave =
                                        (left_bit_i == bit_to_prune) ? right_bit_i : left_bit_i;
                                    prune = true;
                                }
                            }

                            if (prune) { // Only for boolean composite FRep tree
                                bitmask[i / 32] ^= (1 << (i % 32));
                                stack.pop();
                                stack.push(bit_to_leave);
                                // intervals[bit_to_leave] = intervals[i];
                                // std::cout << (intervals[i].radius() / intervals[bit_to_leave].radius()) << std::endl;
                                prune_preRPN_indices(bitmask, indices, bit_to_prune);
                            }
                        }
                    },
                    term.get());
            }
            if ((intervals[stack.top()].lower() > 0 || intervals[stack.top()].upper() < 0)) {
                size_t bit_to_prune = stack.top();
                stack.pop();
                prune_preRPN_indices(bitmask, indices, bit_to_prune);
            }
            pruned_indices.reserve(count_in_indices(bitmask, indices));
            for (size_t i = next_bit(bitmask, 0); i < indices.size();
                 i = next_bit(bitmask, i + 1)) {
                pruned_indices.push_back(static_cast<uint32_t>(indices[i]));
            }
        }

        return pruned_indices;
    }

    /**
     * \brief Prune expression with the given voxel and bitmask
     * \param p center of 3D voxel
     * \param R radius of 3D voxel
     * \param bitmask Bitmask of RPN sequence
     */
    std::vector<uint32_t> prune_indices(
        const XYZ<RetT, dim>& p, double R, const std::vector<uint32_t>& indices) const requires std::is_same_v<RetT, double> {
        ScopedProfilingTimer profiling_guard(pruning_profiler().prune_indices);
        constexpr bool is_new_method = true;
        std::vector<uint32_t> bitmask;
        std::vector<uint32_t> pruned_indices;
        if constexpr (!is_new_method) {
            bitmask = indices_to_bitmask(indices);
            bitmask = prune(p, R, bitmask);
            pruned_indices.reserve(count(bitmask));
            for (size_t i = next_bit(bitmask, 0); i < rpn_.size(); i = next_bit(bitmask, i + 1)) {
                pruned_indices.push_back(static_cast<uint32_t>(i));
            }
        } else {
            // --------------------------------------New method--------------------------------- //
            bitmask = std::vector<uint32_t>(indices.size() / 32 + 1, 0xFFFFFFFF);

            std::vector<RetT> values(indices.size());
            std::stack<size_t> stack;
            for (size_t i = next_bit(bitmask, 0); i < indices.size();
                 i = next_bit(bitmask, i + 1)) {
                const Term<RetT, dim>& term = rpn_[indices[i]];
                std::visit(
                    [&]<class TermType>(TermType&& arg) {
                        using TT = std::remove_cvref_t<TermType>;
                        if constexpr (std::is_same_v<TT, FRepPrimitive>) {
                            std::visit(
                                [&](auto&& frep_prim) {
                                    values[i] = frep_prim(p);
                                    stack.push(i);
                                },
                                std::get<FRepPrimitive>(term.get()));
                        } else if constexpr (requires(RetT op) { arg(op); }) {
                            if (stack.empty()) {
                                std::cout << "HERE 1" << std::endl;
                                throw std::runtime_error("Invalid RPN expression during pruning");
                            }
                            size_t bit_i = stack.top();
                            stack.pop();
                            RetT operand = values[bit_i];
                            values[i] = arg(operand);
                            stack.push(i);
                        } else if constexpr (
                            // TODO: Remove code here
                            std::is_same_v<TT, Intersection<RetT>> ||
                            std::is_same_v<TT, Union<RetT>>) {
                            if (stack.size() < 2) {
                                std::cout << "HERE 2" << std::endl;
                                throw std::runtime_error("Invalid RPN expression during pruning");
                            }
                            size_t right_bit_i = stack.top();
                            stack.pop();
                            size_t left_bit_i = stack.top();
                            stack.pop();
                            RetT right = values[right_bit_i];
                            RetT left = values[left_bit_i];
                            values[i] = arg(left, right);
                            stack.push(i);
                            size_t bit_to_prune, bit_to_leave;
                            bool prune = false;
                            constexpr double k = 0;
                            constexpr bool is_union = std::is_same_v<TT, Union<RetT>>;
                            if (std::abs(right - left) > k + 2 * R) {
                                if (left > right) {
                                    bit_to_prune = is_union ? right_bit_i : left_bit_i;
                                } else {
                                    bit_to_prune = is_union ? left_bit_i : right_bit_i;
                                }
                                bit_to_leave = (left_bit_i == bit_to_prune) ? right_bit_i : left_bit_i;
                                prune = true;
                            }
                            if (prune) { // Only for boolean composite FRep tree
                                bitmask[i / 32] ^= (1 << (i % 32));
                                stack.pop();
                                stack.push(bit_to_leave);
                                prune_preRPN_indices(bitmask, indices, bit_to_prune);
                            }
                        }
                    },
                    term.get());
            }
            constexpr double C = 1;
            if (std::abs(values[stack.top()]) > C * R) {
                size_t bit_to_prune = stack.top();
                stack.pop();
                prune_preRPN_indices(bitmask, indices, bit_to_prune);
            }
            pruned_indices.reserve(count_in_indices(bitmask, indices));
            for (size_t i = next_bit(bitmask, 0); i < indices.size();
                 i = next_bit(bitmask, i + 1)) {
                pruned_indices.push_back(static_cast<uint32_t>(indices[i]));
            }
        }

        return pruned_indices;
    }

    /**
     * \brief Prune expression with the given voxel and array of indices using Keeter pruning
     * algorithm from Keeter, 2020. Basis is Lipschitz pruning algorithm. 
     * \param voxel 3D voxel in interval-based arithmetic
     * \param bitmask Indices of active elements of RPN sequence
     */
    // void prune_Keeter(
    //     const XYZ<RetT, dim>& voxel, std::vector<uint32_t>& indices,
    //     std::vector<uint32_t>& parents, double& far_field_value) const {
    //     ScopedProfilingTimer profiling_guard(pruning_profiler().prune_lipschitz);
    //     // if (std::is_arithmetic_v<RetT>) {
    //     //     throw std::runtime_error(
    //     //         "Invalid return type of F-rep expression for pruning operation");
    //     // }
    //     // --------------------------------------New method--------------------------------- //
    //     enum class LocalState { Active, Inactive, Skipped };

    //     struct StackEl {
    //         RetT interval;
    //         size_t i;
    //     };

    //     // const XYZ<double, dim> vr = voxel.unaryExpr(
    //     //     [](const arithmetic::SimpleIF& axis_interval) { return axis_interval.radius(); });

    //     // const double R = sqrt(std::inner_product(vr.begin(), vr.end(), vr.begin(), 0.));
    //     // std::cout << "vr:" << vr << std::endl;
    //     // if (R > 0.1) std::cout << R << ",";
    //     // Traversal #1 (ComputeLocalState)
    //     std::vector<LocalState> local_states(indices.size());
    //     std::vector<uint32_t> parents_est = parents;
    //     std::stack<StackEl> stack;

    //     if (parents.back() >= indices.size()) {
    //         std::cout << "HERE ERROR" << std::endl;
    //         throw std::runtime_error("Bad situation");
    //     }
    //     for (size_t i = 0; i < indices.size(); i++) {
    //         const Term<RetT, dim>& term = rpn_[indices[i]];
    //         std::visit(
    //             [&]<class TermType>(TermType&& arg) {
    //                 using TT = std::remove_cvref_t<TermType>;
    //                 if constexpr (std::is_same_v<TT, FRepPrimitive>) {
    //                     std::visit(
    //                         [&](auto&& frep_prim) {
    //                             local_states[i] = LocalState::Active;
    //                             stack.push(StackEl{frep_prim(voxel), i});
    //                         },
    //                         std::get<FRepPrimitive>(term.get()));
    //                 } else if constexpr (requires(RetT op) { arg(op); }) {
    //                     if (stack.empty()) {
    //                         std::cout << "HERE 1" << std::endl;
    //                         throw std::runtime_error("Invalid RPN expression during pruning");
    //                     }
    //                     StackEl stack_el = stack.top();
    //                     stack.pop();
    //                     local_states[i] = LocalState::Active;
    //                     stack.push(StackEl{arg(stack_el.interval), i});
    //                 } else if constexpr (
    //                     // TODO: Remove code here
    //                     std::is_same_v<TT, Intersection<RetT>> ||
    //                     std::is_same_v<TT, Union<RetT>>) {
    //                     if (stack.size() < 2) {
    //                         std::cout << "HERE 2 " << i << " " << indices[i] << std::endl;
    //                         throw std::runtime_error("Invalid RPN expression during pruning");
    //                     }
    //                     StackEl right_el = stack.top();
    //                     stack.pop();
    //                     StackEl left_el = stack.top();
    //                     stack.pop();
    //                     constexpr double k = 0;
    //                     constexpr bool is_union = std::is_same_v<TT, Union<RetT>>;
    //                     // std::cout << is_union << std::endl;
    //                     if (left_el.interval.lower() > right_el.interval.upper()) {
    //                         if (is_union)
    //                             local_states[right_el.i] = LocalState::Inactive;
    //                         else
    //                             local_states[left_el.i] = LocalState::Inactive;
    //                         local_states[i] = LocalState::Skipped;
    //                     } else if (left_el.interval.upper() < right_el.interval.lower()) {
    //                         if (is_union)
    //                             local_states[left_el.i] = LocalState::Inactive;
    //                         else
    //                             local_states[right_el.i] = LocalState::Inactive;
    //                         local_states[i] = LocalState::Skipped;
    //                     } else {
    //                         local_states[i] = LocalState::Active;
    //                     }
    //                     stack.push(StackEl{arg(left_el.interval, right_el.interval), i});
    //                 }
    //             },
    //             term.get());
    //     }

    //     // std::cout << "Local states" << std::endl;
    //     // for (int i = 0; i < local_states.size(); ++i) {
    //     //     std::cout << static_cast<int>(local_states[i]) << "(" << indices[i] << "),";
    //     // }
    //     // std::cout << std::endl;

    //     // Far-field culling
    //     // constexpr double C = 2;
    //     const RetT interval = stack.top().interval;
    //     // std::cout << interval.lower() << " " << interval.upper() << std::endl;
    //     // if (std::abs(dist) > C * R) {
    //     if (interval.lower() > 0 || interval.upper() < 0) {
    //         far_field_value = interval.lower() > 0 ? interval.lower() : interval.upper();
    //         indices.clear();
    //         // std::cout << indices.size() << std::endl;
    //         parents.clear();
    //         return;
    //     }

    //     // Traversal #2 (ComputeGlobalState)
    //     std::vector<uint32_t> global_states =
    //         std::vector<uint32_t>(indices.size() / 32 + 1, 0xFFFFFFFF);
    //     std::vector<bool> inactive_ancestors(indices.size(), false);
    //     std::vector<uint32_t> pruned_indices;
    //     // std::vector<uint32_t> new_local_indices;
    //     size_t num_active_global = 0;
    //     for (int i = static_cast<int>(indices.size() - 1); i >= 0; i--) {
    //         // std::cout << "1 " << i << " " << parents_est[i] << std::endl;
    //         bool is_active_global = true;
    //         // const Term<double, dim>& term = rpn_[indices[i]];
    //         if (local_states[static_cast<size_t>(i)] == LocalState::Inactive) {
    //             global_states[static_cast<size_t>(i) / 32] ^= (1 << (i % 32));
    //             // std::cout << "2 " << i << " " << parents_est[i] << std::endl;
    //             is_active_global = false;
    //             inactive_ancestors[static_cast<size_t>(i)] = true;
    //         } else {
    //             // std::cout << "3 " << i << " " << parents_est[i] << std::endl;
    //             inactive_ancestors[static_cast<size_t>(i)] = inactive_ancestors[parents_est[static_cast<size_t>(i)]];
    //             if (!(local_states[static_cast<size_t>(i)] == LocalState::Active && !inactive_ancestors[static_cast<size_t>(i)])) {
    //                 global_states[static_cast<size_t>(i) / 32] ^= (1 << (i % 32));
    //                 // std::cout << "4 " << i << " " << parents_est[i] << std::endl;
    //                 is_active_global = false;
    //             } else {
    //                 // More optimal method
    //                 // new_local_indices.push_back(i);
    //             }
    //             if (local_states[parents_est[static_cast<size_t>(i)]] == LocalState::Skipped) {
    //                 // std::cout << "5 " << i << " " << parents_est[i] << std::endl;
    //                 parents_est[static_cast<size_t>(i)] = parents_est[parents_est[static_cast<size_t>(i)]];
    //             }
    //             if (is_active_global) ++num_active_global;
    //         }
    //     }

    //     // std::cout << "HERE Lipschitz Pruning 2" << std::endl;
    //     std::vector<uint32_t> parents_map(parents.size());
    //     // std::vector<uint32_t> indices_from_global_states;

    //     // indices_from_global_states.reserve(num_active_global);
    //     // pruned_indices.reserve(count_in_indices(global_states, indices));
    //     pruned_indices.reserve(num_active_global);
    //     for (size_t i = next_bit(global_states, 0); i < indices.size();
    //          i = next_bit(global_states, i + 1)) {
    //         // for (int i = new_local_indices.size() - 1; i >= 0; i--) {
    //         pruned_indices.push_back(static_cast<uint32_t>(indices[i]));
    //         // pruned_indices.push_back(static_cast<uint32_t>(indices[new_local_indices[i]]));
    //         // indices_from_global_states.push_back(static_cast<uint32_t>(i));
    //         // parents_map[parents_est[i]] = std::min(pruned_indices.size(), indices.size() - 1);
    //         parents_map[parents_est[i]] = static_cast<uint32_t>(std::min(pruned_indices.size(), num_active_global - 1));
    //         // parents_map[parents_est[new_local_indices[i]]] = std::min(pruned_indices.size(),
    //         // num_active_global - 1);
    //     }
    //     // Create new array of parents local to pruned_indices
    //     std::vector<uint32_t> parents_res;
    //     parents_res.reserve(num_active_global);
    //     for (size_t i = next_bit(global_states, 0); i < indices.size();
    //          i = next_bit(global_states, i + 1)) {
    //         if (parents_est[i] >= parents_map.size()) {
    //             std::cout << "HERE ERROR 2" << std::endl;
    //             throw std::runtime_error("Bad situation");
    //         }
    //         // for (int i = new_local_indices.size() - 1; i >= 0; i--) {
    //         parents_res.push_back(parents_map[parents_est[i]]);
    //         // parents_res.push_back(parents_map[parents_est[new_local_indices[i]]]);
    //     }
    //     indices.swap(pruned_indices);
    //     parents.swap(parents_res);
    // }

    /**
     * \brief Prune expression with the given voxel and array of indices using Lipschitz pruning
     * algorithm from Barbier, 2025
     * \param voxel 3D voxel in interval-based arithmetic
     * \param bitmask Indices of active elements of RPN sequence
     */
    // void prune_Lipschitz(
    //     const XYZ<arithmetic::SimpleIF, dim>& voxel, std::vector<uint32_t>& indices,
    //     std::vector<uint32_t>& parents, double& far_field_value) const {
    //     ScopedProfilingTimer profiling_guard(pruning_profiler().prune_lipschitz);
    //     // if (std::is_arithmetic_v<RetT>) {
    //     //     throw std::runtime_error(
    //     //         "Invalid return type of F-rep expression for pruning operation");
    //     // }
    //     // --------------------------------------New method--------------------------------- //
    //     enum class LocalState { Active, Inactive, Skipped };

    //     struct StackEl {
    //         double dist;
    //         size_t i;
    //     };

    //     const XYZ<double, dim> p = voxel.unaryExpr([](const arithmetic::SimpleIF& axis_interval) {
    //         return axis_interval.lower() + axis_interval.radius();
    //     });

    //     const XYZ<double, dim> vr = voxel.unaryExpr(
    //         [](const arithmetic::SimpleIF& axis_interval) { return axis_interval.radius(); });

    //     const double R = sqrt(std::inner_product(vr.begin(), vr.end(), vr.begin(), 0.));
    //     // std::cout << "vr:" << vr << std::endl;
    //     // if (R > 0.1) std::cout << R << ",";
    //     // Traversal #1 (ComputeLocalState)
    //     std::vector<LocalState> local_states(indices.size());
    //     std::vector<uint32_t> parents_est = parents;
    //     std::stack<StackEl> stack;

    //     // std::cout << "HERE Lipschitz Pruning " << parents_est.size() << " " << indices.size() <<
    //     // " "
    //     //           << local_states.size() << "; R = " << R << std::endl;
    //     // std::cout << (local_states[505] == LocalState::Active) << std::endl;
    //     // std::cout << "Indices" << std::endl;
    //     // for (auto index : indices) {
    //     //     std::cout << index << " ";
    //     // }
    //     // std::cout << std::endl;

    //     // std::cout << "RPN from indices" << std::endl;
    //     // for (auto index : indices) {
    //     //     // std::cout << rpn_[index] << ",";
    //     //     std::cout << rpn_[index] << "(" << index << "),";
    //     // }
    //     // std::cout << std::endl;

    //     // std::cout << "Parents" << std::endl;
    //     // for (auto parent : parents_est) {
    //     //     std::cout << parent << " ";
    //     // }
    //     // std::cout << std::endl;

    //     if (parents.back() >= indices.size()) {
    //         std::cout << "HERE ERROR" << std::endl;
    //         throw std::runtime_error("Bad situation");
    //     }
    //     for (size_t i = 0; i < indices.size(); i++) {
    //         const Term<double, dim>& term = rpn_[indices[i]];
    //         std::visit(
    //             [&]<class TermType>(TermType&& arg) {
    //                 using TT = std::remove_cvref_t<TermType>;
    //                 if constexpr (std::is_same_v<TT, FRepPrimitive>) {
    //                     std::visit(
    //                         [&](auto&& frep_prim) {
    //                             local_states[i] = LocalState::Active;
    //                             stack.push(StackEl{frep_prim(p), i});
    //                         },
    //                         std::get<FRepPrimitive>(term.get()));
    //                 } else if constexpr (requires(RetT op) { arg(op); }) {
    //                     if (stack.empty()) {
    //                         std::cout << "HERE 1" << std::endl;
    //                         throw std::runtime_error("Invalid RPN expression during pruning");
    //                     }
    //                     StackEl stack_el = stack.top();
    //                     stack.pop();
    //                     local_states[i] = LocalState::Active;
    //                     stack.push(StackEl{arg(stack_el.dist), i});
    //                 } else if constexpr (
    //                     // TODO: Remove code here
    //                     std::is_same_v<TT, Intersection<RetT>> ||
    //                     std::is_same_v<TT, Union<RetT>>) {
    //                     if (stack.size() < 2) {
    //                         std::cout << "HERE 2 " << i << " " << indices[i] << std::endl;
    //                         throw std::runtime_error("Invalid RPN expression during pruning");
    //                     }
    //                     StackEl right_el = stack.top();
    //                     stack.pop();
    //                     StackEl left_el = stack.top();
    //                     stack.pop();
    //                     constexpr double k = 0;
    //                     if (std::abs(right_el.dist - left_el.dist) > k + 2 * R) {
    //                         constexpr bool is_union = std::is_same_v<TT, Union<double>>;
    //                         // std::cout << is_union << std::endl;
    //                         if (left_el.dist > right_el.dist) {
    //                             if (is_union)
    //                                 local_states[right_el.i] = LocalState::Inactive;
    //                             else
    //                                 local_states[left_el.i] = LocalState::Inactive;
    //                             // local_states[left_el.i] =
    //                             //     is_union ? LocalState::Active : LocalState::Inactive;
    //                             // local_states[right_el.i] =
    //                             //     is_union ? LocalState::Inactive : LocalState::Active;
    //                         } else {
    //                             if (is_union)
    //                                 local_states[left_el.i] = LocalState::Inactive;
    //                             else
    //                                 local_states[right_el.i] = LocalState::Inactive;
    //                             // local_states[left_el.i] =
    //                             //     is_union ? LocalState::Inactive : LocalState::Active;
    //                             // local_states[right_el.i] =
    //                             //     is_union ? LocalState::Active : LocalState::Inactive;
    //                         }
    //                         local_states[i] = LocalState::Skipped;
    //                     } else {
    //                         local_states[i] = LocalState::Active;
    //                     }
    //                     stack.push(StackEl{arg(left_el.dist, right_el.dist), i});
    //                 }
    //             },
    //             term.get());
    //     }

    //     // std::cout << "Local states" << std::endl;
    //     // for (int i = 0; i < local_states.size(); ++i) {
    //     //     std::cout << static_cast<int>(local_states[i]) << "(" << indices[i] << "),";
    //     // }
    //     // std::cout << std::endl;

    //     // Far-field culling
    //     constexpr double C = 1;
    //     const double dist = stack.top().dist;
    //     if (std::abs(dist) > C * R) {
    //         far_field_value = dist > 0 ? std::abs(dist) - R : R - std::abs(dist);
    //         indices.clear();
    //         parents.clear();
    //         return;
    //     }

    //     // Traversal #2 (ComputeGlobalState)
    //     std::vector<uint32_t> global_states =
    //         std::vector<uint32_t>(indices.size() / 32 + 1, 0xFFFFFFFF);
    //     std::vector<bool> inactive_ancestors(indices.size(), false);
    //     std::vector<uint32_t> pruned_indices;
    //     // std::vector<uint32_t> new_local_indices;
    //     size_t num_active_global = 0;
    //     for (int i = static_cast<int>(indices.size() - 1); i >= 0; i--) {
    //         // std::cout << "1 " << i << " " << parents_est[i] << std::endl;
    //         bool is_active_global = true;
    //         // const Term<double, dim>& term = rpn_[indices[i]];
    //         if (local_states[static_cast<size_t>(i)] == LocalState::Inactive) {
    //             global_states[static_cast<size_t>(i) / 32] ^= (1 << (i % 32));
    //             // std::cout << "2 " << i << " " << parents_est[i] << std::endl;
    //             is_active_global = false;
    //             inactive_ancestors[static_cast<size_t>(i)] = true;
    //         } else {
    //             // std::cout << "3 " << i << " " << parents_est[i] << std::endl;
    //             inactive_ancestors[static_cast<size_t>(i)] = inactive_ancestors[parents_est[static_cast<size_t>(i)]];
    //             if (!(local_states[static_cast<size_t>(i)] == LocalState::Active && !inactive_ancestors[static_cast<size_t>(i)])) {
    //                 global_states[static_cast<size_t>(i) / 32] ^= (1 << (i % 32));
    //                 // std::cout << "4 " << i << " " << parents_est[i] << std::endl;
    //                 is_active_global = false;
    //             } else {
    //                 // More optimal method
    //                 // new_local_indices.push_back(i);
    //             }
    //             if (local_states[parents_est[static_cast<size_t>(i)]] == LocalState::Skipped) {
    //                 // std::cout << "5 " << i << " " << parents_est[i] << std::endl;
    //                 parents_est[static_cast<size_t>(i)] = parents_est[parents_est[static_cast<size_t>(i)]];
    //             }
    //             if (is_active_global) ++num_active_global;
    //         }
    //     }

    //     // std::cout << "HERE Lipschitz Pruning 2" << std::endl;
    //     std::vector<uint32_t> parents_map(parents.size());
    //     // std::vector<uint32_t> indices_from_global_states;

    //     // indices_from_global_states.reserve(num_active_global);
    //     // pruned_indices.reserve(count_in_indices(global_states, indices));
    //     pruned_indices.reserve(num_active_global);
    //     for (size_t i = next_bit(global_states, 0); i < indices.size();
    //          i = next_bit(global_states, i + 1)) {
    //         // for (int i = new_local_indices.size() - 1; i >= 0; i--) {
    //         pruned_indices.push_back(static_cast<uint32_t>(indices[i]));
    //         // pruned_indices.push_back(static_cast<uint32_t>(indices[new_local_indices[i]]));
    //         // indices_from_global_states.push_back(static_cast<uint32_t>(i));
    //         // parents_map[parents_est[i]] = std::min(pruned_indices.size(), indices.size() - 1);
    //         parents_map[parents_est[i]] = static_cast<uint32_t>(std::min(pruned_indices.size(), num_active_global - 1));
    //         // parents_map[parents_est[new_local_indices[i]]] = std::min(pruned_indices.size(),
    //         // num_active_global - 1);
    //     }

    //     // std::vector<uint32_t> indices_from_global_states;
    //     // indices_from_global_states.reserve(num_active_global);
    //     // for (size_t i = next_bit(global_states, 0); i < indices.size();
    //     //      i = next_bit(global_states, i + 1)) {
    //     //     pruned_indices.push_back(static_cast<uint32_t>(indices[i]));
    //     //     indices_from_global_states.push_back(static_cast<uint32_t>(i));
    //     //     parents_map[parents_est[i]] = std::min(pruned_indices.size(), num_active_global - 1);
    //     // }

    //     // Check the equality of two arrays

    //     // if (num_active_global != new_local_indices.size()) std::cout << "ERROR " <<
    //     // num_active_global << " " << new_local_indices.size() << std::endl;

    //     // for (size_t i = 0; i < num_active_global; ++i) {
    //     //     if (indices_from_global_states[i] != new_local_indices[new_local_indices.size() - 1 -
    //     //     i]) std::cout << "ERROR not equal elem " << indices_from_global_states[i] << " " <<
    //     //     new_local_indices[i] << std::endl;
    //     // }

    //     // Create new array of parents local to pruned_indices
    //     std::vector<uint32_t> parents_res;
    //     parents_res.reserve(num_active_global);
    //     for (size_t i = next_bit(global_states, 0); i < indices.size();
    //          i = next_bit(global_states, i + 1)) {
    //         // for (int i = new_local_indices.size() - 1; i >= 0; i--) {
    //         parents_res.push_back(parents_map[parents_est[i]]);
    //         // parents_res.push_back(parents_map[parents_est[new_local_indices[i]]]);
    //     }

    //     // std::cout << "New local indices" << std::endl;
    //     // for (auto index : new_local_indices) {
    //     //     std::cout << index << " ";
    //     // }
    //     // std::cout << std::endl;

    //     // std::cout << "Pruned indices" << std::endl;
    //     // for (auto index : pruned_indices) {
    //     //     std::cout << index << " ";
    //     // }
    //     // std::cout << std::endl;

    //     // std::cout << "Parents Res" << std::endl;
    //     // for (auto parent : parents_res) {
    //     //     std::cout << parent << " ";
    //     // }
    //     // std::cout << std::endl;

    //     // for (auto parent : parents_est) {
    //     //     std::cout << parent << " ";
    //     // }
    //     // std::cout << std::endl;

    //     // std::cout << num_active_global << std::endl;

    //     indices.swap(pruned_indices);
    //     parents.swap(parents_res);
    // }

    /**
     * \brief Count number of active ('1') bits in bitmask
     * \param bitmask Bitmask of RPN sequence
     */
    size_t count(const std::vector<uint32_t>& bitmask) const {
        size_t number = 0;
        for (size_t i = next_bit(bitmask, 0); i < rpn_.size(); i = next_bit(bitmask, i + 1)) {
            ++number;
        }
        return number;
    }

    /**
     * \brief Count number of active ('1') bits in bitmask for indices array
     * \param bitmask Bitmask of array of indices
     */
    size_t count_in_indices(
        const std::vector<uint32_t>& bitmask, const std::vector<uint32_t>& indices) const {
        size_t number = 0;
        for (size_t i = next_bit(bitmask, 0); i < indices.size(); i = next_bit(bitmask, i + 1)) {
            ++number;
        }
        return number;
    }

    /**
     * \returns Full bitmask of RPN sequence
     */
    std::vector<uint32_t> full_bitmask() const {
        return std::vector<uint32_t>(rpn_.size() / 32 + 1, 0xFFFFFFFF);
    }

    std::vector<uint32_t> full_indices() const {
        std::vector<uint32_t> indices(rpn_.size());
        std::iota(indices.begin(), indices.end(), 0);
        return indices;
    }

    // Use, when F-rep scene is built and you need to generate vector of global parents for each
    // node
    void generate_global_parents() {
        global_parents_.reserve(rpn_.size());
        for (uint32_t i = 0; i < rpn_.size(); i++) {
            global_parents_.push_back(i + rpn_[i].get_parent_i());
            // std::cout << global_parents_[i] << " ";
        }
        // std::cout << std::endl;
    }

private:
    struct ProfilingCounters {
        std::atomic<long long> total_ns{0};
        std::atomic<long long> total_calls{0};

        void reset() {
            total_ns.store(0, std::memory_order_relaxed);
            total_calls.store(0, std::memory_order_relaxed);
        }
    };

    struct PruningProfiler {
        ProfilingCounters prune_bitmask;
        ProfilingCounters prune_indices;
        ProfilingCounters prune_lipschitz;
    };

    class ScopedProfilingTimer {
    public:
        explicit ScopedProfilingTimer(ProfilingCounters& counters)
            : counters_(&counters), start_(std::chrono::steady_clock::now()) {}

        ScopedProfilingTimer(const ScopedProfilingTimer&) = delete;
        ScopedProfilingTimer& operator=(const ScopedProfilingTimer&) = delete;

        ~ScopedProfilingTimer() {
            if (counters_ == nullptr) return;
            const auto end = std::chrono::steady_clock::now();
            const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - start_)
                                    .count();
            counters_->total_ns.fetch_add(elapsed, std::memory_order_relaxed);
            counters_->total_calls.fetch_add(1, std::memory_order_relaxed);
        }

    private:
        ProfilingCounters* counters_;
        std::chrono::steady_clock::time_point start_;
    };

    static PruningProfiler& pruning_profiler() {
        static PruningProfiler profiler;
        return profiler;
    }

    RPNSeq rpn_;
    // Used only for Lipcshitz pruning algorithm
    std::vector<uint32_t> global_parents_;

    std::vector<uint32_t> indices_to_bitmask(const std::vector<uint32_t>& indices) const {
        std::vector<uint32_t> bitmask(rpn_.size() / 32 + 1, 0);
        for (uint32_t index : indices) {
            if (index >= rpn_.size()) {
                throw std::out_of_range("Index out of bounds for FRepExpression bitmask");
            }
            bitmask[index / 32] |= (1U << (index % 32));
        }
        return bitmask;
    }

    void prune_preRPN(std::vector<uint32_t>& bitmask, size_t bit_i) const {
        size_t pruned_num = 1;
        while (pruned_num > 0) {
            const Term<RetT, dim>& term = rpn_[bit_i];
            std::visit(
                [&term, &pruned_num]<class TermType>(TermType&&) {
                    using TT = std::remove_cvref_t<TermType>;
                    if constexpr (std::is_same_v<TT, FRepPrimitive>) {
                        std::visit(
                            [&pruned_num]<class FRepType>(FRepType&&) {
                                using FT = std::remove_cvref_t<FRepType>;
                                pruned_num += FT::arity;
                            },
                            std::get<FRepPrimitive>(term.get()));
                    } else {
                        pruned_num += TT::arity;
                    }
                },
                term.get());
            bitmask[bit_i / 32] ^= (1 << (bit_i % 32));
            --pruned_num;
            // if (pruned_num == 0) break;
            int prev_bit_ = prev_bit(bitmask, bit_i);
            if (prev_bit_ != -1) {
                bit_i = static_cast<size_t>(prev_bit_);
            } else if (pruned_num != 0) {
                throw std::domain_error("Wrong pruning algorithm");
            }
        }
    }

    void prune_preRPN_indices(
        std::vector<uint32_t>& bitmask, const std::vector<uint32_t>& indices, size_t bit_i) const {
        size_t pruned_num = 1;
        while (pruned_num > 0) {
            const Term<RetT, dim>& term = rpn_[indices[bit_i]];
            std::visit(
                [&term, &pruned_num]<class TermType>(TermType&&) {
                    using TT = std::remove_cvref_t<TermType>;
                    if constexpr (std::is_same_v<TT, FRepPrimitive>) {
                        std::visit(
                            [&pruned_num]<class FRepType>(FRepType&&) {
                                using FT = std::remove_cvref_t<FRepType>;
                                pruned_num += FT::arity;
                            },
                            std::get<FRepPrimitive>(term.get()));
                    } else {
                        pruned_num += TT::arity;
                    }
                },
                term.get());
            bitmask[bit_i / 32] ^= (1 << (bit_i % 32));
            --pruned_num;
            // if (pruned_num == 0) break;
            int prev_bit_ = prev_bit(bitmask, bit_i);
            if (prev_bit_ != -1) {
                bit_i = static_cast<size_t>(prev_bit_);
            } else if (pruned_num != 0) {
                throw std::domain_error("Wrong pruning algorithm");
            }
        }
    }
};

template<typename RetT, int dim>
std::ostream& operator<<(std::ostream& os, const FRepExpression<RetT, dim>& rpn) {
    typename FRepExpression<RetT, dim>::RPNSeq rpn_seq = rpn.rpn();
    os << '[';
    for (auto& term : rpn_seq) {
        os << term << ",";
    }
    os << ']';
    return os;
}

template<typename RetT, int d>
typename FRepExpression<RetT, d>::PruningStatistics
FRepExpression<RetT, d>::consume_pruning_statistics() {
    auto& profiler = pruning_profiler();
    PruningStatistics stats;
    stats.prune_bitmask_ns = profiler.prune_bitmask.total_ns.exchange(0, std::memory_order_relaxed);
    stats.prune_bitmask_calls =
        profiler.prune_bitmask.total_calls.exchange(0, std::memory_order_relaxed);
    stats.prune_indices_ns = profiler.prune_indices.total_ns.exchange(0, std::memory_order_relaxed);
    stats.prune_indices_calls =
        profiler.prune_indices.total_calls.exchange(0, std::memory_order_relaxed);
    stats.prune_lipschitz_ns =
        profiler.prune_lipschitz.total_ns.exchange(0, std::memory_order_relaxed);
    stats.prune_lipschitz_calls =
        profiler.prune_lipschitz.total_calls.exchange(0, std::memory_order_relaxed);

    // const auto log_stats = [](const char* label, long long total_ns, long long calls) {
    //     if (total_ns == 0 && calls == 0) return;
    //     constexpr double to_ms = 1.0 / 1'000'000.0;
    //     const double total_ms = static_cast<double>(total_ns) * to_ms;
    //     std::clog << '[' << label << "] total: " << total_ms << " ms across " << calls
    //               << " calls";
    //     if (calls > 0) {
    //         const long long per_call_ns = total_ns / calls;
    //         std::clog << " (" << per_call_ns << " ns per call)";
    //     }
    //     std::clog << std::endl;
    // };

    // log_stats("prune", stats.prune_bitmask_ns, stats.prune_bitmask_calls);
    // log_stats("prune_indices", stats.prune_indices_ns, stats.prune_indices_calls);
    // log_stats("prune_Lipschitz", stats.prune_lipschitz_ns, stats.prune_lipschitz_calls);
    return stats;
}

// Intersection operator for FRep expressions
template<typename RetT, int dim>
FRepExpression<RetT, dim> operator&&(
    const FRepExpression<RetT, dim>& lhs, const FRepExpression<RetT, dim>& rhs) {
    typename FRepExpression<RetT, dim>::RPNSeq rpn;
    typename FRepExpression<RetT, dim>::RPNSeq lhs_rpn = lhs.rpn();
    typename FRepExpression<RetT, dim>::RPNSeq rhs_rpn = rhs.rpn();
    rpn.reserve(lhs_rpn.size() + lhs_rpn.size() + 1);

    lhs_rpn.back().set_parent_i(static_cast<uint32_t>(rhs_rpn.size()) + 1);
    rhs_rpn.back().set_parent_i(1);

    rpn.insert(
        rpn.end(), std::make_move_iterator(lhs_rpn.begin()),
        std::make_move_iterator(lhs_rpn.end()));

    rpn.insert(
        rpn.end(), std::make_move_iterator(rhs_rpn.begin()),
        std::make_move_iterator(rhs_rpn.end()));

    rpn.push_back(Intersection<RetT>());

    return FRepExpression<RetT, dim>(std::move(rpn));
}

// Intersection operators between FRep expressions/primitives and FRep expressions/primitives
template<typename RetT, int dim>
FRepExpression<RetT, dim> operator&&(
    const FRepExpression<RetT, dim>& lhs,
    const typename FRepExpression<RetT, dim>::FRepPrimitive& rhs) {
    return lhs && FRepExpression<RetT, dim>(rhs);
}

template<typename RetT, int dim>
FRepExpression<RetT, dim> operator&&(
    const typename FRepExpression<RetT, dim>::FRepPrimitive& lhs,
    const FRepExpression<RetT, dim>& rhs) {
    return FRepExpression<RetT, dim>(lhs) && rhs;
}

// QUESTION: Cannot write FRepExpression<RetT>::FRepPrimitive, because compiler cannot deduce type
// RetT
template<typename FRepPrimitiveL, typename FRepPrimitiveR>
    requires std::same_as<typename FRepPrimitiveL::RetT, typename FRepPrimitiveR::RetT> &&
             (FRepPrimitiveL::dim == FRepPrimitiveR::dim)
FRepExpression<typename FRepPrimitiveL::RetT, FRepPrimitiveL::dim> operator&&(
    const FRepPrimitiveL& lhs, const FRepPrimitiveR& rhs) {
    return FRepExpression<typename FRepPrimitiveL::RetT, FRepPrimitiveL::dim>(lhs) &&
           FRepExpression<typename FRepPrimitiveL::RetT, FRepPrimitiveL::dim>(rhs);
}

// Union operator for FRep expressions
template<typename RetT, int dim>
FRepExpression<RetT, dim> operator||(
    const FRepExpression<RetT, dim>& lhs, const FRepExpression<RetT, dim>& rhs) {
    typename FRepExpression<RetT, dim>::RPNSeq rpn;
    typename FRepExpression<RetT, dim>::RPNSeq lhs_rpn = lhs.rpn();
    typename FRepExpression<RetT, dim>::RPNSeq rhs_rpn = rhs.rpn();
    rpn.reserve(lhs_rpn.size() + lhs_rpn.size() + 1);

    lhs_rpn.back().set_parent_i(static_cast<uint32_t>(rhs_rpn.size()) + 1);
    rhs_rpn.back().set_parent_i(1);

    rpn.insert(
        rpn.end(), std::make_move_iterator(lhs_rpn.begin()),
        std::make_move_iterator(lhs_rpn.end()));

    rpn.insert(
        rpn.end(), std::make_move_iterator(rhs_rpn.begin()),
        std::make_move_iterator(rhs_rpn.end()));

    rpn.push_back(Union<RetT>());

    return FRepExpression<RetT, dim>(std::move(rpn));
}

// Union operators between FRep expressions/primitives and FRep expressions/primitives
template<typename RetT, int dim>
FRepExpression<RetT, dim> operator||(
    const FRepExpression<RetT, dim>& lhs,
    const typename FRepExpression<RetT, dim>::FRepPrimitive& rhs) {
    return lhs || FRepExpression<RetT, dim>(rhs);
}

template<typename RetT, int dim>
FRepExpression<RetT, dim> operator||(
    const typename FRepExpression<RetT, dim>::FRepPrimitive& lhs,
    const FRepExpression<RetT, dim>& rhs) {
    return FRepExpression<RetT, dim>(lhs) || rhs;
}

template<typename FRepPrimitiveL, typename FRepPrimitiveR>
    requires std::same_as<typename FRepPrimitiveL::RetT, typename FRepPrimitiveR::RetT> &&
             (FRepPrimitiveL::dim == FRepPrimitiveR::dim)
FRepExpression<typename FRepPrimitiveL::RetT, FRepPrimitiveL::dim> operator||(
    const FRepPrimitiveL& lhs, const FRepPrimitiveR& rhs) {
    return FRepExpression<typename FRepPrimitiveL::RetT, FRepPrimitiveL::dim>(lhs) ||
           FRepExpression<typename FRepPrimitiveL::RetT, FRepPrimitiveL::dim>(rhs);
}

// Negation operator FRep expression
template<typename RetT, int dim>
FRepExpression<RetT, dim> operator!(const FRepExpression<RetT, dim>& expr) {
    typename FRepExpression<RetT, dim>::RPNSeq rpn;
    typename FRepExpression<RetT, dim>::RPNSeq expr_rpn = expr.rpn();
    rpn.reserve(expr_rpn.size() + 1);

    expr_rpn.back().set_parent_i(1);

    rpn.insert(
        rpn.end(), std::make_move_iterator(expr_rpn.begin()),
        std::make_move_iterator(expr_rpn.end()));

    rpn.push_back(Negation<RetT>());

    return FRepExpression<RetT, dim>(std::move(rpn));
}

// Negation operator FRep primitive
template<typename FRepPrimitive>
FRepExpression<typename FRepPrimitive::RetT, FRepPrimitive::dim> operator!(
    const FRepPrimitive& frep_primitive) {
    return !FRepExpression<typename FRepPrimitive::RetT, FRepPrimitive::dim>(frep_primitive);
}

// Translation in 3D domain
template<class RetT, int dim = 3>
struct TranslateBy {
    Eigen::Matrix<RetT, dim + 1, dim + 1> affine_matrix_;

    /**
     * \brief Create an augmented matrix of translation by given vector.
     * \param vec Displacement vector in 3D domain.
     */
    TranslateBy(const XYZ<RetT, dim>& vec)
        : affine_matrix_(Eigen::Matrix<RetT, dim + 1, dim + 1>::Zero()) {
        affine_matrix_.template topLeftCorner<dim, dim>() =
            Eigen::Matrix<RetT, dim, dim>::Identity();
        affine_matrix_.template block<dim, 1>(0, dim) = vec;
        affine_matrix_(dim, dim) = 1;
        affine_matrix_ = affine_matrix_.inverse().eval();
    }

    FRepExpression<RetT, dim> operator()(const FRepExpression<RetT, dim>& expr) {
        typename FRepExpression<RetT, dim>::RPNSeq rpn = expr.rpn();
        for (auto& term : rpn) {
            if (std::holds_alternative<typename FRepExpression<RetT, dim>::FRepPrimitive>(
                    term.get())) {
                std::visit(
                    [this](auto&& arg) {
                        arg.affine_matrix_ =
                            arithmetic::interval_matrix_multiply<RetT, dim + 1, dim + 1, dim + 1>(
                                arg.affine_matrix_, affine_matrix_);
                    },
                    std::get<typename FRepExpression<RetT, dim>::FRepPrimitive>(term.get()));
            }
        }
        return FRepExpression<RetT, dim>(std::move(rpn));
    }

    FRepExpression<RetT, dim> operator()(
        const typename FRepExpression<RetT, dim>::FRepPrimitive& frep_primitive) {
        return this->operator()(FRepExpression<RetT, dim>(frep_primitive));
    }
};

// Rotation by given angle around the given axis in 3D domain
template<class RetT, int dim = 3>
    requires(dim <= 3)
struct Rotate {
    Eigen::Matrix<RetT, dim + 1, dim + 1> affine_matrix_;

    /**
     * \brief Create an augmented matrix of rotation by given angle around given axis.
     * \param axis Vector in 3D domain.
     * \param angle Angle of proper rotation in radians.
     */
    Rotate(const XYZ<double, 3>& axis, double angle)
        : affine_matrix_(Eigen::Matrix<RetT, dim + 1, dim + 1>::Identity()) {
        Eigen::AngleAxisd angle_axis(angle, axis.normalized());
        Eigen::Matrix3d rotation_matrix_double = angle_axis.toRotationMatrix();

        Eigen::Matrix<RetT, dim, dim> rotation_matrix_retT;
        for (int i = 0; i < dim; ++i) {
            for (int j = 0; j < dim; ++j) {
                // Direct assignment might work if RetT is double.
                // If RetT is interval, you might need to create an interval around the double.
                rotation_matrix_retT(i, j) = static_cast<RetT>(rotation_matrix_double(i, j));
                // Example for IF: rotation_matrix_retT(i, j) = RetT{rotation_matrix_double(i, j)};
            }
        }
        affine_matrix_.template topLeftCorner<dim, dim>() = rotation_matrix_retT;
        // affine_matrix_.template topLeftCorner<3, 3>() = Eigen::Matrix3<RetT>::Identity();
        // affine_matrix_(3, 3) = 1;
        affine_matrix_ = affine_matrix_.inverse().eval();
    }

    /**
     * \brief Create an augmented matrix of rotation by given transformation matrix.
     * \param transform_matrix Given transformation matrix
     */
    Rotate(
        const Eigen::Matrix<RetT, dim, dim>& transform_matrix =
            Eigen::Matrix<RetT, dim, dim>::Identity())
        : affine_matrix_(Eigen::Matrix<RetT, dim + 1, dim + 1>::Zero()) {
        affine_matrix_.template topLeftCorner<dim, dim>() = transform_matrix;
        affine_matrix_(dim, dim) = 1;
        affine_matrix_ = affine_matrix_.inverse().eval();
    }

    FRepExpression<RetT, dim> operator()(const FRepExpression<RetT, dim>& expr) {
        typename FRepExpression<RetT, dim>::RPNSeq rpn = expr.rpn();
        for (auto& term : rpn) {
            if (std::holds_alternative<typename FRepExpression<RetT, dim>::FRepPrimitive>(
                    term.get())) {
                std::visit(
                    [this](auto&& arg) {
                        arg.affine_matrix_ =
                            arithmetic::interval_matrix_multiply<RetT, dim + 1, dim + 1, dim + 1>(
                                arg.affine_matrix_, affine_matrix_);
                    },
                    std::get<typename FRepExpression<RetT, dim>::FRepPrimitive>(term.get()));
            }
        }
        return FRepExpression<RetT, dim>(std::move(rpn));
    }

    FRepExpression<RetT, dim> operator()(
        const typename FRepExpression<RetT, dim>::FRepPrimitive& frep_primitive) {
        return this->operator()(FRepExpression<RetT, dim>(frep_primitive));
    }
};

template<class RetT, int dim = 3>
struct Scale {
    Eigen::Matrix<RetT, dim + 1, dim + 1> affine_matrix_;

    // Constructor for non-uniform scaling
    explicit Scale(const Eigen::Vector<RetT, dim>& s)
        : affine_matrix_(Eigen::Matrix<RetT, dim + 1, dim + 1>::Identity()) {
        // if (sx == 0 || sy == 0 || sz == 0) {
        //     throw std::domain_error("Scaling factors cannot be zero.");
        // }
        // affine_matrix_(0, 0) = sx;
        // affine_matrix_(1, 1) = sy;
        // affine_matrix_(2, 2) = sz;
        affine_matrix_.template topLeftCorner<dim, dim>() = s.asDiagonal();
        affine_matrix_ = affine_matrix_.inverse().eval();
    }

    // Constructor for uniform scaling
    explicit Scale(RetT s) : Scale(Eigen::Vector<RetT, dim>::Ones() * s) {}

    // Apply the scaling to an expression
    FRepExpression<RetT, dim> operator()(const FRepExpression<RetT, dim>& expr) {
        typename FRepExpression<RetT, dim>::RPNSeq rpn = expr.rpn();
        for (auto& term : rpn) {
            if (std::holds_alternative<typename FRepExpression<RetT, dim>::FRepPrimitive>(
                    term.get())) {
                std::visit(
                    [this](auto&& arg) {
                        // Multiply existing inverse transform by the inverse scale transform
                        arg.affine_matrix_ =
                            arithmetic::interval_matrix_multiply<RetT, dim + 1, dim + 1, dim + 1>(
                                arg.affine_matrix_, affine_matrix_);
                    },
                    std::get<typename FRepExpression<RetT, dim>::FRepPrimitive>(term.get()));
            }
        }
        return FRepExpression<RetT, dim>(std::move(rpn));
    }

    // Apply scaling to a single primitive
    FRepExpression<RetT, dim> operator()(
        const typename FRepExpression<RetT, dim>::FRepPrimitive& frep_primitive) {
        return this->operator()(FRepExpression<RetT, dim>(frep_primitive));
    }
};

// TODO: generalize to N dimensions
template<class RetT, int dim = 3>
    requires(dim == 3)
struct Reflect {
    Eigen::Matrix4<RetT> affine_matrix_; // Stores the combined reflection matrix

    /**
     * @brief Construct a reflection transformation across a plane.
     *
     * @param plane_normal The normal vector of the reflection plane (will be normalized).
     * @param point_on_plane A point lying on the reflection plane.
     */
    Reflect(const XYZ<double>& plane_normal, const XYZ<double>& point_on_plane = {0, 0, 0})
        : affine_matrix_(Eigen::Matrix4<RetT>::Identity()) {
        Eigen::Vector3d n = plane_normal.normalized();
        Eigen::Vector3d p = point_on_plane;

        // 1. Translation matrices to move the plane to the origin and back
        Eigen::Matrix4d T_inv = Eigen::Matrix4d::Identity(); // T(-p)
        T_inv.block<3, 1>(0, 3) = -p;
        Eigen::Matrix4d T = Eigen::Matrix4d::Identity(); // T(p)
        T.block<3, 1>(0, 3) = p;

        // 2. Rotation matrices to align n with x-axis ([1,0,0]) and back
        Eigen::Vector3d target_axis = {1.0, 0.0, 0.0};
        Eigen::Matrix4d R = Eigen::Matrix4d::Identity();
        Eigen::Matrix4d R_inv = Eigen::Matrix4d::Identity();

        Eigen::Vector3d rotation_axis = n.cross(target_axis);
        double angle = std::acos(n.dot(target_axis));

        // Check for collinearity (n parallel or anti-parallel to x-axis)
        if (rotation_axis.norm() < 1e-9) {
            if (n.dot(target_axis) < 0) { // Anti-parallel, rotate 180 deg around Y-axis
                Eigen::AngleAxisd angle_axis(M_PI, Eigen::Vector3d::UnitY());
                R.block<3, 3>(0, 0) = angle_axis.toRotationMatrix();
                R_inv = R.transpose(); // Rotation matrix inverse is transpose
            }
            // If parallel, angle is 0, R is Identity, do nothing.
        } else {
            Eigen::AngleAxisd angle_axis(angle, rotation_axis.normalized());
            R.block<3, 3>(0, 0) = angle_axis.toRotationMatrix();
            R_inv = R.transpose(); // Rotation matrix inverse is transpose
        }

        // 3. Reflection matrix across YZ plane (x -> -x)
        Eigen::Matrix4d M_reflect_yz = Eigen::Matrix4d::Identity();
        M_reflect_yz(0, 0) = -1.0;

        // 4. Combine transformations for the inverse coordinate mapping needed by F-Rep:
        // r_map = T(p) * R * M_reflect_yz * R_inv * T(-p)
        Eigen::Matrix4d combined_double = T * R * M_reflect_yz * R_inv * T_inv;

        // 5. Convert the final double matrix to RetT (handle intervals if necessary)
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                // Direct assignment might work if RetT is double.
                // If RetT is interval, you might need to create an interval.
                affine_matrix_(i, j) = static_cast<RetT>(combined_double(i, j));
                // Example for IF: affine_matrix_(i, j) = RetT{combined_double(i, j)};
            }
        }
        // NOTE: Unlike other transforms, this combined matrix is already the inverse mapping
        // needed. We do NOT take .inverse().eval() here.
    }

    // Apply the reflection transformation to an expression
    FRepExpression<RetT, dim> operator()(const FRepExpression<RetT, dim>& expr) {
        typename FRepExpression<RetT, dim>::RPNSeq rpn = expr.rpn();
        for (auto& term : rpn) {
            if (std::holds_alternative<typename FRepExpression<RetT, dim>::FRepPrimitive>(
                    term.get())) {
                std::visit(
                    [this](auto&& arg) {
                        arg.affine_matrix_ = arithmetic::interval_matrix_multiply<RetT, 4, 4, 4>(
                            arg.affine_matrix_, affine_matrix_);
                    },
                    std::get<typename FRepExpression<RetT, dim>::FRepPrimitive>(term.get()));
            }
        }
        return FRepExpression<RetT, dim>(std::move(rpn));
    }

    // Apply reflection to a single primitive
    FRepExpression<RetT, dim> operator()(
        const typename FRepExpression<RetT, dim>::FRepPrimitive& frep_primitive) {
        return this->operator()(FRepExpression<RetT, dim>(frep_primitive));
    }
};

template<class RetT, int dim = 3>
struct ChangeMaterial {
    Material material_;

    explicit ChangeMaterial(const Material& material) : material_(material) {}

    // Apply the colorizing to an expression
    FRepExpression<RetT, dim> operator()(const FRepExpression<RetT, dim>& expr) {
        typename FRepExpression<RetT, dim>::RPNSeq rpn = expr.rpn();
        for (auto& term : rpn) {
            if (std::holds_alternative<typename FRepExpression<RetT, dim>::FRepPrimitive>(
                    term.get())) {
                std::visit(
                    [this](auto&& arg) {
                        // Multiply existing inverse transform by the inverse scale transform
                        arg.material = material_;
                    },
                    std::get<typename FRepExpression<RetT, dim>::FRepPrimitive>(term.get()));
            }
        }
        return FRepExpression<RetT, dim>(std::move(rpn));
    }

    // Apply colorizing to a single primitive
    FRepExpression<RetT, dim> operator()(
        const typename FRepExpression<RetT, dim>::FRepPrimitive& frep_primitive) {
        return this->operator()(FRepExpression<RetT, dim>(frep_primitive));
    }
};

} // namespace geometry_kernel

#endif // CSGP_SRC_FREP_TREE_EXPRESSION_HPP
