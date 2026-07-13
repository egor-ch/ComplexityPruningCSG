#ifndef SAFREP_SRC_GEOMETRY_KERNEL_SPATIAL_VOXEL_GRID_HPP
#define SAFREP_SRC_GEOMETRY_KERNEL_SPATIAL_VOXEL_GRID_HPP

#include <cmath>
#include <functional>
#include <numeric>
#include <vector>

#include <Eigen/Dense>

#include "geometry_kernel/frep/expression.hpp" // Assuming FRepExpression is generalized
#include "geometry_kernel/frep/primitives.hpp" // For XYZ
#include "geometry_kernel/spatial/spatial_params.hpp" // For Domain, IJK

namespace geometry_kernel {

template <int dim, int f_dim = 3> // Template parameter for dimension N
requires (f_dim >= dim)
class VoxelGrid {
public:
    struct VoxelCell {
        std::vector<uint32_t> bit_mask;
        int rpn_length = 0;
    };

    // using VoxelCell = std::pair<std::vector<uint32_t>, int>;
    // Use a flat vector for N-dimensional storage
    using Grid = std::vector<VoxelCell>;

    VoxelGrid() = default;

    template <class RetT> // Allow FRep dimension to differ if needed, default to N
    VoxelGrid(
        Domain<dim> domain, Eigen::Vector<size_t, dim> partition, const FRepExpression<RetT, f_dim>& expr)
        : domain_(domain), partition_(partition) {

        // Calculate voxel size for each dimension
        voxel_size_ = Eigen::Vector<double, dim>::Zero();
        for (int i = 0; i < dim; ++i) {
            if (partition[i] == 0) {
                throw std::invalid_argument("Partition size cannot be zero in any dimension.");
            }
            // Use interval width (radius * 2)
            voxel_size_[i] = domain_[i].radius() * 2.0 / static_cast<double>(partition_[i]);
        }

        // Initialize the flat grid
        size_t total_voxels = 1;
        for (int i = 0; i < dim; ++i) {
            total_voxels *= partition_[i];
        }
        voxel_grid_.resize(total_voxels, VoxelCell{expr.full_bitmask(), 0});

        // Iterate through N dimensions to populate the grid
        IJK<dim> current_ijk = IJK<dim>::Zero();
        populate_grid_recursive<RetT>(current_ijk, 0, expr);
    }

    // Access the voxel cell using N-dimensional IJK coordinates
    const VoxelCell& operator()(const IJK<dim>& ijk) const {
        size_t flat_idx = calculate_flat_index(ijk);
        if (flat_idx >= voxel_grid_.size()) {
             throw std::out_of_range("IJK coordinates are out of grid bounds.");
        }
        return voxel_grid_[flat_idx];
    }

    // Modifiable access to the voxel cell using N-dimensional IJK coordinates
    VoxelCell& operator()(const IJK<dim>& ijk) {
       size_t flat_idx = calculate_flat_index(ijk);
       if (flat_idx >= voxel_grid_.size()) {
            throw std::out_of_range("IJK coordinates are out of grid bounds.");
       }
       return voxel_grid_[flat_idx];
    }

    // Get bitmask based on spatial coordinates (XYZ)
    std::vector<uint32_t> get_bit_mask(const XYZ<double, dim>& r) const {
        IJK<dim> ijk = ijk_from_xyz(r);
        // Check if ijk is valid before accessing
        if (!ijk.is_valid(partition_)) {
             // Return a default or handle appropriately - perhaps throw or return empty mask?
             // For now, throwing an error similar to operator() access
             throw std::out_of_range("XYZ coordinates are out of grid bounds.");
        }
        return operator()(ijk).bit_mask;
    }

    // Calculate the N-dimensional domain of a specific voxel
    Domain<dim> voxel_domain(const IJK<dim>& ijk) const {
        if (!ijk.is_valid(partition_)) {
            throw std::out_of_range("IJK coordinates are out of grid bounds.");
        }
        Domain<dim> voxel_domain;
        for (int i = 0; i < dim; ++i) {
            double lower_bound = domain_[i].lower() + static_cast<double>(ijk[i]) * voxel_size_[i];
            double upper_bound = lower_bound + voxel_size_[i];
            voxel_domain[i] = DomainRetT{lower_bound, upper_bound};
        }
        return voxel_domain;
    }

    // --- Getters ---
    const Domain<dim>& get_domain() const { return domain_; }
    const Eigen::Vector<size_t, dim>& get_partition() const { return partition_; }
    const Eigen::Vector<double, dim>& get_voxel_size() const { return voxel_size_; }


private:
    // Helper to recursively populate the grid during construction
    template <class RetT>
    void populate_grid_recursive(IJK<dim>& current_ijk, int dim_index, const FRepExpression<RetT, f_dim>& expr) {
        if (dim_index == dim) {
            // Base case: We have a full IJK, process this voxel
            size_t flat_idx = calculate_flat_index(current_ijk);

            // Create the N-dimensional interval voxel for pruning
            // This assumes FRepDim matches N or is handled appropriately by FRepExpression
            XYZ<RetT, f_dim> voxel_interval = XYZ<RetT, f_dim>::Zero();
            Domain<dim> current_voxel_domain = voxel_domain(current_ijk);

             // Small margin for interval calculations to avoid boundary issues
            const double margin_factor = 1E-3;

            for (size_t i = 0; i < std::min(dim, f_dim); ++i) {
                 double width = current_voxel_domain[i].radius() * 2.0;
                 double margin = width * margin_factor;
                 voxel_interval[i] = RetT{arithmetic::IntervalParams{
                    current_voxel_domain[i].lower() - margin,
                    current_voxel_domain[i].upper() + margin,
                    i + 1 // Unique ID for interval tracking if needed by RetT
                 }};
            }
             // If FRepDim > N, handle remaining dimensions if necessary (e.g., set to zero interval)
            //  for (int i = dim; i < f_dim; ++i) {
            //      // Define how to handle extra dimensions for F-Rep evaluation
            //      // Option 1: Set to a default interval (e.g., zero)
            //     //  voxel_interval[i] = RetT{0.0};
            //      // Option 2: Throw an error if FRepDim > N is not supported for grid construction
            //       throw std::logic_error("FRep dimension > Grid dimension not handled in this VoxelGridN implementation.");
            //      // Option 3: Adjust based on specific needs if FRep evaluation requires it.
            //  }


            // Prune the expression for this voxel
            // The initial bitmask for pruning comes from the previously calculated mask
            // for this voxel (initially the full mask).
            voxel_grid_[flat_idx].bit_mask = expr.prune(voxel_interval, voxel_grid_[flat_idx].bit_mask);
            voxel_grid_[flat_idx].rpn_length = expr.count(voxel_grid_[flat_idx].bit_mask);

            return;
        }

        // Recursive step: Iterate through the current dimension
        for (size_t i = 0; i < partition_[dim_index]; ++i) {
            current_ijk[dim_index] = i;
            populate_grid_recursive<RetT>(current_ijk, dim_index + 1, expr);
        }
    }

    // Calculate the flat 1D index from N-dimensional IJK coordinates
    size_t calculate_flat_index(const IJK<dim>& ijk) const {
        size_t index = 0;
        size_t stride = 1;
        for (int d = dim - 1; d >= 0; --d) {
            // if (ijk[d] >= partition_[d]) {
            //      // This check prevents out-of-bounds access based on partition sizes
            //      throw std::out_of_range("IJK coordinate is out of bounds for its dimension.");
            // }
            index += ijk[d] * stride;
            stride *= partition_[d];
        }
        return index;
    }

    // Calculate N-dimensional IJK coordinates from spatial point r (XYZ)
    IJK<dim> ijk_from_xyz(const XYZ<double, dim>& r) const {
        IJK<dim> ijk;
        for (int i = 0; i < dim; ++i) {
            // Check if point is outside the domain bounds including a small tolerance
             const double epsilon = 1000.0 * std::numeric_limits<double>::epsilon();
             if (r[i] > domain_[i].upper() + epsilon || r[i] < domain_[i].lower() - epsilon) {
                  // Handle out-of-bounds coordinate - return an invalid IJK state
                  // Setting one coordinate >= partition size makes it invalid
                  return IJK<dim>(partition_); // Returns an IJK where ijk[0] = partition[0], etc.
             }

            // Ensure voxel size is not zero to avoid division by zero
            if (std::abs(voxel_size_[i]) < std::numeric_limits<double>::epsilon()) {
                // Handle zero voxel size case (e.g., if partition is 1 in that dim)
                ijk[i] = 0;
            } else {
                double normalized_coord = (r[i] - domain_[i].lower()) / voxel_size_[i];
                // Clamp to handle potential floating point inaccuracies near boundaries
                size_t calculated_index = static_cast<size_t>(std::floor(normalized_coord));
                ijk[i] = std::min(calculated_index, partition_[i] - 1);
            }
        }
        return ijk;
    }

    // --- Member Variables ---
    Domain<dim> domain_;                 // N-dimensional domain bounds
    Eigen::Vector<size_t, dim> partition_; // Number of voxels in each dimension
    Eigen::Vector<double, dim> voxel_size_; // Size of a voxel in each dimension
    Grid voxel_grid_;                 // Flat storage for bitmasks
};

} // namespace geometry_kernel

#endif // SAFREP_SRC_GEOMETRY_KERNEL_SPATIAL_VOXEL_GRID_HPP