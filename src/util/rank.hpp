#ifndef PAWEMM_SRC_UTIL_RANK_HPP
#define PAWEMM_SRC_UTIL_RANK_HPP

#include <cstddef> // for std::size_t

namespace hpx::serialization {
class access;
}

namespace util {

/// Number of the locality.
using Rank = std::size_t;

/// Object with a rank.
class RankedObject {
public:
    /**
     * \returns Object rank.
     */
    Rank rank() const { return rank_; }

    /// Sets the rank.
    /**
     * \param rank Rank to be set.
     */
    void rank(Rank rank) { rank_ = rank; }

    /**
     * \returns True if the object rank is specified.
     */
    bool ranked() const { return rank_ != Rank(-1); }

private:
    friend bool operator==(RankedObject, RankedObject) = default;

    template<class Archive>
    void serialize(Archive& archive, unsigned /*unused*/) {
        archive & rank_;
    }

    friend class hpx::serialization::access;

    Rank rank_ = Rank(-1);
};

} // namespace util

#endif // PAWEMM_SRC_UTIL_RANK_HPP
