#ifndef CSGP_SRC_UTIL_RANK_HPP
#define CSGP_SRC_UTIL_RANK_HPP

#include <cstddef> // for std::size_t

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

    Rank rank_ = Rank(-1);
};

} // namespace util

#endif // CSGP_SRC_UTIL_RANK_HPP
