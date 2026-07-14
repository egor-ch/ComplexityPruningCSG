#pragma once

#include <ostream>

namespace geometry_kernel::test_utils {

class StreamStateSaver {
public:
    explicit StreamStateSaver(std::ostream& stream)
        : stream_(stream), flags_(stream.flags()), precision_(stream.precision()) {}

    ~StreamStateSaver() {
        stream_.flags(flags_);
        stream_.precision(precision_);
    }

private:
    std::ostream& stream_;
    std::ios::fmtflags flags_;
    std::streamsize precision_;
};

} // namespace geometry_kernel::test_utils
