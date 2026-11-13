#include "Progress.h"

#include <utility>

namespace SCESS::Progress {
    namespace {
        thread_local Sink tSink;
    }

    bool IsListening() {
        return static_cast<bool>(tSink);
    }

    void Report(const Point &point) {
        if (tSink)
            tSink(point);
    }

    ScopedSink::ScopedSink(Sink sink) : mPrevious(std::exchange(tSink, std::move(sink))) {
    }

    ScopedSink::~ScopedSink() {
        tSink = std::move(mPrevious);
    }
}
