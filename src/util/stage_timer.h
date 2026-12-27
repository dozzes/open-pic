#pragma once

// Wall time of the stages of a time step. Off (one branch per stage) unless
// the environment variable OPIC_TIMINGS is set; then simulate() prints the
// table at the end of the run. Main thread only, outside parallel regions.
//
//   StageTimer t("push");   // from here to the end of the scope

#include <fmt/core.h>
#include <omp.h>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace PIC {

class StageTimer
{
public:
    explicit StageTimer(const char* name) : name_(on() ? name : nullptr)
    {
        if (name_) start_ = omp_get_wtime();
    }

    ~StageTimer()
    {
        if (!name_) return;
        const double dt = omp_get_wtime() - start_;
        for (Stage& s : stages())
            if (std::strcmp(s.name, name_) == 0) { s.seconds += dt; ++s.calls; return; }
        stages().push_back({ name_, dt, 1 });
    }

    StageTimer(const StageTimer&) = delete;
    StageTimer& operator=(const StageTimer&) = delete;

    static bool on()
    {
        static const bool value = std::getenv("OPIC_TIMINGS") != nullptr;
        return value;
    }

    // Stages in the order of their first call, ms per call.
    static void report()
    {
        for (const Stage& s : stages())
            fmt::print("TIMING {:<12} {:>10.3f} ms/call {:>8} calls {:>9.3f} s\n",
                       s.name, 1.0e3*s.seconds/s.calls, s.calls, s.seconds);
    }

private:
    struct Stage { const char* name; double seconds; long calls; };
    static std::vector<Stage>& stages() { static std::vector<Stage> v; return v; }

    const char* name_;
    double start_ = 0.0;
};

} // namespace PIC
