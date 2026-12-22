/**
 * @file Timer.hpp
 * @brief Wall-clock times, measured on demand (library-internal).
 *
 * All times of PentaSolver::Timings (the whole solve, its stages and their
 * parts) are measured by Timers, and only with Options::logTimings
 * (optimisation.md, Q34): the measuring is a service, not part of the
 * solve; otherwise a Timer is disabled, calls no MPI_Wtime and leaves the
 * times at 0.
 *
 * Use: one Timer per measured span (a solve, a stage call); each lap(time)
 * adds the time since the previous lap (or the construction) to @p time,
 * so consecutive laps divide the span into times that add up to it. Times
 * are those of the calling process (no extra synchronisation); within an
 * OpenMP region only one thread may use the timer.
 */
#pragma once

#include <mpi.h>

namespace EigenExa
{

/// Wall-clock times by laps, measured only when enabled.
class Timer
{
private:
    bool m_enabled;
    double m_last;

public:
    /// A timer that starts now if @p enabled, and otherwise measures nothing.
    explicit Timer(bool enabled) :
        m_enabled(enabled),
        m_last(enabled ? MPI_Wtime() : 0.0)
    {
        // nop.
    }

    /// Adds the time since the previous lap (or the construction) to @p time; nothing if disabled.
    void lap(double &time)
    {
        if (m_enabled)
        {
            const double now = MPI_Wtime();
            time += now - m_last;
            m_last = now;
        }
    }

    /// Whether the timer measures.
    bool enabled() const { return m_enabled; }
};

}  // namespace EigenExa
