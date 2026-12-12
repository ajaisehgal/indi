/*
    Steps/rev drift trim for the ATCS driver.

    Copyright (C) 2026 Ajai Sehgal

    This library is free software; you can redistribute it and/or
    modify it under the terms of the GNU Lesser General Public
    License as published by the Free Software Foundation; either
    version 2.1 of the License, or (at your option) any later version.

    This library is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    Lesser General Public License for more details.

    You should have received a copy of the GNU Lesser General Public
    License along with this library; if not, write to the Free Software
    Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA

    Positive rate error means the mount tracks fast: stars drift east on the
    sensor, and the plate-solved RA decreases over time. Drift is in RA-axis
    arcseconds per minute (15 times seconds of RA), not multiplied by cos(Dec).
    The corrected count is round(current / (1+f)), so a fast mount gets fewer
    steps per revolution.
*/

#pragma once

#include "atcl_format.h"

#include <cmath>
#include <cstdio>
#include <string>

namespace atcl
{

/* Mean sidereal rate, 360 degrees per sidereal day (kSiderealArcsecPerSec).
   Drift is RA-axis arcsec/min (15 arcsec per second of RA, not times cos(Dec)).
   It is divided by this rate times 60 to get the fractional error f. */
inline constexpr double kSiderealArcsecPerMin = kSiderealArcsecPerSec * 60.0;

inline constexpr double kMaxStepsChangeFraction = 0.05;
inline constexpr long long kStepsPerRevMin = 1000;
inline constexpr long long kStepsPerRevMax = 99999998;

/* f > 0: the mount tracks fast. proposed = round(current / (1+f)). */
inline long long stepsForRateError(long long current, double rateError)
{
    const long double denom = 1.0L + static_cast<long double>(rateError);
    if (current <= 0 || !(denom > 0.0L))
        return -1;
    const long double raw = static_cast<long double>(current) / denom;
    if (!(raw > 0.0L))
        return -1;
    return std::llround(raw);
}

inline double rateErrorFromDriftArcsecPerMin(double arcsecPerMin)
{
    return arcsecPerMin / kSiderealArcsecPerMin;
}

inline bool stepsPerRevInRange(long long steps)
{
    return steps >= kStepsPerRevMin && steps <= kStepsPerRevMax;
}

/* True when |proposed-current| is at most 5% of current. Exactly 5% is allowed. */
inline bool stepsChangeWithinLimit(long long current, long long proposed)
{
    if (current <= 0)
        return false;
    const long double frac = std::fabs(static_cast<long double>(proposed - current))
                             / static_cast<long double>(current);
    return frac <= static_cast<long double>(kMaxStepsChangeFraction) + 1e-12L;
}

inline bool isWholeSteps(double value, long long &steps)
{
    if (!std::isfinite(value))
        return false;
    const long double nearest = std::round(static_cast<long double>(value));
    if (std::fabs(static_cast<long double>(value) - nearest) > 1.0e-3L)
        return false;
    steps = static_cast<long long>(nearest);
    return true;
}

/* Fills why and returns false when the proposal must not be sent. */
inline bool explainStepsProposal(long long current, long long proposed, std::string &why)
{
    if (current <= 0)
    {
        why = "The controller steps/rev are unknown, so the change was refused.";
        return false;
    }
    if (!stepsPerRevInRange(proposed))
    {
        why = "The value must be a whole number from 1000 to 99999998.";
        return false;
    }
    if (!stepsChangeWithinLimit(current, proposed))
    {
        const double pct = (static_cast<double>(proposed) - static_cast<double>(current))
                           * 100.0 / static_cast<double>(current);
        char buf[192];
        std::snprintf(buf, sizeof(buf),
                      "A change of %+.2f%% is larger than the ±5%% limit in one step (%.0f -> %.0f).",
                      pct, static_cast<double>(current), static_cast<double>(proposed));
        why = buf;
        return false;
    }
    return true;
}

} // namespace atcl
