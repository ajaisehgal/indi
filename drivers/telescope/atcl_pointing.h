/*
    Pointing-model fit for the ATCS dynamic-correction coefficients.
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

    Equatorial terms are fitted in hour angle and declination, then converted
    for a northern mount: IX=+IH, IY=-ID, YX=NP, OY=CH, YXD=-DNP, SA=-ME,
    SH=MA, FF=-FO, FS=TF, FT=TX, SX=-PHH*2pi, SY=-PDD*2pi. Flop has no entry
    in that table and is written in arcseconds as fitted. U and V harmonics
    are not modelled.
*/

#pragma once

#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace atcl
{

enum class SkyTerm : int
{
    IH = 0,
    ID,
    CH,
    NP,
    DNP,
    ME,
    MA,
    FO,
    TF,
    TX,
    PHH,
    PDD,
    FL,
    Count
};

inline constexpr int kSkyTermCount = static_cast<int>(SkyTerm::Count);

/* Geometric dynamic-correction coefficients, in the order the tab shows. */
enum class AtcsTerm : int
{
    IX = 0,
    IY,
    YX,
    OY,
    YXD,
    SA,
    SH,
    FF,
    FS,
    FT,
    SX,
    SY,
    FL,
    Count
};

inline constexpr int kAtcsTermCount = static_cast<int>(AtcsTerm::Count);

struct Harmonic
{
    bool present = false;
    int frequency = 1;
    double magnitude = 0;
    double phaseDeg = 0;
};

struct SkyCoeffs
{
    double v[kSkyTermCount] {};
};

struct AtcsCoeffs
{
    double v[kAtcsTermCount] {};
    Harmonic x1, x2, y1, y2;
};

struct PointingSample
{
    double utc = 0;
    double lstHours = 0;
    double solvedRaHours = 0;
    double solvedDecDeg = 0;
    double atcsRaHours = 0;
    double atcsDecDeg = 0;
    double haHours = 0;
    double altDeg = 0;
    double azDeg = 0;
    double axialXDeg = 0;
    double axialYDeg = 0;
    std::string orientation;
    bool dcEnabled = false;
    bool calBlocking = false;
    bool used = true;
};

struct TermSelection
{
    bool enabled[kSkyTermCount] {};
    bool forced[kSkyTermCount] {};
    bool x1 = false;
    bool x2 = false;
    bool y1 = false;
    bool y2 = false;
    bool forceX1 = false;
    bool forceX2 = false;
    bool forceY1 = false;
    bool forceY2 = false;
};

struct FitNote
{
    std::string term;
    std::string reason;
    bool kept = false;
};

struct PointingFit
{
    bool ok = false;
    std::string error;
    SkyCoeffs sky;
    AtcsCoeffs atcs;
    double sigma[kSkyTermCount] {};
    bool kept[kSkyTermCount] {};
    double rmsBefore = 0;
    double rmsAfter = 0;
    int used = 0;
    int rejected = 0;
    std::vector<char> pointUsed;
    std::vector<FitNote> notes;
};

/* Correction added to the mount hour angle and declination, in arcseconds,
   to reach the solved sky. */
struct SkyCorrection
{
    double dHaArcsec = 0;
    double dDecArcsec = 0;
};

SkyCorrection pointingCorrection(const PointingSample &sample, const SkyCoeffs &sky, const AtcsCoeffs *harmonics);

/* Northern equatorial conversion. Southern sites are not given a second table. */
AtcsCoeffs northernCoefficients(const SkyCoeffs &sky);

/* IX and IY are +/-1800 arcsec. The other geometric terms are +/-900.
   Harmonic magnitude is 900 at frequency 1..4 and 200 above that.
   Phase is +/-180 degrees. Frequency is an integer 1..20. */
bool geometricInRange(AtcsTerm term, double value);
bool harmonicInRange(int frequency, double magnitude, double phaseDeg);

PointingFit fitPointingModel(const std::vector<PointingSample> &samples, const TermSelection &selection);

std::string formatPointsCsv(const std::vector<PointingSample> &samples);
std::optional<std::vector<PointingSample>> parsePointsCsv(std::string_view text, std::string &error);

/* CGa1 as RA | Dec | HA | Alt | Az, sexagesimal. */
struct SkyAggregate
{
    double raHours = 0;
    double decDeg = 0;
    double haHours = 0;
    double altDeg = 0;
    double azDeg = 0;
};
std::optional<SkyAggregate> parseSkyAggregate(std::string_view text);

/* CGa2 as used by the driver poll: flag | orientation | axial X | axial Y | ...
   A shorter X | Y | orientation reply is accepted as well. */
struct AxialAggregate
{
    double xDeg = 0;
    double yDeg = 0;
    std::string orientation;
};
std::optional<AxialAggregate> parseAxialAggregate(std::string_view text);

const char *skyTermName(SkyTerm term);
const char *atcsTermName(AtcsTerm term);
SkyTerm skyTermForAtcs(AtcsTerm term);

} // namespace atcl
