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
*/

#include "atcl_pointing.h"

#include "atcl_format.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>

namespace atcl
{
namespace
{

constexpr double kArcsecPerHour = 54000.0;
constexpr double kPi = 3.14159265358979323846;

const char *kSkyNames[] = {"IH", "ID", "CH", "NP", "DNP", "ME", "MA", "FO", "TF", "TX", "PHH", "PDD", "FL"};
const char *kAtcsNames[] = {"IX", "IY", "YX", "OY", "YXD", "SA", "SH", "FF", "FS", "FT", "SX", "SY", "FL"};

double wrapHours(double hours)
{
    while (hours > 12.0)
        hours -= 24.0;
    while (hours < -12.0)
        hours += 24.0;
    return hours;
}

int pierSide(const std::string &orientation)
{
    if (orientation.find("Sec") != std::string::npos || orientation.find("sec") != std::string::npos)
        return -1;
    if (orientation.find("Pri") != std::string::npos || orientation.find("pri") != std::string::npos)
        return 1;
    return 0;
}

bool nearPole(double decDeg)
{
    return std::fabs(std::cos(decDeg * kPi / 180.0)) < 0.10;
}

struct Obs
{
    double ha = 0;
    double dec = 0;
    double radius = 0;
    bool pole = false;
};

Obs observation(const PointingSample &sample)
{
    Obs out;
    const double solvedHa = wrapHours(sample.lstHours - sample.solvedRaHours);
    const double mountHa = wrapHours(sample.haHours);
    out.ha = wrapHours(solvedHa - mountHa) * kArcsecPerHour;
    out.dec = (sample.solvedDecDeg - sample.atcsDecDeg) * 3600.0;
    const double decRad = sample.atcsDecDeg * kPi / 180.0;
    const double skyHa = out.ha * std::cos(decRad);
    out.radius = std::sqrt(skyHa * skyHa + out.dec * out.dec);
    out.pole = nearPole(sample.atcsDecDeg);
    return out;
}

SkyCorrection basis(const PointingSample &sample, SkyTerm term)
{
    const double ha = sample.haHours * 15.0 * kPi / 180.0;
    const double dec = sample.atcsDecDeg * kPi / 180.0;
    const double sH = std::sin(ha);
    const double cH = std::cos(ha);
    const double sD = std::sin(dec);
    const double cD = std::cos(dec);
    const double secD = std::fabs(cD) < 1e-3 ? 0.0 : 1.0 / cD;
    const double tanD = std::fabs(cD) < 1e-3 ? 0.0 : sD / cD;
    const double alt = sample.altDeg * kPi / 180.0;
    SkyCorrection c;
    switch (term)
    {
        case SkyTerm::IH:
            c.dHaArcsec = 1;
            break;
        case SkyTerm::ID:
            c.dDecArcsec = 1;
            break;
        case SkyTerm::CH:
            c.dHaArcsec = secD;
            break;
        case SkyTerm::NP:
            c.dHaArcsec = tanD;
            break;
        case SkyTerm::DNP:
            c.dHaArcsec = ha * tanD;
            break;
        case SkyTerm::ME:
            c.dHaArcsec = sH * tanD;
            c.dDecArcsec = cH;
            break;
        case SkyTerm::MA:
            c.dHaArcsec = cH * tanD;
            c.dDecArcsec = -sH;
            break;
        case SkyTerm::FO:
            c.dDecArcsec = cH;
            break;
        case SkyTerm::TF:
            c.dDecArcsec = std::cos(alt);
            break;
        case SkyTerm::TX:
            c.dDecArcsec = tanD;
            break;
        case SkyTerm::PHH:
            c.dHaArcsec = ha;
            break;
        case SkyTerm::PDD:
            c.dDecArcsec = dec;
            break;
        case SkyTerm::FL:
            c.dDecArcsec = static_cast<double>(pierSide(sample.orientation));
            break;
        case SkyTerm::Count:
            break;
    }
    return c;
}

double harmonicAngle(const PointingSample &sample, bool xAxis, int frequency)
{
    const double deg = xAxis ? sample.axialXDeg : sample.axialYDeg;
    return frequency * deg * kPi / 180.0;
}

bool invert(std::vector<double> m, int n, std::vector<double> &inv)
{
    const int stride = n * 2;
    std::vector<double> a(static_cast<std::size_t>(n * stride), 0.0);
    for (int r = 0; r < n; ++r)
    {
        for (int c = 0; c < n; ++c)
            a[static_cast<std::size_t>(r * stride + c)] = m[static_cast<std::size_t>(r * n + c)];
        a[static_cast<std::size_t>(r * stride + n + r)] = 1.0;
    }
    for (int col = 0; col < n; ++col)
    {
        int pivot = col;
        double best = std::fabs(a[static_cast<std::size_t>(col * stride + col)]);
        for (int r = col + 1; r < n; ++r)
        {
            const double value = std::fabs(a[static_cast<std::size_t>(r * stride + col)]);
            if (value > best)
            {
                best = value;
                pivot = r;
            }
        }
        if (best < 1e-12)
            return false;
        if (pivot != col)
        {
            for (int c = 0; c < stride; ++c)
                std::swap(a[static_cast<std::size_t>(col * stride + c)], a[static_cast<std::size_t>(pivot * stride + c)]);
        }
        const double diag = a[static_cast<std::size_t>(col * stride + col)];
        for (int c = 0; c < stride; ++c)
            a[static_cast<std::size_t>(col * stride + c)] /= diag;
        for (int r = 0; r < n; ++r)
        {
            if (r == col)
                continue;
            const double factor = a[static_cast<std::size_t>(r * stride + col)];
            if (factor == 0.0)
                continue;
            for (int c = 0; c < stride; ++c)
                a[static_cast<std::size_t>(r * stride + c)] -= factor * a[static_cast<std::size_t>(col * stride + c)];
        }
    }
    inv.assign(static_cast<std::size_t>(n * n), 0.0);
    for (int r = 0; r < n; ++r)
    {
        for (int c = 0; c < n; ++c)
            inv[static_cast<std::size_t>(r * n + c)] = a[static_cast<std::size_t>(r * stride + n + c)];
    }
    return true;
}

struct Solved
{
    bool ok = false;
    SkyCoeffs sky;
    double sigma[kSkyTermCount] {};
    double corr[kSkyTermCount][kSkyTermCount] {};
    double rms = 0;
    int used = 0;
    std::vector<char> keep;
};

Solved solveTerms(const std::vector<PointingSample> &samples, const std::vector<Obs> &obs, const bool active[kSkyTermCount],
                  bool clip)
{
    Solved out;
    out.keep.assign(samples.size(), 0);
    std::vector<int> cols;
    for (int i = 0; i < kSkyTermCount; ++i)
    {
        if (active[i])
            cols.push_back(i);
    }
    std::vector<char> live(samples.size(), 0);
    for (std::size_t i = 0; i < samples.size(); ++i)
        live[i] = samples[i].used && !obs[i].pole ? 1 : 0;

    if (cols.empty())
    {
        out.ok = true;
        out.keep = live;
        double sum = 0;
        int n = 0;
        for (std::size_t i = 0; i < samples.size(); ++i)
        {
            if (!live[i])
                continue;
            sum += obs[i].radius * obs[i].radius;
            ++n;
        }
        out.used = n;
        out.rms = n > 0 ? std::sqrt(sum / n) : 0;
        return out;
    }

    for (int pass = 0; pass < 8; ++pass)
    {
        const int n = static_cast<int>(cols.size());
        std::vector<double> scale(static_cast<std::size_t>(n), 0.0);
        int nobs = 0;
        for (std::size_t p = 0; p < samples.size(); ++p)
        {
            if (!live[p])
                continue;
            nobs += 2;
            for (int c = 0; c < n; ++c)
            {
                const SkyCorrection b = basis(samples[p], static_cast<SkyTerm>(cols[static_cast<std::size_t>(c)]));
                scale[static_cast<std::size_t>(c)] += b.dHaArcsec * b.dHaArcsec + b.dDecArcsec * b.dDecArcsec;
            }
        }
        if (nobs <= n)
            return out;
        bool singular = false;
        for (int c = 0; c < n; ++c)
        {
            scale[static_cast<std::size_t>(c)] = std::sqrt(scale[static_cast<std::size_t>(c)]);
            if (scale[static_cast<std::size_t>(c)] < 1e-8)
                singular = true;
        }
        if (singular)
            return out;

        std::vector<double> ata(static_cast<std::size_t>(n * n), 0.0);
        std::vector<double> atb(static_cast<std::size_t>(n), 0.0);
        for (std::size_t p = 0; p < samples.size(); ++p)
        {
            if (!live[p])
                continue;
            std::vector<double> rowH(static_cast<std::size_t>(n));
            std::vector<double> rowD(static_cast<std::size_t>(n));
            for (int c = 0; c < n; ++c)
            {
                const SkyCorrection b = basis(samples[p], static_cast<SkyTerm>(cols[static_cast<std::size_t>(c)]));
                rowH[static_cast<std::size_t>(c)] = b.dHaArcsec / scale[static_cast<std::size_t>(c)];
                rowD[static_cast<std::size_t>(c)] = b.dDecArcsec / scale[static_cast<std::size_t>(c)];
            }
            for (int r = 0; r < n; ++r)
            {
                atb[static_cast<std::size_t>(r)] += rowH[static_cast<std::size_t>(r)] * obs[p].ha
                                                    + rowD[static_cast<std::size_t>(r)] * obs[p].dec;
                for (int c = 0; c < n; ++c)
                {
                    ata[static_cast<std::size_t>(r * n + c)] += rowH[static_cast<std::size_t>(r)] * rowH[static_cast<std::size_t>(c)]
                            + rowD[static_cast<std::size_t>(r)] * rowD[static_cast<std::size_t>(c)];
                }
            }
        }
        std::vector<double> inv;
        if (!invert(ata, n, inv))
            return out;
        SkyCoeffs sky;
        std::vector<double> scaled(static_cast<std::size_t>(n), 0.0);
        for (int r = 0; r < n; ++r)
        {
            double sum = 0;
            for (int c = 0; c < n; ++c)
                sum += inv[static_cast<std::size_t>(r * n + c)] * atb[static_cast<std::size_t>(c)];
            scaled[static_cast<std::size_t>(r)] = sum;
            sky.v[cols[static_cast<std::size_t>(r)]] = sum / scale[static_cast<std::size_t>(r)];
        }

        double sse = 0;
        std::vector<double> radius(samples.size(), 0.0);
        int kept = 0;
        for (std::size_t p = 0; p < samples.size(); ++p)
        {
            if (!live[p])
                continue;
            SkyCorrection pred;
            for (int c = 0; c < n; ++c)
            {
                const SkyCorrection b = basis(samples[p], static_cast<SkyTerm>(cols[static_cast<std::size_t>(c)]));
                const double coef = sky.v[cols[static_cast<std::size_t>(c)]];
                pred.dHaArcsec += coef * b.dHaArcsec;
                pred.dDecArcsec += coef * b.dDecArcsec;
            }
            const double eH = obs[p].ha - pred.dHaArcsec;
            const double eD = obs[p].dec - pred.dDecArcsec;
            const double decRad = samples[p].atcsDecDeg * kPi / 180.0;
            const double skyH = eH * std::cos(decRad);
            radius[p] = std::sqrt(skyH * skyH + eD * eD);
            sse += eH * eH + eD * eD;
            ++kept;
        }
        const int dof = std::max(1, kept * 2 - n);
        const double variance = sse / dof;
        Solved next;
        next.ok = true;
        next.sky = sky;
        next.rms = 0;
        next.keep = live;
        next.used = kept;
        double sumR = 0;
        int nR = 0;
        for (std::size_t p = 0; p < samples.size(); ++p)
        {
            if (!live[p])
                continue;
            sumR += radius[p] * radius[p];
            ++nR;
        }
        next.rms = nR > 0 ? std::sqrt(sumR / nR) : 0;
        for (int r = 0; r < n; ++r)
        {
            for (int c = 0; c < n; ++c)
            {
                const double cov = variance * inv[static_cast<std::size_t>(r * n + c)]
                                   / (scale[static_cast<std::size_t>(r)] * scale[static_cast<std::size_t>(c)]);
                const int ir = cols[static_cast<std::size_t>(r)];
                const int ic = cols[static_cast<std::size_t>(c)];
                if (r == c)
                    next.sigma[ir] = std::sqrt(std::max(0.0, cov));
                next.corr[ir][ic] = cov;
            }
        }
        for (int r = 0; r < n; ++r)
        {
            for (int c = 0; c < n; ++c)
            {
                const int ir = cols[static_cast<std::size_t>(r)];
                const int ic = cols[static_cast<std::size_t>(c)];
                const double den = next.sigma[ir] * next.sigma[ic];
                next.corr[ir][ic] = den > 1e-12 ? next.corr[ir][ic] / den : (r == c ? 1.0 : 0.0);
            }
        }
        out = next;
        if (!clip)
            return out;
        const double limit = 2.5 * std::max(next.rms, 1e-6);
        bool dropped = false;
        int remain = 0;
        for (std::size_t p = 0; p < samples.size(); ++p)
        {
            if (live[p] && radius[p] > limit)
            {
                live[p] = 0;
                dropped = true;
            }
            if (live[p])
                ++remain;
        }
        if (!dropped || remain < n + 2)
        {
            out.keep = live;
            out.used = 0;
            for (char flag : live)
                out.used += flag ? 1 : 0;
            return out;
        }
    }
    out.keep = live;
    return out;
}

double populationRms(const std::vector<PointingSample> &samples, const std::vector<Obs> &obs, const std::vector<char> &keep,
                     const SkyCoeffs &sky)
{
    double sum = 0;
    int n = 0;
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        if (i >= keep.size() || !keep[i])
            continue;
        const SkyCorrection pred = pointingCorrection(samples[i], sky, nullptr);
        const double eH = obs[i].ha - pred.dHaArcsec;
        const double eD = obs[i].dec - pred.dDecArcsec;
        const double decRad = samples[i].atcsDecDeg * kPi / 180.0;
        const double skyH = eH * std::cos(decRad);
        sum += skyH * skyH + eD * eD;
        ++n;
    }
    return n > 0 ? std::sqrt(sum / n) : 0;
}

std::vector<std::string> splitComma(const std::string &line)
{
    std::vector<std::string> fields;
    std::string cur;
    for (char ch : line)
    {
        if (ch == ',')
        {
            fields.push_back(cur);
            cur.clear();
        }
        else if (ch != '\r')
            cur.push_back(ch);
    }
    fields.push_back(cur);
    return fields;
}

double fieldNumber(const std::vector<std::string> &fields, std::size_t index, bool &ok)
{
    if (index >= fields.size())
    {
        ok = false;
        return 0;
    }
    auto value = parseNumber(fields[index]);
    if (!value)
    {
        ok = false;
        return 0;
    }
    return *value;
}

} // namespace

const char *skyTermName(SkyTerm term)
{
    const int index = static_cast<int>(term);
    if (index < 0 || index >= kSkyTermCount)
        return "";
    return kSkyNames[index];
}

const char *atcsTermName(AtcsTerm term)
{
    const int index = static_cast<int>(term);
    if (index < 0 || index >= kAtcsTermCount)
        return "";
    return kAtcsNames[index];
}

SkyTerm skyTermForAtcs(AtcsTerm term)
{
    switch (term)
    {
        case AtcsTerm::IX:
            return SkyTerm::IH;
        case AtcsTerm::IY:
            return SkyTerm::ID;
        case AtcsTerm::YX:
            return SkyTerm::NP;
        case AtcsTerm::OY:
            return SkyTerm::CH;
        case AtcsTerm::YXD:
            return SkyTerm::DNP;
        case AtcsTerm::SA:
            return SkyTerm::ME;
        case AtcsTerm::SH:
            return SkyTerm::MA;
        case AtcsTerm::FF:
            return SkyTerm::FO;
        case AtcsTerm::FS:
            return SkyTerm::TF;
        case AtcsTerm::FT:
            return SkyTerm::TX;
        case AtcsTerm::SX:
            return SkyTerm::PHH;
        case AtcsTerm::SY:
            return SkyTerm::PDD;
        case AtcsTerm::FL:
            return SkyTerm::FL;
        case AtcsTerm::Count:
            break;
    }
    return SkyTerm::IH;
}

SkyCorrection pointingCorrection(const PointingSample &sample, const SkyCoeffs &sky, const AtcsCoeffs *harmonics)
{
    SkyCorrection sum;
    for (int i = 0; i < kSkyTermCount; ++i)
    {
        if (sky.v[i] == 0.0)
            continue;
        const SkyCorrection part = basis(sample, static_cast<SkyTerm>(i));
        sum.dHaArcsec += sky.v[i] * part.dHaArcsec;
        sum.dDecArcsec += sky.v[i] * part.dDecArcsec;
    }
    if (harmonics == nullptr)
        return sum;
    const Harmonic *slots[] = {&harmonics->x1, &harmonics->x2, &harmonics->y1, &harmonics->y2};
    const bool xAxis[] = {true, true, false, false};
    for (int s = 0; s < 4; ++s)
    {
        if (!slots[s]->present || slots[s]->frequency <= 0)
            continue;
        const double angle = harmonicAngle(sample, xAxis[s], slots[s]->frequency) + slots[s]->phaseDeg * kPi / 180.0;
        const double wave = slots[s]->magnitude * std::sin(angle);
        if (xAxis[s])
            sum.dHaArcsec += wave;
        else
            sum.dDecArcsec += wave;
    }
    return sum;
}

AtcsCoeffs northernCoefficients(const SkyCoeffs &sky)
{
    AtcsCoeffs out;
    out.v[static_cast<int>(AtcsTerm::IX)] = sky.v[static_cast<int>(SkyTerm::IH)];
    out.v[static_cast<int>(AtcsTerm::IY)] = -sky.v[static_cast<int>(SkyTerm::ID)];
    out.v[static_cast<int>(AtcsTerm::YX)] = sky.v[static_cast<int>(SkyTerm::NP)];
    out.v[static_cast<int>(AtcsTerm::OY)] = sky.v[static_cast<int>(SkyTerm::CH)];
    out.v[static_cast<int>(AtcsTerm::YXD)] = -sky.v[static_cast<int>(SkyTerm::DNP)];
    out.v[static_cast<int>(AtcsTerm::SA)] = -sky.v[static_cast<int>(SkyTerm::ME)];
    out.v[static_cast<int>(AtcsTerm::SH)] = sky.v[static_cast<int>(SkyTerm::MA)];
    out.v[static_cast<int>(AtcsTerm::FF)] = -sky.v[static_cast<int>(SkyTerm::FO)];
    out.v[static_cast<int>(AtcsTerm::FS)] = sky.v[static_cast<int>(SkyTerm::TF)];
    out.v[static_cast<int>(AtcsTerm::FT)] = sky.v[static_cast<int>(SkyTerm::TX)];
    out.v[static_cast<int>(AtcsTerm::SX)] = -sky.v[static_cast<int>(SkyTerm::PHH)] * 2.0 * kPi;
    out.v[static_cast<int>(AtcsTerm::SY)] = -sky.v[static_cast<int>(SkyTerm::PDD)] * 2.0 * kPi;
    out.v[static_cast<int>(AtcsTerm::FL)] = sky.v[static_cast<int>(SkyTerm::FL)];
    return out;
}

bool geometricInRange(AtcsTerm term, double value)
{
    const double limit = (term == AtcsTerm::IX || term == AtcsTerm::IY) ? 1800.0 : 900.0;
    return std::fabs(value) <= limit + 1e-6;
}

bool harmonicInRange(int frequency, double magnitude, double phaseDeg)
{
    if (frequency < 1 || frequency > 20)
        return false;
    const double limit = frequency <= 4 ? 900.0 : 200.0;
    return magnitude >= -1e-6 && magnitude <= limit + 1e-6 && std::fabs(phaseDeg) <= 180.0 + 1e-6;
}

PointingFit fitPointingModel(const std::vector<PointingSample> &samples, const TermSelection &selection)
{
    PointingFit fit;
    std::vector<Obs> obs(samples.size());
    int enter = 0;
    double raw = 0;
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        obs[i] = observation(samples[i]);
        if (!samples[i].used || obs[i].pole)
            continue;
        raw += obs[i].radius * obs[i].radius;
        ++enter;
    }
    fit.rmsBefore = enter > 0 ? std::sqrt(raw / enter) : 0;
    if (enter < 4)
    {
        fit.error = "At least 4 points away from the pole are required.";
        return fit;
    }

    bool active[kSkyTermCount] {};
    int nActive = 0;
    for (int i = 0; i < kSkyTermCount; ++i)
    {
        active[i] = selection.enabled[i];
        nActive += active[i] ? 1 : 0;
    }
    if (nActive == 0)
    {
        fit.error = "Turn on at least one term.";
        return fit;
    }

    Solved current;
    for (int guard = 0; guard < kSkyTermCount + 1; ++guard)
    {
        current = solveTerms(samples, obs, active, true);
        if (!current.ok)
        {
            int weakest = -1;
            double weakestNorm = 1e300;
            for (int i = 0; i < kSkyTermCount; ++i)
            {
                if (!active[i] || selection.forced[i])
                    continue;
                double norm = 0;
                for (std::size_t p = 0; p < samples.size(); ++p)
                {
                    if (!samples[p].used || obs[p].pole)
                        continue;
                    const SkyCorrection b = basis(samples[p], static_cast<SkyTerm>(i));
                    norm += b.dHaArcsec * b.dHaArcsec + b.dDecArcsec * b.dDecArcsec;
                }
                if (norm < weakestNorm)
                {
                    weakestNorm = norm;
                    weakest = i;
                }
            }
            if (weakest < 0)
            {
                fit.error = "The selected terms cannot be separated with these points.";
                return fit;
            }
            active[weakest] = false;
            FitNote note;
            note.term = skyTermName(static_cast<SkyTerm>(weakest));
            note.reason = "not determined by these points";
            fit.notes.push_back(note);
            continue;
        }

        int drop = -1;
        std::string why;
        double worst = -1;
        for (int i = 0; i < kSkyTermCount; ++i)
        {
            if (!active[i])
                continue;
            bool withoutOn[kSkyTermCount];
            for (int k = 0; k < kSkyTermCount; ++k)
                withoutOn[k] = active[k] && k != i;
            const Solved without = solveTerms(samples, obs, withoutOn, false);
            const double sdWith = populationRms(samples, obs, current.keep, current.sky);
            SkyCoeffs zero;
            for (int k = 0; k < kSkyTermCount; ++k)
            {
                if (withoutOn[k])
                    zero.v[k] = without.sky.v[k];
            }
            const double sdWithout = without.ok ? populationRms(samples, obs, current.keep, zero) : sdWith + 1.0;
            double maxCorr = 0;
            for (int k = 0; k < kSkyTermCount; ++k)
            {
                if (k != i && active[k])
                    maxCorr = std::max(maxCorr, std::fabs(current.corr[i][k]));
            }
            const bool lowers = sdWith < sdWithout - 1e-4;
            const bool significant = std::fabs(current.sky.v[i]) > 3.0 * current.sigma[i];
            const bool independent = maxCorr < 0.90;
            const bool pass = lowers && significant && independent;
            if (pass)
                continue;
            std::string reason;
            if (!lowers)
                reason = "does not lower the scatter";
            else if (!significant)
            {
                char buf[80];
                std::snprintf(buf, sizeof(buf), "|value| %.3g is not above 3 sigma (%.3g)", current.sky.v[i],
                              current.sigma[i]);
                reason = buf;
            }
            else
            {
                char buf[64];
                std::snprintf(buf, sizeof(buf), "correlation %.2f with another term", maxCorr);
                reason = buf;
            }
            if (selection.forced[i])
            {
                FitNote note;
                note.term = skyTermName(static_cast<SkyTerm>(i));
                note.reason = reason + "; kept because its switch was turned back on";
                note.kept = true;
                fit.notes.push_back(note);
                continue;
            }
            const double score = !independent ? maxCorr + 2.0 : (!significant ? 1.0 : 0.5);
            if (score > worst)
            {
                worst = score;
                drop = i;
                why = reason;
            }
        }
        if (drop < 0)
            break;
        active[drop] = false;
        FitNote note;
        note.term = skyTermName(static_cast<SkyTerm>(drop));
        note.reason = why;
        fit.notes.push_back(note);
    }

    if (!current.ok)
    {
        fit.error = "The selected terms cannot be separated with these points.";
        return fit;
    }
    fit.ok = true;
    fit.sky = current.sky;
    for (int i = 0; i < kSkyTermCount; ++i)
    {
        fit.kept[i] = active[i];
        fit.sigma[i] = current.sigma[i];
        if (!active[i])
            fit.sky.v[i] = 0;
    }
    fit.atcs = northernCoefficients(fit.sky);
    fit.rmsAfter = populationRms(samples, obs, current.keep, fit.sky);
    auto searchHarmonic = [&](bool xAxis, bool forced, const char *name) -> Harmonic
    {
        Harmonic best;
        double bestRms = fit.rmsAfter;
        for (int frequency = 1; frequency <= 20; ++frequency)
        {
            double ss = 0, cc = 0, sc = 0, rs = 0, rc = 0;
            int n = 0;
            for (std::size_t i = 0; i < samples.size(); ++i)
            {
                if (i >= current.keep.size() || !current.keep[i])
                    continue;
                const double angle = harmonicAngle(samples[i], xAxis, frequency);
                const double s = std::sin(angle);
                const double c = std::cos(angle);
                const SkyCorrection pred = pointingCorrection(samples[i], fit.sky, nullptr);
                const double resid = xAxis ? obs[i].ha - pred.dHaArcsec : obs[i].dec - pred.dDecArcsec;
                ss += s * s;
                cc += c * c;
                sc += s * c;
                rs += resid * s;
                rc += resid * c;
                ++n;
            }
            const double det = ss * cc - sc * sc;
            if (n < 4 || std::fabs(det) < 1e-8)
                continue;
            const double sine = (rs * cc - rc * sc) / det;
            const double cosine = (rc * ss - rs * sc) / det;
            const double magnitude = std::sqrt(sine * sine + cosine * cosine);
            const double limit = frequency <= 4 ? 900.0 : 200.0;
            if (magnitude > limit)
                continue;
            double phase = std::atan2(cosine, sine) * 180.0 / kPi;
            while (phase > 180.0)
                phase -= 360.0;
            while (phase < -180.0)
                phase += 360.0;
            Harmonic trial;
            trial.present = true;
            trial.frequency = frequency;
            trial.magnitude = magnitude;
            trial.phaseDeg = phase;
            AtcsCoeffs harm;
            if (xAxis)
                harm.x1 = trial;
            else
                harm.y1 = trial;
            const double rms = populationRms(samples, obs, current.keep, fit.sky);
            SkyCoeffs with = fit.sky;
            double sse = 0;
            int counted = 0;
            for (std::size_t i = 0; i < samples.size(); ++i)
            {
                if (i >= current.keep.size() || !current.keep[i])
                    continue;
                const SkyCorrection pred = pointingCorrection(samples[i], with, &harm);
                const double eH = obs[i].ha - pred.dHaArcsec;
                const double eD = obs[i].dec - pred.dDecArcsec;
                const double decRad = samples[i].atcsDecDeg * kPi / 180.0;
                const double skyH = eH * std::cos(decRad);
                sse += skyH * skyH + eD * eD;
                ++counted;
            }
            const double trialRms = counted > 0 ? std::sqrt(sse / counted) : rms;
            if (trialRms + 1e-4 < bestRms && (forced || magnitude > 1.0))
            {
                best = trial;
                bestRms = trialRms;
            }
        }
        if (!best.present)
        {
            FitNote note;
            note.term = name;
            note.reason = "no frequency lowered the scatter within the magnitude limit";
            fit.notes.push_back(note);
        }
        return best;
    };
    if (selection.x1)
        fit.atcs.x1 = searchHarmonic(true, selection.forceX1, "X1");
    if (selection.x2)
        fit.atcs.x2 = searchHarmonic(true, selection.forceX2, "X2");
    if (selection.y1)
        fit.atcs.y1 = searchHarmonic(false, selection.forceY1, "Y1");
    if (selection.y2)
        fit.atcs.y2 = searchHarmonic(false, selection.forceY2, "Y2");
    fit.pointUsed = current.keep;
    fit.used = 0;
    fit.rejected = 0;
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const bool keep = i < current.keep.size() && current.keep[i];
        if (keep)
            ++fit.used;
        else if (samples[i].used)
            ++fit.rejected;
    }
    return fit;
}

std::string formatPointsCsv(const std::vector<PointingSample> &samples)
{
    std::ostringstream out;
    out << "utc,lst,solved_ra,solved_dec,atcs_ra,atcs_dec,ha,alt,az,axial_x,axial_y,"
        << "orientation,dc_enabled,cal_blocking,used\n";
    for (const PointingSample &sample : samples)
    {
        char line[512];
        std::string orientation = sample.orientation;
        for (char &ch : orientation)
        {
            if (ch == ',')
                ch = ' ';
        }
        std::snprintf(line, sizeof(line),
                      "%.0f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%s,%s,%s,%d\n",
                      sample.utc, sample.lstHours, sample.solvedRaHours, sample.solvedDecDeg, sample.atcsRaHours,
                      sample.atcsDecDeg, sample.haHours, sample.altDeg, sample.azDeg, sample.axialXDeg, sample.axialYDeg,
                      orientation.c_str(), sample.dcEnabled ? "Yes" : "No", sample.calBlocking ? "Yes" : "No",
                      sample.used ? 1 : 0);
        out << line;
    }
    return out.str();
}

std::optional<std::vector<PointingSample>> parsePointsCsv(std::string_view text, std::string &error)
{
    std::string body(text);
    std::istringstream in(body);
    std::string header;
    if (!std::getline(in, header))
    {
        error = "The points file is empty.";
        return std::nullopt;
    }
    if (!header.empty() && header.back() == '\r')
        header.pop_back();
    if (header.find("solved_ra") == std::string::npos)
    {
        error = "The points file is missing its header.";
        return std::nullopt;
    }
    std::vector<PointingSample> samples;
    std::string line;
    int number = 1;
    while (std::getline(in, line))
    {
        ++number;
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.empty())
            continue;
        const std::vector<std::string> fields = splitComma(line);
        bool ok = true;
        PointingSample sample;
        sample.utc = fieldNumber(fields, 0, ok);
        sample.lstHours = fieldNumber(fields, 1, ok);
        sample.solvedRaHours = fieldNumber(fields, 2, ok);
        sample.solvedDecDeg = fieldNumber(fields, 3, ok);
        sample.atcsRaHours = fieldNumber(fields, 4, ok);
        sample.atcsDecDeg = fieldNumber(fields, 5, ok);
        sample.haHours = fieldNumber(fields, 6, ok);
        sample.altDeg = fieldNumber(fields, 7, ok);
        sample.azDeg = fieldNumber(fields, 8, ok);
        sample.axialXDeg = fieldNumber(fields, 9, ok);
        sample.axialYDeg = fieldNumber(fields, 10, ok);
        if (fields.size() < 15)
            ok = false;
        if (!ok)
        {
            error = "Line " + std::to_string(number) + " is not a points row.";
            return std::nullopt;
        }
        sample.orientation = fields[11];
        sample.dcEnabled = fields[12] == "Yes";
        sample.calBlocking = fields[13] == "Yes";
        sample.used = fields[14] != "0";
        samples.push_back(sample);
    }
    return samples;
}

std::optional<SkyAggregate> parseSkyAggregate(std::string_view text)
{
    const std::vector<std::string> fields = splitPipe(text);
    if (fields.size() < 5)
        return std::nullopt;
    SkyAggregate sky;
    auto ra = parseSexagesimal(fields[0]);
    auto dec = parseSexagesimal(fields[1]);
    auto ha = parseSexagesimal(fields[2]);
    auto alt = parseSexagesimal(fields[3]);
    auto az = parseSexagesimal(fields[4]);
    if (!ra || !dec || !ha || !alt || !az)
        return std::nullopt;
    sky.raHours = *ra;
    sky.decDeg = *dec;
    sky.haHours = *ha;
    sky.altDeg = *alt;
    sky.azDeg = *az;
    return sky;
}

std::optional<AxialAggregate> parseAxialAggregate(std::string_view text)
{
    const std::vector<std::string> fields = splitPipe(text);
    AxialAggregate axial;
    if (fields.size() >= 4)
    {
        auto x = parseSexagesimal(fields[2]);
        auto y = parseSexagesimal(fields[3]);
        if (x && y)
        {
            axial.xDeg = *x;
            axial.yDeg = *y;
            axial.orientation = fields[1];
            return axial;
        }
    }
    if (fields.size() >= 3)
    {
        auto x = parseSexagesimal(fields[0]);
        auto y = parseSexagesimal(fields[1]);
        if (x && y)
        {
            axial.xDeg = *x;
            axial.yDeg = *y;
            axial.orientation = fields[2];
            return axial;
        }
    }
    return std::nullopt;
}

} // namespace atcl
