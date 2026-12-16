/*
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

#include <cmath>
#include <string>

#include <gtest/gtest.h>

namespace
{

atcl::PointingSample sampleAt(double haHours, double decDeg, double altDeg)
{
    atcl::PointingSample sample;
    sample.lstHours = 12.0;
    sample.haHours = haHours;
    sample.atcsDecDeg = decDeg;
    sample.atcsRaHours = sample.lstHours - haHours;
    sample.altDeg = altDeg;
    sample.azDeg = 180.0;
    sample.axialXDeg = haHours * 15.0;
    sample.axialYDeg = decDeg;
    sample.orientation = "Primary";
    sample.used = true;
    return sample;
}

void applyTruth(atcl::PointingSample &sample, const atcl::SkyCoeffs &truth)
{
    const atcl::SkyCorrection corr = atcl::pointingCorrection(sample, truth, nullptr);
    const double trueHa = sample.haHours + corr.dHaArcsec / 54000.0;
    sample.solvedDecDeg = sample.atcsDecDeg + corr.dDecArcsec / 3600.0;
    sample.solvedRaHours = sample.lstHours - trueHa;
}

atcl::TermSelection only(atcl::SkyTerm term)
{
    atcl::TermSelection selection;
    selection.enabled[static_cast<int>(term)] = true;
    return selection;
}

} // namespace

TEST(PointingModel, NorthernConversionSigns)
{
    atcl::SkyCoeffs sky;
    sky.v[static_cast<int>(atcl::SkyTerm::IH)] = 10;
    sky.v[static_cast<int>(atcl::SkyTerm::ID)] = 10;
    sky.v[static_cast<int>(atcl::SkyTerm::NP)] = 5;
    sky.v[static_cast<int>(atcl::SkyTerm::CH)] = 4;
    sky.v[static_cast<int>(atcl::SkyTerm::DNP)] = 3;
    sky.v[static_cast<int>(atcl::SkyTerm::ME)] = 2;
    sky.v[static_cast<int>(atcl::SkyTerm::MA)] = 1;
    sky.v[static_cast<int>(atcl::SkyTerm::FO)] = 6;
    sky.v[static_cast<int>(atcl::SkyTerm::TF)] = 7;
    sky.v[static_cast<int>(atcl::SkyTerm::TX)] = 8;
    sky.v[static_cast<int>(atcl::SkyTerm::PHH)] = 9;
    sky.v[static_cast<int>(atcl::SkyTerm::PDD)] = 1;
    sky.v[static_cast<int>(atcl::SkyTerm::FL)] = 11;
    const atcl::AtcsCoeffs atcs = atcl::northernCoefficients(sky);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::IX)], 10.0, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::IY)], -10.0, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::YX)], 5.0, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::OY)], 4.0, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::YXD)], -3.0, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::SA)], -2.0, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::SH)], 1.0, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::FF)], -6.0, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::FS)], 7.0, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::FT)], 8.0, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::SX)], -9.0 * 2.0 * 3.14159265358979323846, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::SY)], -2.0 * 3.14159265358979323846, 1e-9);
    EXPECT_NEAR(atcs.v[static_cast<int>(atcl::AtcsTerm::FL)], 11.0, 1e-9);
}

TEST(PointingModel, FitRecoversIndexTerms)
{
    atcl::SkyCoeffs truth;
    truth.v[static_cast<int>(atcl::SkyTerm::IH)] = 30.0;
    truth.v[static_cast<int>(atcl::SkyTerm::ID)] = -20.0;
    std::vector<atcl::PointingSample> samples;
    for (int h = -3; h <= 3; ++h)
    {
        for (int d = 10; d <= 50; d += 10)
        {
            atcl::PointingSample sample = sampleAt(h * 0.8, d, 40.0);
            const double noise = 0.2 * std::sin(samples.size() * 1.7);
            applyTruth(sample, truth);
            sample.solvedRaHours -= noise / 54000.0;
            sample.solvedDecDeg += noise / 3600.0;
            samples.push_back(sample);
        }
    }
    atcl::TermSelection selection = only(atcl::SkyTerm::IH);
    selection.enabled[static_cast<int>(atcl::SkyTerm::ID)] = true;
    const atcl::PointingFit fit = atcl::fitPointingModel(samples, selection);
    ASSERT_TRUE(fit.ok) << fit.error;
    EXPECT_NEAR(fit.sky.v[static_cast<int>(atcl::SkyTerm::IH)], 30.0, 1.0);
    EXPECT_NEAR(fit.sky.v[static_cast<int>(atcl::SkyTerm::ID)], -20.0, 1.0);
    EXPECT_TRUE(fit.kept[static_cast<int>(atcl::SkyTerm::IH)]);
    EXPECT_TRUE(fit.kept[static_cast<int>(atcl::SkyTerm::ID)]);
    EXPECT_LT(fit.rmsAfter, fit.rmsBefore);
}

TEST(PointingModel, ClippingRejectsAWildPoint)
{
    std::vector<atcl::PointingSample> samples;
    atcl::SkyCoeffs truth;
    truth.v[static_cast<int>(atcl::SkyTerm::IH)] = 40.0;
    for (int i = 0; i < 12; ++i)
    {
        atcl::PointingSample sample = sampleAt(-2.0 + 0.3 * i, 20.0 + i, 35.0);
        applyTruth(sample, truth);
        samples.push_back(sample);
    }
    atcl::PointingSample wild = sampleAt(0.5, 25.0, 40.0);
    applyTruth(wild, truth);
    wild.solvedRaHours -= 2000.0 / 54000.0;
    samples.push_back(wild);
    const atcl::PointingFit fit = atcl::fitPointingModel(samples, only(atcl::SkyTerm::IH));
    ASSERT_TRUE(fit.ok) << fit.error;
    EXPECT_NEAR(fit.sky.v[static_cast<int>(atcl::SkyTerm::IH)], 40.0, 1.0);
    EXPECT_GE(fit.rejected, 1);
}

TEST(PointingModel, CsvRoundTrip)
{
    atcl::PointingSample sample = sampleAt(1.5, -12.25, 33.0);
    sample.utc = 1700000000;
    sample.solvedRaHours = 10.5;
    sample.solvedDecDeg = -12.0;
    sample.dcEnabled = true;
    sample.calBlocking = false;
    sample.used = true;
    sample.orientation = "Secondary";
    std::string error;
    const auto back = atcl::parsePointsCsv(atcl::formatPointsCsv({sample}), error);
    ASSERT_TRUE(back) << error;
    ASSERT_EQ(back->size(), 1u);
    EXPECT_NEAR((*back)[0].utc, sample.utc, 1e-6);
    EXPECT_NEAR((*back)[0].lstHours, sample.lstHours, 1e-6);
    EXPECT_NEAR((*back)[0].solvedRaHours, sample.solvedRaHours, 1e-6);
    EXPECT_NEAR((*back)[0].solvedDecDeg, sample.solvedDecDeg, 1e-6);
    EXPECT_NEAR((*back)[0].haHours, sample.haHours, 1e-6);
    EXPECT_NEAR((*back)[0].axialXDeg, sample.axialXDeg, 1e-6);
    EXPECT_EQ((*back)[0].orientation, "Secondary");
    EXPECT_TRUE((*back)[0].dcEnabled);
    EXPECT_FALSE((*back)[0].calBlocking);
    EXPECT_TRUE((*back)[0].used);
}

TEST(PointingModel, Ranges)
{
    EXPECT_TRUE(atcl::geometricInRange(atcl::AtcsTerm::IX, 1800));
    EXPECT_FALSE(atcl::geometricInRange(atcl::AtcsTerm::IX, 1801));
    EXPECT_TRUE(atcl::geometricInRange(atcl::AtcsTerm::SA, -900));
    EXPECT_FALSE(atcl::geometricInRange(atcl::AtcsTerm::SA, 901));
    EXPECT_TRUE(atcl::harmonicInRange(4, 900, 180));
    EXPECT_FALSE(atcl::harmonicInRange(5, 201, 0));
    EXPECT_FALSE(atcl::harmonicInRange(0, 10, 0));
    EXPECT_FALSE(atcl::harmonicInRange(3, 10, 181));
}

TEST(PointingModel, AggregateParsers)
{
    const auto sky = atcl::parseSkyAggregate("05:30:00.0|+30:00:00|01:00:00|+40:00:00|180:00:00");
    ASSERT_TRUE(sky);
    EXPECT_NEAR(sky->raHours, 5.5, 1e-6);
    EXPECT_NEAR(sky->decDeg, 30.0, 1e-6);
    EXPECT_NEAR(sky->haHours, 1.0, 1e-6);
    EXPECT_NEAR(sky->altDeg, 40.0, 1e-6);
    EXPECT_NEAR(sky->azDeg, 180.0, 1e-6);
    EXPECT_FALSE(atcl::parseSkyAggregate("not-a-reply"));

    const auto axial = atcl::parseAxialAggregate("No|Primary|+12:00:00|+45:00:00|0|0");
    ASSERT_TRUE(axial);
    EXPECT_NEAR(axial->xDeg, 12.0, 1e-6);
    EXPECT_NEAR(axial->yDeg, 45.0, 1e-6);
    EXPECT_EQ(axial->orientation, "Primary");
}
