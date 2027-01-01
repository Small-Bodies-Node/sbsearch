#include <gtest/gtest.h>

#include "sbsearch/constants.h"
#include "sbsearch/units.h"

namespace sbsearch::units
{
    TEST(UnitsTests, Angles)
    {
        EXPECT_EQ(convert(Angular::rad, Angular::rad), 1.0);
        EXPECT_EQ(convert(Angular::rad, Angular::deg), 180 / PI);
        EXPECT_EQ(convert(Angular::deg, Angular::arcmin), 60);
        EXPECT_EQ(convert(Angular::arcmin, Angular::arcsec), 60);
        EXPECT_EQ(convert(Angular::hour, Angular::deg), 15);
    }
}
