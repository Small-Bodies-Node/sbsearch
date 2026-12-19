#ifndef SBS_SBSEPHEMERIS_INTERPOLATE_H_
#define SBS_SBSEPHEMERIS_INTERPOLATE_H_

#include "sbsearch/config.h"
#include "sbsearch/date.h"
#include "sbsearch/ephemeris/ephemeris.h"
#include "sbsearch/sbsearch.h"

using namespace sbsearch;
using sbsearch::ephemeris::Ephemeris;

namespace sbsearch::sbs_ephemeris
{
    // helper for ephemeris interpolation: step is in units of days
    Ephemeris::Data interpolate(Ephemeris &eph, const Date start, const Date stop, const double step);
}

#endif