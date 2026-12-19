#ifndef SBS_PARALLAX_OFFSET_H_
#define SBS_PARALLAX_OFFSET_H_

#include "sbsearch/ephemeris/ephemeris.h"
#include "sbsearch/observatory.h"

namespace sbsearch::ephemeris
{
    // Offset the ephemeris for parallax.
    Ephemeris parallax_offset(const Ephemeris &eph, const Observatory &observatory);
}

#endif