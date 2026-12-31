#ifndef SBS_PARALLAX_OFFSET_H_
#define SBS_PARALLAX_OFFSET_H_

// forward declarations
namespace sbsearch
{
    class Observatory;
    namespace ephemeris
    {
        class Ephemeris;
    }
}

namespace sbsearch::ephemeris
{
    // Offset the ephemeris for parallax.
    Ephemeris parallax_offset(const Ephemeris &eph, const Observatory &observatory);
}

#endif