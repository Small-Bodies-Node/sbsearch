#ifndef SBS_EPHEMERIS_SPLIT_H_
#define SBS_EPHEMERIS_SPLIT_H_

#include <vector>

using std::vector;

// forward declarations
namespace sbsearch::ephemeris
{
    class Ephemeris;
}

namespace sbsearch::ephemeris
{
    // Split ephemeris in segments of approximate length `length` in degrees and `time` in days.
    vector<Ephemeris> split(const Ephemeris &eph, const double length, const double time);
}

#endif
