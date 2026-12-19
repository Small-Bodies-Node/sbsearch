#include <string>

#include "sbsearch/exceptions.h"
#include "sbsearch/observation.h"
#include "sbsearch/sbsdb.h"
#include "sbsearch/sbsearch.h"
#include "sbsearch/ephemeris/ephemeris.h"

using sbsearch::ephemeris::Ephemeris;
using sbsearch::sbsdb::Postgresql;

namespace sbsearch
{
    template <typename SBSDB>
    void SBSearch<SBSDB>::add_ephemeris(Ephemeris &eph)
    {
        if (sbsdb::count::ephemeris(&db_, eph.target(), eph.data().front().mjd, eph.data().back().mjd) != 0)
            throw EphemerisError("data already present in database for target and date range: " +
                                 eph.target().to_string() + ", " +
                                 std::to_string(eph.data().front().mjd) + ", " +
                                 std::to_string(eph.data().back().mjd));

        sbsdb::add::ephemeris(&db_, eph);
    }

    template <typename SBSDB>
    void SBSearch<SBSDB>::add_observations(Observations &observations)
    {
        index_observations(observations);
        sbsdb::add::observations(&db_, observations);
    }

    template void SBSearch<Postgresql>::add_ephemeris(Ephemeris &);
    template void SBSearch<Postgresql>::add_observations(Observations &);
}