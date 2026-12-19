#include "sbsearch/config.h"

#include "sbsearch/observatory.h"
#include "sbsearch/vertices.h"
#include "sbsearch/ephemeris/ephemeris.h"
#include "sbsearch/ephemeris/parallax_offset.h"

namespace sbsearch::ephemeris
{
    Ephemeris parallax_offset(const Ephemeris &eph, const Observatory &observatory)
    {
        Ephemeris::Data data(eph.data());
        for (auto &d : data)
        {
            const S2LatLng coords = observatory.parallax(
                make_latlng(d), d.mjd, d.delta);
            d.radec(coords.Normalized().ToPoint());
        }
        return {eph.target(), data, eph.format};
    }
}